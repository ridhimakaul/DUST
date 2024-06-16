#include <iostream>
#include <cuda.h>
#include <math.h>
#include <cuda_runtime.h>

__device__ __constant__ float const_one_4pi = 1.0f / (4.0f * M_PI);
__device__ __constant__ float const_15_8pi = 15.0f/(4.0f*M_PI);
__device__ __constant__  bool d_use_vs;  
__device__ __constant__  bool d_use_divfilt;  
__device__ __constant__  bool d_use_vd;  
__device__ __constant__ float d_nu_inf;

__device__ void cross(const float* a, const float* b, float* cross_v) {
    cross_v[0] = a[1] * b[2] - a[2] * b[1];
    cross_v[1] = a[2] * b[0] - a[0] * b[2];
    cross_v[2] = a[0] * b[1] - a[1] * b[0];
}

__device__ void dot_product(const float* a, const float* b, float* prod_v) {
    prod_v[0] =  a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

extern "C" {
    void UpdateFMM(
        // Octree Matrix
        int nleaves,
        int *p_octree_leaves, int octree_leaves_row, int octree_leaves_col,
        float *p_octree_leaf_cen, int octree_leaf_cen_row, int octree_leaf_cen_col,
        int size_exp_octree,
        int *p_octree_neighbours, int octree_neighbours_row, int octree_neighbours_col,
        int ncells_tot,
        int octree_cell_start[],
        int octree_cell_npart[],
        int octree_cell_particles_id_size,
        int octree_cell_particles_id[],
        int *p_octree_leaf_neigh, int octree_leaf_neigh_row, int octree_leaf_neigh_col,
        // multipole expansion
        float p_mp_b[],
        float p_mp_c[],
        int p_pexp_pwr[],
        // Particle quantities
        int npart,
        float particle_cen[], 
        float particle_dir[], 
        float particle_Vortex[],
        float particle_mag[], 
        float particle_vol[],
        // Output quantities
        float* result_vel, 
        float* result_rotu, 
        float* result_stretch, 
        float* result_diff,
        // Boolean
        bool use_vs, 
        bool use_divfilt, 
        bool use_vd,
        float nu_inf);
}

__device__ void ComputeQuantites(float *pos_q, float *rVortex_q, 
                                         float *dir_q,  float *mag_q,
                                        float *pos_p, float *alpha_p, float *rVortex_p,
                                        float *vol_p, float *vol_q,
                                        float *vels, float *stretch,float *rotu, float *diff){
    float dist[3] = {0.0f, 0.0f, 0.0f};
    float cross_v[3] = {0.0f, 0.0f, 0.0f};
    float vecprod_2[3] = {0.0f, 0.0f, 0.0f};
    float this_alpha[3] = {0.0f, 0.0f, 0.0f};
    float alpha[3] = {0.0f, 0.0f, 0.0f};
    float dot_prod[1] = {0.0f};
    float distn = 0.0f;
    float distn_r = 0.0f;
    float r_squared = 0.0f;
    float r_vort_squared = 0.0f;
    float eta = 0.0f;
    float c = 0.0f;
    float d = 0.0f;
    
    // ** update velocity ** 
    dist[0] = pos_p[0] - pos_q[0];
    dist[1] = pos_p[1] - pos_q[1];
    dist[2] = pos_p[2] - pos_q[2];

    distn = sqrtf(dist[0] * dist[0] + dist[1] * dist[1] + dist[2] * dist[2]);
    r_squared = distn * distn;
    r_vort_squared = rVortex_q[0] * rVortex_q[0];
    distn_r = sqrtf(r_squared + r_vort_squared);

   c = -1.0f/powf(distn_r,3.0f);
   d = 3.0f/powf(distn_r,5.0f);

    // HOA Kernel 
    //c =     -(r_squared + 2.5f*r_vort_squared)/powf(distn, 5.0f);
    //d = 3.0f*(r_squared + 3.5f*r_vort_squared)/powf(distn, 7.0f); 
    //// ** update velocity **
    cross(dist, &dir_q[0], cross_v);
    vels[0]=vels[0]+(c * cross_v[0] * mag_q[0]) * const_one_4pi;
    vels[1]=vels[1]+(c * cross_v[1] * mag_q[0]) * const_one_4pi;
    vels[2]=vels[2]+(c * cross_v[2] * mag_q[0]) * const_one_4pi;
    // ** update stretch **
    this_alpha[0] = mag_q[0] * dir_q[0];
    this_alpha[1] = mag_q[0] * dir_q[1];
    this_alpha[2] = mag_q[0] * dir_q[2];
    // ** update stretch **
    if (d_use_vs) {
        cross(alpha_p, this_alpha, cross_v);
        dot_product(dist, cross_v, dot_prod);
        stretch[0]=stretch[0]-(c * cross_v[0] + d * dist[0] * dot_prod[0]) * const_one_4pi;
        stretch[1]=stretch[1]-(c * cross_v[1] + d * dist[1] * dot_prod[0]) * const_one_4pi;
        stretch[2]=stretch[2]-(c * cross_v[2] + d * dist[2] * dot_prod[0]) * const_one_4pi;
    };
    // ** update rotu **
    if (d_use_divfilt) {
        cross(dist, this_alpha, cross_v);
        cross(dist,cross_v,vecprod_2);
        rotu[0]=rotu[0]+ (-2.0f * c * this_alpha[0] + d * vecprod_2[0]) * const_one_4pi;
        rotu[1]=rotu[1]+ (-2.0f * c * this_alpha[1] + d * vecprod_2[1]) * const_one_4pi;
        rotu[2]=rotu[2]+ (-2.0f * c * this_alpha[2] + d * vecprod_2[2]) * const_one_4pi;
    };
    // ** update diffusion **
    if (d_use_vd) {
        //diffusion (PSE) ** (careful with signularities! if l.306 mod_wake_test not implemented yet)
        eta = const_15_8pi / (powf(powf((distn /rVortex_q[0]), 2) + 1.0f, 3.5f));
        eta = eta/powf(rVortex_q[0], 3);
        //check volumes 
        diff[0]=diff[0] + 1.0f / r_vort_squared * (vol_p[0] * this_alpha[0] - vol_q[0] * alpha_p[0]) * eta*2*d_nu_inf;
        diff[1]=diff[1] + 1.0f / r_vort_squared * (vol_p[0] * this_alpha[1] - vol_q[0] * alpha_p[1]) * eta*2*d_nu_inf;
        diff[2]=diff[2] + 1.0f / r_vort_squared * (vol_p[0] * this_alpha[2] - vol_q[0] * alpha_p[2]) * eta*2*d_nu_inf;
    };
};

__global__ void ComputeVelGPU(
    int nleaves, int size_exp_octree,
    int *octree_leaves, int leaves_rows, int leaves_cols,
    float *octree_leaf_cen, int cen_rows, int cen_cols,
    int *octree_neighbours, int neighbours_rows, int neighbours_cols,
    int *octree_leaf_neigh, int leaf_neigh_rows, int leaf_neigh_cols, 
    int *octree_cell_start, int ncells_tot,
    int *octree_cell_npart, int *octree_cell_particles_id, int octree_cell_particles_id_size,
    float *mp_b, float *mp_c, int *pexp_pwr,
    float *cen, float *dir, float *Vortex, float *mag, float *vol,
    float *vel, float *rotu, float *stretch, float *diff) {
    
    
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    
    if (i < nleaves){
        int cell_idx = 0;
        int part_p_start_idx = 0;

        int cell_neigh_idx = 0;

        int part_p_idx = 0;
        int neigh_idx = 0;
        int part_start_idx = 0;
        int n_of_particles = 0;
        int part_q_idx = 0;

        float pos_q[3] = {0.0f, 0.0f, 0.0f};
        float dir_q[3] = {0.0f, 0.0f, 0.0f};
        float alpha_q[3] = {0.0f, 0.0f, 0.0f};
        float rVortex_q[1] =  {0.0f};
        float vol_q[1] = {0.0f};
        float mag_q[1] = {0.0f};

        float prod_multipole = 0.0f;


        int neighbouring_size = 27; 

        cell_idx = octree_leaves[i + 1*leaves_rows];
        part_p_start_idx = octree_cell_start[cell_idx - 1];

        if (octree_cell_npart[cell_idx - 1] > 0){
            for (int j = 0; j < octree_cell_npart[cell_idx - 1]+1; j++){
                part_p_idx = octree_cell_particles_id[part_p_start_idx + j-2]-1;
                float vel_tmp[3]     = {0.0f, 0.0f, 0.0f};
                float stretch_tmp[3] = {0.0f, 0.0f, 0.0f};
                float diff_tmp[3]    = {0.0f, 0.0f, 0.0f};
                float grad_tmp[9]    = {0.0f, 0.0f, 0.0f,0.0f, 0.0f, 0.0f,0.0f, 0.0f, 0.0f};
                float rotu_tmp[3]    = {0.0f, 0.0f, 0.0f};

                float pos_p[3] = {0.0f, 0.0f, 0.0f};
                float dir_p[3] = {0.0f, 0.0f, 0.0f};
                float alpha_p[3] = {0.0f, 0.0f, 0.0f};
                float cen_leaf[3] = {0.0f, 0.0f, 0.0f};
                float dist[3] = {0.0f, 0.0f, 0.0f};
                float rVortex_p[1] = {0.0f};
                float vol_p[1] = {0.0f};
                float mag_p[1] = {0.0f};
    
                // get the particle position
                pos_p[0] = cen[part_p_idx*3    ];  
                pos_p[1] = cen[part_p_idx*3 + 1];
                pos_p[2] = cen[part_p_idx*3 + 2]; 
                // get the particle direction
                dir_p[0] = dir[part_p_idx*3    ]; 
                dir_p[1] = dir[part_p_idx*3 + 1];
                dir_p[2] = dir[part_p_idx*3 + 2]; 
                // get the particle intensity 
                alpha_p[0] = mag[part_p_idx] * dir_p[0];
                alpha_p[1] = mag[part_p_idx] * dir_p[1];
                alpha_p[2] = mag[part_p_idx] * dir_p[2]; 
   
                // get the particle radius
                rVortex_p[0] = Vortex[part_p_idx];
                // get the particle volume
                vol_p[0] = vol[part_p_idx];
                mag_p[0] = mag[part_p_idx];
                // get center of leaf
                cen_leaf[0] = octree_leaf_cen[i + 0*cen_rows];  
                cen_leaf[1] = octree_leaf_cen[i + 1*cen_rows];
                cen_leaf[2] = octree_leaf_cen[i + 2*cen_rows];

                // distance between particle and leaf cen 
                dist[0] = pos_p[0] - cen_leaf[0];
                dist[1] = pos_p[1] - cen_leaf[1];
                dist[2] = pos_p[2] - cen_leaf[2];
                //////////////////// WIP ////////////////////

                for (int k = 0; k < size_exp_octree; k++){
                    // can't use powf for the numerical precision, it gives nan
                    prod_multipole =  __dmul_rn( __dmul_rn(pow(dist[0], pexp_pwr[k *3]),pow(dist[1], pexp_pwr[k *3 + 1])),pow(dist[2], pexp_pwr[k *3 + 2]));
                    //printf("%.8f\n",     prod_multipole);
                    // velocity 
                    vel_tmp[0] = fma(mp_b[i*3*size_exp_octree + k*3],prod_multipole,vel_tmp[0]);
                    vel_tmp[1] = fma(mp_b[i*3*size_exp_octree + k*3+1],prod_multipole,vel_tmp[1]);
                    vel_tmp[2] = fma(mp_b[i*3*size_exp_octree + k*3+2],prod_multipole,vel_tmp[2]);
                    // gradient 
                    grad_tmp[0] = fma(mp_c[i*9*size_exp_octree + k*9],prod_multipole,grad_tmp[0]);
                    grad_tmp[1] = fma(mp_c[i*9*size_exp_octree + k*9+1],prod_multipole,grad_tmp[1]);
                    grad_tmp[2] = fma(mp_c[i*9*size_exp_octree + k*9+2],prod_multipole,grad_tmp[2]);
                    grad_tmp[3] = fma(mp_c[i*9*size_exp_octree + k*9+3],prod_multipole,grad_tmp[3]);
                    grad_tmp[4] = fma(mp_c[i*9*size_exp_octree + k*9+4],prod_multipole,grad_tmp[4]);
                    grad_tmp[5] = fma(mp_c[i*9*size_exp_octree + k*9+5],prod_multipole,grad_tmp[5]);
                    grad_tmp[6] = fma(mp_c[i*9*size_exp_octree + k*9+6],prod_multipole,grad_tmp[6]);
                    grad_tmp[7] = fma(mp_c[i*9*size_exp_octree + k*9+7],prod_multipole,grad_tmp[7]);
                    grad_tmp[8] = fma(mp_c[i*9*size_exp_octree + k*9+8],prod_multipole,grad_tmp[8]); 
                }
                // stretch alpha*grad^T 
                stretch_tmp[0] = stretch_tmp[0] + alpha_p[0]*grad_tmp[0] + alpha_p[1]*grad_tmp[1] + alpha_p[2]*grad_tmp[2];
                stretch_tmp[1] = stretch_tmp[1] + alpha_p[0]*grad_tmp[3] + alpha_p[1]*grad_tmp[4] + alpha_p[2]*grad_tmp[5];
                stretch_tmp[2] = stretch_tmp[2] + alpha_p[0]*grad_tmp[6] + alpha_p[1]*grad_tmp[7] + alpha_p[2]*grad_tmp[8]; 
                // gradcross 
                rotu_tmp[0] = grad_tmp[5] - grad_tmp[7]; 
                rotu_tmp[1] = grad_tmp[6] - grad_tmp[2]; 
                rotu_tmp[2] = grad_tmp[1] - grad_tmp[3]; 

                //printf("%i %f\n", i,  rotu_tmp[0]);
                //printf("%f\n",    rotu_tmp[0]);
                
                // interact with all the neighbouring cell particles 
                for (int h = 0; h < neighbouring_size; h++){
                    // get the index of the neighbour cell
                    neigh_idx = octree_neighbours[i +  h*neighbours_rows];
                    if (neigh_idx > 0){
                        part_start_idx = octree_cell_start[neigh_idx-1]; // get the index of the first particle in the neighbour cell 
                        n_of_particles = octree_cell_npart[neigh_idx-1]; // get the number of particles in the neighbour cell
                        for (int m = 0; m < n_of_particles; m++){
                            // get particles idx 
                            part_q_idx = octree_cell_particles_id[part_start_idx + m - 1]-1;   
                            // get quantities of the particle 
                            pos_q[0] = cen[part_q_idx*3    ];
                            pos_q[1] = cen[part_q_idx*3 + 1];
                            pos_q[2] = cen[part_q_idx*3 + 2];
                            dir_q[0] = dir[part_q_idx*3    ];
                            dir_q[1] = dir[part_q_idx*3 + 1];
                            dir_q[2] = dir[part_q_idx*3 + 2];
                            mag_q[0] = mag[part_q_idx];
                            alpha_q[0] = mag_q[0]*dir_q[0];
                            alpha_q[1] = mag_q[0]*dir_q[1];
                            alpha_q[2] = mag_q[0]*dir_q[2]; 
                            rVortex_q[0] = Vortex[part_q_idx];
                            vol_q[0] = vol[part_q_idx]; 
                            ComputeQuantites(pos_q, rVortex_q, dir_q, mag_q,
                                        pos_p, alpha_p, rVortex_p, vol_p, vol_q, 
                                        vel_tmp, stretch_tmp, rotu_tmp, diff_tmp);
                        }
                    }
                } 
                
                int neigh_idx = 0 ;
                // interact with the leaf neighbours 
                for (int ie = 0; ie < leaf_neigh_cols; ie++){
                    neigh_idx = octree_leaf_neigh[i + ie*leaf_neigh_rows]-1;
                    if (neigh_idx > 0){
                        cell_neigh_idx = octree_leaves[neigh_idx +  1*leaves_rows];
                        part_start_idx = octree_cell_start[cell_neigh_idx - 1];
                        n_of_particles = octree_cell_npart[cell_neigh_idx - 1];
                        if (n_of_particles > 0){
                            for (int ip = 0; ip < n_of_particles; ip++){
                                part_q_idx = octree_cell_particles_id[part_start_idx + ip - 1]-1;
                                // get quantities of the particle 
                                pos_q[0] = cen[part_q_idx*3    ];
                                pos_q[1] = cen[part_q_idx*3 + 1];
                                pos_q[2] = cen[part_q_idx*3 + 2];
                                dir_q[0] = dir[part_q_idx*3    ];
                                dir_q[1] = dir[part_q_idx*3 + 1];
                                dir_q[2] = dir[part_q_idx*3 + 2];
                                mag_q[0] = mag[part_q_idx];
                                alpha_q[0] = mag_q[0]*dir_q[0];
                                alpha_q[1] = mag_q[0]*dir_q[1];
                                alpha_q[2] = mag_q[0]*dir_q[2]; 
                                rVortex_q[0] = Vortex[part_q_idx];
                                vol_q[0] = vol[part_q_idx]; 
                                ComputeQuantites(pos_q, rVortex_q, dir_q, mag_q,
                                        pos_p, alpha_p, rVortex_p, vol_p, vol_q, 
                                        vel_tmp, stretch_tmp, rotu_tmp, diff_tmp);
                            }
                        }
                    }
                }
                // interact with the particles inside the cell 
                int cell_idx_part =  octree_leaves[i + 2*leaves_rows];
                for (int is = 0; is < cell_idx_part; is++){
                    // get the index of the particle_q 
                    part_start_idx = octree_cell_start[cell_idx - 1];
                    part_q_idx = octree_cell_particles_id[part_start_idx + is-1]-1;
                    if (part_q_idx != part_p_idx){
                        // get quantities of the particle 
                        pos_q[0] = cen[part_q_idx*3    ];
                        pos_q[1] = cen[part_q_idx*3 + 1];
                        pos_q[2] = cen[part_q_idx*3 + 2];
                        dir_q[0] = dir[part_q_idx*3    ];
                        dir_q[1] = dir[part_q_idx*3 + 1];
                        dir_q[2] = dir[part_q_idx*3 + 2];
                        mag_q[0] = mag[part_q_idx];
                        alpha_q[0] = mag_q[0]*dir_q[0];
                        alpha_q[1] = mag_q[0]*dir_q[1];
                        alpha_q[2] = mag_q[0]*dir_q[2]; 
                        rVortex_q[0] = Vortex[part_q_idx];
                        vol_q[0] = vol[part_q_idx]; 
                        ComputeQuantites(pos_q, rVortex_q, dir_q, mag_q,
                                        pos_p, alpha_p, rVortex_p, vol_p, vol_q, 
                                        vel_tmp, stretch_tmp, rotu_tmp, diff_tmp);
                    }
                }
                vel[part_p_idx*3    ]     = vel_tmp[0]; 
                vel[part_p_idx*3 + 1]     = vel_tmp[1];
                vel[part_p_idx*3 + 2]     = vel_tmp[2]; 
                stretch[part_p_idx*3    ] = stretch_tmp[0];
                stretch[part_p_idx*3 + 1] = stretch_tmp[1];
                stretch[part_p_idx*3 + 2] = stretch_tmp[2];      
                rotu[part_p_idx*3    ]    = rotu_tmp[0];
                rotu[part_p_idx*3 + 1]    = rotu_tmp[1];
                rotu[part_p_idx*3 + 2]    = rotu_tmp[2];
                diff[part_p_idx*3    ]    = diff_tmp[0];  
                diff[part_p_idx*3 + 1]    = diff_tmp[1];
                diff[part_p_idx*3 + 2]    = diff_tmp[2]; 
            }
        }
    }
} 

void UpdateFMM(
        // Octree Matrix
        int nleaves,
        int *p_octree_leaves, int octree_leaves_row, int octree_leaves_col,
        float *p_octree_leaf_cen, int octree_leaf_cen_row, int octree_leaf_cen_col,
        int size_exp_octree,
        int *p_octree_neighbours, int octree_neighbours_row, int octree_neighbours_col,
        int ncells_tot,
        int octree_cell_start[],
        int octree_cell_npart[],
        int octree_cell_particles_id_size, 
        int octree_cell_particles_id[],
        int *p_octree_leaf_neigh, int octree_leaf_neigh_row, int octree_leaf_neigh_col,
        // multipole expansion
        float p_mp_b[],
        float p_mp_c[],
        int p_pexp_pwr[],
        // Particle quantities
        int npart,
        float particle_cen[], 
        float particle_dir[], 
        float particle_Vortex[],
        float particle_mag[], 
        float particle_vol[],
        // Output quantities
        float* result_vel, 
        float* result_rotu, 
        float* result_stretch, 
        float* result_diff,
        // Boolean
        bool use_vs, 
        bool use_divfilt, 
        bool use_vd,
        float nu_inf){
    /*
    // Convert the column-major order array to a 2D array
    int octree_leaves[octree_leaves_row][octree_leaves_col];
    float octree_leaf_cen[octree_leaf_cen_row][octree_leaf_cen_col];
    int octree_neighbours[octree_neighbours_row][octree_neighbours_col];
    int octree_leaf_neigh[octree_leaf_neigh_row][octree_leaf_neigh_col];

    for (size_t i = 0; i < octree_leaves_row; i++) {
        for (size_t j = 0; j < octree_leaves_col; j++) {
            octree_leaves[i][j] = p_octree_leaves[i + j * octree_leaves_row];
        }
    }
       /*
    for (size_t i = 0; i < octree_leaf_cen_row; i++) {
        for (size_t j = 0; j < octree_leaf_cen_col; j++) {
            octree_leaf_cen[i][j] = p_octree_leaf_cen[i + j * octree_leaf_cen_row];
        }
    }
    for (size_t i = 0; i < octree_neighbours_row; i++) {
        for (size_t j = 0; j < octree_neighbours_col; j++) {
            octree_neighbours[i][j] = p_octree_neighbours[i + j * octree_neighbours_row];
        }
    }
    for (size_t i = 0; i < octree_leaf_neigh_row; i++) {
        for (size_t j = 0; j < octree_leaf_neigh_col; j++) {
            octree_leaf_neigh[i][j] = p_octree_leaf_neigh[i + j * octree_leaf_neigh_row];
        }
    }*/

    float *d_mp_b, *d_mp_c;
    int *d_pexp_pwr;

    float *d_cen, *d_dir, *d_mag, *d_rVortex, *d_vol, *d_stretch, *d_rotu, *d_vels, *d_diff;

    int *d_octree_leaves, *d_octree_neighbours, *d_octree_leaf_neigh;
    float *d_octree_leaf_cen;

    int   *d_octree_cell_start,  *d_octree_cell_npart, *d_octree_cell_particles_id;
    
    cudaError_t cudaStatus;
    // Copy data from host to constant memory
    cudaMemcpyToSymbol(d_use_vs, &use_vs, sizeof(bool));    
    cudaMemcpyToSymbol(d_use_divfilt, &use_divfilt, sizeof(bool)); 
    cudaMemcpyToSymbol(d_use_vd, &use_vd, sizeof(bool)); 
    cudaMemcpyToSymbol(d_nu_inf, &nu_inf, sizeof(float));    

    // Allocate 2D arrays on the GPU
    cudaMalloc(&d_octree_leaves, octree_leaves_row * octree_leaves_col * sizeof(int));
    cudaMalloc(&d_octree_leaf_cen, octree_leaf_cen_row * octree_leaf_cen_col * sizeof(float));
    cudaMalloc(&d_octree_neighbours, octree_neighbours_row * octree_neighbours_col * sizeof(int));
    cudaMalloc(&d_octree_leaf_neigh, octree_leaf_neigh_row * octree_leaf_neigh_col * sizeof(int));
    // Allocate multiple expasion arrays
    cudaMalloc(&d_mp_b, 3*size_exp_octree*nleaves * sizeof(float));
    cudaMalloc(&d_mp_c, 9*size_exp_octree*nleaves * sizeof(float));
    cudaMalloc(&d_pexp_pwr, 3*size_exp_octree * sizeof(int));
    // Allocate quantities arrays 
    cudaMalloc(&d_octree_cell_start,       sizeof(int) * ncells_tot);
    cudaMalloc(&d_octree_cell_npart,       sizeof(int) * ncells_tot);
    cudaMalloc(&d_octree_cell_particles_id,sizeof(int) * octree_cell_particles_id_size);
    cudaMalloc(&d_cen,     sizeof(float) * 3 * npart);
    cudaMalloc(&d_dir,     sizeof(float) * 3 * npart);
    cudaMalloc(&d_stretch, sizeof(float) * 3 * npart);
    cudaMalloc(&d_rotu,    sizeof(float) * 3 * npart);
    cudaMalloc(&d_vels,    sizeof(float) * 3 * npart);
    cudaMalloc(&d_diff,    sizeof(float) * 3 * npart);
    cudaMalloc(&d_mag,     sizeof(float) * 1 * npart);
    cudaMalloc(&d_rVortex, sizeof(float) * 1 * npart);
    cudaMalloc(&d_vol,     sizeof(float) * 1 * npart);

    // Copy the 2D arrays from host to device
    cudaMemcpy(d_octree_leaves, p_octree_leaves, octree_leaves_row * octree_leaves_col * sizeof(int), cudaMemcpyHostToDevice);
    cudaMemcpy(d_octree_leaf_cen, p_octree_leaf_cen, octree_leaf_cen_row * octree_leaf_cen_col * sizeof(float), cudaMemcpyHostToDevice); 
    cudaMemcpy(d_octree_neighbours, p_octree_neighbours, octree_neighbours_row * octree_neighbours_col * sizeof(int), cudaMemcpyHostToDevice); 
    cudaMemcpy(d_octree_leaf_neigh, p_octree_leaf_neigh, octree_leaf_neigh_row * octree_leaf_neigh_col * sizeof(int), cudaMemcpyHostToDevice);
    // Copy the multiple expasion arrays from host to device
    cudaMemcpy(d_mp_b, p_mp_b,3*size_exp_octree*nleaves * sizeof(float),cudaMemcpyHostToDevice);
    cudaMemcpy(d_mp_c, p_mp_c,9*size_exp_octree*nleaves * sizeof(float),cudaMemcpyHostToDevice);
    cudaMemcpy(d_pexp_pwr, p_pexp_pwr,3*size_exp_octree * sizeof(int),cudaMemcpyHostToDevice);
    // copy the data from the host to the device (input)
    cudaMemcpy(d_octree_cell_start, octree_cell_start, sizeof(int) * ncells_tot,cudaMemcpyHostToDevice);
    cudaMemcpy(d_octree_cell_npart,octree_cell_npart , sizeof(int) * ncells_tot,cudaMemcpyHostToDevice);
    cudaMemcpy(d_octree_cell_particles_id,octree_cell_particles_id,sizeof(int) * octree_cell_particles_id_size,cudaMemcpyHostToDevice);
    cudaMemcpy(d_cen, particle_cen,       sizeof(float) * 3 * npart, cudaMemcpyHostToDevice);
    cudaMemcpy(d_dir, particle_dir,       sizeof(float) * 3 * npart, cudaMemcpyHostToDevice);
    cudaMemcpy(d_mag, particle_mag,       sizeof(float) * 1 * npart, cudaMemcpyHostToDevice);
    cudaMemcpy(d_rVortex, particle_Vortex,sizeof(float) * 1 * npart, cudaMemcpyHostToDevice);
    cudaMemcpy(d_vol, particle_vol,       sizeof(float) * 1 * npart, cudaMemcpyHostToDevice);

    cudaStatus = cudaGetLastError();
    if (cudaStatus != cudaSuccess) {
        fprintf(stderr, "1---kernel launch failed: %s\n", cudaGetErrorString(cudaStatus));
    }

    // Kernel invocation
    //dim3 threadsPerBlock(16, 16);
    //dim3 numBlocks(
    //    (max(max(octree_leaves_row, octree_leaf_cen_row), max(octree_neighbours_row, octree_leaf_neigh_row)) + threadsPerBlock.x - 1) / threadsPerBlock.x,
    //    (max(max(octree_leaves_col, octree_leaf_cen_col), max(octree_neighbours_col, octree_leaf_neigh_col)) + threadsPerBlock.y - 1) / threadsPerBlock.y);
    /*    ComputeVelGPU<<<numBlocks, threadsPerBlock>>>(
        d_octree_leaves, octree_leaves_row, octree_leaves_col,
        d_octree_leaf_cen, octree_leaf_cen_row, octree_leaf_cen_col,
        d_octree_neighbours, octree_neighbours_row, octree_neighbours_col,
        d_octree_leaf_neigh, octree_leaf_neigh_row, octree_leaf_neigh_col,
        d_octree_cell_start, ncells_tot,
        d_octree_cell_npart, d_octree_cell_particles_id, octree_cell_particles_id_size,
        d_mp_b, d_mp_c, d_pexp_pwr,
        d_cen, d_dir, d_rVortex, d_mag, d_vol,
        d_vels, d_rotu, d_stretch, d_diff);*/

    int threadsPerBlock = 256;
    int blocksPerGrid = (nleaves + threadsPerBlock - 1) / threadsPerBlock;

    ComputeVelGPU<<<blocksPerGrid, threadsPerBlock>>>(
        nleaves,size_exp_octree,
        d_octree_leaves, octree_leaves_row, octree_leaves_col,
        d_octree_leaf_cen, octree_leaf_cen_row, octree_leaf_cen_col,
        d_octree_neighbours, octree_neighbours_row, octree_neighbours_col,
        d_octree_leaf_neigh, octree_leaf_neigh_row, octree_leaf_neigh_col,
        d_octree_cell_start, ncells_tot,
        d_octree_cell_npart, d_octree_cell_particles_id, octree_cell_particles_id_size,
        d_mp_b, d_mp_c, d_pexp_pwr,
        d_cen, d_dir, d_rVortex, d_mag, d_vol,
        d_vels, d_rotu, d_stretch, d_diff);

    //cudaDeviceSynchronize();
    // copy the result back to the host (CPU)
    cudaMemcpy(result_vel, d_vels,        sizeof(float) * 3 * npart, cudaMemcpyDeviceToHost);
    cudaMemcpy(result_rotu, d_rotu,       sizeof(float) * 3 * npart, cudaMemcpyDeviceToHost);
    cudaMemcpy(result_stretch, d_stretch, sizeof(float) * 3 * npart, cudaMemcpyDeviceToHost);
    cudaMemcpy(result_diff, d_diff,       sizeof(float) * 3 * npart, cudaMemcpyDeviceToHost);

    // Free the allocated device memory
    cudaFree(d_octree_leaves);
    cudaFree(d_octree_leaf_cen);
    cudaFree(d_octree_neighbours);
    cudaFree(d_octree_leaf_neigh);
    cudaFree(d_mp_b);
    cudaFree(d_mp_c);
    cudaFree(d_pexp_pwr);
    cudaFree(d_cen);
    cudaFree(d_dir);
    cudaFree(d_mag);
    cudaFree(d_rVortex);
    cudaFree(d_stretch);
    cudaFree(d_rotu);
    cudaFree(d_vels);
    cudaFree(d_diff);
    cudaFree(d_vol);
    cudaFree(d_octree_cell_start);
    cudaFree(d_octree_cell_npart);
    cudaFree(d_octree_cell_particles_id);
}






/*****************************************WIP*******************************************

__global__ void PrintMatrix(int* matrix, size_t pitch, int rows, int cols) {
    int row = blockIdx.y * blockDim.y + threadIdx.y;
    int col = blockIdx.x * blockDim.x + threadIdx.x;

    if (row < rows && col < cols) {
        int* row_ptr = (int*)((char*)matrix + row * pitch);
        printf("matrix[%d][%d] = %d\n", row, col, row_ptr[col]);
    }
}

void UpdateFMM(
        // Octree Matrix
        int nleaves,
        int *p_octree_leaves, int octree_leaves_row, int octree_leaves_col,
        float *p_octree_leaf_cen, int octree_leaf_cen_row, int octree_leaf_cen_col,
        int size_exp_octree,
        int *p_octree_neighbours, int octree_neighbours_row, int octree_neighbours_col,
        int octree_cell_start[],
        int octree_cell_npart[],
        int octree_cell_particles_id[],
        int *p_octree_leaf_neigh, int octree_leaf_neigh_row, int octree_leaf_neigh_col,
        // multipole expansion
        float p_mp_b[],
        float p_mp_c[],
        float p_pexp_pwr[],
        // Particle quantities
        float particle_cen[], 
        float particle_dir[], 
        float particle_Vortex[],
        float particle_mag[], 
        float particle_vol[],
        // Output quantities
        float* result_vel, 
        float* result_rotu, 
        float* result_stretch, 
        float* result_diff,
        // Boolean
        bool use_vs, 
        bool use_divfilt, 
        bool use_vd){
    
    // Convert the column-major order array to a 2D array
    int octree_leaves[octree_leaves_row][octree_leaves_col];
    float octree_leaf_cen[octree_leaf_cen_row][octree_leaf_cen_col];
    int octree_neighbours[octree_neighbours_row][octree_neighbours_col];
    int octree_leaf_neigh[octree_leaf_neigh_row][octree_leaf_neigh_col];

    for (size_t i = 0; i < octree_leaves_row; i++) {
        for (size_t j = 0; j < octree_leaves_col; j++) {
            octree_leaves[i][j] = p_octree_leaves[i + j * octree_leaves_row];
        }
    }
    for (size_t i = 0; i < octree_leaf_cen_row; i++) {
        for (size_t j = 0; j < octree_leaf_cen_col; j++) {
            octree_leaf_cen[i][j] = p_octree_leaf_cen[i + j * octree_leaf_cen_row];
        }
    }
    for (size_t i = 0; i < octree_neighbours_row; i++) {
        for (size_t j = 0; j < octree_neighbours_col; j++) {
            octree_neighbours[i][j] = p_octree_neighbours[i + j * octree_neighbours_row];
        }
    }
    for (size_t i = 0; i < octree_leaf_neigh_row; i++) {
        for (size_t j = 0; j < octree_leaf_neigh_col; j++) {
            octree_leaf_neigh[i][j] = p_octree_leaf_neigh[i + j * octree_leaf_neigh_row];
        }
    }

    float *d_cen, *d_dir, *d_mag, *d_rVortex, *d_vol, *d_stretch, *d_rotu, *d_vels, *d_diff;

    cudaError_t cudaStatus;
    // Copy data from host to constantArray
    cudaMemcpyToSymbol(d_use_vs, &use_vs, sizeof(bool));    
    cudaMemcpyToSymbol(d_use_divfilt, &use_divfilt, sizeof(bool)); 
    cudaMemcpyToSymbol(d_use_vd, &use_vd, sizeof(bool)); 

    int *dev_CONNEC;
    size_t pitch_CONNEC;
    int connrow, conncol;
    // Initialize connrow and conncol with appropriate values

    // Allocate pitched memory for dev_CONNEC
    
    int *d_octree_leaves, *d_octree_neighbours, *d_octree_leaf_neigh;
    float *d_octree_leaf_cen;
    size_t pitch_octree_leaves, pitch_octree_neighbours, pitch_octree_leaf_neigh, pitch_octree_leaf_cen;

    // Allocate pitched memory for 2D arrays
    if (cudaMallocPitch(&d_octree_leaves, &pitch_octree_leaves, octree_leaves_col * sizeof(int), octree_leaves_row) != cudaSuccess) {
        std::cout << "Error allocating memory in the GPU for d_octree_leaves!" << std::endl;
    }
    if (cudaMallocPitch(&d_octree_leaf_cen, &pitch_octree_leaf_cen, octree_leaf_cen_col * sizeof(float), octree_leaf_cen_row) != cudaSuccess) {
        std::cout << "Error allocating memory in the GPU for d_octree_leaf_cen!" << std::endl;
        cudaFree(d_octree_leaves);
    }
    if (cudaMallocPitch(&d_octree_neighbours, &pitch_octree_neighbours, octree_neighbours_col * sizeof(int), octree_neighbours_row) != cudaSuccess) {
        std::cout << "Error allocating memory in the GPU for d_octree_neighbours!" << std::endl;
        cudaFree(d_octree_leaves);
        cudaFree(d_octree_leaf_cen);
    }
    if (cudaMallocPitch(&d_octree_leaf_neigh, &pitch_octree_leaf_neigh, octree_leaf_neigh_col * sizeof(int), octree_leaf_neigh_row) != cudaSuccess) {
        std::cout << "Error allocating memory in the GPU for d_octree_leaf_neigh!" << std::endl;
        cudaFree(d_octree_leaves);
        cudaFree(d_octree_leaf_cen);
        cudaFree(d_octree_neighbours);
    }

    // Copying the 2D arrays from host to device using cudaMemcpy2D
    if (cudaMemcpy2D(d_octree_leaves, pitch_octree_leaves, octree_leaves, octree_leaves_col * sizeof(int), octree_leaves_col * sizeof(int), octree_leaves_row, cudaMemcpyHostToDevice) != cudaSuccess || 
        cudaMemcpy2D(d_octree_leaf_cen, pitch_octree_leaf_cen, octree_leaf_cen, octree_leaf_cen_col * sizeof(float), octree_leaf_cen_col * sizeof(float), octree_leaf_cen_row, cudaMemcpyHostToDevice) != cudaSuccess || 
        cudaMemcpy2D(d_octree_neighbours, pitch_octree_neighbours, octree_neighbours, octree_neighbours_col * sizeof(int), octree_neighbours_col * sizeof(int), octree_neighbours_row, cudaMemcpyHostToDevice) != cudaSuccess || 
        cudaMemcpy2D(d_octree_leaf_neigh, pitch_octree_leaf_neigh, octree_leaf_neigh, octree_leaf_neigh_col * sizeof(int), octree_leaf_neigh_col * sizeof(int), octree_leaf_neigh_row, cudaMemcpyHostToDevice) != cudaSuccess) {
        std::cout << "Error copying memory from the CPU to the GPU!" << std::endl;
        // Free allocated device memory in case of error
        cudaFree(d_octree_leaves);
        cudaFree(d_octree_leaf_cen);
        cudaFree(d_octree_neighbours);
        cudaFree(d_octree_leaf_neigh);
    }

	cudaStatus = cudaGetLastError();
    if (cudaStatus != cudaSuccess) {
        fprintf(stderr, "1---kernel launch failed: %s\n", cudaGetErrorString(cudaStatus));
    }

    //// Kernel invocation
    dim3 threadsPerBlock(16, 16);
    dim3 numBlocks(nleaves / threadsPerBlock.x, nleaves/ threadsPerBlock.y);

    ComputeVelGPU<<<numBlocks, threadsPerBlock>>>(d_octree_leaves, pitch_octree_leaves, octree_leaves_row, octree_leaves_col);

    
    cudaFree(d_octree_leaves);
    cudaFree(d_octree_leaf_cen);
    cudaFree(d_octree_neighbours);
    cudaFree(d_octree_leaf_neigh);
}*/