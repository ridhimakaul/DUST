#include <iostream>
#include <cuda.h>
#include <math.h>
#include <cuda_runtime.h>

extern "C"
{
    void apply_multipole_gpu(
        // Octree Matrix
        int n_prt, int n_interaction, int size_exp_octree, int part_idx_unsorted[], int part_idx_start[],
        int part_intlist_npart[], int part_intlist_idx[], float octree_leaf_cen[],
        // multipole expansion
        float p_mp_b[], float p_mp_c[], int p_pexp_pwr[],
        // Particle quantities
        int npart, float particle_cen[], float particle_dir[], float particle_Vortex[],
        float particle_mag[], float particle_vol[],
        // Output quantities
        float *result_vel, float *result_rotu, float *result_stretch, float *result_diff,
        // Boolean
        bool use_vs, bool use_divfilt, bool use_vd,
        // Parameters (viscosity)
        float nu_inf);
}

__device__ __constant__ float const_one_4pi = 1.0f / (4.0f * M_PI);
__device__ __constant__ float const_15_8pi = 15.0f / (4.0f * M_PI);
__device__ __constant__ float const_105_8pi = 105.0f / (8.0f * M_PI);
__device__ __constant__ float d_nu_inf;

__device__ __constant__ bool d_use_vs;
__device__ __constant__ bool d_use_divfilt;
__device__ __constant__ bool d_use_vd;

__device__ void cross(const float *a, const float *b, float *cross_v)
{
    cross_v[0] = a[1] * b[2] - a[2] * b[1];
    cross_v[1] = a[2] * b[0] - a[0] * b[2];
    cross_v[2] = a[0] * b[1] - a[1] * b[0];
}

__device__ void dot_product(const float *a, const float *b, float *prod_v)
{
    prod_v[0] = a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

__device__ void compute_quantities(float *cen_p,     float *cen_q,
                                   float *dir_p,     float *dir_q,
                                   float *mag_p,     float *mag_q, 
                                   float *alpha_p,   float *alpha_q, 
                                   float *vol_p,     float *vol_q,
                                   float *rVortex_p, float *rVortex_q,
                                   float *v, float*str, float *ru, float *df){

    float dist[3] = {0.0f, 0.0f, 0.0f};
    float cross_v[3] = {0.0f, 0.0f, 0.0f};
    float vecprod[3] = {0.0f, 0.0f, 0.0f};
    float vecprod_1[3] = {0.0f, 0.0f, 0.0f};
    float vecprod_2[3] = {0.0f, 0.0f, 0.0f};
    float dot_prod[1] = {0.0f};
    float distn = 0.0f;
    float distn_r = 0.0f;
    float r_squared = 0.0f;
    float r_vort_squared = 0.0f;
    float eta = 0.0f;
    float c = 0.0f;
    float d = 0.0f;

    // Compute the distance between the two particles (vector)
    dist[0] = cen_p[0] - cen_q[0];
    dist[1] = cen_p[1] - cen_q[1];
    dist[2] = cen_p[2] - cen_q[2]; 

    // Norm of the distance vector 
    distn = sqrtf(dist[0] * dist[0] + dist[1] * dist[1] + dist[2] * dist[2]); 
    r_squared = distn * distn;
    r_vort_squared = rVortex_q[0] * rVortex_q[0]; 
    distn_r = sqrtf(r_squared + r_vort_squared);

    // HOA Kernel
    c = -(r_squared + 2.5f * r_vort_squared) / powf(distn, 5.0f);
    d = 3.0f * (r_squared + 3.5f * r_vort_squared) / powf(distn, 7.0f);

    // update velocity 
    cross(dist, &dir_q[0], cross_v);
    v[0] = c * cross_v[0] * mag_q[0] * const_one_4pi; 
    v[1] = c * cross_v[1] * mag_q[0] * const_one_4pi;
    v[2] = c * cross_v[2] * mag_q[0] * const_one_4pi;

    // update stretch 
    if (d_use_vs){
        cross(alpha_p, alpha_q, vecprod); 
        dot_product(dist, vecprod, dot_prod); 
        str[0] = -(c * vecprod[0] + d * dist[0] * dot_prod[0]) * const_one_4pi;
        str[1] = -(c * vecprod[1] + d * dist[1] * dot_prod[0]) * const_one_4pi;
        str[2] = -(c * vecprod[2] + d * dist[2] * dot_prod[0]) * const_one_4pi;
    }
    // update rotor 
    if (d_use_divfilt){
        cross(dist, alpha_p, vecprod_1);
        cross(dist, vecprod_1, vecprod_2); 
        ru[0] = (-2.0f * c * alpha_p[0] + d * vecprod_2[0])*const_one_4pi;
        ru[1] = (-2.0f * c * alpha_p[1] + d * vecprod_2[1])*const_one_4pi;
        ru[2] = (-2.0f * c * alpha_p[2] + d * vecprod_2[2])*const_one_4pi;
    }
    // update diffusion
    if (d_use_vd){
        eta = const_105_8pi / (powf(powf((distn / rVortex_q[0]), 2) + 1.0f, 4.5f)); 
        eta = eta / powf(rVortex_q[0], 3);
        df[0] = (1.0f / r_vort_squared * (vol_p[0] * alpha_p[0] - vol_q[0] * alpha_p[0]) * eta)*d_nu_inf;
        df[1] = (1.0f / r_vort_squared * (vol_p[0] * alpha_p[1] - vol_q[0] * alpha_p[1]) * eta)*d_nu_inf;
        df[2] = (1.0f / r_vort_squared * (vol_p[0] * alpha_p[2] - vol_q[0] * alpha_p[2]) * eta)*d_nu_inf;
    }


}

// Kernel function to calculate the velocity, rotation, stretch and diffusion of particles 
__global__ void apply_multipole_kernel( 
    // Octree Matrix
    int n_prt, int n_interaction, int size_exp_octree, int part_idx_unsorted[], int part_idx_start[],
    int part_intlist_npart[], int part_intlist_idx[], float octree_leaf_cen[],
    // multipole expansion
    float p_mp_b[], float p_mp_c[], int p_pexp_pwr[],
    // Particle quantities
    float particle_cen[], float particle_dir[], float particle_mag[], float particle_Vortex[], float particle_vol[],
    // Output quantities
    float vel[], float rotu[], float stretch[], float diff[])
{
    float cen_leaf[3] = {0.0f, 0.0f, 0.0f}; 
    float alpha_p[3] = {0.0f, 0.0f, 0.0f};
    float dist[3] = {0.0f, 0.0f, 0.0f};
    float grad[9] = {0.0f, 0.0f, 0.0f, 
                    0.0f, 0.0f, 0.0f,
                    0.0f, 0.0f, 0.0f}; 
    float b[3] = {  0.0f, 0.0f, 0.0f}; 
    float c[9] = {  0.0f, 0.0f, 0.0f,
                    0.0f, 0.0f, 0.0f,
                    0.0f, 0.0f, 0.0f};
    int pwr[3] = {0, 0, 0}; 
    float v[3] = {0.0f, 0.0f, 0.0f};
    float str[3] = {0.0f, 0.0f, 0.0f};
    float ru[3] = {0.0f, 0.0f, 0.0f};
    float df[3] = {0.0f, 0.0f, 0.0f};


    // get particle index 
    int ip = blockIdx.x * blockDim.x + threadIdx.x; 
    if (ip < n_prt) { 

        // get the center of the leaf 
        cen_leaf[0]  = octree_leaf_cen[3 * ip]; 
        cen_leaf[1]  = octree_leaf_cen[3 * ip + 1];
        cen_leaf[2]  = octree_leaf_cen[3 * ip + 2];

        // particle_idx 
        int p_idx = part_idx_unsorted[ip]; 
        int p_idx_vec = 3 * p_idx; 

        // number of particle to interact with 
        int n_prt_p = part_intlist_npart[ip]; 
        
        // get the start index of the interaction list
        int start_idx = part_idx_start[ip]; 

        // get particle position 
        float cen_p[3] = {particle_cen[p_idx_vec], particle_cen[p_idx_vec + 1], particle_cen[p_idx_vec + 2]}; 

        // get particle direction
        float dir_p[3] = {particle_dir[p_idx_vec], particle_dir[p_idx_vec + 1], particle_dir[p_idx_vec + 2]}; 

        // get particle magnitude
        float mag_p[1] = {particle_mag[p_idx]};

        // get particle alpha
        alpha_p[0] = mag_p[0] * dir_p[0];
        alpha_p[1] = mag_p[0] * dir_p[1];
        alpha_p[2] = mag_p[0] * dir_p[2];

        // get particle volume
        float vol_p[1] = {particle_vol[p_idx]}; 

        // get particle Rvortex
        float rVortex_p[1] = {particle_Vortex[p_idx]}; 

        // distance between the leaf and the particle
        dist[0] = cen_p[0] - cen_leaf[0];
        dist[1] = cen_p[1] - cen_leaf[1];
        dist[2] = cen_p[2] - cen_leaf[2];

        // multipole application 
        for (int m = 0; m < size_exp_octree; m++){

            // velocity 
            int mult_vel_idx = (ip*size_exp_octree + m)*3; 
            b[0] = p_mp_b[mult_vel_idx];
            b[1] = p_mp_b[mult_vel_idx + 1];
            b[2] = p_mp_b[mult_vel_idx + 2];

            // exponent 
            pwr[0] = p_pexp_pwr[m*3]; 
            pwr[1] = p_pexp_pwr[m*3 + 1];
            pwr[2] = p_pexp_pwr[m*3 + 2];

            // product multipole
            float product_multipole = __dmul_rn(__dmul_rn(pow(dist[0], pwr[0]), 
                                                        pow(dist[1], pwr[1])), 
                                                        pow(dist[2], pwr[2])); 
            // velocity: vel = vel + b * product_multipole 
            vel[p_idx_vec  ] += __dmul_rn(b[0], product_multipole);
            vel[p_idx_vec+1] += __dmul_rn(b[1], product_multipole);
            vel[p_idx_vec+2] += __dmul_rn(b[2], product_multipole);

            // gradient
            int mult_grad_idx = (ip * size_exp_octree + m) * 9;
            grad[0] += __dmul_rn(p_mp_c[mult_grad_idx],     product_multipole);
            grad[1] += __dmul_rn(p_mp_c[mult_grad_idx + 1], product_multipole);
            grad[2] += __dmul_rn(p_mp_c[mult_grad_idx + 2], product_multipole);
            grad[3] += __dmul_rn(p_mp_c[mult_grad_idx + 3], product_multipole);
            grad[4] += __dmul_rn(p_mp_c[mult_grad_idx + 4], product_multipole);
            grad[5] += __dmul_rn(p_mp_c[mult_grad_idx + 5], product_multipole);
            grad[6] += __dmul_rn(p_mp_c[mult_grad_idx + 6], product_multipole);
            grad[7] += __dmul_rn(p_mp_c[mult_grad_idx + 7], product_multipole);
            grad[8] += __dmul_rn(p_mp_c[mult_grad_idx + 8], product_multipole);
        }
        // strecth = alpha_p * grad^T 
        stretch[p_idx_vec]   += (__dmul_rn(alpha_p[0], grad[0]) + 
                                __dmul_rn(alpha_p[1], grad[1]) + 
                                __dmul_rn(alpha_p[2], grad[2]));
        stretch[p_idx_vec+1] += (__dmul_rn(alpha_p[0], grad[3]) +
                                __dmul_rn(alpha_p[1], grad[4]) + 
                                __dmul_rn(alpha_p[2], grad[5]));
        stretch[p_idx_vec+2] += (__dmul_rn(alpha_p[0], grad[7]) + 
                                __dmul_rn(alpha_p[1], grad[8]) + 
                                __dmul_rn(alpha_p[2], grad[9]));
        
        // curl = gradcross 
        rotu[p_idx_vec  ] = grad[5] - grad[7];
        rotu[p_idx_vec+1] = grad[6] - grad[2];
        rotu[p_idx_vec+2] = grad[1] - grad[3];
        
        // particle to particle interaction
        for (int iq = 0; ip < n_prt_p; iq++){
            int q_idx = part_intlist_idx[start_idx + iq]; 
            int q_idx_vec = 3 * q_idx;

            // get particle position
            float cen_q[3] = {particle_cen[q_idx_vec], particle_cen[q_idx_vec + 1], particle_cen[q_idx_vec + 2]};
            // get particle direction
            float dir_q[3] = {particle_dir[q_idx_vec], particle_dir[q_idx_vec + 1], particle_dir[q_idx_vec + 2]};
            // get particle magnitude
            float mag_q[1] = {particle_mag[q_idx]};
            // get particle alpha
            float alpha_q[3] = {mag_q[0] * dir_q[0], mag_q[0] * dir_q[1], mag_q[0] * dir_q[2]};
            // get particle volume
            float vol_q[1] = {particle_vol[q_idx]};
            // get particle Rvortex
            float rVortex_q[1] = {particle_Vortex[q_idx]};

            compute_quantities(cen_p, cen_q,
                                dir_p, dir_q,
                                mag_p, mag_q,
                                alpha_p, alpha_q,
                                vol_p, vol_q,
                                rVortex_p, rVortex_q,
                                v, str, ru, df); 

            vel[p_idx_vec  ] += v[0];
            vel[p_idx_vec+1] += v[1];
            vel[p_idx_vec+2] += v[2];

            stretch[p_idx_vec]   += str[0];
            stretch[p_idx_vec+1] += str[1];
            stretch[p_idx_vec+2] += str[2];
            
            rotu[p_idx_vec]   += ru[0];
            rotu[p_idx_vec+1] += ru[1];
            rotu[p_idx_vec+2] += ru[2];
            
            diff[p_idx_vec]   += df[0];
            diff[p_idx_vec+1] += df[1];
            diff[p_idx_vec+2] += df[2];
        }
    }
}


void apply_multipole_gpu(
    // Octree Matrix
    int n_prt, int n_interaction, int size_exp_octree, int part_idx_unsorted[], int part_idx_start[],
    int part_intlist_npart[], int part_intlist_idx[], float octree_leaf_cen[],
    // multipole expansion
    float p_mp_b[], float p_mp_c[], int p_pexp_pwr[],
    // Particle quantities
    int npart, float particle_cen[], float particle_dir[], float particle_Vortex[],
    float particle_mag[], float particle_vol[],
    // Output quantities
    float *result_vel, float *result_rotu, float *result_stretch, float *result_diff,
    // Boolean
    bool use_vs, bool use_divfilt, bool use_vd,
    // Parameters (viscosity)
    float nu_inf)
{
    // Declare device variables
    // 1) octree vectors 
    int *d_part_idx_unsorted, *d_part_idx_start, *d_part_intlist_npart, *d_part_intlist_idx;
    float *d_cen_leaf; 
    // 2) multipole expansion coefficients 
    float *d_mp_b, *d_mp_c; 
    int *d_pexp_pwr; 

    // 3) particle quantities
    float *d_cen, *d_dir, *d_mag, *d_rVortex, *d_vol, *d_stretch, *d_rotu, *d_vels, *d_diff;

    // Copy data from host to constant memory
    cudaMemcpyToSymbol(d_use_vs, &use_vs, sizeof(bool));
    cudaMemcpyToSymbol(d_use_divfilt, &use_divfilt, sizeof(bool));
    cudaMemcpyToSymbol(d_use_vd, &use_vd, sizeof(bool));
    cudaMemcpyToSymbol(d_nu_inf, &nu_inf, sizeof(float));

    // Allocate 2D arrays on the GPU 
    cudaMalloc(&d_part_idx_unsorted,    n_prt         * sizeof(int)); 
    cudaMalloc(&d_part_idx_start,       n_prt         * sizeof(int));
    cudaMalloc(&d_part_intlist_npart,   n_prt         * sizeof(int)); 
    cudaMalloc(&d_part_intlist_idx,     n_interaction * sizeof(int));
    cudaMalloc(&d_mp_b,   3 * size_exp_octree * n_prt * sizeof(float));
    cudaMalloc(&d_mp_c,   9 * size_exp_octree * n_prt * sizeof(float));
    cudaMalloc(&d_pexp_pwr,           size_exp_octree * sizeof(int));
    cudaMalloc(&d_cen_leaf,                 3 * n_prt * sizeof(float));
    cudaMalloc(&d_cen,                      3 * n_prt * sizeof(float));
    cudaMalloc(&d_dir,                      3 * n_prt * sizeof(float));
    cudaMalloc(&d_mag,                          n_prt * sizeof(float));
    cudaMalloc(&d_rVortex,                      n_prt * sizeof(float));
    cudaMalloc(&d_vol,                          n_prt * sizeof(float));
    cudaMalloc(&d_stretch,                  3 * n_prt * sizeof(float));
    cudaMalloc(&d_rotu,                     3 * n_prt * sizeof(float));
    cudaMalloc(&d_vels,                     3 * n_prt * sizeof(float));
    cudaMalloc(&d_diff,                     3 * n_prt * sizeof(float));  

    // Copy data from host to device 
    cudaMemcpy(d_part_idx_unsorted,           part_idx_unsorted, n_prt * sizeof(int), cudaMemcpyHostToDevice);
    cudaMemcpy(d_part_idx_start,              part_idx_start,    n_prt * sizeof(int), cudaMemcpyHostToDevice);
    cudaMemcpy(d_part_intlist_npart,         part_intlist_npart, n_prt * sizeof(int), cudaMemcpyHostToDevice);
    cudaMemcpy(d_part_intlist_idx,   part_intlist_idx,   n_interaction * sizeof(int), cudaMemcpyHostToDevice);
    cudaMemcpy(d_mp_b, p_mp_b,           3 * size_exp_octree * n_prt * sizeof(float), cudaMemcpyHostToDevice);
    cudaMemcpy(d_mp_c, p_mp_c,           9 * size_exp_octree * n_prt * sizeof(float), cudaMemcpyHostToDevice);
    cudaMemcpy(d_pexp_pwr, p_pexp_pwr,                 size_exp_octree * sizeof(int), cudaMemcpyHostToDevice);
    cudaMemcpy(d_cen_leaf, octree_leaf_cen,                3 * n_prt * sizeof(float), cudaMemcpyHostToDevice);
    cudaMemcpy(d_cen, particle_cen,                        3 * n_prt * sizeof(float), cudaMemcpyHostToDevice);
    cudaMemcpy(d_dir, particle_dir,                        3 * n_prt * sizeof(float), cudaMemcpyHostToDevice);
    cudaMemcpy(d_mag, particle_mag,                            n_prt * sizeof(float), cudaMemcpyHostToDevice);
    cudaMemcpy(d_rVortex, particle_Vortex,                     n_prt * sizeof(float), cudaMemcpyHostToDevice);
    cudaMemcpy(d_vol, particle_vol,                            n_prt * sizeof(float), cudaMemcpyHostToDevice);

    // Launch the kernel
    int threadsPerBlock = 256;
    int blocksPerGrid = (n_prt + threadsPerBlock - 1) / threadsPerBlock; 
    apply_multipole_kernel<<<blocksPerGrid, threadsPerBlock>>>(
        n_prt, n_interaction, size_exp_octree, d_part_idx_unsorted, d_part_idx_start,
        d_part_intlist_npart, d_part_intlist_idx, d_cen_leaf, d_mp_b, d_mp_c, d_pexp_pwr,
        d_cen, d_dir, d_mag, d_rVortex, d_vol, d_stretch, d_rotu, d_vels, d_diff);

    // Copy data from device to host
    cudaMemcpy(result_vel,     d_vels,     3 * n_prt * sizeof(float), cudaMemcpyDeviceToHost);
    cudaMemcpy(result_rotu,    d_rotu,     3 * n_prt * sizeof(float), cudaMemcpyDeviceToHost);
    cudaMemcpy(result_stretch, d_stretch,  3 * n_prt * sizeof(float), cudaMemcpyDeviceToHost);
    cudaMemcpy(result_diff,    d_diff,     3 * n_prt * sizeof(float), cudaMemcpyDeviceToHost);

    // Free device memory
    cudaFree(d_part_idx_unsorted);
    cudaFree(d_part_idx_start);
    cudaFree(d_part_intlist_npart);
    cudaFree(d_part_intlist_idx);
    cudaFree(d_mp_b);
    cudaFree(d_mp_c);
    cudaFree(d_pexp_pwr);
    cudaFree(d_cen_leaf);
    cudaFree(d_cen);
    cudaFree(d_dir);
    cudaFree(d_mag);
    cudaFree(d_rVortex);
    cudaFree(d_vol);
    cudaFree(d_stretch);
    cudaFree(d_rotu);
    cudaFree(d_vels);
    cudaFree(d_diff); 

} // end of apply_multipole_gpu
