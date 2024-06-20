#include <iostream>
#include <cuda.h>
#include <math.h>
#include <cuda_runtime.h>
#include "cuda_math.cuh"
#include "cuda_vortpart.cuh" 

extern "C"
{
    void cuda_apply_multipole(
        // Octree Matrix
        int n_prt, int max_prt, int n_interaction, int size_exp_octree, int part_idx_unsorted[], 
        int part_idx_start[], int part_intlist_npart[], int part_intlist_idx[], 
        float octree_leaf_cen[],
        // multipole expansion
        float p_mp_b[], float p_mp_c[], int p_pexp_pwr[],
        // Particle quantities
        float cen[], float dir[], float rVortex[], float mag[], float vol[],
        // Boolean
        bool use_vs, bool use_divfilt, bool use_vd,
        // Parameters (viscosity)
        float two_nu_inf,
        // Output quantities
        float *result_vel, float *result_rotu, float *result_stretch, float *result_diff);
}

//__device__ __constant__ float d_two_nu_inf;
//__device__ __constant__ bool d_use_vs;
//__device__ __constant__ bool d_use_divfilt;
//__device__ __constant__ bool d_use_vd;


// Kernel function to calculate the velocity, rotation, stretch and diffusion of particles
__global__ void ker_apply_multipole(
    // Octree Matrix
    int n_prt, int size_exp_octree, int *part_idx_unsorted, int *part_idx_start,
    int *part_intlist_npart, int *part_intlist_idx, float *octree_leaf_cen,
    // multipole expansion
    float *p_mp_b, float *p_mp_c, int *p_pexp_pwr,
    // Particle quantities
    float *cen, float *dir, float *mag, float *rVortex, float *vol,
    // Output quantities
    float *vel, float *rotu, float *stretch, float *diff)
{

    // get particle index
    int ip = blockIdx.x * blockDim.x + threadIdx.x;
    if (ip < n_prt)
    {   
        // initialize quantities to zero for each particle
        float grad[9] = {0.0f, 0.0f, 0.0f,
                        0.0f, 0.0f, 0.0f,
                        0.0f, 0.0f, 0.0f};
        float v[3]   =  {0.0f, 0.0f, 0.0f};
        float str[3] =  {0.0f, 0.0f, 0.0f};
        float ru[3]  =  {0.0f, 0.0f, 0.0f};
        float df[3]  =  {0.0f, 0.0f, 0.0f}; 
        
        // particle_idx
        int p_idx = part_idx_unsorted[ip] - 1;        
        int p_idx_vec = 3 * p_idx;        
        // number of particle to interact with
        int n_prt_p = part_intlist_npart[ip];
        // get the start index of the interaction list
        int start_idx = part_idx_start[ip] - 1;
        // get particle position
        float cen_p[3] = {cen[p_idx_vec], cen[p_idx_vec + 1], cen[p_idx_vec + 2]};
        // get particle direction
        float dir_p[3] = {dir[p_idx_vec], dir[p_idx_vec + 1], dir[p_idx_vec + 2]};
        // get particle magnitude
        float mag_p[1] = {mag[p_idx]};
        // get particle alpha_p = mag_p * dir_p
        float alpha_p[3] = {mag_p[0] * dir_p[0], mag_p[0] * dir_p[1], mag_p[0] * dir_p[2]};
        // get particle volume
        float vol_p[1] = {vol[p_idx]};
        // get particle Rvortex
        float rVortex_p[1] = {rVortex[p_idx]};
        // get the center of the leaf
        float cen_leaf[3] = {octree_leaf_cen[3 * ip], octree_leaf_cen[3 * ip + 1], octree_leaf_cen[3 * ip + 2]};
        // distance between the leaf and the particle
        float dist[3] =     {cen_p[0] - cen_leaf[0], cen_p[1] - cen_leaf[1], cen_p[2] - cen_leaf[2]};
        
        // multipole application
        for (int m = 0; m < size_exp_octree; m++)
        {
            // exponent
            int pwr[3] = {p_pexp_pwr[m * 3], p_pexp_pwr[m * 3 + 1], p_pexp_pwr[m * 3 + 2]};
            // product_multipole = ((dist[0]^pwr[0] * dist[1]^pwr[1]) * dist[2]^pwr[2])
            float product_multipole = __dmul_rn(__dmul_rn(pow(dist[0], pwr[0]),
                                                        pow(dist[1], pwr[1])),
                                                        pow(dist[2], pwr[2])); 
            
            // velocity: vel = vel + b * product_multipole
            int mult_vel_idx = (ip * size_exp_octree + m) * 3;
            vel[p_idx_vec]     = fma(p_mp_b[mult_vel_idx],     product_multipole, vel[p_idx_vec]    );
            vel[p_idx_vec + 1] = fma(p_mp_b[mult_vel_idx + 1], product_multipole, vel[p_idx_vec + 1]);
            vel[p_idx_vec + 2] = fma(p_mp_b[mult_vel_idx + 2], product_multipole, vel[p_idx_vec + 2]);

            // gradient: grad = grad + c * product_multipole
            int mult_grad_idx = (ip * size_exp_octree + m) * 9;
            grad[0] = fma(p_mp_c[mult_grad_idx    ], product_multipole, grad[0]);
            grad[1] = fma(p_mp_c[mult_grad_idx + 1], product_multipole, grad[1]);
            grad[2] = fma(p_mp_c[mult_grad_idx + 2], product_multipole, grad[2]);
            grad[3] = fma(p_mp_c[mult_grad_idx + 3], product_multipole, grad[3]);
            grad[4] = fma(p_mp_c[mult_grad_idx + 4], product_multipole, grad[4]);
            grad[5] = fma(p_mp_c[mult_grad_idx + 5], product_multipole, grad[5]);
            grad[6] = fma(p_mp_c[mult_grad_idx + 6], product_multipole, grad[6]);
            grad[7] = fma(p_mp_c[mult_grad_idx + 7], product_multipole, grad[7]);
            grad[8] = fma(p_mp_c[mult_grad_idx + 8], product_multipole, grad[8]);
        }
        
        // stretch = alpha_p * grad^T
        stretch[p_idx_vec    ] += ( __dmul_rn(alpha_p[0], grad[0]) +
                                    __dmul_rn(alpha_p[1], grad[1]) +
                                    __dmul_rn(alpha_p[2], grad[2]));
        stretch[p_idx_vec + 1] +=  (__dmul_rn(alpha_p[0], grad[3]) +
                                    __dmul_rn(alpha_p[1], grad[4]) +
                                    __dmul_rn(alpha_p[2], grad[5]));
        stretch[p_idx_vec + 2] +=  (__dmul_rn(alpha_p[0], grad[6]) +
                                    __dmul_rn(alpha_p[1], grad[7]) +
                                    __dmul_rn(alpha_p[2], grad[8]));
        // curl = gradcross
        rotu[p_idx_vec    ] = grad[5] - grad[7];
        rotu[p_idx_vec + 1] = grad[6] - grad[2];
        rotu[p_idx_vec + 2] = grad[1] - grad[3];

        // particle to particle interaction
        for (int iq = 0; iq < n_prt_p; iq++)
        {
            // get particle index
            int q_idx = part_intlist_idx[start_idx + iq] - 1;
            int q_idx_vec = 3 * q_idx;
            // get particle position
            float cen_q[3] = {cen[q_idx_vec], cen[q_idx_vec + 1], cen[q_idx_vec + 2]};
            // get particle direction
            float dir_q[3] = {dir[q_idx_vec], dir[q_idx_vec + 1], dir[q_idx_vec + 2]};
            // get particle magnitude
            float mag_q[1] = {mag[q_idx]};
            // get particle alpha_q = mag_q * dir_q
            float alpha_q[3] = {mag_q[0] * dir_q[0], mag_q[0] * dir_q[1], mag_q[0] * dir_q[2]};
            // get particle volume
            float vol_q[1] = {vol[q_idx]};
            // get particle Rvortex
            float rVortex_q[1] = {rVortex[q_idx]};

            compute_all_vortpart(cen_p, cen_q, dir_p, dir_q, mag_p, mag_q, alpha_p, alpha_q,
                                    vol_p, vol_q, rVortex_p, rVortex_q,
                                    d_use_vs, d_use_divfilt, d_use_vd, d_two_nu_inf,
                                    v, str, ru, df);

            // update velocity
            vel[p_idx_vec]         += v[0];
            vel[p_idx_vec + 1]     += v[1];
            vel[p_idx_vec + 2]     += v[2];
            // update stretch
            stretch[p_idx_vec]     += str[0];
            stretch[p_idx_vec + 1] += str[1];
            stretch[p_idx_vec + 2] += str[2]; 
            // update rotor
            rotu[p_idx_vec]     += ru[0];
            rotu[p_idx_vec + 1] += ru[1];
            rotu[p_idx_vec + 2] += ru[2];
            // update diffusion
            diff[p_idx_vec]     += df[0];
            diff[p_idx_vec + 1] += df[1];
            diff[p_idx_vec + 2] += df[2]; 
        }
    }
}

void cuda_apply_multipole(
    // Octree Matrix
    int n_prt, int max_prt, int n_interaction, int size_exp_octree, int part_idx_unsorted[], int part_idx_start[],
    int part_intlist_npart[], int part_intlist_idx[], float octree_leaf_cen[],
    // multipole expansion
    float p_mp_b[], float p_mp_c[], int p_pexp_pwr[],
    // Particle quantities
    float cen[], float dir[], float rVortex[], float mag[], float vol[],
    // Boolean
    bool use_vs, bool use_divfilt, bool use_vd,
    // Parameters (viscosity)
    float two_nu_inf,
    // Output quantities
    float *result_vel, float *result_rotu, float *result_stretch, float *result_diff)
{
    
    // Declare device variables
    // 1) octree vectors
    int   *d_part_idx_unsorted, *d_part_idx_start, *d_part_intlist_npart, *d_part_intlist_idx;
    float *d_cen_leaf;
    // 2) multipole expansion coefficients
    int   *d_pexp_pwr;
    float *d_mp_b, *d_mp_c;
    // 3) particle quantities
    float *d_cen, *d_dir, *d_mag, *d_rVortex, *d_vol, *d_stretch, *d_rotu, *d_vels, *d_diff;
    
    cudaError_t cudaStatus;
    // Copy data from host to constant memory
    cudaMemcpyToSymbol(d_use_vs,      &use_vs, sizeof(bool));
    cudaMemcpyToSymbol(d_use_divfilt, &use_divfilt, sizeof(bool));
    cudaMemcpyToSymbol(d_use_vd,      &use_vd, sizeof(bool));
    cudaMemcpyToSymbol(d_two_nu_inf,  &two_nu_inf, sizeof(float));
    
    // Allocate arrays on the GPU
    cudaMalloc(&d_part_idx_unsorted,    1 * n_prt * sizeof(int));
    cudaMalloc(&d_part_idx_start,       1 * n_prt * sizeof(int));
    cudaMalloc(&d_part_intlist_npart,   1 * n_prt * sizeof(int));
    cudaMalloc(&d_part_intlist_idx,     1 * n_interaction * sizeof(int));
    cudaMalloc(&d_mp_b,                 3 * size_exp_octree * n_prt * sizeof(float));
    cudaMalloc(&d_mp_c,                 9 * size_exp_octree * n_prt * sizeof(float));
    cudaMalloc(&d_pexp_pwr,             3 * size_exp_octree * sizeof(int));
    cudaMalloc(&d_cen_leaf,             3 * n_prt * sizeof(float));
    cudaMalloc(&d_cen,                  3 * max_prt * sizeof(float));
    cudaMalloc(&d_dir,                  3 * max_prt * sizeof(float));
    cudaMalloc(&d_mag,                  1 * max_prt * sizeof(float));
    cudaMalloc(&d_rVortex,              1 * max_prt * sizeof(float));
    cudaMalloc(&d_vol,                  1 * max_prt * sizeof(float));
    cudaMalloc(&d_stretch,              3 * max_prt * sizeof(float));
    cudaMalloc(&d_rotu,                 3 * max_prt * sizeof(float));
    cudaMalloc(&d_vels,                 3 * max_prt * sizeof(float));
    cudaMalloc(&d_diff,                 3 * max_prt * sizeof(float));
    
    // Copy data from host to device
    cudaMemcpy(d_part_idx_unsorted,  part_idx_unsorted,  1 * n_prt * sizeof(int),                     cudaMemcpyHostToDevice);
    cudaMemcpy(d_part_idx_start,     part_idx_start,     1 * n_prt * sizeof(int),                     cudaMemcpyHostToDevice);
    cudaMemcpy(d_part_intlist_npart, part_intlist_npart, 1 * n_prt * sizeof(int),                     cudaMemcpyHostToDevice);
    cudaMemcpy(d_part_intlist_idx,   part_intlist_idx,   1 * n_interaction * sizeof(int),             cudaMemcpyHostToDevice);
    cudaMemcpy(d_mp_b,               p_mp_b,             3 * size_exp_octree * n_prt * sizeof(float), cudaMemcpyHostToDevice);
    cudaMemcpy(d_mp_c,               p_mp_c,             9 * size_exp_octree * n_prt * sizeof(float), cudaMemcpyHostToDevice);
    cudaMemcpy(d_pexp_pwr,           p_pexp_pwr,         3 * size_exp_octree * sizeof(int),           cudaMemcpyHostToDevice);
    cudaMemcpy(d_cen_leaf,           octree_leaf_cen,    3 * n_prt * sizeof(float),                   cudaMemcpyHostToDevice);
    cudaMemcpy(d_cen,                cen,                3 * max_prt * sizeof(float),                 cudaMemcpyHostToDevice);
    cudaMemcpy(d_dir,                dir,                3 * max_prt * sizeof(float),                 cudaMemcpyHostToDevice);
    cudaMemcpy(d_mag,                mag,                1 * max_prt * sizeof(float),                 cudaMemcpyHostToDevice);
    cudaMemcpy(d_rVortex,            rVortex,            1 * max_prt * sizeof(float),                 cudaMemcpyHostToDevice);
    cudaMemcpy(d_vol,                vol,                1 * max_prt * sizeof(float),                 cudaMemcpyHostToDevice);


    cudaStatus = cudaGetLastError();
    if (cudaStatus != cudaSuccess)
    {
        fprintf(stderr, "1---kernel launch failed: %s\n", cudaGetErrorString(cudaStatus));
    }

    // Launch the kernel
    int threadsPerBlock = 256;
    int blocksPerGrid = (n_prt + threadsPerBlock - 1) / threadsPerBlock;

    ker_apply_multipole<<<blocksPerGrid, threadsPerBlock>>>(n_prt, size_exp_octree, d_part_idx_unsorted, d_part_idx_start,
                                                            d_part_intlist_npart, d_part_intlist_idx, d_cen_leaf,
                                                            d_mp_b, d_mp_c, d_pexp_pwr,
                                                            d_cen, d_dir, d_mag, d_rVortex, d_vol,
                                                            d_vels, d_rotu, d_stretch, d_diff);
    
    // Copy data from device to host
    cudaMemcpy(result_vel,      d_vels,     3 * max_prt * sizeof(float), cudaMemcpyDeviceToHost);
    cudaMemcpy(result_rotu,     d_rotu,     3 * max_prt * sizeof(float), cudaMemcpyDeviceToHost);
    cudaMemcpy(result_stretch,  d_stretch,  3 * max_prt * sizeof(float), cudaMemcpyDeviceToHost);
    cudaMemcpy(result_diff,     d_diff,     3 * max_prt * sizeof(float), cudaMemcpyDeviceToHost);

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
