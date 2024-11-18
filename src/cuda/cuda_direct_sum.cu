#include <iostream>
#include <cuda.h>
#include <math.h>
#include "cuda_math.cuh" 
#include "cuda_vortpart.cuh"  

__global__ void cuda_update_particle(int n_prt, int *id_part, 
                                    float *cen, float *dir, float *mag, float *rVortex, float *vol, 
                                    float *vels, float *stretch, float *rotu, float *diff)
{

    int ip = blockIdx.x * blockDim.x + threadIdx.x;

    if (ip < n_prt) {
        
        float v[3] = {0.0f, 0.0f, 0.0f};
        float str[3] = {0.0f, 0.0f, 0.0f};
        float ru[3] = {0.0f, 0.0f, 0.0f};
        float df[3] = {0.0f, 0.0f, 0.0f};

        // particle_idx
        int p_idx = id_part[ip] - 1;
        int p_idx_vec = p_idx * 3;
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


        for (int iq = 0; iq < n_prt; iq++) {

            int q_idx = id_part[iq] - 1; 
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
            if (p_idx != q_idx) // if the particles are not the same 
            {
                compute_all_vortpart(cen_p, cen_q, 
                                    dir_p, dir_q, 
                                    mag_p, mag_q, 
                                    alpha_p, alpha_q, 
                                    vol_p, vol_q, 
                                    rVortex_p, rVortex_q, 
                                    v, str, ru, df);
            }
            else // if the particles are the same (compute only the velocity part)
            {
                compute_vel_vortpart(cen_p, cen_q, 
                                    dir_q, mag_q, rVortex_q, v); 
            }   
            // update velocity
            vels[p_idx_vec]     += v[0];
            vels[p_idx_vec + 1] += v[1];
            vels[p_idx_vec + 2] += v[2];
            // update stretch
            stretch[p_idx_vec]     += str[0];
            stretch[p_idx_vec + 1] += str[1];
            stretch[p_idx_vec + 2] += str[2];
            // update rotor
            rotu[p_idx_vec] += ru[0];
            rotu[p_idx_vec + 1] += ru[1];
            rotu[p_idx_vec + 2] += ru[2];
            // update diffusion
            diff[p_idx_vec] += df[0];
            diff[p_idx_vec + 1] += df[1];
            diff[p_idx_vec + 2] += df[2];
        }
    }
} 

void cuda_direct_sum(int n_prt, int max_prt, int* id_part,
                    float* cen, float* dir, float* mag, float* rVortex, float* vol,
                    //bool* use_vs, bool* use_divfilt, bool* use_vd, float* two_nu_inf,
                    float* vels, float* rotu, float* stretch, float* diff,
                    cudaStream_t stream)
{
    // define the number of threads and blocks
    int threadsPerBlock = 256;
    int blocksPerGrid = (n_prt + threadsPerBlock - 1) / threadsPerBlock;
    
    // call the kernel
    cuda_update_particle<<<blocksPerGrid, threadsPerBlock>>>(n_prt, id_part, cen, dir, mag, rVortex, vol,
                                                            vels, stretch, rotu, diff);

}
