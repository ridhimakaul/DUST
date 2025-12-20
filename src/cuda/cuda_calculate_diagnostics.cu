#include <iostream>
#include <cuda.h>
#include <math.h>
#include "cuda_math.cuh" 
#include "cuda_vortpart.cuh"  

__global__ void ker_diagnostic(int n_prt, int* id_part, 
                                float* cen, float* dir, float* mag, float *rVortex, 
                                float *impulse, float *energy, float *enstropy)
{

    int ip = blockIdx.x * blockDim.x + threadIdx.x;
    
    
    
    if (ip < n_prt) {
        
        float imp[3] = {0.0f, 0.0f, 0.0f};
        float ener = 0.0f;
        float enst = 0.0f; 
        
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
        // get particle Rvortex
        float rVortex_p[1] = {rVortex[p_idx]}; 
        
        //printf("cen_p: %f %f %f\n", cen_p[0], cen_p[1], cen_p[2]); 
        //printf("dir_p: %f %f %f\n", dir_p[0], dir_p[1], dir_p[2]); 
        //printf("mag_p: %f\n", mag_p[0]);

        compute_impulse_vortpart(cen_p, alpha_p, imp); 
        
        // update impulse 
        atomicAdd(&impulse[p_idx_vec], imp[0]);
        atomicAdd(&impulse[p_idx_vec + 1], imp[1]);
        atomicAdd(&impulse[p_idx_vec + 2], imp[2]);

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
            // get particle Rvortex
            float rVortex_q[1] = {rVortex[q_idx]}; 
            if (p_idx != q_idx) // if the particles are not the same 
            {
                compute_energy_vortpart(cen_p, cen_q, 
                                        rVortex_p, rVortex_q, 
                                        alpha_p, alpha_q,
                                        &ener);
                atomicAdd(&energy[p_idx], ener);
                
            }
            // update enstropy
            compute_enstropy_vortpart(cen_p, cen_q, 
                                        rVortex_p, rVortex_q, 
                                        alpha_p, alpha_q,
                                        &enst);
            atomicAdd(&enstropy[p_idx], enst);
        }
        // update with self energy 
        compute_self_energy_vortpart(alpha_p, rVortex_p, &ener); 
        atomicAdd(&energy[p_idx], ener);
        
    }
} 

void cuda_calculate_diagnostics(int n_prt, int* id_part,
                            float* cen, float* dir, float* mag, float* rVortex,
                            float* impulse, float* energy, float* enstropy, 
                            cudaStream_t stream) 
{
    // define the number of threads and blocks
    int threadsPerBlock = 256;
    int blocksPerGrid = (n_prt + threadsPerBlock - 1) / threadsPerBlock;

    // call the kernel
    ker_diagnostic<<<blocksPerGrid, threadsPerBlock, 0, stream>>>(n_prt, id_part, cen, dir, mag, rVortex,
                                                                impulse, energy, enstropy);  
}
