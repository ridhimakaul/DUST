#include <iostream>
#include <cuda.h>
#include <math.h>
#include "cuda_math.cuh" 
#include "cuda_vortpart.cuh"  

__global__ void ker_diagnostic(int n_prt, int *id_part, 
                                float *cen, float *dir, float *mag, float *rVortex, 
                                float *impulse, float *energy, float *enstropy)
{

    int ip = blockIdx.x * blockDim.x + threadIdx.x;
    
    float imp[3] = {0.0f, 0.0f, 0.0f};
    float ener = 0.0f;
    float enst = 0.0f;  

    if (ip < n_prt) {
        
        // set quantities to zero 
        imp[0] = 0.0f;
        imp[1] = 0.0f;
        imp[2] = 0.0f;
        ener = 0.0f;
        enst = 0.0f;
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
        // get particle Rvortex
        float rVortex_p[1] = {rVortex[p_idx]}; 
        
        compute_impulse_vortpart(cen_p, alpha_p, imp); 
        // update impulse 
        impulse[p_idx_vec]     += imp[0];
        impulse[p_idx_vec + 1] += imp[1];
        impulse[p_idx_vec + 2] += imp[2]; 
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
                compute_enstropy_vortpart(cen_p, cen_q, 
                                        rVortex_p, rVortex_q, 
                                        alpha_p, alpha_q,
                                        &enst);
                // update energy
                energy[p_idx_vec]      += ener;
                // update enstropy
                enstropy[p_idx_vec]    += enst;
            }
            
        }
        // update with self energy 
        compute_self_energy_vortpart(dir_p, mag_p, rVortex_p, 
                                        &ener); 
        energy[p_idx_vec]      += ener;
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
