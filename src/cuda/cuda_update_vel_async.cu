#include <iostream>
#include <cuda.h>
#include <math.h>
#include "cuda_math.cuh"
#include "cuda_vortpart.cuh" 
#include "cuda_interface.cuh" 


// Assume that n_prt >> n_elem (for elements)
__global__ void ker_vortpart_vel(int n_prt, int n_elem, int *id_part,
                                float *cen_part, float *cen_elem, 
                                float *dir, float *mag, float *rVortex, 
                                float *vels)

{
    int ip = blockIdx.x * blockDim.x + threadIdx.x; // particle index 

    if (ip < n_prt)
    {
        // retrive particle properties
        int p_idx = id_part[ip] - 1; 
        int p_idx_vec = p_idx * 3; 
        float cen_p[3] = {cen_part[p_idx_vec], cen_part[p_idx_vec + 1], cen_part[p_idx_vec + 2]}; 
        float dir_p[3] = {dir[p_idx_vec], dir[p_idx_vec + 1], dir[p_idx_vec + 2]}; 
        float mag_p[1] = {mag[ip]}; 
        float rVortex_p[1] = {rVortex[ip]}; 

        // Loop over the elements and accumulate the velocity contribution 
        for (int iel = 0; iel < n_elem; iel++)
        {   
            // velocity of the particle
            float v[3] = {0.0f, 0.0f, 0.0f};
            // point of interest
            float cen_iel[3] = {cen_elem[iel * 3], cen_elem[iel * 3 + 1], cen_elem[iel * 3 + 2]}; 
            // Compute the velocity of the particle
            compute_vel_vortpart(cen_iel, cen_p, dir_p, mag_p, rVortex_p, v);

            // Update the velocity of the panel using atomicAdd -> thread safe  
            atomicAdd(&vels[iel * 3    ], v[0]);
            atomicAdd(&vels[iel * 3 + 1], v[1]);
            atomicAdd(&vels[iel * 3 + 2], v[2]);
        }
    }
}


void cuda_update_vel_async( int n_prt, int max_prt, int n_elems,
                            int* id_part, float* cen, float* elem_cen,
                            float* dir, float* mag, float* rVortex,
                            float* result_vel, cudaStream_t stream)
{
    // Define the number of threads and blocks
    int threadsPerBlock = 256;
    int max_size = n_prt; 
    int blocksPerGrid = (max_size + threadsPerBlock - 1) / threadsPerBlock;

    // Call the kernel
    ker_vortpart_vel<<<blocksPerGrid, threadsPerBlock, 0, stream>>>(n_prt, n_elems, id_part,
                                                                    cen, elem_cen,
                                                                    dir, mag, rVortex,
                                                                    result_vel); 
}
