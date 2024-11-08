#include <iostream>
#include <cuda.h>
#include <math.h>
#include "cuda_math.cuh"
#include "cuda_vortpart.cuh" 
#include "cuda_interface.cuh" 

void cuda_update_vel_async( int n_prt, int max_prt, int n_elems,
                            int* id_part, float* cen, float* elem_cen,
                            float* dir, float* mag, float* rVortex,
                            float* result_vel, cudaStream_t stream)
{
    // Define the number of threads and blocks
    int threadsPerBlock = 256;
    int max_size = max(max_prt, n_elems); 
    int blocksPerGrid = (max_size + threadsPerBlock - 1) / threadsPerBlock;

    // Call the kernel
    ker_vortpart_vel<<<blocksPerGrid, threadsPerBlock, 0, stream>>>(n_prt, n_elems, id_part,
                                                                    elem_cen, cen,
                                                                    dir, mag, rVortex,
                                                                    result_vel); 
}
