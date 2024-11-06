#include <iostream>
#include <cuda.h>
#include <math.h>
#include "cuda_math.cuh"
#include "cuda_vortpart.cuh" 
#include "cuda_interface.cuh" 

void cuda_update_vel_async(int n_prt, int max_prt, int n_elems, int id_part[],
                    float cen[], float elem_cen[],
                    float dir[], float mag[], float rVortex[],
                    float *result_vel, cudaStream_t stream)
{
    //int   *d_id_part;
    //float *d_cen_part, *d_elem_cen, *d_dir, *d_mag, *d_rVortex, *d_vels; 

    // Allocate memory on the device (GPU) (move to fortran)
    //cudaMallocAsync(&d_id_part,   sizeof(int)   * 1 * n_prt, stream);
    //cudaMallocAsync(&d_elem_cen,  sizeof(float) * 3 * n_elems, stream);
    //cudaMallocAsync(&d_cen_part,  sizeof(float) * 3 * max_prt, stream);
    //cudaMallocAsync(&d_dir,       sizeof(float) * 3 * max_prt, stream);
    //cudaMallocAsync(&d_mag,       sizeof(float) * 1 * max_prt, stream);
    //cudaMallocAsync(&d_rVortex,   sizeof(float) * 1 * max_prt, stream);
    //cudaMallocAsync(&d_vels,      sizeof(float) * 3 * n_elems, stream);

    // Copy the data from the host to the device (input) (move to fortran)
    //cudaMemcpyAsync(d_elem_cen, elem_cen,  sizeof(float) * 3 * n_elems, cudaMemcpyHostToDevice, stream);
    //cudaMemcpyAsync(d_id_part, id_part,    sizeof(int)   * 1 * n_prt,   cudaMemcpyHostToDevice, stream);
    //cudaMemcpyAsync(d_cen_part, cen,       sizeof(float) * 3 * max_prt, cudaMemcpyHostToDevice, stream);
    //cudaMemcpyAsync(d_dir, dir,            sizeof(float) * 3 * max_prt, cudaMemcpyHostToDevice, stream);
    //cudaMemcpyAsync(d_mag, mag,            sizeof(float) * 1 * max_prt, cudaMemcpyHostToDevice, stream);
    //cudaMemcpyAsync(d_rVortex, rVortex,    sizeof(float) * 1 * max_prt, cudaMemcpyHostToDevice, stream);
    //printf("hello from gpu\n");  
    //printf("n_prt: %d\n", n_prt); 
    //printf("max_prt: %d\n", max_prt);
    //printf("n_elems: %d\n", n_elems);
    //printf("cudaStream_t: %p\n", stream); 
    //printf("id_part[0]: %d\n", id_part[0]); 
    //printf("cen: %p\n", cen);
    //printf("elem_cen: %p\n", elem_cen);
    // Define the number of threads and blocks
    int threadsPerBlock = 256;
    int max_size = n_elems;
    int blocksPerGrid = (max_size + threadsPerBlock - 1) / threadsPerBlock;

    // Call the kernel
    ker_vortpart_vel<<<blocksPerGrid, threadsPerBlock, 0, stream>>>(n_prt, n_elems, id_part,
                                                        elem_cen, cen,
                                                        dir, mag, rVortex,
                                                        result_vel); 
    //printf("result_vel[0]: %f\n", result_vel[0]);
    //cudaDeviceSynchronize(); 
    // Copy the result back to the host (CPU) (move to fortran)
    //cudaMemcpyAsync(result_vel, d_vels, sizeof(float) * 3 * n_elems, cudaMemcpyDeviceToHost, stream);

    // Cleanup memory
    //cudaFreeAsync(d_id_part, stream); 
    //cudaFreeAsync(d_cen_part, stream);
    //cudaFreeAsync(d_elem_cen, stream);
    //cudaFreeAsync(d_dir, stream);
    //cudaFreeAsync(d_mag, stream);
    //cudaFreeAsync(d_rVortex, stream);
    //cudaFreeAsync(d_vels, stream);
}
