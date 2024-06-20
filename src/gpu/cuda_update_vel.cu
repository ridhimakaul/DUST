#include <iostream>
#include <cuda.h>
#include <math.h>
#include "cuda_math.cuh"
#include "cuda_vortpart.cuh" 

extern "C" 
{
    void cuda_update_vel(int n_prt, int max_prt, int n_elems, int id_part[],
                        float cen[], float elem_cen[],
                        float dir[], float mag[], float rVortex[],
                        float *result_vel);
}

void cuda_update_vel(int n_prt, int max_prt, int n_elems, int id_part[],
                    float cen[], float elem_cen[],
                    float dir[], float mag[], float rVortex[],
                    float *result_vel)
{
    int   *d_id_part;
    float *d_cen_part, *d_elem_cen, *d_dir, *d_mag, *d_rVortex, *d_vels; 
    
    // Allocate memory on the device (GPU)
    cudaMalloc(&d_id_part,   sizeof(int)   * 1 * n_prt);
    cudaMalloc(&d_elem_cen,  sizeof(float) * 3 * n_elems);
    cudaMalloc(&d_cen_part,  sizeof(float) * 3 * max_prt);
    cudaMalloc(&d_dir,       sizeof(float) * 3 * max_prt);
    cudaMalloc(&d_mag,       sizeof(float) * 1 * max_prt);
    cudaMalloc(&d_rVortex,   sizeof(float) * 1 * max_prt);
    cudaMalloc(&d_vels,      sizeof(float) * 3 * n_elems);

    // Copy the data from the host to the device (input)
    cudaMemcpy(d_id_part, id_part,    sizeof(int)   * 1 * n_prt,   cudaMemcpyHostToDevice);
    cudaMemcpy(d_cen_part, cen,       sizeof(float) * 3 * max_prt, cudaMemcpyHostToDevice);
    cudaMemcpy(d_elem_cen, elem_cen,  sizeof(float) * 3 * n_elems, cudaMemcpyHostToDevice);
    cudaMemcpy(d_dir, dir,            sizeof(float) * 3 * max_prt, cudaMemcpyHostToDevice);
    cudaMemcpy(d_vels, d_vels,        sizeof(float) * 3 * n_elems, cudaMemcpyHostToDevice);
    cudaMemcpy(d_mag, mag,            sizeof(float) * 1 * max_prt, cudaMemcpyHostToDevice);
    cudaMemcpy(d_rVortex, rVortex,    sizeof(float) * 1 * max_prt, cudaMemcpyHostToDevice);
    
    // Define the number of threads and blocks
    int threadsPerBlock = 256;
    int max_size = max(n_prt, n_elems); // max size of the two arrays
    int blocksPerGrid = (max_size + threadsPerBlock - 1) / threadsPerBlock;
    
    // Call the kernel
    ker_vortpart_vel<<<blocksPerGrid, threadsPerBlock>>>(n_prt, n_elems, d_id_part,
                                                        d_cen_part, d_elem_cen,
                                                        d_dir, d_mag, d_rVortex,
                                                        d_vels); 
    
    // Copy the result back to the host (CPU)
    cudaMemcpy(result_vel, d_vels, sizeof(float) * 3 * n_elems, cudaMemcpyDeviceToHost);

    // Cleanup memory
    cudaFree(d_id_part); 
    cudaFree(d_cen_part);
    cudaFree(d_elem_cen);
    cudaFree(d_dir);
    cudaFree(d_mag);
    cudaFree(d_rVortex);
    cudaFree(d_vels);
}
