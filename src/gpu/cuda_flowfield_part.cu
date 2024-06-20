#include <iostream>
#include <cuda.h>
#include <math.h>
#include <cuda_runtime.h>
#include "cuda_math.cuh"
#include "cuda_vortpart.cuh"

extern "C"
{
    void cuda_flowfield_part(int n_prt, int n_box, int max_prt, int id_part[],
                            float cen_part[], float box_pos[],
                            float dir[], float mag[], float rVortex[], 
                            float *result_vel);
}


void cuda_flowfield_part(int n_prt, int n_box, int max_prt, int id_part[],
                        float cen_part[], float cen_box[],
                        float dir[], float mag[], float rVortex[],
                        float *result_vel)
{
    int *d_id_part;
    float *d_cen_part, *d_cen_box, *d_dir, *d_mag, *d_rVortex, *d_vels;

    // allocate memory on the device (GPU)
    cudaMalloc(&d_cen_box,   sizeof(float) * 3 * n_box); 
    cudaMalloc(&d_vels,      sizeof(float) * 3 * n_box);
    cudaMalloc(&d_id_part,   sizeof(int)   * 1 * n_prt);
    cudaMalloc(&d_cen_part,  sizeof(float) * 3 * max_prt);
    cudaMalloc(&d_dir,       sizeof(float) * 3 * max_prt);
    cudaMalloc(&d_mag,       sizeof(float) * 1 * max_prt);
    cudaMalloc(&d_rVortex,   sizeof(float) * 1 * max_prt);

    // copy the data from the host to the device (input)
    cudaMemcpy(d_cen_box,  cen_box,    sizeof(float) * 3 * n_box, cudaMemcpyHostToDevice); 
    cudaMemcpy(d_vels,     d_vels,     sizeof(float) * 3 * n_box, cudaMemcpyHostToDevice);
    cudaMemcpy(d_id_part,  id_part,    sizeof(int)   * 1 * n_prt, cudaMemcpyHostToDevice);
    cudaMemcpy(d_cen_part, cen_part,   sizeof(float) * 3 * max_prt, cudaMemcpyHostToDevice);
    cudaMemcpy(d_dir,      dir,        sizeof(float) * 3 * max_prt, cudaMemcpyHostToDevice);
    cudaMemcpy(d_mag,      mag,        sizeof(float) * 1 * max_prt, cudaMemcpyHostToDevice);
    cudaMemcpy(d_rVortex,  rVortex,    sizeof(float) * 1 * max_prt, cudaMemcpyHostToDevice);
    
    // define the number of threads and blocks
    int threadsPerBlock = 256;
    int max_size = max(n_prt, n_box); 
    int blocksPerGrid = (max_size + threadsPerBlock - 1) / threadsPerBlock; // number of blocks

    // call the kernel vortpart 
    ker_vortpart_vel<<<blocksPerGrid, threadsPerBlock>>>(n_prt, n_box, id_part, 
                                                        d_cen_part, d_cen_box, 
                                                        d_dir, d_mag, d_rVortex, 
                                                        d_vels);
    
    // copy the result back to the host (CPU)
    cudaMemcpy(result_vel, d_vels, sizeof(float) * 3 * n_box, cudaMemcpyDeviceToHost);
    
    // cleanup memory
    cudaFree(d_id_part);
    cudaFree(d_cen_part);
    cudaFree(d_cen_box);
    cudaFree(d_dir);
    cudaFree(d_mag);
    cudaFree(d_rVortex);
    cudaFree(d_vels);
}



