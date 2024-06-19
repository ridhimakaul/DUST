#include <iostream>
#include <cuda.h>
#include <math.h>
#include <cuda_math.cuh>
#include <cuda_vortpart.cuh> 

extern "C" 
{
    void cuda_update_vel(int n_prt, int max_prt, int n_elems, int id_part[],
                        float cen[], float elem_cen[],
                        float dir[], float mag[], float rVortex[],
                        float *result_vel);
}

__global__ void cuda_get_vel(int n_prt, int n_elems, int *id_part,
                            float *cen, float *elem_cen,
                            float *dir, float *mag, float *rVortex,
                            float *vels)
{
    
    int iel = blockIdx.x * blockDim.x + threadIdx.x;

    if (iel < n_elems) 
    {
        float elem_pos[3] = {elem_cen[iel * 3], elem_cen[iel * 3 + 1], elem_cen[iel * 3 + 2]};
        
        for (int ip = 0; ip < n_prt; ip++) 
        {    
            // velocity of the particle
            float v[3] = {0.0f, 0.0f, 0.0f}; 
            // particle_idx
            int p_idx = id_part[ip];
            int p_idx_vec = p_idx * 3;
            // get particle position
            float cen_p[3] = {cen[p_idx_vec], cen[p_idx_vec + 1], cen[p_idx_vec + 2]};
            // get particle direction
            float dir_p[3] = {dir[p_idx_vec], dir[p_idx_vec + 1], dir[p_idx_vec + 2]};
            // get particle magnitude
            float mag_p[1] = {mag[p_idx]};
            // get particle Rvortex
            float rVortex_p[1] = {rVortex[p_idx]}; 
            // Compute the velocity of the particle
            compute_vel_vortpart(elem_pos, cen_p, dir_p, mag_p, rVortex_p, v);
            // Update the velocity of the panel 
            vels[iel * 3    ] += v[0];
            vels[iel * 3 + 1] += v[1];
            vels[iel * 3 + 2] += v[2]; 

        }
    }
}

void cuda_update_vel(int n_prt, int max_prt, int n_elems, int id_part[],
                    float cen[], float elem_cen[],
                    float dir[], float mag[], float rVortex[],
                    float *result_vel)
{
    int   *d_id_part;
    float *d_cen, *d_elem_cen, *d_dir, *d_mag, *d_rVortex, *d_vels; 
    
    //allocate memory on the device (GPU)
    cudaMalloc(&d_id_part, sizeof(int)   * 1 * n_prt);
    cudaMalloc(&d_elem_cen,sizeof(float) * 3 * n_elems);
    cudaMalloc(&d_cen,     sizeof(float) * 3 * max_prt);
    cudaMalloc(&d_dir,     sizeof(float) * 3 * max_prt);
    cudaMalloc(&d_mag,     sizeof(float) * 1 * max_prt);
    cudaMalloc(&d_rVortex, sizeof(float) * 1 * max_prt);
    cudaMalloc(&d_vels,    sizeof(float) * 3 * n_elems);

    // Copy the data from the host to the device (input)
    cudaMemcpy(d_id_part, id_part,    sizeof(int) * 1 * n_prt, cudaMemcpyHostToDevice);
    cudaMemcpy(d_cen, cen,          sizeof(float) * 3 * max_prt, cudaMemcpyHostToDevice);
    cudaMemcpy(d_elem_cen, elem_cen,sizeof(float) * 3 * n_elems, cudaMemcpyHostToDevice);
    cudaMemcpy(d_dir, dir,          sizeof(float) * 3 * max_prt, cudaMemcpyHostToDevice);
    cudaMemcpy(d_vels, d_vels,       sizeof(float) * 3 * n_elems, cudaMemcpyHostToDevice);
    cudaMemcpy(d_mag, mag,         sizeof(float) * max_prt, cudaMemcpyHostToDevice);
    cudaMemcpy(d_rVortex, rVortex, sizeof(float) * max_prt, cudaMemcpyHostToDevice);
    
    // Define the number of threads and blocks
    int threadsPerBlock = 256;
    int max_size = max(n_prt, n_elems); // max size of the two arrays
    int blocksPerGrid = (max_size + threadsPerBlock - 1) / threadsPerBlock;
    
    // Call the kernel
    cuda_get_vel<<<blocksPerGrid, threadsPerBlock>>>(n_prt, n_elems, d_id_part,
                                                    d_cen, d_elem_cen,
                                                    d_dir, d_mag, d_rVortex,
                                                    d_vels); 
    
    // Copy the result back to the host (CPU)
    cudaMemcpy(result_vel, d_vels, sizeof(float) * 3 * n_elems, cudaMemcpyDeviceToHost);

    // Cleanup memory
    cudaFree(d_id_part); 
    cudaFree(d_cen);
    cudaFree(d_elem_cen);
    cudaFree(d_dir);
    cudaFree(d_mag);
    cudaFree(d_rVortex);
    cudaFree(d_vels);
}
