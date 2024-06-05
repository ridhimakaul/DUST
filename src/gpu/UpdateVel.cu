#include <iostream>
#include <cuda.h>
#include <math.h>

extern "C" 
{
    void UpdateVel(float cen[],
                   float elem_cen[], 
                   float dir[], float mag[], 
                   float rVortex[], 
                   int size, 
                   int size_cens,
                   float* result_vel);
}

__constant__ float const_one_4pi = 1.0f/(4.0f*M_PI);

__device__ void cross_product(const float* a, const float* b, float* cross_v) 
{
    cross_v[0] = a[1] * b[2] - a[2] * b[1];
    cross_v[1] = a[2] * b[0] - a[0] * b[2];
    cross_v[2] = a[0] * b[1] - a[1] * b[0];
}

__global__ void ComputeVelGPU(float* cen,
                              float* elem_cen, 
                              float* dir, 
                              float* mag, 
                              float* rVortex, 
                              float* vels, 
                              int size, 
                              int size_cens) 
{
    
    int i = blockIdx.x * blockDim.x + threadIdx.x;

    if (i < size_cens) 
    {
        float elem_pos[3] =     {elem_cen[i * 3], elem_cen[i * 3 + 1], elem_cen[i * 3 + 2]};
        float cross_v[3] =      {0.0f, 0.0f, 0.0f};
        float dist[3] =         {0.0f, 0.0f, 0.0f};
        float distn =            0.0f;
        float r_squared =        0.0f;
        float r_vort_squared =   0.0f;
        float c =                0.0f;
        
        for (int k = 0; k < size; k++) 
        {    
            // ** Variables set-up for kernel definition ** 
            dist[0] = elem_pos[0] - cen[k * 3];
            dist[1] = elem_pos[1] - cen[k * 3 + 1];
            dist[2] = elem_pos[2] - cen[k * 3 + 2];

            distn = sqrtf(dist[0] * dist[0] + dist[1] * dist[1] + dist[2] * dist[2]);
            r_squared = distn * distn;
            r_vort_squared = rVortex[k] * rVortex[k];
            distn = sqrtf(r_squared + r_vort_squared);
            
            // HOA Kernel 
            c =     -(r_squared + 2.5f*r_vort_squared)/powf(distn, 5.0f);
           
            // ** Update velocity **
            cross_product(dist, &dir[k * 3], cross_v);
            atomicAdd(&vels[i * 3],     (c * cross_v[0] * mag[k]) * const_one_4pi);
            atomicAdd(&vels[i * 3 + 1], (c * cross_v[1] * mag[k]) * const_one_4pi);
            atomicAdd(&vels[i * 3 + 2], (c * cross_v[2] * mag[k]) * const_one_4pi);
        }
    }
}


void UpdateVel(float cen[],
               float elem_cen[], 
               float dir[], 
               float mag[], 
               float rVortex[], 
               int size, 
               int size_cens,
               float* result_vel)
{
                
    float *d_cen, *d_elem_cen, *d_dir, *d_mag, *d_rVortex, *d_vels;
    
    //allocate memory on the device (GPU)
    cudaMalloc(&d_cen,     sizeof(float) * 3 * size);
    cudaMalloc(&d_elem_cen,sizeof(float) * 3 * size_cens);
    cudaMalloc(&d_dir,     sizeof(float) * 3 * size);
    cudaMalloc(&d_vels,    sizeof(float) * 3 * size_cens);
    cudaMalloc(&d_mag,     sizeof(float) * size);
    cudaMalloc(&d_rVortex, sizeof(float) * size);

    // debug print (check the data on the host side transfered from fortran)
    /*std::cout << "cen[" << 1 << "] = " << cen[0] << cen[1] << cen[2] << std::endl;
    std::cout << "dir[" << 1 << "] = " << dir[0] << dir[1] << dir[2] << std::endl;
    std::cout << "mag[" << 1 << "] = " << mag[0] << std::endl;
    std::cout << "rVortex[" << 1 << "] = " << rVortex[0] << std::endl;
    std::cout << "vol[" << 1 << "] = " << vol[0] << std::endl; 
    std::cout << "size = " << size << std::endl;*/

    // Copy the data from the host to the device (input)
    cudaMemcpy(d_cen, cen,          sizeof(float) * 3 * size, cudaMemcpyHostToDevice);
    cudaMemcpy(d_elem_cen, elem_cen,sizeof(float) * 3 * size_cens, cudaMemcpyHostToDevice);
    cudaMemcpy(d_dir, dir,          sizeof(float) * 3 * size, cudaMemcpyHostToDevice);
    cudaMemcpy(d_vels, d_vels,       sizeof(float) * 3 * size_cens, cudaMemcpyHostToDevice);
    cudaMemcpy(d_mag, mag,         sizeof(float) * size, cudaMemcpyHostToDevice);
    cudaMemcpy(d_rVortex, rVortex, sizeof(float) * size, cudaMemcpyHostToDevice);
    
    // Define the number of threads and blocks
    int threadsPerBlock = 256;
    int max_size = max(size, size_cens); // max size of the two arrays
    int blocksPerGrid = (max_size + threadsPerBlock - 1) / threadsPerBlock;
    
    // Call the kernel
    ComputeVelGPU<<<blocksPerGrid, threadsPerBlock>>>(d_cen, d_elem_cen, d_dir, d_mag, d_rVortex, d_vels, size, size_cens);

    // Copy the result back to the host (CPU)
    cudaMemcpy(result_vel, d_vels, sizeof(float) * 3 * size_cens, cudaMemcpyDeviceToHost);

    // Cleanup memory
    cudaFree(d_cen);
    cudaFree(d_elem_cen);
    cudaFree(d_dir);
    cudaFree(d_mag);
    cudaFree(d_rVortex);
    cudaFree(d_vels);
}
