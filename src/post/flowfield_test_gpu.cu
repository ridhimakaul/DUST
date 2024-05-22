#include <iostream>
#include <cuda.h>
#include <math.h>

extern "C"
{
    void flowfield_test_gpu( float cen[], 
                        float box_pos[],
                        float dir[], 
                        float mag[], 
                        float rVortex[], 
                        int size_part,
                        int size_box, 
                        float *result_vel);
}

__constant__ float const_one_4pi = 1.0f / (4.0f * M_PI);

__device__ void cross(const float *a, const float *b, float *cross_v)
{
    cross_v[0] = a[1] * b[2] - a[2] * b[1];
    cross_v[1] = a[2] * b[0] - a[0] * b[2];
    cross_v[2] = a[0] * b[1] - a[1] * b[0];
}

__global__ void compute_vel_GPU(float *cen, 
                                float *box_pos, 
                                float *dir, 
                                float *mag, 
                                float *rVortex, 
                                float *vels, 
                                int size_part, 
                                int size_box)
{

    int i = blockIdx.x * blockDim.x + threadIdx.x;

    if (i < size_box)
    {
        float pos[3] = {box_pos[i * 3], box_pos[i * 3 + 1], box_pos[i * 3 + 2]}; // point of interest
        float dist[3] = {0.0f, 0.0f, 0.0f};
        float cross_v[3] = {0.0f, 0.0f, 0.0f};
        float distn = 0.0f;
        float r_squared = 0.0f;
        float r_vort_squared = 0.0f;
        float c = 0.0f;

        for (int k = 0; k < size_part; k++)
        {

            // ** update velocity **
            dist[0] = pos[0] - cen[k * 3];
            dist[1] = pos[1] - cen[k * 3 + 1];
            dist[2] = pos[2] - cen[k * 3 + 2];

            distn = sqrtf(dist[0] * dist[0] + dist[1] * dist[1] + dist[2] * dist[2]);

            r_squared = distn * distn;
            r_vort_squared = rVortex[k] * rVortex[k];

            distn = sqrtf(r_squared + r_vort_squared);
            // HOA Kernel
            c = -(r_squared + 2.5f * r_vort_squared) / powf(distn, 5.0f);
            // ** update velocity **
            cross(dist, &dir[k * 3], cross_v);
            atomicAdd(&vels[i * 3],     (c * cross_v[0] * mag[k]) * const_one_4pi);
            atomicAdd(&vels[i * 3 + 1], (c * cross_v[1] * mag[k]) * const_one_4pi);
            atomicAdd(&vels[i * 3 + 2], (c * cross_v[2] * mag[k]) * const_one_4pi);
        }
    }
}

void flowfield_test_gpu(float cen[],
                        float box_pos[],
                        float dir[],
                        float mag[],
                        float rVortex[],
                        int size_part,
                        int size_box,
                        float *result_vel)
{

    float *d_cen, *d_box_pos, *d_dir, *d_mag, *d_rVortex, *d_vels;

    // allocate memory on the device (GPU)
    cudaMalloc(&d_cen,     sizeof(float) * 3 * size_part);
    cudaMalloc(&d_box_pos, sizeof(float) * 3 * size_box); 
    cudaMalloc(&d_dir,     sizeof(float) * 3 * size_part);
    cudaMalloc(&d_vels,    sizeof(float) * 3 * size_box);
    cudaMalloc(&d_mag,     sizeof(float) * size_part);
    cudaMalloc(&d_rVortex, sizeof(float) * size_part);
    
    // debug print (check the data on the host side transfered from fortran)
    /*std::cout << "cen[" << 1 << "] = " << cen[0] << cen[1] << cen[2] << std::endl;
    std::cout << "dir[" << 1 << "] = " << dir[0] << dir[1] << dir[2] << std::endl;
    std::cout << "mag[" << 1 << "] = " << mag[0] << std::endl;
    std::cout << "rVortex[" << 1 << "] = " << rVortex[0] << std::endl;
    std::cout << "vol[" << 1 << "] = " << vol[0] << std::endl;
    std::cout << "size_box = " << size_box << std::endl;
    std::cout << "size_part = " << size_part << std:endl;*/

    // copy the data from the host to the device (input)
    cudaMemcpy(d_cen, cen,         sizeof(float) * 3 * size_part, cudaMemcpyHostToDevice);
    cudaMemcpy(d_box_pos, box_pos, sizeof(float) * 3 * size_box, cudaMemcpyHostToDevice); 
    cudaMemcpy(d_dir, dir,         sizeof(float) * 3 * size_part, cudaMemcpyHostToDevice);
    cudaMemcpy(d_vels, d_vels,     sizeof(float) * 3 * size_box, cudaMemcpyHostToDevice);
    cudaMemcpy(d_mag, mag,         sizeof(float) * size_part, cudaMemcpyHostToDevice);
    cudaMemcpy(d_rVortex, rVortex, sizeof(float) * size_part, cudaMemcpyHostToDevice);
    // define the number of threads and blocks

    int threadsPerBlock = 256;
    int max_size = max(size_part, size_box); // max size of the two arrays
    int blocksPerGrid = (max_size + threadsPerBlock - 1) / threadsPerBlock; // number of blocks
    // call the kernel
    compute_vel_GPU<<<blocksPerGrid, threadsPerBlock>>>(d_cen, d_box_pos, d_dir, d_mag, d_rVortex, d_vels, size_part, size_box);

    // copy the result back to the host (CPU)
    cudaMemcpy(result_vel, d_vels, sizeof(float) * 3 * size_box, cudaMemcpyDeviceToHost);
    
    // debug print (check the data on the host side transfered from fortran) still not working
    /*std::cout << "h_vels[" << 1 << "] x = " << result_vel[0]         <<" y : " << result_vel[1]    <<" z: " << result_vel[2] << std::endl;
    std::cout << "h_stretch[" << 1 << "] x = " << result_streach[0]  <<" y : " << result_streach[1]  <<" z: " <<   result_streach[2] << std::endl;
    std::cout << "h_rotu[" << 1 << "] x = " << result_rotu[0]        <<" y : " << result_rotu[1]   <<" z: " <<  result_rotu[2] << std::endl;
    std::cout << "h_diff[" << 1 << "] x = " << result_diff[0]        <<" y : " << result_diff[1] <<" z: " <<  result_diff[2] << std::endl;*/

    // cleanup memory
    cudaFree(d_cen);
    cudaFree(d_dir);
    cudaFree(d_mag);
    cudaFree(d_rVortex);
    cudaFree(d_vels);
}


