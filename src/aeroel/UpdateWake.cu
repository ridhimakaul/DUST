//./\\\\\\\\\\\...../\\\......./\\\..../\\\\\\\\\..../\\\\\\\\\\\\\.
//.\/\\\///////\\\..\/\\\......\/\\\../\\\///////\\\.\//////\\\////..
//..\/\\\.....\//\\\.\/\\\......\/\\\.\//\\\....\///.......\/\\\......
//...\/\\\......\/\\\.\/\\\......\/\\\..\////\\.............\/\\\......
//....\/\\\......\/\\\.\/\\\......\/\\\.....\///\\...........\/\\\......
//.....\/\\\......\/\\\.\/\\\......\/\\\.......\///\\\........\/\\\......
//......\/\\\....../\\\..\//\\\...../\\\../\\\....\//\\\.......\/\\\......
//.......\/\\\\\\\\\\\/....\///\\\\\\\\/..\///\\\\\\\\\/........\/\\\......
//........\///////////........\////////......\/////////..........\///.......
//=========================================================================
//
// Copyright (C) 2018-2024 Politecnico di Milano,
//                           with support from A^3 from Airbus
//                    and  Davide   Montagnani,
//                         Matteo   Tugnoli,
//                         Federico Fonte
//
// This file is part of DUST, an aerodynamic solver for complex
// configurations.
//
// Permission is hereby granted, free of charge, to any person
// obtaining a copy of this software and associated documentation
// files (the "Software"), to deal in the Software without
// restriction, including without limitation the rights to use,
// copy, modify, merge, publish, distribute, sublicense, and/or sell
// copies of the Software, and to permit persons to whom the
// Software is furnished to do so, subject to the following
// conditions:
//
// The above copyright notice and this permission notice shall be
// included in all copies or substantial portions of the Software.
//
// THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
// EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES
// OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
// NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT
// HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY,
// WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING
// FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR
// OTHER DEALINGS IN THE SOFTWARE.
//
// Authors:
//          Gianni Cassoni 
//          Alessandro Cocco 
//=========================================================================

//> Module containing the specific subroutines for a single vortex particle in GPU 
#include <iostream>
#include <cuda.h>
 
extern "C"
{
    void UpdateWake(float cen[],
                    float dir[],
                    float mag[],
                    float rVortex[],
                    float vol[],
                    int size,
                    float* vels_r, 
                    float* stretch_r, 
                    float* rotu_r, 
                    float* diff_r);
}

__device__ void cross(float *cross_v, float &a1, float &a2, float &a3, float &b1, float &b2, float &b3)
{
    cross_v[0] = a2 * b3 - a3 * b2;
    cross_v[1] = a3 * b1 - a1 * b3;
    cross_v[2] = a1 * b2 - a2 * b1;
}

__device__ float dot_product(float &a1, float &a2, float &a3, float &b1, float &b2, float &b3)
{
    float dot_prod = a1 * b1 + a2 * b2 + a3 * b3;
    return dot_prod;
}

__global__ void ComputeVelGPU(float* cen,
                              float* dir,
                              float* mag,
                              float* rVortex,
                              float* vol,
                                int size,
                              float* vels,
                              float* stretch,
                              float* rotu,
                              float* diff)
{
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    
    if (i < size)
    {
        float pos[3] =          {0.0f, 0.0f, 0.0f};
        float alpha[3] =        {0.0f, 0.0f, 0.0f};
        float this_alpha[3] =   {0.0f, 0.0f, 0.0f};
        float cross_v[3] =      {0.0f, 0.0f, 0.0f};
        float dist[3] =         {0.0f, 0.0f, 0.0f};
        float vecprod[3] =      {0.0f, 0.0f, 0.0f};
        float vecprod_1[3] =    {0.0f, 0.0f, 0.0f};
        float vecprod_2[3] =    {0.0f, 0.0f, 0.0f};
        float dot_prod =        {0.0f}; 
        float distn =           {0.0f};
        float r_squared =       {0.0f};
        float r_vort_squared =  {0.0f};
        float c =               {0.0f};
        float d =               {0.0f};
        float eta[3] =          {0.0f, 0.0f, 0.0f};

        // i index is the induced particle 
        // k index is the this%particle 
        pos[0] = cen[i * 3];     
        pos[1] = cen[i * 3 + 1];
        pos[2] = cen[i * 3 + 2];
        
        alpha[0] = mag[i]*dir[i * 3]; 
        alpha[1] = mag[i]*dir[i * 3 + 1];
        alpha[2] = mag[i]*dir[i * 3 + 2];

        for (int k = 0; k < size; k++)
        {
            // ** update velocity ** 
            dist[0] = pos[0] - cen[k * 3];
            dist[1] = pos[1] - cen[k * 3 + 1];
            dist[2] = pos[2] - cen[k * 3 + 2]; // distance between the two points

            r_squared = distn * distn; 
            r_vort_squared = rVortex[k] * rVortex[k]; 
            distn = sqrt(r_squared + r_vort_squared); // distance between the two points 
            
            // HOA Kernel 
            c =    -(r_squared + 2.5*r_vort_squared)/powf(distn, 5.0); 
            d = 3.0*(r_squared + 3.5*r_vort_squared)/powf(distn, 7.0); 
            
            // ** update velocity **
            
            cross(cross_v, dist[0], dist[1], dist[2], dir[k * 3], dir[k * 3 + 1], dir[k * 3 + 2]);
            atomicAdd(&vels[i * 3],     (c * cross_v[0] * mag[k]));
            atomicAdd(&vels[i * 3 + 1], (c * cross_v[1] * mag[k]));
            atomicAdd(&vels[i * 3 + 2], (c * cross_v[2] * mag[k]));
            
            // ** update stretch **
            this_alpha[0] = mag[k] * dir[k * 3];
            this_alpha[1] = mag[k] * dir[k * 3 + 1];
            this_alpha[2] = mag[k] * dir[k * 3 + 2];
            // dot_prod = dot(dist, alpha_i x alpha_k)
            cross(vecprod, alpha[0], alpha[1], alpha[2], this_alpha[0], this_alpha[1], this_alpha[2]);
            dot_prod = dot_product(dist[0], dist[1], dist[2], vecprod[0], vecprod[1], vecprod[2]);
            if (i != k)
            {
                atomicAdd(&stretch[i * 3],     -(c * vecprod[0] + d * dist[0] * dot_prod));
                atomicAdd(&stretch[i * 3 + 1], -(c * vecprod[1] + d * dist[1] * dot_prod));
                atomicAdd(&stretch[i * 3 + 2], -(c * vecprod[2] + d * dist[2] * dot_prod));
            }

            // ** update rotu **
            cross(vecprod_1, dist[0], dist[1], dist[2], this_alpha[0], this_alpha[1], this_alpha[2]);
            cross(vecprod_2, dist[0], dist[1], dist[2], vecprod_1[0], vecprod_1[1], vecprod_1[2]);
            if (i != k)
            {
                atomicAdd(&rotu[i * 3],     -2.0 * c * this_alpha[0] + d * vecprod_2[0]);
                atomicAdd(&rotu[i * 3 + 1], -2.0 * c * this_alpha[1] + d * vecprod_2[1]);
                atomicAdd(&rotu[i * 3 + 2], -2.0 * c * this_alpha[2] + d * vecprod_2[2]);
            } 
            // ** diffusion (PSE) ** (careful with signularities! if l.306 mod_wake_test not implemented yet)  
            if (i != k){
                eta[0] = (105.0 / (8.0 * M_PI) / powf(powf(dist[0] / rVortex[k], 2) + 1.0, 4.5)) / powf(rVortex[k], 3);
                eta[1] = (105.0 / (8.0 * M_PI) / powf(powf(dist[1] / rVortex[k], 2) + 1.0, 4.5)) / powf(rVortex[k], 3);
                eta[2] = (105.0 / (8.0 * M_PI) / powf(powf(dist[2] / rVortex[k], 2) + 1.0, 4.5)) / powf(rVortex[k], 3);
                atomicAdd(&diff[i * 3], 1.0 / (r_vort_squared) * (vol[k] * this_alpha[0] - vol[i] * alpha[0]) * eta[0]);
                atomicAdd(&diff[i * 3 + 1], 1.0 / (r_vort_squared) * (vol[k] * this_alpha[1] - vol[i] * alpha[1]) * eta[1]);
                atomicAdd(&diff[i * 3 + 2], 1.0 / (r_vort_squared) * (vol[k] * this_alpha[2] - vol[i] * alpha[2]) * eta[2]);
            }
        }
    }
}

void UpdateWake(float cen[],
                float dir[],
                float mag[],
                float rVortex[],
                float vol[],
                int size,
                float *h_vels,
                float *h_stretch,
                float *h_rotu,
                float *h_diff)
{
    float *d_cen, *d_dir, *d_mag, *d_rVortex, *d_vol;  
    float *d_rotu, *d_vels, *d_stretch, *d_diff;
    //allocate memory on the device (GPU)
    cudaMalloc(&d_cen,      sizeof(float) * 3 * size);
    cudaMalloc(&d_dir,      sizeof(float) * 3 * size);
    cudaMalloc(&d_mag,      sizeof(float) * size);
    cudaMalloc(&d_rVortex,  sizeof(float) * size);
    cudaMalloc(&d_vol,      sizeof(float) * size);
    cudaMalloc(&d_vels,     sizeof(float) * 3 * size);
    cudaMalloc(&d_stretch,  sizeof(float) * 3 * size);
    cudaMalloc(&d_rotu,     sizeof(float) * 3 * size);
    cudaMalloc(&d_diff,     sizeof(float) * 3 * size);
    
    // debug print (check the data on the host side transfered from fortran)
    std::cout << "cen[" << 1 << "] = " << cen[0] << cen[1] << cen[2] << std::endl;
    std::cout << "dir[" << 1 << "] = " << dir[0] << dir[1] << dir[2] << std::endl;
    std::cout << "mag[" << 1 << "] = " << mag[0] << std::endl;
    std::cout << "rVortex[" << 1 << "] = " << rVortex[0] << std::endl;
    std::cout << "vol[" << 1 << "] = " << vol[0] << std::endl; 
    std::cout << "size = " << size << std::endl;

    // copy the data from the host to the device (input)
    cudaMemcpy(d_cen,     cen,      sizeof(float) * 3 * size, cudaMemcpyHostToDevice);
    cudaMemcpy(d_dir,     dir,      sizeof(float) * 3 * size, cudaMemcpyHostToDevice);
    cudaMemcpy(d_mag,     mag,      sizeof(float) * size, cudaMemcpyHostToDevice);
    cudaMemcpy(d_rVortex, rVortex,  sizeof(float) * size, cudaMemcpyHostToDevice);
    cudaMemcpy(d_vol,     vol,      sizeof(float) * size, cudaMemcpyHostToDevice);
    
    // define the number of threads and blocks
    int threadsPerBlock = 256;
    int blocksPerGrid = (size + threadsPerBlock - 1) / threadsPerBlock;

    // call the kernel
    ComputeVelGPU<<<blocksPerGrid, threadsPerBlock>>>  (d_cen,
                                                        d_dir,
                                                        d_mag,
                                                        d_rVortex,
                                                        d_vol,
                                                        size,
                                                        d_vels,
                                                        d_stretch,
                                                        d_rotu,
                                                        d_diff);
    
    // copy the result back to the host (CPU)
    cudaMemcpy(h_vels,      d_vels,     sizeof(float) * 3 * size, cudaMemcpyDeviceToHost);
    cudaMemcpy(h_stretch,   d_stretch,  sizeof(float) * 3 * size, cudaMemcpyDeviceToHost);
    cudaMemcpy(h_rotu,      d_rotu,     sizeof(float) * 3 * size, cudaMemcpyDeviceToHost);
    cudaMemcpy(h_diff,      d_diff,     sizeof(float) * 3 * size, cudaMemcpyDeviceToHost);

    // debug print (check the data on the host side transfered from fortran) still not working 
    std::cout << "h_vels[" << 1 << "] = " << h_vels[0] << h_vels[1] << h_vels[2] << std::endl;
    std::cout << "h_stretch[" << 1 << "] = " << h_stretch[0] << h_stretch[1] << h_stretch[2] << std::endl;
    std::cout << "h_rotu[" << 1 << "] = " << h_rotu[0] << h_rotu[1] << h_rotu[2] << std::endl;
    std::cout << "h_diff[" << 1 << "] = " << h_diff[0] << h_diff[1] << h_diff[2] << std::endl;

    // cleanup memory
    cudaFree(d_cen);
    cudaFree(d_dir);
    cudaFree(d_mag);
    cudaFree(d_rVortex);
    cudaFree(d_stretch);
    cudaFree(d_rotu);
    cudaFree(d_vels);
    cudaFree(d_diff);
    cudaFree(d_vol);
    
}

