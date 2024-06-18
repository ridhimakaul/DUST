#include <iostream>
#include <cuda.h>
#include <math.h>

extern "C" {
    void UpdateWake(float cen[], float dir[], float mag[], float rVortex[], float vol[], int size,
                    float* result_vel, float* result_rotu, float* result_stretch, float* result_diff,
                    bool use_vs, bool use_divfilt, bool use_vd);
}

__device__ __constant__ float const_one_4pi = 1.0f/(4.0f*M_PI);
__device__ __constant__ float const_105_8pi = 105.0f/(8.0f*M_PI);
__device__ __constant__  bool d_use_vs;  
__device__ __constant__  bool d_use_divfilt;  
__device__ __constant__  bool d_use_vd;  

__device__ void cross(const float* a, const float* b, float* cross_v) {
    cross_v[0] = a[1] * b[2] - a[2] * b[1];
    cross_v[1] = a[2] * b[0] - a[0] * b[2];
    cross_v[2] = a[0] * b[1] - a[1] * b[0];
}

__device__ void dot_product(const float* a, const float* b, float* prod_v) {
    prod_v[0] =  a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

__global__ void ComputeVelGPU(float* cen, float* dir, float* mag, float* rVortex, float* stretch, float* rotu, float* vels, float* diff, float* vol, int size) {
    
    int i = blockIdx.x * blockDim.x + threadIdx.x;

    if (i < size) {
        float pos[3] = {cen[i * 3], cen[i * 3 + 1], cen[i * 3 + 2]};
        
        float alpha[3] =      {0.0f, 0.0f, 0.0f};
        float this_alpha[3] = {0.0f, 0.0f, 0.0f};
        float cross_v[3] =    {0.0f, 0.0f, 0.0f};
        float dist[3] =       {0.0f, 0.0f, 0.0f};
        float vecprod[3] =    {0.0f, 0.0f, 0.0f};
        float vecprod_1[3] =  {0.0f, 0.0f, 0.0f};
        float vecprod_2[3] =  {0.0f, 0.0f, 0.0f};
        float eta =             0.0f;
        float dot_prod[1] =   {0.0f};
        float distn =         0.0f;
        float r_squared =     0.0f;
        float r_vort_squared = 0.0f;
        float c =              0.0f;
        float d =              0.0f;
        
        alpha[0] = mag[i] * dir[i * 3];
        alpha[1] = mag[i] * dir[i * 3 + 1];
        alpha[2] = mag[i] * dir[i * 3 + 2];
        
        for (int k = 0; k < size; k++) {
            
            // ** update velocity ** 
            dist[0] = pos[0] - cen[k * 3];
            dist[1] = pos[1] - cen[k * 3 + 1];
            dist[2] = pos[2] - cen[k * 3 + 2];

            distn = sqrtf(dist[0] * dist[0] + dist[1] * dist[1] + dist[2] * dist[2]);

            r_squared = distn * distn;
            r_vort_squared = rVortex[k] * rVortex[k];

            distn = sqrtf(r_squared + r_vort_squared);
            // HOA Kernel 
            c =     -(r_squared + 2.5f*r_vort_squared)/powf(distn, 5.0f);
            d = 3.0f*(r_squared + 3.5f*r_vort_squared)/powf(distn, 7.0f); 
            // ** update velocity **
            cross(dist, &dir[k * 3], cross_v);
            atomicAdd(&vels[i * 3],     (c * cross_v[0] * mag[k]) * const_one_4pi);
            atomicAdd(&vels[i * 3 + 1], (c * cross_v[1] * mag[k]) * const_one_4pi);
            atomicAdd(&vels[i * 3 + 2], (c * cross_v[2] * mag[k]) * const_one_4pi);

            if (i != k) {
                // ** update stretch **dot_product+ 1];
                this_alpha[0] = mag[k] * dir[k * 3];
                this_alpha[1] = mag[k] * dir[k * 3 + 1];
                this_alpha[2] = mag[k] * dir[k * 3 + 2];
                // ** update stretch **
                if (d_use_vs) {
                    cross(alpha, this_alpha, vecprod);
                    dot_product(dist, vecprod, dot_prod);
    
                    atomicAdd(&stretch[i * 3],     -(c * vecprod[0] + d * dist[0] * dot_prod[0]) * const_one_4pi);
                    atomicAdd(&stretch[i * 3 + 1], -(c * vecprod[1] + d * dist[1] * dot_prod[0]) * const_one_4pi);
                    atomicAdd(&stretch[i * 3 + 2], -(c * vecprod[2] + d * dist[2] * dot_prod[0]) * const_one_4pi);
                };
                // ** update rotu **
                if (d_use_divfilt) {
                    cross(dist, this_alpha, vecprod_1);
                    cross(dist,  vecprod_1, vecprod_2);
                    atomicAdd(&rotu[i * 3],     (-2.0f * c * this_alpha[0] + d * vecprod_2[0]) * const_one_4pi);
                    atomicAdd(&rotu[i * 3 + 1], (-2.0f * c * this_alpha[1] + d * vecprod_2[1]) * const_one_4pi);
                    atomicAdd(&rotu[i * 3 + 2], (-2.0f * c * this_alpha[2] + d * vecprod_2[2]) * const_one_4pi);
                };
                // ** update diffusion **
                if (d_use_vd) {
                    //diffusion (PSE) ** (careful with signularities! if l.306 mod_wake_test not implemented yet)
                    eta = const_105_8pi / (powf(powf((distn / rVortex[k]), 2) + 1.0f, 4.5f));
                    eta = eta / powf(rVortex[k], 3);
                    //check volumes 
                    atomicAdd(&diff[i * 3],     1.0f / r_vort_squared * (vol[i] * this_alpha[0] - vol[k] * alpha[0]) * eta);
                    atomicAdd(&diff[i * 3 + 1], 1.0f / r_vort_squared * (vol[i] * this_alpha[1] - vol[k] * alpha[1]) * eta);
                    atomicAdd(&diff[i * 3 + 2], 1.0f / r_vort_squared * (vol[i] * this_alpha[2] - vol[k] * alpha[2]) * eta);
                };
            }
        }
    }
}


void UpdateWake(float cen[], float dir[], float mag[], float rVortex[], float vol[], int size,
                float* result_vel,float* result_rotu,float* result_stretch,float* result_diff,bool use_vs,
                bool use_divfilt, bool use_vd){
                
    float *d_cen, *d_dir, *d_mag, *d_rVortex, *d_vol, *d_stretch, *d_rotu, *d_vels, *d_diff;
    
    // Copy data from host to constantArray
    cudaMemcpyToSymbol(d_use_vs, &use_vs, sizeof(bool));    
    cudaMemcpyToSymbol(d_use_divfilt, &use_divfilt, sizeof(bool)); 
    cudaMemcpyToSymbol(d_use_vd, &use_vd, sizeof(bool)); 

    //allocate memory on the device (GPU)
    cudaMalloc(&d_cen,     sizeof(float) * 3 * size);
    cudaMalloc(&d_dir,     sizeof(float) * 3 * size);
    cudaMalloc(&d_stretch, sizeof(float) * 3 * size);
    cudaMalloc(&d_rotu,    sizeof(float) * 3 * size);
    cudaMalloc(&d_vels,    sizeof(float) * 3 * size);
    cudaMalloc(&d_diff,    sizeof(float) * 3 * size);
    cudaMalloc(&d_mag,     sizeof(float) * 1 * size);
    cudaMalloc(&d_rVortex, sizeof(float) * 1 * size);
    cudaMalloc(&d_vol,     sizeof(float) * 1 * size);

    // copy the data from the host to the device (input)
    cudaMemcpy(d_cen, cen,           sizeof(float) * 3 * size, cudaMemcpyHostToDevice);
    cudaMemcpy(d_dir, dir,           sizeof(float) * 3 * size, cudaMemcpyHostToDevice);
    cudaMemcpy(d_mag, mag,           sizeof(float) * 1 * size, cudaMemcpyHostToDevice);
    cudaMemcpy(d_rVortex, rVortex,   sizeof(float) * 1 * size, cudaMemcpyHostToDevice);
    cudaMemcpy(d_vol, vol,           sizeof(float) * 1 * size, cudaMemcpyHostToDevice);
    
    // define the number of threads and blocks
    int threadsPerBlock = 256;
    int blocksPerGrid = (size + threadsPerBlock - 1) / threadsPerBlock;
    
    // call the kernel
    ComputeVelGPU<<<blocksPerGrid, threadsPerBlock>>>(d_cen, d_dir, d_mag, d_rVortex, 
                                                    d_stretch, d_rotu, d_vels, d_diff, d_vol, size);

    // copy the result back to the host (CPU)
    cudaMemcpy(result_vel, d_vels,        sizeof(float) * 3 * size, cudaMemcpyDeviceToHost);
    cudaMemcpy(result_rotu, d_rotu,       sizeof(float) * 3 * size, cudaMemcpyDeviceToHost);
    cudaMemcpy(result_stretch, d_stretch, sizeof(float) * 3 * size, cudaMemcpyDeviceToHost);
    cudaMemcpy(result_diff, d_diff,       sizeof(float) * 3 * size, cudaMemcpyDeviceToHost);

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
