#include <iostream>
#include <cuda.h>
#include <math.h>

extern "C" {
    void UpdateWake(float cen[], float dir[], float mag[], float rVortex[], float vol[], float stretch[], float rotu[], float vels[], float diff[], int size,
                    float* result_vel, float* result_rotu, float* result_stretch, float* result_diff);
}

__constant__ float const_one_4pi = 1.0f / (4.0f * M_PI);
__constant__ float const_105_8pi = 1.0f / (4.0f * M_PI);

__device__ void cross(float* cross_v,  float &a1,  float &a2,  float &a3,  float &b1,  float &b2,  float &b3) {
    cross_v[0] = a2 * b3 - a3 * b2;
    cross_v[1] = a3 * b1 - a1 * b3;
    cross_v[2] = a1 * b2 - a2 * b1;
}


__device__ float dot_product( float &a1,  float &a2,  float &a3,  float &b1,  float &b2,  float &b3) {
    return a1 * b1 + a2 * b2 + a3 * b3;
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
        float eta[3] =        {0.0f, 0.0f, 0.0f};
        float dot_prod =      0.0f;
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
            cross(cross_v, dist[0], dist[1], dist[2], dir[k * 3], dir[k * 3 + 1], dir[k * 3 + 2]);
            atomicAdd(&vels[i * 3],     (c * cross_v[0] * mag[k]) * const_one_4pi);
            atomicAdd(&vels[i * 3 + 1], (c * cross_v[1] * mag[k]) * const_one_4pi);
            atomicAdd(&vels[i * 3 + 2], (c * cross_v[2] * mag[k]) * const_one_4pi);

            if (i != k) {
                // ** update stretch **
                this_alpha[0] = mag[k] * dir[k * 3];
                this_alpha[1] = mag[k] * dir[k * 3 + 1];
                this_alpha[2] = mag[k] * dir[k * 3 + 2];
                // dot_prod = dot(dist, alpha_i x alpha_k)
                cross(vecprod, alpha[0], alpha[1], alpha[2], this_alpha[0], this_alpha[1], this_alpha[2]);
                dot_prod = dot_product(dist[0], dist[1], dist[2], vecprod[0], vecprod[1], vecprod[2]);

                atomicAdd(&stretch[i * 3],     -(c * vecprod[0] + d * dist[0] * dot_prod) * const_one_4pi);
                atomicAdd(&stretch[i * 3 + 1], -(c * vecprod[1] + d * dist[1] * dot_prod) * const_one_4pi);
                atomicAdd(&stretch[i * 3 + 2], -(c * vecprod[2] + d * dist[2] * dot_prod) * const_one_4pi);

                cross(vecprod_1, dist[0], dist[1], dist[2], this_alpha[0], this_alpha[1], this_alpha[2]);
                cross(vecprod_2, dist[0], dist[1], dist[2], vecprod_1[0], vecprod_1[1], vecprod_1[2]);
                // ** update rotu **
                atomicAdd(&rotu[i * 3],     (-2.0f * c * this_alpha[0] + d * vecprod_2[0]) * const_one_4pi);
                atomicAdd(&rotu[i * 3 + 1], (-2.0f * c * this_alpha[1] + d * vecprod_2[1]) * const_one_4pi);
                atomicAdd(&rotu[i * 3 + 2], (-2.0f * c * this_alpha[2] + d * vecprod_2[2]) * const_one_4pi);

                eta[0] = (const_105_8pi/(powf(powf((dist[0]/rVortex[k]), 2) + 1.0f, 4.5f)))/powf(rVortex[k], 3);
                eta[1] = (const_105_8pi/(powf(powf((dist[1]/rVortex[k]), 2) + 1.0f, 4.5f)))/powf(rVortex[k], 3);
                eta[2] = (const_105_8pi/(powf(powf((dist[2]/rVortex[k]), 2) + 1.0f, 4.5f)))/powf(rVortex[k], 3);
                // ** diffusion (PSE) ** (careful with signularities! if l.306 mod_wake_test not implemented yet) 
                atomicAdd(&diff[i * 3],     1.0f / r_vort_squared * (vol[k] * this_alpha[0] - vol[i] * alpha[0]) * eta[0]);
                atomicAdd(&diff[i * 3 + 1], 1.0f / r_vort_squared * (vol[k] * this_alpha[1] - vol[i] * alpha[1]) * eta[1]);
                atomicAdd(&diff[i * 3 + 2], 1.0f / r_vort_squared * (vol[k] * this_alpha[2] - vol[i] * alpha[2]) * eta[2]);
            }
        }
    }
}


void UpdateWake(float cen[], float dir[], float mag[], float rVortex[], float vol[], float stretch[],float rotu[],float vels[], float diff[], int size,
                float* result_vel,float* result_rotu,float* result_streach,float* result_diff){
                //float3 *v_r[],float *stretch_r[], float *rotu_r[]) {

    float *d_cen, *d_dir, *d_mag, *d_rVortex, *d_vels, *d_stretch, *d_rotu, *d_diff, *d_vol;
    //allocate memory on the device (GPU)
    cudaMalloc(&d_cen,     sizeof(float) * 3 * size);
    cudaMalloc(&d_dir,     sizeof(float) * 3 * size);
    cudaMalloc(&d_stretch, sizeof(float) * 3 * size);
    cudaMalloc(&d_rotu,    sizeof(float) * 3 * size);
    cudaMalloc(&d_vels,    sizeof(float) * 3 * size);
    cudaMalloc(&d_diff,    sizeof(float) * 3 * size);
    cudaMalloc(&d_mag,     sizeof(float) * size);
    cudaMalloc(&d_rVortex, sizeof(float) * size);
    cudaMalloc(&d_vol,    sizeof(float) * size);

    // debug print (check the data on the host side transfered from fortran)
    /*std::cout << "cen[" << 1 << "] = " << cen[0] << cen[1] << cen[2] << std::endl;
    std::cout << "dir[" << 1 << "] = " << dir[0] << dir[1] << dir[2] << std::endl;
    std::cout << "mag[" << 1 << "] = " << mag[0] << std::endl;
    std::cout << "rVortex[" << 1 << "] = " << rVortex[0] << std::endl;
    std::cout << "vol[" << 1 << "] = " << vol[0] << std::endl; */
    std::cout << "size = " << size << std::endl;

    // copy the data from the host to the device (input)
    cudaMemcpy(d_cen, cen,         sizeof(float) * 3 * size, cudaMemcpyHostToDevice);
    cudaMemcpy(d_dir, dir,         sizeof(float) * 3 * size, cudaMemcpyHostToDevice);
    cudaMemcpy(d_stretch, stretch, sizeof(float) * 3 * size, cudaMemcpyHostToDevice);
    cudaMemcpy(d_rotu, rotu,       sizeof(float) * 3 * size, cudaMemcpyHostToDevice);
    cudaMemcpy(d_vels, vels,       sizeof(float) * 3 * size, cudaMemcpyHostToDevice);
    cudaMemcpy(d_diff, diff,       sizeof(float) * 3 * size, cudaMemcpyHostToDevice);
    cudaMemcpy(d_mag, mag,         sizeof(float) * size, cudaMemcpyHostToDevice);
    cudaMemcpy(d_rVortex, rVortex, sizeof(float) * size, cudaMemcpyHostToDevice);
    cudaMemcpy(d_vol, vol,         sizeof(float) * size, cudaMemcpyHostToDevice);
     // define the number of threads and blocks
    int threadsPerBlock = 256;
    int blocksPerGrid = (size + threadsPerBlock - 1) / threadsPerBlock;
    // call the kernel
    ComputeVelGPU<<<blocksPerGrid, threadsPerBlock>>>(d_cen, d_dir, d_mag, d_rVortex, d_stretch, d_rotu, d_vels, d_diff, d_vol, size);

    // copy the result back to the host (CPU)
    cudaMemcpy(result_vel, d_vels, sizeof(float) * 3 * size, cudaMemcpyDeviceToHost);
    cudaMemcpy(result_rotu, d_rotu, sizeof(float) * 3 * size, cudaMemcpyDeviceToHost);
    cudaMemcpy(result_streach, d_stretch, sizeof(float) * 3 * size, cudaMemcpyDeviceToHost);
    cudaMemcpy(result_diff, d_diff, sizeof(float) * 3 * size, cudaMemcpyDeviceToHost);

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
    cudaFree(d_stretch);
    cudaFree(d_rotu);
    cudaFree(d_vels);
    cudaFree(d_diff);
    cudaFree(d_vol);
}
