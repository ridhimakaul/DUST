#include <iostream>
#include <cuda.h>
#include <math.h>

__device__ __constant__ float const_one_4pi = 1.0f/(4.0f*M_PI);
__device__ __constant__ float const_105_8pi = 105.0f/(8.0f*M_PI);

__device__ void cross(const float* a, const float* b, float* cross_v) {
    cross_v[0] = a[1] * b[2] - a[2] * b[1];
    cross_v[1] = a[2] * b[0] - a[0] * b[2];
    cross_v[2] = a[0] * b[1] - a[1] * b[0];
}

__device__ void dot_product(const float* a, const float* b, float* prod_v) {
    prod_v[0] =  a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

extern "C" {
    void UpdateMultipole(
                         // Cell ID from which the particle is from
                         int particle_cell_id[],      
                         // Particle ID
                         int particle_id[], 
                         // Particle quantities
                         float particle_cen[], 
                         float particle_dir[], 
                         float particle_Vortex[],
                         float particle_mag[], 
                         float particle_vol[],
                         // Number of particles
                         int total_particles,
                         // Output quantities
                         float* result_vel, 
                         float* result_rotu, 
                         float* result_stretch, 
                         float* result_diff,
                         // Boolean
                         bool use_vs, 
                         bool use_divfilt, 
                         bool use_vd);
}


__global__ void ComputeVelGPU(float* cen, 
                              float* dir, 
                              float* mag, 
                              float* rVortex, 
                              float* stretch, 
                              float* rotu, 
                              float* vels, 
                              float* diff, 
                              float* vol, 
                              int size) {
    
    int i = blockIdx.x * blockDim.x + threadIdx.x;

    if (i < size) {
    }
}


void UpdateMultipole(
                    // Cell ID from which the particle is from
                    int particle_cell_id[],      
                    // Particle ID
                    int particle_id[], 
                    // Particle quantities
                    float particle_cen[], 
                    float particle_dir[], 
                    float particle_Vortex[],
                    float particle_mag[], 
                    float particle_vol[],
                    // Number of particles
                    int total_particles,
                    // Output quantities
                    float* result_vel, 
                    float* result_rotu, 
                    float* result_stretch, 
                    float* result_diff,
                    // Boolean
                    bool use_vs, 
                    bool use_divfilt, 
                    bool use_vd){

    // debug print (check the data on the host side transfered from fortran)
    /*std::cout << "cen[" << 1 << "] = " << cen[0] << cen[1] << cen[2] << std::endl;
    std::cout << "dir[" << 1 << "] = " << dir[0] << dir[1] << dir[2] << std::endl;
    std::cout << "mag[" << 1 << "] = " << mag[0] << std::endl;
    std::cout << "rVortex[" << 1 << "] = " << rVortex[0] << std::endl;
    std::cout << "vol[" << 1 << "] = " << vol[0] << std::endl; 
    std::cout << "size = " << size << std::endl;*/
    std::cout << "size = " << size << std::endl;


}
