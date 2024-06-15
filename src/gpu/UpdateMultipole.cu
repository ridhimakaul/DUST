#include <iostream>
#include <cuda.h>
#include <math.h>

__device__ __constant__ float const_one_4pi = 1.0f / (4.0f * M_PI);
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

extern "C" {
    void UpdateFMM(
        // Octree Matrix
        int nleaves,
        int *p_octree_leaves, int octree_leaves_row, int octree_leaves_col,
        float *p_octree_leaf_cen, int octree_leaf_cen_row, int octree_leaf_cen_col,
        int size_exp_octree,
        int *p_octree_neighbours, int octree_neighbours_row, int octree_neighbours_col,
        int octree_cell_start[],
        int octree_cell_npart[],
        int octree_cell_particles_id[],
        int *p_octree_leaf_neigh, int octree_leaf_neigh_row, int octree_leaf_neigh_col,
        // multipole expansion
        float p_mp_b[],
        float p_mp_c[],
        float p_pexp_pwr[],
        // Particle quantities
        float particle_cen[], 
        float particle_dir[], 
        float particle_Vortex[],
        float particle_mag[], 
        float particle_vol[],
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

void UpdateFMM(
        // Octree Matrix
        int nleaves,
        int *p_octree_leaves, int octree_leaves_row, int octree_leaves_col,
        float *p_octree_leaf_cen, int octree_leaf_cen_row, int octree_leaf_cen_col,
        int size_exp_octree,
        int *p_octree_neighbours, int octree_neighbours_row, int octree_neighbours_col,
        int octree_cell_start[],
        int octree_cell_npart[],
        int octree_cell_particles_id[],
        int *p_octree_leaf_neigh, int octree_leaf_neigh_row, int octree_leaf_neigh_col,
        // multipole expansion
        float p_mp_b[],
        float p_mp_c[],
        float p_pexp_pwr[],
        // Particle quantities
        float particle_cen[], 
        float particle_dir[], 
        float particle_Vortex[],
        float particle_mag[], 
        float particle_vol[],
        // Output quantities
        float* result_vel, 
        float* result_rotu, 
        float* result_stretch, 
        float* result_diff,
        // Boolean
        bool use_vs, 
        bool use_divfilt, 
        bool use_vd){

    // Convert the column-major order array to a 2D array
    int octree_leaves[octree_leaves_row][octree_leaves_col];
    float octree_leaf_cen[octree_leaf_cen_row][octree_leaf_cen_col];
    int octree_neighbours[octree_neighbours_row][octree_neighbours_col];
    int octree_leaf_neigh[octree_leaf_neigh_row][octree_leaf_neigh_col];

    for (size_t i = 0; i < octree_leaves_row; i++) {
        for (size_t j = 0; j < octree_leaves_col; j++) {
            octree_leaves[i][j] = p_octree_leaves[i + j * octree_leaves_row];
        }
    }
    for (size_t i = 0; i < octree_leaf_cen_row; i++) {
        for (size_t j = 0; j < octree_leaf_cen_col; j++) {
            octree_leaf_cen[i][j] = p_octree_leaf_cen[i + j * octree_leaf_cen_row];
        }
    }
    for (size_t i = 0; i < octree_neighbours_row; i++) {
        for (size_t j = 0; j < octree_neighbours_col; j++) {
            octree_neighbours[i][j] = p_octree_neighbours[i + j * octree_neighbours_row];
        }
    }
    for (size_t i = 0; i < octree_leaf_neigh_row; i++) {
        for (size_t j = 0; j < octree_leaf_neigh_col; j++) {
            octree_leaf_neigh[i][j] = p_octree_leaf_neigh[i + j * octree_leaf_neigh_row];
        }
    }

    float *d_cen, *d_dir, *d_mag, *d_rVortex, *d_vol, *d_stretch, *d_rotu, *d_vels, *d_diff;
    
    int (*d_octree_leaves)[octree_leaves_row];
    float (*d_octree_leaf_cen)[octree_leaf_cen_row];
    int (*d_octree_neighbours)[octree_neighbours_row];
    int (*d_octree_leaf_neigh)[octree_leaf_neigh_row];

    // Copy data from host to constantArray
    cudaMemcpyToSymbol(d_use_vs, &use_vs, sizeof(bool));    
    cudaMemcpyToSymbol(d_use_divfilt, &use_divfilt, sizeof(bool)); 
    cudaMemcpyToSymbol(d_use_vd, &use_vd, sizeof(bool)); 

    //allocate 2D array
    if(cudaMalloc((void**)&d_octree_leaves, (octree_leaves_row*octree_leaves_col)*sizeof(int)) != cudaSuccess)
    {
        std::cout << "Error allocating memory in the GPU!" << std::endl;
    };
    if(cudaMalloc((void**)&d_octree_leaf_cen, (octree_leaf_cen_row*octree_leaf_cen_col)*sizeof(float)) != cudaSuccess)
    {
        std::cout << "Error allocating memory in the GPU!" << std::endl;
        cudaFree(d_octree_leaves);
    };
    if(cudaMalloc((void**)&d_octree_neighbours, (octree_neighbours_row*octree_neighbours_col)*sizeof(int)) != cudaSuccess)
    {
        std::cout << "Error allocating memory in the GPU!" << std::endl;
        cudaFree(d_octree_leaves);
        cudaFree(d_octree_leaf_cen);
    };
    if(cudaMalloc((void**)&d_octree_leaf_neigh, (octree_leaf_neigh_row*octree_leaf_neigh_col)*sizeof(int)) != cudaSuccess)
    {
        std::cout << "Error allocating memory in the GPU!" << std::endl;
        cudaFree(d_octree_leaves);
        cudaFree(d_octree_leaf_cen);
        cudaFree(d_octree_neighbours);
    };
    // Copying the 2D arrays from host to device
    if (cudaMemcpy(d_octree_leaves, octree_leaves, octree_leaves_row * octree_leaves_col * sizeof(int), cudaMemcpyHostToDevice) != cudaSuccess || 
        cudaMemcpy(d_octree_leaf_cen, octree_leaf_cen, octree_leaf_cen_row * octree_leaf_cen_col * sizeof(float), cudaMemcpyHostToDevice) != cudaSuccess || 
        cudaMemcpy(d_octree_neighbours, octree_neighbours, octree_neighbours_row * octree_neighbours_col * sizeof(int), cudaMemcpyHostToDevice) != cudaSuccess || 
        cudaMemcpy(d_octree_leaf_neigh, octree_leaf_neigh, octree_leaf_neigh_row * octree_leaf_neigh_col * sizeof(int), cudaMemcpyHostToDevice) != cudaSuccess) {
        std::cout << "Error copying memory from the CPU to the GPU!" << std::endl;
        // Free allocated device memory in case of error
        cudaFree(d_octree_leaves);
        cudaFree(d_octree_leaf_cen);
        cudaFree(d_octree_neighbours);
        cudaFree(d_octree_leaf_neigh);
    }


    cudaFree(d_octree_leaves);
    cudaFree(d_octree_leaf_cen);
    cudaFree(d_octree_neighbours);
    cudaFree(d_octree_leaf_neigh);
//    //allocate memory on the device (GPU)
//    cudaMalloc(&d_cen,     sizeof(float) * 3 * size);
//    cudaMalloc(&d_dir,     sizeof(float) * 3 * size);
//    cudaMalloc(&d_stretch, sizeof(float) * 3 * size);
//    cudaMalloc(&d_rotu,    sizeof(float) * 3 * size);
//    cudaMalloc(&d_vels,    sizeof(float) * 3 * size);
//    cudaMalloc(&d_diff,    sizeof(float) * 3 * size);
//    cudaMalloc(&d_mag,     sizeof(float) * 1 * size);
//    cudaMalloc(&d_rVortex, sizeof(float) * 1 * size);
//    cudaMalloc(&d_vol,     sizeof(float) * 1 * size);
//
//    // copy the data from the host to the device (input)
//    cudaMemcpy(d_cen, cen,           sizeof(float) * 3 * size, cudaMemcpyHostToDevice);
//    cudaMemcpy(d_dir, dir,           sizeof(float) * 3 * size, cudaMemcpyHostToDevice);
//    cudaMemcpy(d_mag, mag,           sizeof(float) * 1 * size, cudaMemcpyHostToDevice);
//    cudaMemcpy(d_rVortex, rVortex,   sizeof(float) * 1 * size, cudaMemcpyHostToDevice);
//    cudaMemcpy(d_vol, vol,           sizeof(float) * 1 * size, cudaMemcpyHostToDevice);
//    
//    // define the number of threads and blocks
//    int threadsPerBlock = 256;
//    int blocksPerGrid = (size + threadsPerBlock - 1) / threadsPerBlock;
//    
//    // call the kernel
//    ComputeVelGPU<<<blocksPerGrid, threadsPerBlock>>>(d_cen, d_dir, d_mag, d_rVortex, 
//                                                    d_stretch, d_rotu, d_vels, d_diff, d_vol, size);
//
//    // copy the result back to the host (CPU)
//    cudaMemcpy(result_vel, d_vels,        sizeof(float) * 3 * size, cudaMemcpyDeviceToHost);
//    cudaMemcpy(result_rotu, d_rotu,       sizeof(float) * 3 * size, cudaMemcpyDeviceToHost);
//    cudaMemcpy(result_stretch, d_stretch, sizeof(float) * 3 * size, cudaMemcpyDeviceToHost);
//    cudaMemcpy(result_diff, d_diff,       sizeof(float) * 3 * size, cudaMemcpyDeviceToHost);
//
//    // cleanup memory
//    cudaFree(d_cen);
//    cudaFree(d_dir);
//    cudaFree(d_mag);
//    cudaFree(d_rVortex);
//    cudaFree(d_stretch);
//    cudaFree(d_rotu);
//    cudaFree(d_vels);
//    cudaFree(d_diff);
//    cudaFree(d_vol);
}
