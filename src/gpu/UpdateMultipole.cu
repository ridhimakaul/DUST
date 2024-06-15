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


__global__ void ComputeVelGPU(
    int *d_octree_leaves, int leaves_rows, int leaves_cols,
    float *d_octree_leaf_cen, int cen_rows, int cen_cols,
    int *d_octree_neighbours, int neighbours_rows, int neighbours_cols,
    int *d_octree_leaf_neigh, int leaf_neigh_rows, int leaf_neigh_cols) {
    
    int idx = blockIdx.x * blockDim.x + threadIdx.x;
    int idy = blockIdx.y * blockDim.y + threadIdx.y;

    //if (idx < leaves_rows && idy < leaves_cols) {
    //    printf("octree_leaves[%d][%d] = %d\n", idx, idy, d_octree_leaves[idx + idy * leaves_rows]);
    //}

    //if (idx < cen_rows && idy < cen_cols) {
    //    printf("octree_leaf_cen[%d][%d] = %f\n", idx, idy, d_octree_leaf_cen[idx + idy * cen_rows]);
    //}

    //if (idx < neighbours_rows && idy < neighbours_cols) {
    //    printf("octree_neighbours[%d][%d] = %d\n", idx, idy, d_octree_neighbours[idx + idy * neighbours_rows]);
    //}

    //if (idx < leaf_neigh_rows && idy < leaf_neigh_cols) {
    //    printf("octree_leaf_neigh[%d][%d] = %d\n", idx, idy, d_octree_leaf_neigh[idx + idy * leaf_neigh_rows]);
    //}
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
    /*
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
    }*/

    float *d_cen, *d_dir, *d_mag, *d_rVortex, *d_vol, *d_stretch, *d_rotu, *d_vels, *d_diff;
    int *d_octree_leaves, *d_octree_neighbours, *d_octree_leaf_neigh;
    float *d_octree_leaf_cen;

    // Copy data from host to constant memory
    cudaMemcpyToSymbol(d_use_vs, &use_vs, sizeof(bool));    
    cudaMemcpyToSymbol(d_use_divfilt, &use_divfilt, sizeof(bool)); 
    cudaMemcpyToSymbol(d_use_vd, &use_vd, sizeof(bool)); 

    // Allocate 2D arrays on the GPU
    if (cudaMalloc(&d_octree_leaves, octree_leaves_row * octree_leaves_col * sizeof(int)) != cudaSuccess) {
        std::cout << "Error allocating memory for octree_leaves in the GPU!" << std::endl;
        return;
    }

    if (cudaMalloc(&d_octree_leaf_cen, octree_leaf_cen_row * octree_leaf_cen_col * sizeof(float)) != cudaSuccess) {
        std::cout << "Error allocating memory for octree_leaf_cen in the GPU!" << std::endl;
        cudaFree(d_octree_leaves);
        return;
    }

    if (cudaMalloc(&d_octree_neighbours, octree_neighbours_row * octree_neighbours_col * sizeof(int)) != cudaSuccess) {
        std::cout << "Error allocating memory for octree_neighbours in the GPU!" << std::endl;
        cudaFree(d_octree_leaves);
        cudaFree(d_octree_leaf_cen);
        return;
    }

    if (cudaMalloc(&d_octree_leaf_neigh, octree_leaf_neigh_row * octree_leaf_neigh_col * sizeof(int)) != cudaSuccess) {
        std::cout << "Error allocating memory for octree_leaf_neigh in the GPU!" << std::endl;
        cudaFree(d_octree_leaves);
        cudaFree(d_octree_leaf_cen);
        cudaFree(d_octree_neighbours);
        return;
    }

    // Copy the 2D arrays from host to device
    if (cudaMemcpy(d_octree_leaves, p_octree_leaves, octree_leaves_row * octree_leaves_col * sizeof(int), cudaMemcpyHostToDevice) != cudaSuccess ||
        cudaMemcpy(d_octree_leaf_cen, p_octree_leaf_cen, octree_leaf_cen_row * octree_leaf_cen_col * sizeof(float), cudaMemcpyHostToDevice) != cudaSuccess ||
        cudaMemcpy(d_octree_neighbours, p_octree_neighbours, octree_neighbours_row * octree_neighbours_col * sizeof(int), cudaMemcpyHostToDevice) != cudaSuccess ||
        cudaMemcpy(d_octree_leaf_neigh, p_octree_leaf_neigh, octree_leaf_neigh_row * octree_leaf_neigh_col * sizeof(int), cudaMemcpyHostToDevice) != cudaSuccess) {
        std::cout << "Error copying memory from the CPU to the GPU!" << std::endl;
        // Free allocated device memory in case of error
        cudaFree(d_octree_leaves);
        cudaFree(d_octree_leaf_cen);
        cudaFree(d_octree_neighbours);
        cudaFree(d_octree_leaf_neigh);
        return;
    }

    // Kernel invocation
    dim3 threadsPerBlock(16, 16);
    dim3 numBlocks(
        (max(max(octree_leaves_row, octree_leaf_cen_row), max(octree_neighbours_row, octree_leaf_neigh_row)) + threadsPerBlock.x - 1) / threadsPerBlock.x,
        (max(max(octree_leaves_col, octree_leaf_cen_col), max(octree_neighbours_col, octree_leaf_neigh_col)) + threadsPerBlock.y - 1) / threadsPerBlock.y);

    ComputeVelGPU<<<numBlocks, threadsPerBlock>>>(
        d_octree_leaves, octree_leaves_row, octree_leaves_col,
        d_octree_leaf_cen, octree_leaf_cen_row, octree_leaf_cen_col,
        d_octree_neighbours, octree_neighbours_row, octree_neighbours_col,
        d_octree_leaf_neigh, octree_leaf_neigh_row, octree_leaf_neigh_col);

    //cudaDeviceSynchronize();

    // Free the allocated device memory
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






/*****************************************WIP*******************************************

__global__ void PrintMatrix(int* matrix, size_t pitch, int rows, int cols) {
    int row = blockIdx.y * blockDim.y + threadIdx.y;
    int col = blockIdx.x * blockDim.x + threadIdx.x;

    if (row < rows && col < cols) {
        int* row_ptr = (int*)((char*)matrix + row * pitch);
        printf("matrix[%d][%d] = %d\n", row, col, row_ptr[col]);
    }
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

    cudaError_t cudaStatus;
    // Copy data from host to constantArray
    cudaMemcpyToSymbol(d_use_vs, &use_vs, sizeof(bool));    
    cudaMemcpyToSymbol(d_use_divfilt, &use_divfilt, sizeof(bool)); 
    cudaMemcpyToSymbol(d_use_vd, &use_vd, sizeof(bool)); 

    int *dev_CONNEC;
    size_t pitch_CONNEC;
    int connrow, conncol;
    // Initialize connrow and conncol with appropriate values

    // Allocate pitched memory for dev_CONNEC
    
    int *d_octree_leaves, *d_octree_neighbours, *d_octree_leaf_neigh;
    float *d_octree_leaf_cen;
    size_t pitch_octree_leaves, pitch_octree_neighbours, pitch_octree_leaf_neigh, pitch_octree_leaf_cen;

    // Allocate pitched memory for 2D arrays
    if (cudaMallocPitch(&d_octree_leaves, &pitch_octree_leaves, octree_leaves_col * sizeof(int), octree_leaves_row) != cudaSuccess) {
        std::cout << "Error allocating memory in the GPU for d_octree_leaves!" << std::endl;
    }
    if (cudaMallocPitch(&d_octree_leaf_cen, &pitch_octree_leaf_cen, octree_leaf_cen_col * sizeof(float), octree_leaf_cen_row) != cudaSuccess) {
        std::cout << "Error allocating memory in the GPU for d_octree_leaf_cen!" << std::endl;
        cudaFree(d_octree_leaves);
    }
    if (cudaMallocPitch(&d_octree_neighbours, &pitch_octree_neighbours, octree_neighbours_col * sizeof(int), octree_neighbours_row) != cudaSuccess) {
        std::cout << "Error allocating memory in the GPU for d_octree_neighbours!" << std::endl;
        cudaFree(d_octree_leaves);
        cudaFree(d_octree_leaf_cen);
    }
    if (cudaMallocPitch(&d_octree_leaf_neigh, &pitch_octree_leaf_neigh, octree_leaf_neigh_col * sizeof(int), octree_leaf_neigh_row) != cudaSuccess) {
        std::cout << "Error allocating memory in the GPU for d_octree_leaf_neigh!" << std::endl;
        cudaFree(d_octree_leaves);
        cudaFree(d_octree_leaf_cen);
        cudaFree(d_octree_neighbours);
    }

    // Copying the 2D arrays from host to device using cudaMemcpy2D
    if (cudaMemcpy2D(d_octree_leaves, pitch_octree_leaves, octree_leaves, octree_leaves_col * sizeof(int), octree_leaves_col * sizeof(int), octree_leaves_row, cudaMemcpyHostToDevice) != cudaSuccess || 
        cudaMemcpy2D(d_octree_leaf_cen, pitch_octree_leaf_cen, octree_leaf_cen, octree_leaf_cen_col * sizeof(float), octree_leaf_cen_col * sizeof(float), octree_leaf_cen_row, cudaMemcpyHostToDevice) != cudaSuccess || 
        cudaMemcpy2D(d_octree_neighbours, pitch_octree_neighbours, octree_neighbours, octree_neighbours_col * sizeof(int), octree_neighbours_col * sizeof(int), octree_neighbours_row, cudaMemcpyHostToDevice) != cudaSuccess || 
        cudaMemcpy2D(d_octree_leaf_neigh, pitch_octree_leaf_neigh, octree_leaf_neigh, octree_leaf_neigh_col * sizeof(int), octree_leaf_neigh_col * sizeof(int), octree_leaf_neigh_row, cudaMemcpyHostToDevice) != cudaSuccess) {
        std::cout << "Error copying memory from the CPU to the GPU!" << std::endl;
        // Free allocated device memory in case of error
        cudaFree(d_octree_leaves);
        cudaFree(d_octree_leaf_cen);
        cudaFree(d_octree_neighbours);
        cudaFree(d_octree_leaf_neigh);
    }

	cudaStatus = cudaGetLastError();
    if (cudaStatus != cudaSuccess) {
        fprintf(stderr, "1---kernel launch failed: %s\n", cudaGetErrorString(cudaStatus));
    }

    //// Kernel invocation
    dim3 threadsPerBlock(16, 16);
    dim3 numBlocks(nleaves / threadsPerBlock.x, nleaves/ threadsPerBlock.y);

    ComputeVelGPU<<<numBlocks, threadsPerBlock>>>(d_octree_leaves, pitch_octree_leaves, octree_leaves_row, octree_leaves_col);

    
    cudaFree(d_octree_leaves);
    cudaFree(d_octree_leaf_cen);
    cudaFree(d_octree_neighbours);
    cudaFree(d_octree_leaf_neigh);
}*/