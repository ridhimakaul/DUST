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
        int ncells_tot,
        int octree_cell_start[],
        int octree_cell_npart[],
        int octree_cell_particles_id_size,
        int octree_cell_particles_id[],
        int *p_octree_leaf_neigh, int octree_leaf_neigh_row, int octree_leaf_neigh_col,
        // multipole expansion
        float p_mp_b[],
        float p_mp_c[],
        float p_pexp_pwr[],
        // Particle quantities
        int npart,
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
    int nleaves,
    int *octree_leaves, int leaves_rows, int leaves_cols,
    float *octree_leaf_cen, int cen_rows, int cen_cols,
    int *octree_neighbours, int neighbours_rows, int neighbours_cols,
    int *octree_leaf_neigh, int leaf_neigh_rows, int leaf_neigh_cols,
    int *octree_cell_start, int ncells_tot,
    int *octree_cell_npart, int *octree_cell_particles_id, int octree_cell_particles_id_size,
    float *mp_b, float *mp_c, float *pexp_pwr,
    float *cen, float *dir, float *Vortex, float *mag, float *vol,
    float *vel, float *rotu, float *stretch, float *diff) {
    
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < nleaves){
        
    }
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
        int ncells_tot,
        int octree_cell_start[],
        int octree_cell_npart[],
        int octree_cell_particles_id_size, 
        int octree_cell_particles_id[],
        int *p_octree_leaf_neigh, int octree_leaf_neigh_row, int octree_leaf_neigh_col,
        // multipole expansion
        float p_mp_b[],
        float p_mp_c[],
        float p_pexp_pwr[],
        // Particle quantities
        int npart,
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

    float *d_mp_b, *d_mp_c, *d_pexp_pwr;

    float *d_cen, *d_dir, *d_mag, *d_rVortex, *d_vol, *d_stretch, *d_rotu, *d_vels, *d_diff;

    int *d_octree_leaves, *d_octree_neighbours, *d_octree_leaf_neigh;
    float *d_octree_leaf_cen;

    int   *d_octree_cell_start,  *d_octree_cell_npart, *d_octree_cell_particles_id;
    
    cudaError_t cudaStatus;
    // Copy data from host to constant memory
    cudaMemcpyToSymbol(d_use_vs, &use_vs, sizeof(bool));    
    cudaMemcpyToSymbol(d_use_divfilt, &use_divfilt, sizeof(bool)); 
    cudaMemcpyToSymbol(d_use_vd, &use_vd, sizeof(bool)); 

    // Allocate 2D arrays on the GPU
    cudaMalloc(&d_octree_leaves, octree_leaves_row * octree_leaves_col * sizeof(int));
    cudaMalloc(&d_octree_leaf_cen, octree_leaf_cen_row * octree_leaf_cen_col * sizeof(float));
    cudaMalloc(&d_octree_neighbours, octree_neighbours_row * octree_neighbours_col * sizeof(int));
    cudaMalloc(&d_octree_leaf_neigh, octree_leaf_neigh_row * octree_leaf_neigh_col * sizeof(int));
    // Allocate multiple expasion arrays
    cudaMalloc(&d_mp_b, 3*size_exp_octree*nleaves * sizeof(float));
    cudaMalloc(&d_mp_c, 9*size_exp_octree*nleaves * sizeof(float));
    cudaMalloc(&d_pexp_pwr, 3*size_exp_octree * sizeof(float));
    // Allocate quantities arrays 
    cudaMalloc(&d_octree_cell_start,       sizeof(int) * ncells_tot);
    cudaMalloc(&d_octree_cell_npart,       sizeof(int) * ncells_tot);
    cudaMalloc(&d_octree_cell_particles_id,sizeof(int) * octree_cell_particles_id_size);
    cudaMalloc(&d_cen,     sizeof(float) * 3 * npart);
    cudaMalloc(&d_dir,     sizeof(float) * 3 * npart);
    cudaMalloc(&d_stretch, sizeof(float) * 3 * npart);
    cudaMalloc(&d_rotu,    sizeof(float) * 3 * npart);
    cudaMalloc(&d_vels,    sizeof(float) * 3 * npart);
    cudaMalloc(&d_diff,    sizeof(float) * 3 * npart);
    cudaMalloc(&d_mag,     sizeof(float) * 1 * npart);
    cudaMalloc(&d_rVortex, sizeof(float) * 1 * npart);
    cudaMalloc(&d_vol,     sizeof(float) * 1 * npart);

    // Copy the 2D arrays from host to device
    cudaMemcpy(d_octree_leaves, p_octree_leaves, octree_leaves_row * octree_leaves_col * sizeof(int), cudaMemcpyHostToDevice);
    cudaMemcpy(d_octree_leaf_cen, p_octree_leaf_cen, octree_leaf_cen_row * octree_leaf_cen_col * sizeof(float), cudaMemcpyHostToDevice); 
    cudaMemcpy(d_octree_neighbours, p_octree_neighbours, octree_neighbours_row * octree_neighbours_col * sizeof(int), cudaMemcpyHostToDevice); 
    cudaMemcpy(d_octree_leaf_neigh, p_octree_leaf_neigh, octree_leaf_neigh_row * octree_leaf_neigh_col * sizeof(int), cudaMemcpyHostToDevice);
    // Copy the multiple expasion arrays from host to device
    cudaMemcpy(d_mp_b, p_mp_b,3*size_exp_octree*nleaves * sizeof(float),cudaMemcpyHostToDevice);
    cudaMemcpy(d_mp_c, p_mp_c,9*size_exp_octree*nleaves * sizeof(float),cudaMemcpyHostToDevice);
    cudaMemcpy(d_pexp_pwr, p_pexp_pwr,3*size_exp_octree * sizeof(float),cudaMemcpyHostToDevice);
    // copy the data from the host to the device (input)
    cudaMemcpy(d_octree_cell_start, octree_cell_start, sizeof(int) * ncells_tot,cudaMemcpyHostToDevice);
    cudaMemcpy(d_octree_cell_npart,octree_cell_npart , sizeof(int) * ncells_tot,cudaMemcpyHostToDevice);
    cudaMemcpy(d_octree_cell_particles_id,octree_cell_particles_id,sizeof(int) * octree_cell_particles_id_size,cudaMemcpyHostToDevice);
    cudaMemcpy(d_cen, particle_cen,       sizeof(float) * 3 * npart, cudaMemcpyHostToDevice);
    cudaMemcpy(d_dir, particle_dir,       sizeof(float) * 3 * npart, cudaMemcpyHostToDevice);
    cudaMemcpy(d_mag, particle_mag,       sizeof(float) * 1 * npart, cudaMemcpyHostToDevice);
    cudaMemcpy(d_rVortex, particle_Vortex,sizeof(float) * 1 * npart, cudaMemcpyHostToDevice);
    cudaMemcpy(d_vol, particle_vol,       sizeof(float) * 1 * npart, cudaMemcpyHostToDevice);

    cudaStatus = cudaGetLastError();
    if (cudaStatus != cudaSuccess) {
        fprintf(stderr, "1---kernel launch failed: %s\n", cudaGetErrorString(cudaStatus));
    }

    // Kernel invocation
    //dim3 threadsPerBlock(16, 16);
    //dim3 numBlocks(
    //    (max(max(octree_leaves_row, octree_leaf_cen_row), max(octree_neighbours_row, octree_leaf_neigh_row)) + threadsPerBlock.x - 1) / threadsPerBlock.x,
    //    (max(max(octree_leaves_col, octree_leaf_cen_col), max(octree_neighbours_col, octree_leaf_neigh_col)) + threadsPerBlock.y - 1) / threadsPerBlock.y);
    /*    ComputeVelGPU<<<numBlocks, threadsPerBlock>>>(
        d_octree_leaves, octree_leaves_row, octree_leaves_col,
        d_octree_leaf_cen, octree_leaf_cen_row, octree_leaf_cen_col,
        d_octree_neighbours, octree_neighbours_row, octree_neighbours_col,
        d_octree_leaf_neigh, octree_leaf_neigh_row, octree_leaf_neigh_col,
        d_octree_cell_start, ncells_tot,
        d_octree_cell_npart, d_octree_cell_particles_id, octree_cell_particles_id_size,
        d_mp_b, d_mp_c, d_pexp_pwr,
        d_cen, d_dir, d_rVortex, d_mag, d_vol,
        d_vels, d_rotu, d_stretch, d_diff);*/

    int threadsPerBlock = 256;
    int blocksPerGrid = (nleaves + threadsPerBlock - 1) / threadsPerBlock;

    ComputeVelGPU<<<blocksPerGrid, threadsPerBlock>>>(
        nleaves,
        d_octree_leaves, octree_leaves_row, octree_leaves_col,
        d_octree_leaf_cen, octree_leaf_cen_row, octree_leaf_cen_col,
        d_octree_neighbours, octree_neighbours_row, octree_neighbours_col,
        d_octree_leaf_neigh, octree_leaf_neigh_row, octree_leaf_neigh_col,
        d_octree_cell_start, ncells_tot,
        d_octree_cell_npart, d_octree_cell_particles_id, octree_cell_particles_id_size,
        d_mp_b, d_mp_c, d_pexp_pwr,
        d_cen, d_dir, d_rVortex, d_mag, d_vol,
        d_vels, d_rotu, d_stretch, d_diff);

    //cudaDeviceSynchronize();

    // Free the allocated device memory
    cudaFree(d_octree_leaves);
    cudaFree(d_octree_leaf_cen);
    cudaFree(d_octree_neighbours);
    cudaFree(d_octree_leaf_neigh);
    cudaFree(d_mp_b);
    cudaFree(d_mp_c);
    cudaFree(d_pexp_pwr);
    cudaFree(d_cen);
    cudaFree(d_dir);
    cudaFree(d_mag);
    cudaFree(d_rVortex);
    cudaFree(d_stretch);
    cudaFree(d_rotu);
    cudaFree(d_vels);
    cudaFree(d_diff);
    cudaFree(d_vol);
    cudaFree(d_octree_cell_start);
    cudaFree(d_octree_cell_npart);
    cudaFree(d_octree_cell_particles_id);

//    // define the number of threads and blocks
//    int threadsPerBlock = 256;
//    int blocksPerGrid = (size + threadsPerBlock - 1) / threadsPerBlock;
//    
//    // call the kernel
//    ComputeVelGPU<<<blocksPerGrid, threadsPerBlock>>>(d_cen, d_dir, d_mag, d_rVortex, 
//                                                    d_stretch, d_rotu, d_vels, d_diff, d_vol, size);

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