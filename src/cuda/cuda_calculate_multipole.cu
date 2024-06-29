#include <iostream>
#include <cuda.h>
#include <math.h>
#include <cuda_runtime.h>
#include "cuda_math.cuh"
#include "cuda_interface.cuh" 

__device__ __constant__ bool d_multipole_use_vs;

void cuda_calculate_multipole(int octree_cell_numb,bool idx_diff_active[],int idx_diff_global[],float a_vel[], 
                        int n_prt,float p_mp_b[],float p_mp_c [],int p_pexp_pwr[],int size_exp_octree,                     
                        int n_mon,int degree, int n_mon_d[], int idx[], int pwr[], int fact[], int nfact[], 
                        bool multipole_use_vs, float *result_mp_b, float  *result_mp_c
                        ){
    bool *d_idx_diff_active;
    int  *d_idx_diff_global;

    cudaError_t cudaStatus;

    // Copy data from host to constant memory
    cudaMemcpyToSymbol(d_use_vs,      &multipole_use_vs, sizeof(bool));
    
    // Allocate memory on the device (GPU)
    cudaMalloc(&d_idx_diff_active,   sizeof(bool)*octree_cell_numb);
    cudaMalloc(&d_idx_diff_global,   sizeof(int)*octree_cell_numb*3);
    // Copy the data from the host to the device (input)
    cudaMemcpy(d_idx_diff_active, idx_diff_active, sizeof(bool)*octree_cell_numb,   cudaMemcpyHostToDevice);
    cudaMemcpy(d_idx_diff_global, idx_diff_global, sizeof(int)*octree_cell_numb*3,  cudaMemcpyHostToDevice);

    cudaStatus = cudaGetLastError();
    if (cudaStatus != cudaSuccess)
    {
        fprintf(stderr, "Kernel launch failed: %s\n", cudaGetErrorString(cudaStatus));
    }

    cudaFree(d_idx_diff_active);
    cudaFree(d_idx_diff_global);
}
