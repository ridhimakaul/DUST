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
    int  *d_idx_diff_global,*d_pexp_pwr, *d_n_mon_d, *d_idx, *d_pwr, *d_fact, *d_nfact;
    float *d_a_vel,*d_mp_b, *d_mp_c;

    cudaError_t cudaStatus;

    // Copy data from host to constant memory
    cudaMemcpyToSymbol(d_use_vs,      &multipole_use_vs, sizeof(bool));

    // Allocate memory on the device (GPU)
    cudaMalloc(&d_idx_diff_active,   sizeof(bool)*octree_cell_numb);
    cudaMalloc(&d_idx_diff_global,   sizeof(int)*octree_cell_numb*3);
    cudaMalloc(&d_a_vel,   sizeof(float)*octree_cell_numb*3*n_mon);
    cudaMalloc(&d_mp_b,   sizeof(float)*3*size_exp_octree*n_prt);
    cudaMalloc(&d_mp_c,   sizeof(float)*9*size_exp_octree*n_prt);
    cudaMalloc(&d_pexp_pwr,   sizeof(int)*3*size_exp_octree);
    cudaMalloc(&d_n_mon_d,   sizeof(int)*(degree+1));
    cudaMalloc(&d_idx,       sizeof(int)*(degree+1)*(degree+1)*(degree+1));
    cudaMalloc(&d_pwr,       sizeof(int)*3*(n_mon + 1));
    cudaMalloc(&d_fact,      sizeof(int)*(degree+1));
    cudaMalloc(&d_nfact,     sizeof(int)*(degree+1)*(degree+1)*(degree+1)*3);

    // Copy the data from the host to the device (input)
    cudaMemcpy(d_idx_diff_active, idx_diff_active, sizeof(bool)*octree_cell_numb,   cudaMemcpyHostToDevice);
    cudaMemcpy(d_idx_diff_global, idx_diff_global, sizeof(int)*octree_cell_numb*3,  cudaMemcpyHostToDevice);
    cudaMemcpy(d_a_vel, a_vel,  sizeof(float)*octree_cell_numb*3*n_mon,  cudaMemcpyHostToDevice);
    cudaMemcpy(d_mp_b,p_mp_b,   sizeof(float)*3*size_exp_octree*n_prt,cudaMemcpyHostToDevice);
    cudaMemcpy(d_mp_c, p_mp_c  ,sizeof(float)*9*size_exp_octree*n_prt,cudaMemcpyHostToDevice);
    cudaMemcpy(d_pexp_pwr, p_pexp_pwr,  sizeof(int)*3*size_exp_octree,cudaMemcpyHostToDevice);
    cudaMemcpy(d_n_mon_d,n_mon_d,   sizeof(int)*(degree+1),cudaMemcpyHostToDevice);
    cudaMemcpy(d_idx,    idx,       sizeof(int)*(degree+1)*(degree+1)*(degree+1),cudaMemcpyHostToDevice);
    cudaMemcpy(d_pwr,    pwr,       sizeof(int)*3*(n_mon + 1),cudaMemcpyHostToDevice);
    cudaMemcpy(d_fact,   fact,      sizeof(int)*(degree+1),cudaMemcpyHostToDevice);
    cudaMemcpy(d_nfact,  nfact,     sizeof(int)*(degree+1)*(degree+1)*(degree+1)*3,cudaMemcpyHostToDevice);

    cudaStatus = cudaGetLastError();
    if (cudaStatus != cudaSuccess)
    {
        fprintf(stderr, "Kernel launch failed: %s\n", cudaGetErrorString(cudaStatus));
    }

    cudaFree(d_idx_diff_active);
    cudaFree(d_idx_diff_global);
    cudaFree(d_a_vel);
    cudaFree(d_mp_b);
    cudaFree(d_mp_c);
    cudaFree(d_pexp_pwr);
    cudaFree(d_n_mon_d);
    cudaFree(d_idx);  
    cudaFree(d_pwr);   
    cudaFree(d_fact);  
    cudaFree(d_nfact); 
}
