#include <iostream>
#include <cuda.h>
#include <math.h>
#include <cuda_runtime.h>
#include "cuda_math.cuh"
#include "cuda_interface.cuh" 

__device__ __constant__ bool d_multipole_use_vs;


__global__ void ker_calculate_multipole(int octree_cell_numb,bool *d_idx_diff_active,
                                    int *d_idx_diff_global,
                                    float *d_a_vel, 
                                    float *d_mp_b,
                                    float *d_mp_c, 
                                    int *d_pexp_pwr, 
                                    int *d_n_mon_d,
                                    int *d_idx,        
                                    int *d_pwr,     
                                    int *d_fact,     
                                    int *d_nfact,
                                    float *d_D,
                                    float *d_Dc,
                                     int n_mon,
                                     int degree,
                                     float *d_result_mp_b,
float *d_result_mp_c){
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    int degree_dev = degree*2 + 2;
    if (i < octree_cell_numb){
        int idx[3] ={0,0,0};
        int idx_der[1] ={0};
        float mult[3] ={0,0,0};
        float Der[3] = {0.0,0.0,0.0};
        float cross_v[3] = {0.0f,0.0f,0.0f};
        float a[3] = {0.0,0.0,0.0};
        for(int j = 0; j < n_mon; j++){
            float sum_g[9] = {0.0f,0.0f,0.0f,0.0f,0.0f,0.0f,0.0f,0.0f,0.0f};
            float sum_v[3] = {0.0f,0.0f,0.0f};
            float const_val[1] ={0.0f};
            for(int z = 0; z < n_mon; z++){
                idx[0] = d_pwr[j*3] + d_pwr[z*3];
                idx[1] = d_pwr[j*3+1] + d_pwr[z*3+1];
                idx[2] = d_pwr[j*3+2] + d_pwr[z*3+2];
               //printf("%i %i %i\n", idx[0], idx[1],idx[2]);
                idx_der[0] = d_idx[idx[0]*(degree_dev + 1)*(degree_dev + 1) + idx[1]*(degree_dev + 1) + idx[2]] - 1;
                //printf("%i\n", idx_der[0]);
      
                mult[0] = d_nfact[(idx[0]*(degree+1)*(degree+1) +idx[1]*(degree+1) + idx[2]) * 3];
                mult[1] = d_nfact[(idx[0]*(degree+1)*(degree+1) +idx[1]*(degree+1) + idx[2]) * 3 + 1];
                mult[2] = d_nfact[(idx[0]*(degree+1)*(degree+1) +idx[1]*(degree+1) + idx[2]) * 3 + 2];

                //mult[0] = mult[0]/(d_nfact[d_pwr[j*3]*(degree+1)*(degree+1) + d_pwr[j*3+1]*(degree+1) +  d_pwr[j*3+2] * 3]);
                //mult[1] = mult[0]/(d_nfact[d_pwr[j*3]*(degree+1)*(degree+1) + d_pwr[j*3+1]*(degree+1) +  d_pwr[j*3+2] * 3 + 1]);
                //mult[2] = mult[0]/(d_nfact[d_pwr[j*3]*(degree+1)*(degree+1) + d_pwr[j*3+1]*(degree+1) +  d_pwr[j*3+2] * 3 + 2]);
                ////
                //mult[0] = mult[0]/(d_nfact[d_pwr[z*3]*(degree+1)*(degree+1) + d_pwr[z*3+1]*(degree+1) +  d_pwr[z*3+2] * 3]);
                //mult[1] = mult[0]/(d_nfact[d_pwr[z*3]*(degree+1)*(degree+1) + d_pwr[z*3+1]*(degree+1) +  d_pwr[z*3+2] * 3 + 1]);
                //mult[2] = mult[0]/(d_nfact[d_pwr[z*3]*(degree+1)*(degree+1) + d_pwr[z*3+1]*(degree+1) +  d_pwr[z*3+2] * 3 + 2]);

                //p//rintf("%f\n ",d_D[(i + idx_der[0]*(d_n_mon_d[degree-1]))*3]);
                Der[0] = d_D[(i + idx_der[0]*(d_n_mon_d[degree-1 -1]))*3];
                Der[1] = d_D[(i + idx_der[0]*(d_n_mon_d[degree-1 -1]))*3 +1];
                Der[2] = d_D[(i + idx_der[0]*(d_n_mon_d[degree-1 -1]))*3 +2];

                a[0] = d_a_vel[z*3];
                a[1] = d_a_vel[z*3+1];
                a[2] = d_a_vel[z*3+2];
                // Der is wrong, due to d_D

                printf("%f\n", mult[0]);

                cross(Der, a, cross_v);
                sum_v[0] = sum_v[0] + mult[0]*cross_v[0];
                sum_v[1] = sum_v[1] + mult[1]*cross_v[1];
                sum_v[2] = sum_v[2] + mult[2]*cross_v[2];

                if (d_multipole_use_vs) {
                    Der[0] = d_Dc[(i + idx_der[0] * (d_n_mon_d[degree - 2 - 1])) * 3];
                    Der[1] = d_Dc[(i + idx_der[0] * (d_n_mon_d[degree - 2 - 1])) * 3 + 1];
                    Der[2] = d_Dc[(i + idx_der[0] * (d_n_mon_d[degree - 2 - 1])) * 3 + 2];
                    cross(Der, a, cross_v);
                    sum_g[0] = sum_g[0] + mult[0] * cross_v[0];
                    sum_g[1] = sum_g[1] + mult[1] * cross_v[1];
                    sum_g[2] = sum_g[2] + mult[2] * cross_v[2];
                    Der[0] = d_Dc[(i + idx_der[0] * (d_n_mon_d[degree - 2 - 1])) * 3 + 3];
                    Der[1] = d_Dc[(i + idx_der[0] * (d_n_mon_d[degree - 2 - 1])) * 3 + 4];
                    Der[2] = d_Dc[(i + idx_der[0] * (d_n_mon_d[degree - 2 - 1])) * 3 + 5];
                    cross(Der, a, cross_v);
                    sum_g[3] = sum_g[3] + mult[0] * cross_v[0];
                    sum_g[4] = sum_g[4] + mult[1] * cross_v[1];
                    sum_g[5] = sum_g[5] + mult[2] * cross_v[2];
                    Der[0] = d_Dc[(i + idx_der[0] * (d_n_mon_d[degree - 2 - 1])) * 3 + 6];
                    Der[1] = d_Dc[(i + idx_der[0] * (d_n_mon_d[degree - 2 - 1])) * 3 + 7];
                    Der[2] = d_Dc[(i + idx_der[0] * (d_n_mon_d[degree - 2 - 1])) * 3 + 8];
                    cross(Der, a, cross_v);
                    sum_g[6] = sum_g[6] + mult[0] * cross_v[0];
                    sum_g[7] = sum_g[7] + mult[1] * cross_v[1];
                    sum_g[8] = sum_g[8] + mult[2] * cross_v[2];
                }
            }
            printf("%f\n", sum_v[0]);
            const_val[0] = ((d_pwr[j*3] + d_pwr[j*3+1] + d_pwr[j*3+2]) % 2 != 0) ? -1 : 1;
            atomicAdd(&d_result_mp_b[(i + j*n_mon) * 3],     const_val[0]*sum_v[0]);
            atomicAdd(&d_result_mp_b[(i + j*n_mon) * 3 + 1], const_val[0]*sum_v[1]);
            atomicAdd(&d_result_mp_b[(i + j*n_mon) * 3 + 2], const_val[0]*sum_v[2]);
            
            if (d_multipole_use_vs) {
            atomicAdd(&d_result_mp_c[(i + j*n_mon) * 3],     const_val[0]*sum_g[0]);
            atomicAdd(&d_result_mp_c[(i + j*n_mon) * 3 + 1], const_val[0]*sum_g[1]);
            atomicAdd(&d_result_mp_c[(i + j*n_mon) * 3 + 2], const_val[0]*sum_g[2]);
            atomicAdd(&d_result_mp_c[(i + j*n_mon) * 3 + 3], const_val[0]*sum_g[3]);
            atomicAdd(&d_result_mp_c[(i + j*n_mon) * 3 + 4], const_val[0]*sum_g[4]);
            atomicAdd(&d_result_mp_c[(i + j*n_mon) * 3 + 5], const_val[0]*sum_g[5]);
            atomicAdd(&d_result_mp_c[(i + j*n_mon) * 3 + 6], const_val[0]*sum_g[6]);
            atomicAdd(&d_result_mp_c[(i + j*n_mon) * 3 + 7], const_val[0]*sum_g[7]);
            atomicAdd(&d_result_mp_c[(i + j*n_mon) * 3 + 8], const_val[0]*sum_g[8]);
            }
        }
    }
}

void cuda_calculate_multipole(int octree_cell_numb,bool idx_diff_active[],int idx_diff_global[],float a_vel[], 
                        int n_prt,float p_mp_b[],float p_mp_c [],int p_pexp_pwr[],int size_exp_octree,                     
                        int n_mon,int degree, int n_mon_d[], int idx[], int pwr[], int fact[], int nfact[], 
                        bool multipole_use_vs, float D[],float Dc[], float *result_mp_b, float  *result_mp_c
                        ){

    bool *d_idx_diff_active;
    int  *d_idx_diff_global,*d_pexp_pwr, *d_n_mon_d, *d_idx, *d_pwr, *d_fact, *d_nfact;
    float *d_a_vel,*d_mp_b, *d_mp_c,*d_D,*d_Dc, *d_result_mp_b, *d_result_mp_c;

    int degree_dev = degree*2 +2;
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
    cudaMalloc(&d_idx,       sizeof(int)*(degree_dev+1)*(degree_dev+1)*(degree_dev+1));
    cudaMalloc(&d_pwr,       sizeof(int)*3*n_mon);
    cudaMalloc(&d_fact,      sizeof(int)*(degree+1));
    cudaMalloc(&d_nfact,     sizeof(int)*(degree_dev+1)*(degree_dev+1)*(degree_dev+1)*3);
    cudaMalloc(&d_D,      sizeof(float)*(degree-1)*octree_cell_numb*3);
    cudaMalloc(&d_Dc,     sizeof(float)*(degree-2)*octree_cell_numb*9);
    cudaMalloc(&d_result_mp_b,     sizeof(float)*octree_cell_numb*3*n_mon);
    cudaMalloc(&d_result_mp_c,     sizeof(float)*octree_cell_numb*9*n_mon);
    // Copy the data from the host to the device (input)
    cudaMemcpy(d_idx_diff_active, idx_diff_active, sizeof(bool)*octree_cell_numb,   cudaMemcpyHostToDevice);
    cudaMemcpy(d_idx_diff_global, idx_diff_global, sizeof(int)*octree_cell_numb*3,  cudaMemcpyHostToDevice);
    cudaMemcpy(d_a_vel, a_vel,  sizeof(float)*octree_cell_numb*3*n_mon,  cudaMemcpyHostToDevice);
    cudaMemcpy(d_mp_b,p_mp_b,   sizeof(float)*3*size_exp_octree*n_prt,cudaMemcpyHostToDevice);
    cudaMemcpy(d_mp_c, p_mp_c  ,sizeof(float)*9*size_exp_octree*n_prt,cudaMemcpyHostToDevice);
    cudaMemcpy(d_pexp_pwr, p_pexp_pwr,  sizeof(int)*3*size_exp_octree,cudaMemcpyHostToDevice);
    cudaMemcpy(d_n_mon_d,n_mon_d,   sizeof(int)*(degree+1),cudaMemcpyHostToDevice);
    cudaMemcpy(d_idx,    idx,       sizeof(int)*(degree_dev+1)*(degree_dev+1)*(degree_dev+1),cudaMemcpyHostToDevice);
    cudaMemcpy(d_pwr,    pwr,       sizeof(int)*3*n_mon,cudaMemcpyHostToDevice);

    cudaMemcpy(d_fact,   fact,      sizeof(int)*(degree+1),cudaMemcpyHostToDevice);
    cudaMemcpy(d_nfact,  nfact,     sizeof(int)*(degree_dev+1)*(degree_dev+1)*(degree_dev+1)*3,cudaMemcpyHostToDevice);
    cudaMemcpy(d_D, D ,     sizeof(float)*(degree-1)*octree_cell_numb*3,cudaMemcpyHostToDevice);
    cudaMemcpy(d_Dc, Dc ,    sizeof(float)*(degree-2)*octree_cell_numb*9,cudaMemcpyHostToDevice);
 // Launch the kernel
    int threadsPerBlock = 256;
    int blocksPerGrid = (octree_cell_numb + threadsPerBlock - 1) / threadsPerBlock;

    ker_calculate_multipole<<<blocksPerGrid, threadsPerBlock>>>(octree_cell_numb,d_idx_diff_active,
                                                                d_idx_diff_global,
                                                                d_a_vel, 
                                                                d_mp_b,
                                                                d_mp_c, 
                                                                d_pexp_pwr, 
                                                                d_n_mon_d,
                                                                d_idx,        
                                                                d_pwr,     
                                                                d_fact,     
                                                                d_nfact,
                                                                d_D,
                                                                d_Dc,
                                                                n_mon,
                                                                degree,
                                                                d_result_mp_b,
                                                                d_result_mp_c);
    
    cudaMemcpy(result_mp_b,     d_result_mp_b,     sizeof(float)*octree_cell_numb*3*n_mon, cudaMemcpyDeviceToHost);
    cudaMemcpy(result_mp_c,     d_result_mp_c,     sizeof(float)*octree_cell_numb*9*n_mon, cudaMemcpyDeviceToHost);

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
    cudaFree(d_D);  
    cudaFree(d_Dc); 
    cudaFree(d_result_mp_b);  
    cudaFree(d_result_mp_c); 

    cudaStatus = cudaGetLastError();
    if (cudaStatus != cudaSuccess)
    {
        fprintf(stderr, "Kernel launch failed: %s\n", cudaGetErrorString(cudaStatus));
    }
}
