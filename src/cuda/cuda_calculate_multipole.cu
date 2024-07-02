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
                                     int degree){
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    int degree_dev = degree*2 + 2;
    if (i < octree_cell_numb){
        int idx[3] ={0,0,0};
        int idx_der[1] ={0};
        float mult[3] ={0,0,0};
        float Der[3] = {0.0,0.0,0.0};
        float cross_v[3] = {0.0f,0.0f,0.0f};
        float a[3] = {0.0,0.0,0.0};
        for(int j = 0; j < n_mon - 1; j++){
            float sum_f[3] = {0.0f,0.0f,0.0f};
            float sum_v[3] = {0.0f,0.0f,0.0f};
            for(int z = 0; z < n_mon - 1; z++){
                idx[0] = d_pwr[j*3] + d_pwr[z*3];
                idx[1] = d_pwr[j*3+1] + d_pwr[z*3+1];
                idx[2] = d_pwr[j*3+2] + d_pwr[z*3+2];
               //printf("%i %i %i\n", idx[0], idx[1],idx[2]);
                idx_der[0] = d_idx[idx[0]*(degree_dev + 1)*(degree_dev + 1) + idx[1]*(degree_dev + 1) + idx[2]] - 1;
                //printf("%i\n", idx_der[0]);
                //mult[0] = d_nfact[((idx[0]-1)*(degree+1)*(degree+1) +(idx[1]-1)*(degree+1) + (idx[2]-1)) * 3 + 1];
                //mult[1] = d_nfact[((idx[0]-1)*(degree+1)*(degree+1) +(idx[1]-1)*(degree+1) + (idx[2]-1)) * 3 + 2];
                //mult[2] = d_nfact[((idx[0]-1)*(degree+1)*(degree+1) +(idx[1]-1)*(degree+1) + (idx[2]-1)) * 3 + 3];
//
                //mult[0] = mult[0]/(d_nfact[d_pwr[j*3]*(degree+1)*(degree+1) + d_pwr[j*3+1]*(degree+1) +  d_pwr[j*3+2] * 3 + 1]);
                //mult[1] = mult[0]/(d_nfact[d_pwr[j*3]*(degree+1)*(degree+1) + d_pwr[j*3+1]*(degree+1) +  d_pwr[j*3+2] * 3 + 2]);
                //mult[2] = mult[0]/(d_nfact[d_pwr[j*3]*(degree+1)*(degree+1) + d_pwr[j*3+1]*(degree+1) +  d_pwr[j*3+2] * 3 + 3]);
                //
                //mult[0] = mult[0]/(d_nfact[d_pwr[z*3]*(degree+1)*(degree+1) + d_pwr[z*3+1]*(degree+1) +  d_pwr[z*3+2] * 3 + 1]);
                //mult[1] = mult[0]/(d_nfact[d_pwr[z*3]*(degree+1)*(degree+1) + d_pwr[z*3+1]*(degree+1) +  d_pwr[z*3+2] * 3 + 2]);
                //mult[2] = mult[0]/(d_nfact[d_pwr[z*3]*(degree+1)*(degree+1) + d_pwr[z*3+1]*(degree+1) +  d_pwr[z*3+2] * 3 + 3]);

                //p//rintf("%f\n ",d_D[(i + idx_der[0]*(d_n_mon_d[degree-1]))*3]);
                Der[0] = d_D[(i + idx_der[0]*(d_n_mon_d[degree-1]))*3];
                // printf("%i\n",idx_der[0]);
                Der[1] = d_D[(i + idx_der[0]*(d_n_mon_d[degree-1]))*3 +1];
                Der[2] = d_D[(i + idx_der[0]*(d_n_mon_d[degree-1]))*3 +2];
                //printf("%f\n", d_D[190000]);
                a[0] = d_a_vel[z*3];
                a[1] = d_a_vel[z*3+1];
                a[2] = d_a_vel[z*3+2];
                // Der is wrong, due to d_D


                cross(Der, a, cross_v);
                //sum_v[0] = sum_v[0] + mult[0]*cross_v[0];
                //sum_v[1] = sum_v[1] + mult[1]*cross_v[1];
                //sum_v[2] = sum_v[2] + mult[2]*cross_v[2];
            }

        }
    }
}


                                    
// do m = 1, pexp%n_mon
//   sum_g = 0.0_wp
//   sum_v = 0.0_wp
//   do n = 1, pexp%n_mon
//     idx = pexp%pwr(:,m) + pexp%pwr(:,n)
//     idx_der = pexp_der%idx(idx(1),idx(2),idx(3))
//
//     !> (m+n)!/(m!n!) 
//     mult = real(pexp_der%nfact(idx(1),idx(2),idx(3)),wp)/real( &
//               pexp%nfact(pexp%pwr(1,m),pexp%pwr(2,m),pexp%pwr(3,m))*&
//               pexp%nfact(pexp%pwr(1,n),pexp%pwr(2,n),pexp%pwr(3,n)),wp)
//
//     !> Dk(:, m+n)
//     Der = ker_der%D(:,idx_der)
//
//     mult_cross = mult * cross(Der, multipol_int%a(:,n))
//     
//     sum_v = sum_v + mult_cross 
//
//     if(multipole_use_vs) then
//       !> === transpose ( 2019.11.19 ) === 
//       ! Dc(:,i,m+n) i = {1,2,3}
//       Der = ker_der%Dc(:,1, idx_der)
//       sum_g(1,:) = sum_g(1,:) + mult * cross(Der, multipol_int%a(:,n))
//       Der = ker_der%Dc(:,2, idx_der)
//       sum_g(2,:) = sum_g(2,:) + mult * cross(Der, multipol_int%a(:,n))
//       Der = ker_der%Dc(:,3, idx_der)
//       sum_g(3,:) = sum_g(3,:) + mult * cross(Der, multipol_int%a(:,n))
//     endif
//   enddo
//
//   !> (-1)^|m| * sum_v 
//   this%b(:,m) = this%b(:,m) + real((-1)**(sum(pexp%pwr(:,m))),wp)*sum_v
//   if(multipole_use_vs) &
//     this%c(:,:,m) = this%c(:,:,m) + real((-1)**(sum(pexp%pwr(:,m))),wp)*sum_g
// enddo
  

void cuda_calculate_multipole(int octree_cell_numb,bool idx_diff_active[],int idx_diff_global[],float a_vel[], 
                        int n_prt,float p_mp_b[],float p_mp_c [],int p_pexp_pwr[],int size_exp_octree,                     
                        int n_mon,int degree, int n_mon_d[], int idx[], int pwr[], int fact[], int nfact[], 
                        bool multipole_use_vs, float D[],float Dc[], float *result_mp_b, float  *result_mp_c
                        ){

    bool *d_idx_diff_active;
    int  *d_idx_diff_global,*d_pexp_pwr, *d_n_mon_d, *d_idx, *d_pwr, *d_fact, *d_nfact;
    float *d_a_vel,*d_mp_b, *d_mp_c,*d_D,*d_Dc;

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
                                                                degree);
    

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

    cudaStatus = cudaGetLastError();
    if (cudaStatus != cudaSuccess)
    {
        fprintf(stderr, "Kernel launch failed: %s\n", cudaGetErrorString(cudaStatus));
    }
}
