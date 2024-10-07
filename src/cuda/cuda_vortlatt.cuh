#ifndef CUDA_VORTLATT_CUH
#define CUDA_VORTLATT_CUH

#include <iostream>
#include <cuda.h>
#include <math.h>
#include "cuda_math.cuh"
#include "cuda_doublet.cuh"
#include "cuda_source.cuh"
#include "cuda_geo.cuh"
#include "cuda_interface.cuh"

__device__ void cuda_compute_pot_vortlatt(int n_ver, float *cen, float *nor, float area, 
                                        float *ver, float *verp, 
                                        float *edge_vec, float *edge_len,      
                                        float *A, float *b, float *pos, int i, int j); 

__device__ void cuda_compute_psi_vortlatt(int n_ver, float *cen, float *nor, float area, float *tang_1, float *tang_2,
                                        float *edge_uni, float *pos, float *nor_pos, float *ver,
                                        float *verp, float *edge_vec, float *edge_len,
                                        float r_cutoff, float r_Rankine, float *cosTi, float *sinTi, 
                                        float *A, float *b, int i, int j); 

__device__ void cuda_compute_vel_vortlatt(int n_ver, float *cen, float *nor, float area, float *tang_1, float *tang_2,
                                        float *edge_uni, float *ver,
                                        float *verp, float *edge_vec, float *edge_len,
                                        float *wind, float *mag, float *ub, float *uvort, 
                                        float r_cutoff, float r_Rankine, float *cosTi, float *sinTi, 
                                        float *pos, float *vel); 

__device__ void cuda_compute_grad_vortlatt(); // TODO implement


#endif /* CUDA_VORTLATT_CUH */