#ifndef CUDA_SURFPAN_CUH
#define CUDA_SURFPAN_CUH

#include <iostream>
#include <cuda.h>
#include <math.h>
#include "cuda_math.cuh"
#include "cuda_doublet.cuh"
#include "cuda_source.cuh"
#include "cuda_geo.cuh"
#include "cuda_interface.cuh"

extern __device__ void cuda_compute_pot_surfpan(int n_ver, float *cen, float *nor, float area, 
                                            float *ver, float *verp, 
                                            float *edge_vec, float *edge_len,      
                                            float *A, float *b, float *pos, int i, int j); 

extern __device__ void cuda_compute_psi_surfpan(int n_ver, float *cen, float *nor,  float area, float *tang_1, float *tang_2,
                                            float *edge_uni, float *ver, float *verp, 
                                            float *edge_vec, float *edge_len,
                                            float r_cutoff, float r_Rankine, float *cosTi, float *sinTi, 
                                            float *A, float *b, float *pos, float *nor_pos, int i, int j); 

extern __device__ void cuda_compute_vel_surfpan(int n_ver, float *cen, float *nor,  float area, float *tang_1, float *tang_2,
                                            float *edge_uni, float *ver,
                                            float *verp, float *edge_vec, float *edge_len,
                                            float *wind, float *mag, float *ub, float *uvort, 
                                            float r_cutoff, float r_Rankine, float *cosTi, float *sinTi, 
                                            float *pos, float *vel); 

extern __device__ void cuda_compute_grad_surfpan(); // TODO implement

#endif /* CUDA_SOURCE_CUH */
