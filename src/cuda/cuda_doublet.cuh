#ifndef CUDA_DOUBLET_CUH
#define CUDA_DOUBLET_CUH

#include <cuda_runtime.h>
#include <math.h>
#include "cuda_math.cuh"
#include "cuda_interface.cuh"


extern __device__ void cuda_potential_calc_doublet(int n_ver, float *cen, float *nor, float area, 
                                                    float *pos, float *ver, float *edge_vec, float *edge_len,
                                                    float *dou);

extern __device__ void cuda_velocity_calc_doublet(int n_ver, float *cen, float *nor, float area, 
                                                  float *edge_uni, float *tang_1, float *tang_2, 
                                                  float *pos, float *ver, float *edge_vec, float *edge_len,
                                                  float r_cutoff, float r_Rankine, float *v_dou);

extern __device__ void cuda_gradient_calc_doublet(); // TODO implement

#endif /* CUDA_DOUBLET_CUH */