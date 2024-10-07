#ifndef CUDA_SOURCE_CUH
#define CUDA_SOURCE_CUH

#include <cuda_runtime.h>
#include <math.h>
#include "cuda_math.cuh"
#include "cuda_doublet.cuh"
#include "cuda_interface.cuh"

extern __device__ void cuda_potential_calc_sou(int n_ver, float *cen, float *nor, float area, float *edge_len,
                                               float *pos, float *ver, float *verp, float *edge_vec, float dou,
                                               float *sou, int i, int j);

extern __device__ void cuda_velocity_calc_sou(int n_ver, float *pos, float *ver, float *cen, float *verp,
                                            float *edge_len, float *edge_vec, 
                                            float *tang_1, float *tang_2, float *nor, float area, 
                                            float *cosTi, float *sinTi,
                                            float *vel, int i, int j);

extern __device__ void cuda_gradient_calc_doublet(); // TODO implement

#endif /* CUDA_SOURCE_CUH */