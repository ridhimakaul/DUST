#ifndef CUDA_DOUBLET_CUH
#define CUDA_DOUBLET_CUH

#include <cuda_runtime.h>
#include <math.h>
#include "cuda_math.cuh"
#include "cuda_doublet.cuh"
#include "cuda_interface.cuh"

extern __device__ void cuda_potential_calc_sou(int n_ver, float *cen, float *nor, float *edge_len,
                                               float *pos, float *ver, float *verp, float *edge_vec, float dou,
                                               float sou);

extern __device__ void cuda_velocity_calc_sou(int n_ver, float *pos, float *verp, float *edge_len,
                                              float *ver, float *edge_vec, float *cosTi, float *sinTi,
                                              float phix, float phi);

extern __device__ void cuda_gradient_calc_doublet(); // TODO implement

#endif /* CUDA_DOUBLET_CUH */