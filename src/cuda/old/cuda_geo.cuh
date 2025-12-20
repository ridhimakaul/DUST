#ifndef CUDA_GEO_CUH
#define CUDA_GEO_CUH

#include <cuda.h>
#include <math.h>
#include "cuda_math.cuh"

extern __device__ void calc_geo_data_quad(float *vert, float *verp,
                                          float *cen, float *nor, float *area,
                                          float *tang_1, float *tang_2,
                                          float *edge_vec, float *edge_uni, float *edge_len,
                                          float *cosTi, float *sinTi);

extern __device__ void calc_geo_data_tri(float *vert, float *verp,
                                         float *cen, float *nor, float *area,
                                         float *tang_1, float *tang_2,
                                         float *edge_vec, float *edge_uni, float *edge_len,
                                         float *cosTi, float *sinTi);

extern __global__ void ker_cuda_build_geo(int ntot, int *d_n_ver, float *d_vert,
                                          float *d_verp, float *d_cen_pan, float *d_area,
                                          float *d_tang_1, float *d_tang_2, float *d_normal,
                                          float *d_edge_vec, float *d_edge_uni, float *d_edge_len,
                                          float *d_sinTi, float *d_cosTi);

#endif /* CUDA_GEO_CUH */ 

