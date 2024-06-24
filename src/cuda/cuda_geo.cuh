#ifndef CUDA_GEO_CUH
#define CUDA_GEO_CUH

#include <cuda.h>
#include <math.h>
#include "cuda_math.cuh"

extern __device__ void calc_geo_data_quad(float *vert, float *verp,
                                          float *cen, float *nor, float area,
                                          float *tang_1, float *tang_2,
                                          float *edge_vec, float *edge_uni,
                                          float *cosTi, float *sinTi);

extern __device__ void calc_geo_data_tri(float *vert, float *verp,
                                         float *cen, float *nor, float area,
                                         float *tang_1, float *tang_2,
                                         float *edge_vec, float *edge_uni,
                                         float *cosTi, float *sinTi); 

#endif /* CUDA_GEO_CUH */ 

