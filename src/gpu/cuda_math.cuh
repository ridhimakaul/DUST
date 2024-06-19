#ifndef CUDA_MATH_CUH
#define CUDA_MATH_CUH

#include <cuda_runtime.h>

// Constant declaration
extern __device__ __constant__ float const_one_4pi = 1.0f / (4.0f * M_PI);
extern __device__ __constant__ float const_105_8pi = 105.0f/(8.0f*M_PI);

// Math functions declaration 
extern __device__ void cross(const float* a, const float* b, float* cross_v);
extern __device__ void dot_product(const float* a, const float* b, float* prod_v);

#endif /* CUDA_MATH_CUH */

