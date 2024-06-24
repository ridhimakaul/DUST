// Include file for math functions
#include <cuda.h> 
#include <math.h>
#include "cuda_math.cuh"

__device__ __constant__ float const_one_4pi = 1.0f   / (4.0f * M_PI);
__device__ __constant__ float const_15_4pi  = 15.0f  / (4.0f * M_PI);
__device__ __constant__ float const_105_8pi = 105.0f / (8.0f * M_PI);
__device__ __constant__ int prev_tri[3] = {2, 0, 1}; 
__device__ __constant__ int next_tri[3] = {1, 2, 0};
__device__ __constant__ int prev_quad[4] = {3, 0, 1, 2};
__device__ __constant__ int next_quad[4] = {1, 2, 3, 0};
__device__ __constant__ float const_eps = 1.0e-6f; 

// ** Vector product **
__device__ void cross(const float* a, const float* b, float* cross_v) 
{
    cross_v[0] = a[1] * b[2] - a[2] * b[1];
    cross_v[1] = a[2] * b[0] - a[0] * b[2];
    cross_v[2] = a[0] * b[1] - a[1] * b[0];
}

// ** Scalar product **
__device__ void dot_product(const float* a, const float* b, float* prod_v) 
{
    prod_v[0] =  a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

//  ** Element per element product and sum **
__device__ void prod_sum(const float *a, const float *b, float *sum_result)
{
    float cross_v[3];

    cross_v[0] = a[0] * b[0];
    cross_v[1] = a[1] * b[1];
    cross_v[2] = a[2] * b[2];

    *sum_result = cross_v[0] + cross_v[1] + cross_v[2];
}
