#ifndef CUDA_MATH_CUH
#define CUDA_MATH_CUH

// Constant declaration
extern __device__ __constant__ float const_one_4pi;
extern __device__ __constant__ float const_15_4pi;
extern __device__ __constant__ float const_105_8pi;
extern __device__ __constant__ int prev_tri[3];
extern __device__ __constant__ int next_tri[3];
extern __device__ __constant__ int prev_quad[4];
extern __device__ __constant__ int next_quad[4];
extern __device__ __constant__ float const_eps; 

// Math functions declaration 
extern __device__ void cross(const float* a, const float* b, float* cross_v);
extern __device__ void dot_product(const float* a, const float* b, float* prod_v);
extern __device__ void prod_sum(const float *a, const float *b, float *sum_result);



#endif /* CUDA_MATH_CUH */

