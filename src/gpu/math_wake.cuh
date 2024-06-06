#ifndef MATH_WAKE_CUH
#define MATH_WAKE_CUH

// Constant declaration
extern __constant__ float const_one_4pi;
extern __constant__ float const_105_8pi;

// Function declarations
extern __device__ void cross_product(const float* a, const float* b, float* cross_v);
extern __device__ void dot_product(const float* a, const float* b, float* prod_v);

#endif // MATH_WAKE_CUH
