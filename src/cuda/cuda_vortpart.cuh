#ifndef CUDA_VORTPART_CUH
#define CUDA_VORTPART_CUH

#include <cuda_runtime.h>
#include <math.h>
#include "cuda_math.cuh"
#include "cuda_interface.cuh" 

extern __device__ __constant__ float d_two_nu_inf;
extern __device__ __constant__ bool d_use_vs;
extern __device__ __constant__ bool d_use_divfilt;
extern __device__ __constant__ bool d_use_vd;

extern __device__ void compute_all_vortpart(float *cen_p, float *cen_q,
                                            float *dir_p, float *dir_q,
                                            float *mag_p, float *mag_q,
                                            float *alpha_p, float *alpha_q,
                                            float *vol_p, float *vol_q,
                                            float *rVortex_p, float *rVortex_q,
                                            bool use_vs, bool use_divfilt,
                                            bool use_vd, float two_nu_inf,
                                            float *v, float *str, float *ru, float *df);

extern __device__ void compute_vel_vortpart(float *cen_p, float *cen_q,
                                            float *dir_q, float *mag_q,
                                            float *rVortex_q, float *v);

extern __global__ void ker_vortpart_vel(int n_prt, int n_elem, int *id_part,
                                        float *cen_part, float *cen_elem, 
                                        float *dir, float *mag, float *rVortex, 
                                        float *vels); 

#endif /* CUDA_VORTPART_CUH */ 