#include <iostream>
#include <cuda.h>
#include <math.h>
#include <cuda_runtime.h>
#include "cuda_math.cuh"
#include "cuda_interface.cuh" 

void cuda_calculate_multipole
                        (
                            int n_mon_d[], int idx[], int pwr[], int fact[], int nfact[], 
                            int n_mon, int degree, int n_prt, int size_exp_octree, 
                            int p_pexp_pwr[], float p_mp_b[], float p_mp_c[], 
                            int idx_diff_global[], float a_vel[], 
                            bool multipole_use_vs, bool idx_diff_active[], 
                            float *result_mp_b, float  *result_mp_c
                        ){

}