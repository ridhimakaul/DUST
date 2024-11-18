#ifndef CUDA_INTERFACE_CUH
#define CUDA_INTERFACE_CUH

#include <cuda.h>
#include <math.h>
#include "cuda_math.cuh"
#include "cuda_vortpart.cuh" 

#ifdef __cplusplus
extern "C"
{
#endif

    void cuda_direct_sum
                        (
                        int n_prt, int max_prt, int* id_part,
                        float* cen, float* dir, float* mag, float* rVortex, float* vol,
                        float *result_vel, float *result_rotu, float *result_stretch, float *result_diff,
                        cudaStream_t stream
                        ); 

    void cuda_apply_multipole
                        (
                        // Octree Matrix
                        int n_prt, int max_prt, int n_interaction, int size_exp_octree, int* part_idx_unsorted,
                        int* part_idx_start, int* part_intlist_npart, int* part_intlist_idx,
                        float* octree_leaf_cen,
                        // multipole expansion
                        float* p_mp_b, float* p_mp_c, int* p_pexp_pwr,
                        // Particle quantities
                        float* cen, float* dir, float* rVortex, float* mag, float* vol,
                        // Output quantities
                        float *result_vel, float *result_rotu, float *result_stretch, float *result_diff, 
                        cudaStream_t stream
                        );

    void cuda_update_vel
                        (
                        int n_prt, int max_prt, int n_elems, int id_part[],
                        float cen[], float elem_cen[],
                        float dir[], float mag[], float rVortex[],
                        float *result_vel
                        );

    void cuda_update_vel_async
                        (
                        int n_prt, int max_prt, int n_elems,
                        int* id_part, float* cen, float* elem_cen,
                        float* dir, float* mag, float* rVortex,
                        float* result_vel, cudaStream_t stream
                        );
    void cuda_calculate_diagnostics
                        (
                        int n_prt, int* id_part,
                        float* cen, float* dir, float* mag, float* rVortex,
                        float* impulse, float* energy, float* enstropy, 
                        cudaStream_t stream
                        );
    /*
    void cuda_calculate_multipole
                        (int octree_cell_numb,bool idx_diff_active[],int idx_diff_global[],float a_vel[], 
                        int n_prt,float p_mp_b[],float p_mp_c [],int p_pexp_pwr[],int size_exp_octree,                     
                        int n_mon,int degree, int n_mon_d[], int idx[], int pwr[], int fact[], int nfact[], 
                        bool multipole_use_vs, float D[],float Dc[],float *result_mp_b, float  *result_mp_c);*/
#ifdef __cplusplus
}
#endif

#endif /* CUDA_INTERFACE_CUH */