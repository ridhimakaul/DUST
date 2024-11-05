#ifndef CUDA_INTERFACE_CUH
#define CUDA_INTERFACE_CUH

#include <cuda.h>
#include <math.h>
#include "cuda_math.cuh"
#include "cuda_geo.cuh"
#include "cuda_vortpart.cuh" 
#include "cuda_doublet.cuh" 
#include "cuda_source.cuh" 

#ifdef __cplusplus
extern "C"
{
#endif

    void cuda_direct_sum
                        (
                        int n_prt, int max_prt, int id_part[],
                        float cen[], float dir[], float mag[], float rVortex[], float vol[],
                        bool use_vs, bool use_divfilt, bool use_vd, float two_nu_inf,
                        float *result_vel, float *result_rotu, float *result_stretch, float *result_diff
                        );

    void cuda_apply_multipole
                        (
                        // Octree Matrix
                        int n_prt, int max_prt, int n_interaction, int size_exp_octree, int part_idx_unsorted[],
                        int part_idx_start[], int part_intlist_npart[], int part_intlist_idx[],
                        float octree_leaf_cen[],
                        // multipole expansion
                        float p_mp_b[], float p_mp_c[], int p_pexp_pwr[],
                        // Particle quantities
                        float cen[], float dir[], float rVortex[], float mag[], float vol[],
                        // Boolean
                        bool use_vs, bool use_divfilt, bool use_vd,
                        // Parameters (viscosity)
                        float two_nu_inf,
                        // Output quantities
                        float *result_vel, float *result_rotu, float *result_stretch, float *result_diff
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
                        int n_prt, int max_prt, int n_elems, int id_part[],
                        float cen[], float elem_cen[],
                        float dir[], float mag[], float rVortex[],
                        float *result_vel, cudaStream_t stream
                        );

    void cuda_build_row(
                        int nstatic_sp, int nstatic_vl, int ndynamic_sp, int ndynamic_vl, 
                        int n_ver[], int id_sp[], int id_vl[],
                        float vert[],
                        float uvort[], float ub[], float wind[],
                        float *A_mat, float *b_vec, float *b_vec_static
                        );

    void cuda_calculate_multipole
                        (int octree_cell_numb,bool idx_diff_active[],int idx_diff_global[],float a_vel[], 
                        int n_prt,float p_mp_b[],float p_mp_c [],int p_pexp_pwr[],int size_exp_octree,                     
                        int n_mon,int degree, int n_mon_d[], int idx[], int pwr[], int fact[], int nfact[], 
                        bool multipole_use_vs, float D[],float Dc[],float *result_mp_b, float  *result_mp_c);
#ifdef __cplusplus
}
#endif

#endif /* CUDA_INTERFACE_CUH */