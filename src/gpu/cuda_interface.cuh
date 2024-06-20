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

    void cuda_flowfield_part
                            (
                            int n_prt, int n_box, int max_prt, int id_part[],
                            float cen_part[], float box_pos[],
                            float dir[], float mag[], float rVortex[],
                            float *result_vel
                            );

#ifdef __cplusplus
}
#endif

#endif /* CUDA_INTERFACE_CUH */