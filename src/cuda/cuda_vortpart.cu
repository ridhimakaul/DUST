#include <stdio.h>
#include <cuda_runtime.h>
#include <cstdio>
#include <math.h>
#include "cuda_math.cuh" 
#include "cuda_vortpart.cuh"
#include "cuda_interface.cuh"

__device__ void compute_all_vortpart( float *cen_p, float *cen_q,
                                    float *dir_p, float *dir_q,
                                    float *mag_p, float *mag_q,
                                    float *alpha_p, float *alpha_q,
                                    float *vol_p, float *vol_q,
                                    float *rVortex_p, float *rVortex_q,
                                    bool use_vs, bool use_divfilt, 
                                    bool use_vd, float two_nu_inf,
                                    float *v, float *str, float *ru, float *df)
{

    float dist[3] = {0.0f, 0.0f, 0.0f}; 
    float cross_v[3] = {0.0f, 0.0f, 0.0f};
    float vecprod[3] = {0.0f, 0.0f, 0.0f};
    float vecprod_1[3] = {0.0f, 0.0f, 0.0f};
    float vecprod_2[3] = {0.0f, 0.0f, 0.0f};
    float dot_prod[1] = {0.0f};
    float c = 0.0f;
    float d = 0.0f;
    float eta = 0.0f;

    // Compute the distance between the two particles (vector)
    dist[0] = cen_p[0] - cen_q[0];
    dist[1] = cen_p[1] - cen_q[1];
    dist[2] = cen_p[2] - cen_q[2];

    // Norm of the distance vector
    float distn = sqrtf(dist[0] * dist[0] + dist[1] * dist[1] + dist[2] * dist[2]);
    float r_squared = distn * distn;
    float r_vort_squared = rVortex_q[0] * rVortex_q[0];
    float distn_r = sqrtf(r_squared + r_vort_squared); 

#if   DUST_KERNEL==1
    // Rosenhead Kernel
    printf("Rosenhead Kernel\n");
    c = -1.0f / powf(distn_r, 3.0f);
    d = 3.0f  / powf(distn_r, 5.0f); 
#elif DUST_KERNEL==2
    // HOA Kernel
    printf("HOA Kernel\n"); 
    c = -(r_squared + 2.5f * r_vort_squared) / powf(distn_r, 5.0f);
    d = 3.0f * (r_squared + 3.5f * r_vort_squared) / powf(distn_r, 7.0f);
#endif

    // update velocity
    cross(dist, dir_q, cross_v);
    v[0] = (c * cross_v[0] * mag_q[0]) * const_one_4pi;
    v[1] = (c * cross_v[1] * mag_q[0]) * const_one_4pi;
    v[2] = (c * cross_v[2] * mag_q[0]) * const_one_4pi;
    
    // update stretch
    if (use_vs)
    {
        cross(alpha_p, alpha_q, vecprod);
        dot_product(dist, vecprod, dot_prod);
        str[0] = -(c * vecprod[0] + d * dist[0] * dot_prod[0]) * const_one_4pi;
        str[1] = -(c * vecprod[1] + d * dist[1] * dot_prod[0]) * const_one_4pi;
        str[2] = -(c * vecprod[2] + d * dist[2] * dot_prod[0]) * const_one_4pi;
    }

    // update rotor
    if (use_divfilt)
    {
        cross(dist, alpha_q, vecprod_1);
        cross(dist, vecprod_1, vecprod_2);
        ru[0] = (-2.0f * c * alpha_q[0] + d * vecprod_2[0]) * const_one_4pi;
        ru[1] = (-2.0f * c * alpha_q[1] + d * vecprod_2[1]) * const_one_4pi;
        ru[2] = (-2.0f * c * alpha_q[2] + d * vecprod_2[2]) * const_one_4pi;
    }

    // update diffusion
    if (use_vd)
    {
#if   DUST_KERNEL==1
        // Low order algebraic 
        eta = const_15_4pi / (powf(powf((distn / rVortex_q[0]), 2) + 1.0f, 3.5f)); 
#elif DUST_KERNEL==2
        // High order algebraic
        eta = const_105_8pi / (powf(powf((distn / rVortex_q[0]), 2) + 1.0f, 4.5f));
#endif 
        eta = eta / powf(rVortex_q[0], 3);
        df[0] = (1.0f / r_vort_squared * (vol_p[0] * alpha_q[0] - vol_q[0] * alpha_p[0]) * eta)*two_nu_inf;
        df[1] = (1.0f / r_vort_squared * (vol_p[0] * alpha_q[1] - vol_q[0] * alpha_p[1]) * eta)*two_nu_inf;
        df[2] = (1.0f / r_vort_squared * (vol_p[0] * alpha_q[2] - vol_q[0] * alpha_p[2]) * eta)*two_nu_inf;
    }
} // end all_quantities_vortpart


__device__ void compute_vel_vortpart(float *cen_p, float *cen_q,
                                     float *dir_q, float *mag_q,
                                    float *rVortex_q, float *v)

{
    float dist[3] = {0.0f, 0.0f, 0.0f};
    float cross_v[3] = {0.0f, 0.0f, 0.0f};
    float c = 0.0f;

    // Compute the distance between the two particles (vector)
    dist[0] = cen_p[0] - cen_q[0];
    dist[1] = cen_p[1] - cen_q[1];
    dist[2] = cen_p[2] - cen_q[2];

    // Norm of the distance vector
    float distn = sqrtf(dist[0] * dist[0] + dist[1] * dist[1] + dist[2] * dist[2]);
    float r_squared = distn * distn;
    float r_vort_squared = rVortex_q[0] * rVortex_q[0];
    float distn_r = sqrtf(r_squared + r_vort_squared);

    // HOA Kernel
#if DUST_KERNEL == 1
    // Rosenhead Kernel
    c = -1.0f / powf(distn_r, 3.0f);
#elif DUST_KERNEL == 2
    // HOA Kernel
    c = -(r_squared + 2.5f * r_vort_squared) / powf(distn_r, 5.0f);
#endif

    // update velocity
    cross(dist, dir_q, cross_v);

    v[0] = (c * cross_v[0] * mag_q[0]) * const_one_4pi;
    v[1] = (c * cross_v[1] * mag_q[0]) * const_one_4pi;
    v[2] = (c * cross_v[2] * mag_q[0]) * const_one_4pi; 

} // end compute_vel_vortpart

/*
// Assume that n_elm >> n_prt (for flowfield) 
__global__ void ker_vortpart_vel(int n_prt, int n_elem, int *id_part,
                                float *cen_part, float *cen_elem, 
                                float *dir, float *mag, float *rVortex, 
                                float *vels)

{
    int iel = blockIdx.x * blockDim.x + threadIdx.x;
    vels[iel * 3] = 0.0f;
    vels[iel * 3 + 1] = 0.0f;
    vels[iel * 3 + 2] = 0.0f; 

    if (iel < n_elem)
    {
        float cen_iel[3] = {cen_elem[iel * 3], cen_elem[iel * 3 + 1], cen_elem[iel * 3 + 2]}; // point of interest
        for (int ip = 0; ip < n_prt; ip++)
        {
            // velocity of the particle
            float v[3] = {0.0f, 0.0f, 0.0f};
            // particle_idx
            int p_idx = id_part[ip] - 1; 
            int p_idx_vec = p_idx * 3;
            // get particle position
            float cen_p[3] = {cen_part[p_idx_vec], cen_part[p_idx_vec + 1], cen_part[p_idx_vec + 2]};
            // get particle direction
            float dir_p[3] = {dir[p_idx_vec], dir[p_idx_vec + 1], dir[p_idx_vec + 2]};

            // get particle magnitude
            float mag_p[1] = {mag[ip]};
            // get particle Rvortex
            float rVortex_p[1] = {rVortex[ip]}; 

            // Compute the velocity of the particle
            compute_vel_vortpart(cen_iel, cen_p, dir_p, mag_p, rVortex_p, v);
            // Update the velocity of the panel 
            vels[iel * 3    ] += v[0];
            vels[iel * 3 + 1] += v[1];
            vels[iel * 3 + 2] += v[2];
        }
    }
}
*/

// Assume that n_prt >> n_elem (for elements)
__global__ void ker_vortpart_vel(int n_prt, int n_elem, int *id_part,
                                float *cen_part, float *cen_elem, 
                                float *dir, float *mag, float *rVortex, 
                                float *vels)

{
    int ip = blockIdx.x * blockDim.x + threadIdx.x; // particle index 

    if (ip < n_prt)
    {
        // retrive particle properties
        int p_idx = id_part[ip] - 1; 
        int p_idx_vec = p_idx * 3; 
        float cen_p[3] = {cen_part[p_idx_vec], cen_part[p_idx_vec + 1], cen_part[p_idx_vec + 2]}; 
        float dir_p[3] = {dir[p_idx_vec], dir[p_idx_vec + 1], dir[p_idx_vec + 2]}; 
        float mag_p[1] = {mag[ip]}; 
        float rVortex_p[1] = {rVortex[ip]}; 

        // Loop over the elements and accumulate the velocity contribution 
        for (int iel = 0; iel < n_elem; iel++)
        {   
            // velocity of the particle
            float v[3] = {0.0f, 0.0f, 0.0f};
            // point of interest
            float cen_iel[3] = {cen_elem[iel * 3], cen_elem[iel * 3 + 1], cen_elem[iel * 3 + 2]}; 
            // Compute the velocity of the particle
            compute_vel_vortpart(cen_iel, cen_p, dir_p, mag_p, rVortex_p, v);

            // Update the velocity of the panel using atomicAdd -> thread safe  
            atomicAdd(&vels[iel * 3    ], v[0]);
            atomicAdd(&vels[iel * 3 + 1], v[1]);
            atomicAdd(&vels[iel * 3 + 2], v[2]);
        }
    }
}

