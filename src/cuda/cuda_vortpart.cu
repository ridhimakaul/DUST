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
    c = -1.0f / powf(distn_r, 3.0f);
    d = 3.0f  / powf(distn_r, 5.0f); 
#elif DUST_KERNEL==2
    // HOA Kernel 
    c = -(r_squared + 2.5f * r_vort_squared) / powf(distn_r, 5.0f);
    d = 3.0f * (r_squared + 3.5f * r_vort_squared) / powf(distn_r, 7.0f);
#endif

    // update velocity
    cross(dist, dir_q, cross_v);
    v[0] = (c * cross_v[0] * mag_q[0]) * const_one_4pi;
    v[1] = (c * cross_v[1] * mag_q[0]) * const_one_4pi;
    v[2] = (c * cross_v[2] * mag_q[0]) * const_one_4pi;
    
    cross(alpha_p, alpha_q, vecprod);
    dot_product(dist, vecprod, dot_prod);
    str[0] = -(c * vecprod[0] + d * dist[0] * dot_prod[0]) * const_one_4pi;
    str[1] = -(c * vecprod[1] + d * dist[1] * dot_prod[0]) * const_one_4pi;
    str[2] = -(c * vecprod[2] + d * dist[2] * dot_prod[0]) * const_one_4pi;
    cross(dist, alpha_q, vecprod_1);
    cross(dist, vecprod_1, vecprod_2);
    ru[0] = (-2.0f * c * alpha_q[0] + d * vecprod_2[0]) * const_one_4pi;
    ru[1] = (-2.0f * c * alpha_q[1] + d * vecprod_2[1]) * const_one_4pi;
    ru[2] = (-2.0f * c * alpha_q[2] + d * vecprod_2[2]) * const_one_4pi;
    
    // update diffusion
#if   DUST_KERNEL==1
        // Low order algebraic 
        eta = const_15_4pi / (powf(powf((distn / rVortex_q[0]), 2) + 1.0f, 3.5f)); 
#elif DUST_KERNEL==2
        // High order algebraic
        eta = const_105_8pi / (powf(powf((distn / rVortex_q[0]), 2) + 1.0f, 4.5f));
#endif 
        eta = eta / powf(rVortex_q[0], 3);
        df[0] = (1.0f / r_vort_squared * (vol_p[0] * alpha_q[0] - vol_q[0] * alpha_p[0]) * eta);
        df[1] = (1.0f / r_vort_squared * (vol_p[0] * alpha_q[1] - vol_q[0] * alpha_p[1]) * eta);
        df[2] = (1.0f / r_vort_squared * (vol_p[0] * alpha_q[2] - vol_q[0] * alpha_p[2]) * eta);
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


// diagnostics
// impulse I = 1/2 sum_{p=1}^N_p x_p cross alpha_p  
__device__ void compute_impulse_vortpart(float *cen, float *alpha, float *impulse)
{
    impulse[0] = 0.5f * cen[1] * alpha[2] - cen[2] * alpha[1];
    impulse[1] = 0.5f * cen[2] * alpha[0] - cen[0] * alpha[2];
    impulse[2] = 0.5f * cen[0] * alpha[1] - cen[1] * alpha[0];
}

// Regularized Kinetic Energy for HOA Kernel 
// E = 1/16pi sum_{p=1}^N_p sum_{q=1}^N_q  1/|r_p - r_q| (2*rho/sqrt(rho^2 + 1) alpha_p dot alpha_q + 
//     rho^3/sqrt((rho^2 + 1)^3) ((dot(r_p - r_q, alpha_p) dot(r_p - r_q, alpha_q))/|r_p - r_q|^2 -  dot(alpha_p, alpha_q))
__device__ void compute_energy_vortpart(float *cen_p, float *cen_q, 
                                        float *rVortex_p, float *rVortex_q, 
                                        float *alpha_p, float *alpha_q,
                                        float *energy) 
{
    float dist[3] = {0.0f, 0.0f, 0.0f};

    dist[0] = cen_p[0] - cen_q[0];
    dist[1] = cen_p[1] - cen_q[1];
    dist[2] = cen_p[2] - cen_q[2];

    // Norm of the distance vector
    float distn = sqrtf(dist[0] * dist[0] + dist[1] * dist[1] + dist[2] * dist[2]); 
    float rho = distn / rVortex_q[0]; 
    // alpha_p dot alpha_q
    float dot_alpha = alpha_p[0] * alpha_q[0] + alpha_p[1] * alpha_q[1] + alpha_p[2] * alpha_q[2];
    // dot(r_p - r_q, alpha_p)
    float dot_alpha_p = dist[0] * alpha_p[0] + dist[1] * alpha_p[1] + dist[2] * alpha_p[2];
    // dot(r_p - r_q, alpha_q)
    float dot_alpha_q = dist[0] * alpha_q[0] + dist[1] * alpha_q[1] + dist[2] * alpha_q[2];
    
    *energy = (1.0f/distn * (2.0f * rho / sqrtf(powf(rho, 2.0f) + 1.0f) * dot_alpha + 
                           powf(rho, 3.0f) / powf(powf(rho, 2.0f) + 1.0f, 1.5f) * 
                           (dot_alpha_p/ distn * 
                            dot_alpha_q/ distn - dot_alpha)))*const_one_16pi;
}

// Self Kinetic Energy for HOA Kernel 
// E = 1/16pi dot(alpha_p, alpha_p) / vRad 
__device__ void compute_self_energy_vortpart(float* alpha_p, float* rVortex_p, float* energy)
{
    float alpha_dot_alpha = alpha_p[0] * alpha_p[0] + alpha_p[1] * alpha_p[1] + alpha_p[2] * alpha_p[2]; 
    *energy = (alpha_dot_alpha / rVortex_p[0])*const_one_16pi;  
} 

// Regularized Enstropy 
// denominator = (vrad^2 + |r_p-r_q|^2)
// first_ratio = (10*vrad^4 + 7/2*vrad^2*|r_p-r_q|^2 + |r_p-r_q|^4) / denominator^7/2 
// second_ratio = (7*vrad^4 + 9*vrad^2*|r_p-r_q|^2 + 2*|r_p-r_q|^4) / denominator^9/2
// S = 1/4pi sum_{p=1}^N_p sum_{q=1}^N_q ((first_ratio * dot(alpha_p, alpha_q) +
//                                        - 3/2*second_ratio*dot(r_p-r_q, alpha_p)*dot(r_p-r_q, alpha_q))
__device__ void compute_enstropy_vortpart(float *cen_p, float *cen_q, 
                                        float *rVortex_p, float *rVortex_q, 
                                        float *alpha_p, float *alpha_q,
                                        float *enstropy)
{
    float dist[3] = {0.0f, 0.0f, 0.0f};

    dist[0] = cen_p[0] - cen_q[0];
    dist[1] = cen_p[1] - cen_q[1];
    dist[2] = cen_p[2] - cen_q[2];

    // distance vector squared
    float distn_squared = dist[0] * dist[0] + dist[1] * dist[1] + dist[2] * dist[2]; 
    // alpha_p dot alpha_q
    float dot_alpha = alpha_p[0] * alpha_q[0] + alpha_p[1] * alpha_q[1] + alpha_p[2] * alpha_q[2]; 
    // dot(r_p - r_q, alpha_p)
    float dot_alpha_p = dist[0] * alpha_p[0] + dist[1] * alpha_p[1] + dist[2] * alpha_p[2];
    // dot(r_p - r_q, alpha_q)
    float dot_alpha_q = dist[0] * alpha_q[0] + dist[1] * alpha_q[1] + dist[2] * alpha_q[2];

    float denominator = powf(rVortex_q[0], 2) + distn_squared; 
    
    float first_ratio = (10.0f * powf(rVortex_q[0], 4) + 3.5f * powf(rVortex_q[0], 2) * distn_squared + powf(distn_squared, 2)) 
                        / powf(denominator, 3.5f); 
    float second_ratio = (7.0f * powf(rVortex_q[0], 4) + 9.0f * powf(rVortex_q[0], 2) * distn_squared + 2.0f * powf(distn_squared, 2)) 
                        / powf(denominator, 4.5f);
    // update enstropy
    *enstropy =  (first_ratio * dot_alpha - 1.5f * second_ratio *dot_alpha_p * dot_alpha_q)*const_one_4pi;
}
