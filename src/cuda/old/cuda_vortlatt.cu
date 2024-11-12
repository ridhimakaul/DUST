#include <iostream>
#include <cuda.h>
#include <math.h>
#include "cuda_math.cuh"
#include "cuda_doublet.cuh"
#include "cuda_source.cuh"
#include "cuda_geo.cuh"
#include "cuda_interface.cuh"


__device__ void cuda_compute_pot_vortlatt(int n_ver, float *cen, float *nor, float area, 
                                        float *ver, float *verp, 
                                        float *edge_vec, float *edge_len,      
                                        float *A, float *b, float *pos, int i, int j)
{
    float dou = 0.0f;
    if (i != j)
    {
        cuda_potential_calc_doublet(n_ver, cen, nor, area, pos, ver, edge_vec, edge_len, &dou);
    }
    else
    {
        dou = -2.0 * M_PI;
    }
    
    A[0] = -dou; 

    b[0] = 0.0f; 

}

__device__ void cuda_compute_psi_vortlatt(int n_ver, float *cen, float *nor, float area, float *tang_1, float *tang_2,
                                        float *edge_uni, float *pos, float *nor_pos, float *ver,
                                        float *verp, float *edge_vec, float *edge_len,
                                        float r_cutoff, float r_Rankine, float *cosTi, float *sinTi, 
                                        float *A, float *b, int i, int j)
{
    float vdou[3] = {0.0f, 0.0f, 0.0f};

    cuda_velocity_calc_doublet(n_ver, cen, nor, area, 
                                edge_uni,  tang_1, tang_2, 
                                pos, ver, edge_vec, edge_len, r_cutoff, r_Rankine, vdou); 
    dot_product(vdou, nor_pos, A); 

    if (i == j)
    {
        b[0] = 4.0f * M_PI;
    }
    else
    {
        b[0] = 0.0f;
    }
}

__device__ void cuda_compute_vel_vortlatt(int n_ver, float *cen, float *nor, float area, float *tang_1, float *tang_2,
                                        float *edge_uni, float *ver,
                                        float *verp, float *edge_vec, float *edge_len,
                                        float *wind, float *mag, float *ub, float *uvort, 
                                        float r_cutoff, float r_Rankine, float *cosTi, float *sinTi, 
                                        float *pos, float *vel)
{
    float vdou[3] = {0.0f, 0.0f, 0.0f};
    
    cuda_velocity_calc_doublet(n_ver, cen, nor, area,  
                                edge_uni, tang_1, tang_2, pos, ver, 
                                edge_vec, edge_len, r_cutoff, r_Rankine, 
                                vdou);
    
    vel[0] = vdou[0]*mag[0]; 
    vel[1] = vdou[1]*mag[0];
    vel[2] = vdou[2]*mag[0];
}


__device__ void cuda_compute_grad_vortlatt() 
{
    //TODO 
}