#include <iostream>
#include <cuda.h>
#include <math.h>
#include "cuda_math.cuh"
#include "cuda_doublet.cuh"
#include "cuda_source.cuh"
#include "cuda_geo.cuh"
#include "cuda_interface.cuh"

__device__ void cuda_compute_pot_surfpan(int n_ver, float *cen, float *nor, float area, 
                                        float *ver, float *verp, 
                                        float *edge_vec, float *edge_len,      
                                        float *A, float *b, float *pos, int i, int j)
{
    float dou = 0.0f;
    float sou = 0.0f;
    if (i != j)
    {
        cuda_potential_calc_doublet(n_ver, cen, nor, area, pos, ver, edge_vec, edge_len, &dou);
    }
    else
    {
        dou = -2.0 * M_PI;
    }
    A[0] = -dou; 

    cuda_potential_calc_sou(n_ver, cen, nor, area, edge_len, pos, ver, verp, edge_vec, dou, &sou, i, j);
    
    //if (i == 29 && j == 388)
    //{
    //    printf("ver: %f, %f, %f \n", ver[0], ver[1], ver[2]); 
    //    printf("verp: %f, %f, %f \n", verp[0], verp[1], verp[2]); 
    //    printf("pos: %f, %f, %f \n", pos[0], pos[1], pos[2]);
    //    //printf("sou: %f, i: %d , j: %d \n", sou, i, j);
    //    printf("doublet: %e \n", dou);  
    //}
    
    b[0] = sou; 

}

__device__ void cuda_compute_psi_surfpan(int n_ver, float *cen, float *nor, float area, float *tang_1, float *tang_2,
                                        float *edge_uni, float *ver, float *verp, 
                                        float *edge_vec, float *edge_len,
                                        float r_cutoff, float r_Rankine, float *cosTi, float *sinTi, 
                                        float *A, float *b, float *pos, float *nor_pos, int i, int j)
{
    float vdou[3] = {0.0f, 0.0f, 0.0f};
    float vsou[3] = {0.0f, 0.0f, 0.0f};

    //debug
    cuda_velocity_calc_doublet(n_ver, cen, nor, area, edge_uni, tang_1, tang_2,
                        pos, ver, edge_vec, edge_len, r_cutoff, r_Rankine, vdou); 
    
    dot_product(vdou, nor_pos, A); 

    cuda_velocity_calc_sou(n_ver, pos, ver, cen, verp, edge_len, edge_vec, tang_1, tang_2, nor, area, cosTi, sinTi, vsou, i, j); 
    vsou[0] = -vsou[0];
    vsou[1] = -vsou[1];
    vsou[2] = -vsou[2]; 
    dot_product(vsou, nor_pos, b); 
}

__device__ void cuda_compute_vel_surfpan(int n_ver, float *cen, float *nor, float area, float *tang_1, float *tang_2,
                                            float *edge_uni, float *ver,
                                            float *verp, float *edge_vec, float *edge_len,
                                            float *wind, float *mag, float *ub, float *uvort, 
                                            float r_cutoff, float r_Rankine, float *cosTi, float *sinTi, 
                                            float *pos, float *vel)
{
    float vdou[3] = {0.0f, 0.0f, 0.0f};
    float vsou[3] = {0.0f, 0.0f, 0.0f};
    int j = 0; 
    int i = 0; 
    cuda_velocity_calc_doublet(n_ver, cen, nor, area, edge_uni, tang_1, tang_2, 
                            pos, ver, edge_vec, edge_len, r_cutoff, r_Rankine, vdou);
    cuda_velocity_calc_sou(n_ver, pos, ver, cen, verp, edge_len, edge_vec, tang_1, tang_2, nor, area, cosTi, sinTi, vsou, i, j);

    float vel_rel[3] = {ub[0] - wind[0] - uvort[0], 
                        ub[1] - wind[1] - uvort[1],
                        ub[2] - wind[2] - uvort[2]};

    float dot_prod = 0.0f;
    dot_product(vel_rel, nor, &dot_prod); 
    vel[0] = vdou[0]*mag[0] - vsou[0]*dot_prod; 
    vel[1] = vdou[1]*mag[0] - vsou[1]*dot_prod;
    vel[2] = vdou[2]*mag[0] - vsou[2]*dot_prod;
}


__device__ void cuda_compute_grad_surfpan() 
{
    //TODO 
}