#include <stdio.h>
#include <cuda_runtime.h>
#include <math.h>
#include "cuda_math.cuh"
#include "cuda_interface.cuh"
#include "cuda_doublet.cuh"
#include "cuda_source.cuh"

__device__ void cuda_potential_calc_sou(int n_ver, float *cen, float *nor, float area, float *edge_len,  
                                        float *pos, float *ver, float *verp, float *edge_vec, float dou, 
                                        float *sou, int i, int j)
{
    *sou = 0.0f;
    float zQ = 0.0f;
    float souLog = 0.0f;
    float vi = 0.0f;
    float R1 = 0.0f;
    float R2 = 0.0f;
    float numerator = 0.0f;
    float denominator = 0.0f;
    float dist_p_i1[3] = {0.0f, 0.0f, 0.0f};
    float dist_p_indp1[3] = {0.0f, 0.0f, 0.0f};
    float cross1[3] = {0.0f, 0.0f, 0.0f};
    float diff[3] = {0.0f, 0.0f, 0.0f};
    float edge_vec_i1[3] = {0.0f, 0.0f, 0.0f};

    float dist[3] = {pos[0] - cen[0], pos[1] - cen[1], pos[2] - cen[2]};
    float radius = normf(3, dist); 

    float max_len = 0.0f;
    for (int i1 = 0; i1 < n_ver; i1 ++) 
    {
        max_len = max(edge_len[i1], max_len); 
    }

    // far field approximation 
    if (radius > max_len * 10.0f)
    {
        *sou = area / radius;
    }
    else 
    {
        float Qp[3] = {pos[0] - zQ * nor[0], pos[1] - zQ * nor[1], pos[2] - zQ * nor[2]};
        dot_product(nor, dist, &zQ);

        for (int i1 = 0; i1 < n_ver; i1++){

            int indp1 = 0;
            if (n_ver == 3)
            {
                indp1 = next_tri[i1];
            }
            else
            {
                indp1 = next_quad[i1];
            };

            dist_p_i1[0] = pos[0] - verp[i1 * 3]; 
            dist_p_i1[1] = pos[1] - verp[i1 * 3 + 1]; 
            dist_p_i1[2] = pos[2] - verp[i1 * 3 + 2]; 

            dist_p_indp1[0] = pos[0] - verp[indp1 * 3];
            dist_p_indp1[1] = pos[1] - verp[indp1 * 3 + 1]; 
            dist_p_indp1[2] = pos[2] - verp[indp1 * 3 + 2];

            R1 = normf(3, dist_p_i1);
            R2 = normf(3, dist_p_indp1);
            denominator = R1 + R2 - edge_len[i1];
            
            if (denominator < 1e-6)
            {
                dist_p_i1[0] = pos[0] - ver[i1 * 3]; 
                dist_p_i1[1] = pos[1] - ver[i1 * 3 + 1]; 
                dist_p_i1[2] = pos[2] - ver[i1 * 3 + 2]; 

                dist_p_indp1[0] = pos[0] - ver[indp1 * 3];
                dist_p_indp1[1] = pos[1] - ver[indp1 * 3 + 1]; 
                dist_p_indp1[2] = pos[2] - ver[indp1 * 3 + 2];

                R1 = normf(3, dist_p_i1);
                R2 = normf(3, dist_p_indp1);
                denominator = R1 + R2 - edge_len[i1];
            }
            numerator = R1 + R2 + edge_len[i1];
            souLog = logf(numerator / denominator); 

            diff[0] = Qp[0] - verp[i1 * 3];
            diff[1] = Qp[1] - verp[i1 * 3 + 1];
            diff[2] = Qp[2] - verp[i1 * 3 + 2];

            edge_vec_i1[0] = edge_vec[i1 * 3];
            edge_vec_i1[1] = edge_vec[i1 * 3 + 1]; 
            edge_vec_i1[2] = edge_vec[i1 * 3 + 2]; 

            cross(diff, edge_vec_i1, cross1); 
            dot_product(nor, cross1, &vi); 
            vi = -vi/edge_len[i1];
            *sou += vi * souLog; 
        }
        *sou -= zQ * dou;
    }
}

__device__ void cuda_velocity_calc_sou(int n_ver, float *pos, float *ver, float *cen, float *verp,
                                       float *edge_len, float *edge_vec, 
                                       float *tang_1, float *tang_2, float *nor, float area, 
                                       float *cosTi, float *sinTi,
                                       float *vel, int i, int j)
{
    float phix = 0.0f;
    float phiy = 0.0f;
    float pdou = 0.0f;
    float souLog = 0.0f;
    float max_len = 0.0f;

    float dist[3] = {pos[0] - cen[0], pos[1] - cen[1], pos[2] - cen[2]};
    float radius = normf(3, dist);

    for (int i1 = 0; i1 < n_ver; i1++)
    {
        max_len = max(edge_len[i1], max_len);
    }

    if (radius > max_len * 10.0f) // Far field 
    {
        float xQ = 0.0f;
        float yQ = 0.0f;
        float zQ = 0.0f;
        dot_product(dist, tang_1, &xQ);
        dot_product(dist, tang_2, &yQ);
        dot_product(dist, nor, &zQ); 

        phix = -area * xQ / powf(radius, 3);
        phiy = -area * yQ / powf(radius, 3);
        pdou = -area * zQ / powf(radius, 3); 
    }

    else
    {

        for (int i1 = 0; i1 < n_ver; i1++)
        {
            int indp1 = 0;
            if (n_ver == 3)
            {
                indp1 = next_tri[i1];
            }
            else
            {
                indp1 = next_quad[i1];
            };
            float dist_p_i1[3] = {pos[0] - verp[i1 * 3],
                                  pos[1] - verp[i1 * 3 + 1],
                                  pos[2] - verp[i1 * 3 + 2]};

            float dist_p_indp1[3] = {pos[0] - verp[indp1 * 3],
                                     pos[1] - verp[indp1 * 3 + 1],
                                     pos[2] - verp[indp1 * 3 + 2]};
            float R1 = normf(3, dist_p_i1);
            float R2 = normf(3, dist_p_indp1);

            if ((R1 + R2 - edge_len[i1]) > const_eps)
            {
                float denominator = R1 + R2 - edge_len[i1];
                float numerator = R1 + R2 + edge_len[i1];
                souLog = logf(numerator/denominator); 
            }
            phix += souLog * sinTi[i1]; 
            phiy -= souLog * cosTi[i1];
        }; 

        cuda_potential_calc_doublet(n_ver, cen, nor, area, pos, ver, edge_vec, edge_len, &pdou);
        phix = -phix; 
        phiy = -phiy; 
        pdou = -pdou;  
    }

    vel[0] = tang_1[0] * phix + tang_2[0] * phiy + nor[0] * pdou;
    vel[1] = tang_1[1] * phix + tang_2[1] * phiy + nor[1] * pdou;
    vel[2] = tang_1[2] * phix + tang_2[2] * phiy + nor[2] * pdou;
}


__device__ void cuda_gradient_calc_sou()
{
    // TODO implement
}

