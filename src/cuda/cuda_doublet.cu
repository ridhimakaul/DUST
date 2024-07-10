#include <iostream>
#include <cuda_runtime.h>
#include <math.h>
#include "cuda_math.cuh"
#include "cuda_doublet.cuh"
#include "cuda_interface.cuh" 

__device__ void cuda_potential_calc_doublet(int n_ver, float* cen, float* nor, float area,  
                                            float* pos, float* ver, float* edge_vec, float *edge_len,              
                                            float *dou) 
{
    float ei[3] = {0.0f, 0.0f, 0.0f};
    float zQ = 0.0f;
    *dou = 0.0f; // Initialize the doublet strength 
    float dist[3] = {pos[0] - cen[0], pos[1] - cen[1], pos[2] - cen[2]};
    float radius = normf(3, dist); 
    
    //Control point(Q) : distance(normal proj) of the point<pos> from the panel<this>
    dot_product(nor, dist, &zQ);

    // get maximum length of the edge
    float max_len = 0.0f; 
    for (int i1 = 0; i1 < n_ver; i1++)
    {
        max_len = max(edge_len[i1], max_len); 
    }

    if (radius > max_len*10.0f)  // Far field 
    {
        *dou = zQ*area/powf(radius, 3); 
    } 
    else 
    {
        for (int i1 = 0; i1 < n_ver; i1++) // 4 vertices of the quad
        {
            int indm1 = 0;
            if (n_ver == 3)
            {
                indm1 = prev_tri[i1];
            }
            else
            {
                indm1 = prev_quad[i1];
            };

            float ver_i1[3] = {ver[i1 * 3], ver[i1 * 3 + 1], ver[i1 * 3 + 2]};
            float edge_vec_i1[3] = {edge_vec[i1 * 3], edge_vec[i1 * 3 + 1], edge_vec[i1 * 3 + 2]};
            float edge_vec_indm1[3] = {edge_vec[indm1 * 3], edge_vec[indm1 * 3 + 1], edge_vec[indm1 * 3 + 2]};

            ei[0] = -(pos[0] - ver_i1[0]);
            ei[1] = -(pos[1] - ver_i1[1]);
            ei[2] = -(pos[2] - ver_i1[2]);

            float norm_ei = normf(3, ei);
            ei[0] = ei[0] / norm_ei;
            ei[1] = ei[1] / norm_ei;
            ei[2] = ei[2] / norm_ei;

            float dot_vec = 0.0f;
            float dot_prev_vec = 0.0f;

            dot_product(edge_vec_i1, ei, &dot_vec);
            dot_product(edge_vec_indm1, ei, &dot_prev_vec);

            float ap1[3] = {0.0f, 0.0f, 0.0f};
            float am1[3] = {0.0f, 0.0f, 0.0f};

            ap1[0] = edge_vec_i1[0] - ei[0] * dot_vec;
            ap1[1] = edge_vec_i1[1] - ei[1] * dot_vec;
            ap1[2] = edge_vec_i1[2] - ei[2] * dot_vec;

            am1[0] = -edge_vec_indm1[0] + ei[0] * dot_prev_vec;
            am1[1] = -edge_vec_indm1[1] + ei[1] * dot_prev_vec;
            am1[2] = -edge_vec_indm1[2] + ei[2] * dot_prev_vec;

            float ap1n = normf(3, ap1);
            float am1n = normf(3, am1);
            float ap1nxam1n = ap1n * am1n;
            float sinB = 0.0f;
            float cosB = 1.0f;

            if (ap1nxam1n < const_eps)
            {
                sinB = 0.0f;
                cosB = 1.0f;
            }
            else
            {
                float cross_a[3] = {0.0f, 0.0f, 0.0f};
                cross(am1, ap1, cross_a);
                dot_product(ei, cross_a, &sinB);
                dot_product(am1, ap1, &cosB);
                sinB = sinB / ap1nxam1n;
                cosB = cosB / ap1nxam1n;
            };

            float beta = atan2f(sinB, cosB);
            *dou += beta;
        };
    
        float n_verf = (float)n_ver;
        if (*dou < (-(n_verf - 2.0f) * M_PI + const_eps))
        {
            *dou = *dou + (n_verf - 2.0f) * M_PI; // +2pi
            //printf("dou: %f\n", *dou);
        }
        else if (*dou > ((n_verf - 2.0f) * M_PI - const_eps))
        {
            *dou = *dou - (n_verf - 2.0f) * M_PI; // -2pi
        };
    };
};

__device__ void cuda_velocity_calc_doublet(int n_ver, float *cen, float *nor, float area, 
                                            float *edge_uni, float *tang_1, float *tang_2, 
                                            float *pos, float *ver, float *edge_vec, float *edge_len,
                                            float r_cutoff, float r_Rankine, float *v_dou)
{
    // v_dou initialization
    v_dou[0] = 0.0f;
    v_dou[1] = 0.0f;
    v_dou[2] = 0.0f;
    float xQ = 0.0f;
    float yQ = 0.0f;
    float zQ = 0.0f; 
    float dist[3] = {pos[0] - cen[0], pos[1] - cen[1], pos[2] - cen[2]};
    float radius = normf(3, dist);
    // get maximum length of the edge
    float max_len = 0.0f;
    for (int i1 = 0; i1 < n_ver; i1++)
    {
        max_len = max(edge_len[i1], max_len);
    }
    if (radius > max_len * 10.0f) // Far field
    {
        dot_product(dist, tang_1, &xQ); 
        dot_product(dist, tang_2, &yQ);
        dot_product(dist, nor,    &zQ);

        float rati = 3.0f * area * zQ / powf(radius, 5);
        float phix = rati * xQ;
        float phiy = rati * yQ; 
        float pdou = area * (- powf(radius, 2) + 3.0f * powf(zQ ,2)) / powf(radius, 5); 

        v_dou[0] = tang_1[0] * phix + tang_2[0] * phiy + nor[0] * pdou; 
        v_dou[1] = tang_1[1] * phix + tang_2[1] * phiy + nor[1] * pdou;
        v_dou[2] = tang_1[2] * phix + tang_2[2] * phiy + nor[2] * pdou;
    }
    else
    {
        for (int i1 = 0; i1 < n_ver; i1++)
        {
            int indp1 = 0; // Declare the variable "indp1" before the if-else statement
            if (n_ver == 3)
            {
                indp1 = next_tri[i1]; // Assign value to "indp1" inside the if statement
            }
            else
            {
                indp1 = next_quad[i1]; // Assign value to "indp1" inside the else statement
            }; 

            float ver_i1[3] = {ver[i1 * 3], ver[i1 * 3 + 1], ver[i1 * 3 + 2]};
            float ver_indp1[3] = {ver[indp1 * 3], ver[indp1 * 3 + 1], ver[indp1 * 3 + 2]};
            float edge_uni_i1[3] = {edge_uni[i1 * 3], edge_uni[i1 * 3 + 1], edge_uni[i1 * 3 + 2]};

            float av[3] = {0.0f, 0.0f, 0.0f};
            float ai = 0.0f; 
            av[0] = pos[0] - ver_i1[0]; 
            av[1] = pos[1] - ver_i1[1];
            av[2] = pos[2] - ver_i1[2]; 
        
            dot_product(av, edge_uni_i1, &ai); 
            float R1 = normf(3, av); 

            float dist_indp1[3] = {0.0f, 0.0f, 0.0f};
            dist_indp1[0] = pos[0] - ver_indp1[0]; 
            dist_indp1[1] = pos[1] - ver_indp1[1];
            dist_indp1[2] = pos[2] - ver_indp1[2];
            float R2 = normf(3, dist_indp1); 

            float hv[3] = {0.0f, 0.0f, 0.0f};
            hv[0] = av[0] - ai * edge_uni_i1[0];
            hv[1] = av[1] - ai * edge_uni_i1[1];
            hv[2] = av[2] - ai * edge_uni_i1[2];
            float hi = normf(3, hv);

            float cross_result[3] = {0.0f, 0.0f, 0.0f}; 
            cross(edge_uni_i1, hv, cross_result);

            float numerator = ((edge_len[i1] - ai) / R2 + ai / R1); 
            float denominator = 0.0f; 
            // Relative threshold
            if (hi > edge_len[i1] * r_Rankine)
            {
                denominator = (hi * hi); 
            }     
            else if (R1 > edge_len[i1]*r_cutoff && R2 > edge_len[i1]*r_cutoff)
            {
                denominator = (r_Rankine * edge_len[i1] * r_Rankine * edge_len[i1]);
            };
            float ratio = numerator / denominator;
            v_dou[0] += cross_result[0] * ratio;
            v_dou[1] += cross_result[1] * ratio;
            v_dou[2] += cross_result[2] * ratio;

        }
    };
};

__device__ void cuda_gradient_calc_doublet() 
{
    // TODO 
};
