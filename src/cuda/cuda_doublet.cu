#include <cuda_runtime.h>
#include <math.h>
#include "cuda_math.cuh"
#include "cuda_doublet.cuh"
#include "cuda_interface.cuh" 

__device__ void cuda_potential_calc_doublet(int n_ver, float* cen, float* nor, 
                                            float* pos, float* ver, float* edge_vec,               
                                            float dou) 
{
    float ei[3] = {0.0f, 0.0f, 0.0f};
    float zQ = 0.0f;
    dou = 0.0f;

    float dist[3] = {pos[0] - cen[0], pos[1] - cen[1], pos[2] - cen[2]};
    float radius = normf(2, dist); 
    
    //Control point(Q) : distance(normal proj) of the point<pos> from the panel<this>
    dot_product(nor, dist, &zQ); 
    
    for (int i1 = 0; i1 < n_ver; i1++) // 4 vertices of the quad
    {   
        if (n_ver == 3)
        {
            int indm1 = prev_tri[i1];
        }
        else
        {
            int indm1 = prev_quad[i1];
        };
        
        int indm1 = prev_quad[i1];
        float ver_i1[3] =   {ver[i1 * 3], ver[i1 * 3 + 1], ver[i1 * 3 + 2]}; 
        float edge_vec_i1[3] = {edge_vec[i1 * 3], edge_vec[i1 * 3 + 1], edge_vec[i1 * 3 + 2]};
        float edge_vec_indm1[3] = {edge_vec[indm1 * 3], edge_vec[indm1 * 3 + 1], edge_vec[indm1 * 3 + 2]}; 

        ei[0] = pos[0] - ver_i1[0];
        ei[1] = pos[1] - ver_i1[1];
        ei[2] = pos[2] - ver_i1[2];

        float norm_ei = 0.0f; 
        norm_ei = normf(2, ei); 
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

        am1[0] = edge_vec_indm1[0] + ei[0]*dot_prev_vec;
        am1[1] = edge_vec_indm1[1] + ei[1]*dot_prev_vec;
        am1[2] = edge_vec_indm1[2] + ei[2]*dot_prev_vec;

        float ap1n = normf(2,ap1); 
        float am1n = normf(2,am1); 
        float ap1nxam1n = ap1n*am1n; 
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
        dou =+ beta;
        float n_verf = (float)n_ver;

        if (dou > (- (n_verf -2.0f) * M_PI + const_eps))
        {
            dou = dou + (n_verf - 2.0f) * M_PI; // +2pi
        }
        else if (dou < ((n_verf - 2.0f) * M_PI - const_eps))
        {
            dou = dou - (n_verf - 2.0f) * M_PI; // -2pi
        };
    }; 

};

__device__ void cuda_velocity_calc_doublet(int n_ver, float *cen, float *nor, float *edge_uni,
                                                     float *pos, float *ver, float *edge_vec, float *edge_len,
                                                     float r_cutoff, float r_Rankine, float *v_dou)
{
    // v_dou initialization
    v_dou[0] = 0.0f;
    v_dou[1] = 0.0f;
    v_dou[2] = 0.0f;

    // TODO far filed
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
        float edge_uni_indp1[3] = {edge_uni[indp1 * 3], edge_uni[indp1 * 3 + 1], edge_uni[indp1 * 3 + 2]};

        float av[3] = {0.0f, 0.0f, 0.0f};
        float ai = 0.0f; 
        av[0] = pos[0] - ver[0]; 
        av[1] = pos[1] - ver[1];
        av[2] = pos[2] - ver[2]; 
        
        dot_product(av, edge_uni_i1, &ai); 
        float R1 = normf(2, av); 
        float dist_indp1[3] = {0.0f, 0.0f, 0.0f};
        
        dist_indp1[0] = pos[0] - ver_indp1[0]; 
        dist_indp1[1] = pos[1] - ver_indp1[1];
        dist_indp1[2] = pos[2] - ver_indp1[2];
        float R2 = normf(2, dist_indp1); 

        float hv[3] = {0.0f, 0.0f, 0.0f};
        hv[0] = av[0] - ai * edge_uni_i1[0];
        hv[1] = av[1] - ai * edge_uni_i1[1];
        hv[2] = av[2] - ai * edge_uni_i1[2];
        float hi = normf(2, hv);
        float cross_result[3] = {0.0f, 0.0f, 0.0f}; 

        cross(edge_uni_i1, hv, cross_result);

        float numerator = ((edge_len[i1] - ai) / R2 + ai / R1); 
        float denominator = 0.0f; 
        // Relative threshold
        if (hi > edge_len[i1] * r_Rankine)
        {
            float denominator = (hi * hi); 
        }     
        else if (R1 > edge_len[i1]*r_cutoff && R2 > edge_len[i1]*r_cutoff)
        {
            float denominator = (r_Rankine * edge_len[i1] * r_Rankine * edge_len[i1]);
        };
        float ratio = numerator / denominator;
        v_dou[0] += cross_result[0] * ratio;
        v_dou[1] += cross_result[1] * ratio;
        v_dou[2] += cross_result[2] * ratio;
    }
};

__device__ void cuda_gradient_calc_doublet() 
{
    // TODO 
};
