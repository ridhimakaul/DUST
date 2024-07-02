#include <iostream>
#include <cuda_runtime.h>
#include <math.h>
#include "cuda_math.cuh"
#include "cuda_geo.cuh"
#include "cuda_interface.cuh"

__global__ void ker_cuda_build_geo(int ntot, int *d_n_ver, float *d_vert, 
                                  float *d_verp, float *d_cen_pan, float *d_area,
                                   float *d_tang_1, float *d_tang_2, float *d_normal, 
                                   float *d_edge_vec, float *d_edge_uni, float *d_edge_len,
                                   float *d_sinTi, float *d_cosTi)
{
    int ie = blockIdx.x * blockDim.x + threadIdx.x;
    if (ie < ntot) // all elements 
    {
        float cen[3] = {0.0f, 0.0f, 0.0f};
        float area = 0.0f;
        float nor[3] = {0.0f, 0.0f, 0.0f};
        float tang_1[3] = {0.0f, 0.0f, 0.0f};
        float tang_2[3] = {0.0f, 0.0f, 0.0f};
        float edge_vec[12] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
        float edge_uni[12] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
        float edge_len[4] = {0.0f, 0.0f, 0.0f, 0.0f};
        float cosTi[4] = {0.0f, 0.0f, 0.0f, 0.0f};
        float sinTi[4] = {0.0f, 0.0f, 0.0f, 0.0f};
        float verp[12] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};

        float vert[12] = {d_vert[ie * 12], d_vert[ie * 12 + 1], d_vert[ie * 12 + 2],
                          d_vert[ie * 12 + 3], d_vert[ie * 12 + 4], d_vert[ie * 12 + 5],
                          d_vert[ie * 12 + 6], d_vert[ie * 12 + 7], d_vert[ie * 12 + 8],
                          d_vert[ie * 12 + 9], d_vert[ie * 12 + 10], d_vert[ie * 12 + 11]}; 
        int n_ver = d_n_ver[ie];
        if (n_ver == 3)
        {
            calc_geo_data_tri(vert, 
                            verp, cen, nor, &area, 
                            tang_1, tang_2, 
                            edge_vec, edge_uni, edge_len, 
                            cosTi, sinTi);
        }
        else if (n_ver == 4) 
        {
            calc_geo_data_quad(vert, 
                            verp, cen, nor, &area, 
                            tang_1, tang_2, 
                            edge_vec, edge_uni, edge_len, 
                            cosTi, sinTi);
        } 
        // recompact results in a single array
        d_cen_pan[ie * 3] = cen[0];
        d_cen_pan[ie * 3 + 1] = cen[1];
        d_cen_pan[ie * 3 + 2] = cen[2];
        d_area[ie] = area;
        d_normal[ie * 3] = nor[0];
        d_normal[ie * 3 + 1] = nor[1];
        d_normal[ie * 3 + 2] = nor[2];
        d_tang_1[ie * 3] = tang_1[0];
        d_tang_1[ie * 3 + 1] = tang_1[1];
        d_tang_1[ie * 3 + 2] = tang_1[2];
        d_tang_2[ie * 3] = tang_2[0];
        d_tang_2[ie * 3 + 1] = tang_2[1];
        d_tang_2[ie * 3 + 2] = tang_2[2];
        for (int i1 = 0; i1 < n_ver; i1++)
        {
            d_verp[ie * 12 + i1 * 3] = verp[i1 * 3];
            d_verp[ie * 12 + i1 * 3 + 1] = verp[i1 * 3 + 1];
            d_verp[ie * 12 + i1 * 3 + 2] = verp[i1 * 3 + 2];
            d_edge_vec[ie * 12 + i1 * 3] = edge_vec[i1 * 3];
            d_edge_vec[ie * 12 + i1 * 3 + 1] = edge_vec[i1 * 3 + 1];
            d_edge_vec[ie * 12 + i1 * 3 + 2] = edge_vec[i1 * 3 + 2];
            d_edge_uni[ie * 12 + i1 * 3] = edge_uni[i1 * 3];
            d_edge_uni[ie * 12 + i1 * 3 + 1] = edge_uni[i1 * 3 + 1];
            d_edge_uni[ie * 12 + i1 * 3 + 2] = edge_uni[i1 * 3 + 2];
            d_edge_len[ie * 4 + i1] = edge_len[i1];
            d_cosTi[ie * 4 + i1] = cosTi[i1];
            d_sinTi[ie * 4 + i1] = sinTi[i1];
        }
        // debug
        /*
        if (ie == 0)
        {
            printf("cen: %f %f %f\n", cen[0], cen[1], cen[2]);
            printf("darea: %f\n", d_area[ie]);
            printf("nor: %f %f %f\n", nor[0], nor[1], nor[2]);
            printf("tang_1: %f %f %f\n", tang_1[0], tang_1[1], tang_1[2]);
            printf("tang_2: %f %f %f\n", tang_2[0], tang_2[1], tang_2[2]);
            printf("abs nor %f:\n", 0.5f*normf(3, nor));

            for (int i1 = 0; i1 < n_ver; i1++)
            {

                printf("vert: %f %f %f\n", vert[i1 * 3], vert[i1 * 3 + 1], vert[i1 * 3 + 2]);
                printf("edge_vec: %f %f %f\n", edge_vec[i1 * 3], edge_vec[i1 * 3 + 1], edge_vec[i1 * 3 + 2]);
                printf("edge_uni: %f %f %f\n", edge_uni[i1 * 3], edge_uni[i1 * 3 + 1], edge_uni[i1 * 3 + 2]);
                printf("edge_len: %f\n", edge_len[i1]);
                printf("cosTi: %f\n", cosTi[i1]);
                printf("sinTi: %f\n", sinTi[i1]);
            } 
            
            printf("diag: %f\n ", vert[6] - vert[0]);
            printf("diag: %f\n ", vert[7] - vert[1]);
            printf("diag: %f\n ", vert[8] - vert[2]);
            printf("diag: %f\n ", vert[9] - vert[3]);
            printf("diag: %f\n ", vert[10] - vert[4]);
            printf("diag: %f\n ", vert[11] - vert[5]);
        
        }
        */
    }
    
}



    // quad
    // vert = {1x, 1y, 1z, 2x, 2y, 2z, 3x, 3y, 3z, 4x, 4y, 4z}
    //        0   1   2   3   4   5   6   7   8   9  10  11
    // ver_1 = {0 1 2}
    // ver_2 = {3 4 5}
    // ver_3 = {6 7 8}
    // ver_4 = {9 10 11}

    // tria
    // vert = {1x, 1y, 1z, 2x, 2y, 2z, 3x, 3y, 3z}
    //         0   1   2   3   4   5   6   7   8
    // ver_1 = {0 1 2}
    // ver_2 = {3 4 5}
    // ver_3 = {6 7 8}

    __device__ void calc_geo_data_quad(float *vert, float *verp,
                                       float *cen, float *nor, float *area,
                                       float *tang_1, float *tang_2,
                                       float *edge_vec, float *edge_uni, float *edge_len,
                                       float *cosTi, float *sinTi)
{   
    // calculate center of the panel
    int n_ver = 4;
    cen[0] = {0.0f};
    cen[1] = {0.0f};
    cen[2] = {0.0f};

    for (int i1 = 0; i1 < n_ver; i1++)
    {
        cen[0] += vert[i1 * 3];
        cen[1] += vert[i1 * 3 + 1];
        cen[2] += vert[i1 * 3 + 2];
    }

    cen[0] = cen[0] / n_ver;
    cen[1] = cen[1] / n_ver;
    cen[2] = cen[2] / n_ver; 

    // diagonal vector of the panel 
    float diag_1[3] = {0.0f, 0.0f, 0.0f};
    float diag_2[3] = {0.0f, 0.0f, 0.0f};
    
    // calculate normal of the panel
    // this%ver(:,3) - this%ver(:,1)
    diag_1[0] = vert[6] - vert[0]; 
    diag_1[1] = vert[7] - vert[1]; 
    diag_1[2] = vert[8] - vert[2];
    // this%ver(:,4) - this%ver(:,2)
    diag_2[0] = vert[9] - vert[3];
    diag_2[1] = vert[10] - vert[4]; 
    diag_2[2] = vert[11] - vert[5];
    cross(diag_1, diag_2, nor); 

    // area of the panel
    area[0] = 0.5f*normf(3, nor);
    // normalize norm
    float norm_nor = normf(3, nor);
    nor[0] = nor[0]/norm_nor;
    nor[1] = nor[1]/norm_nor;
    nor[2] = nor[2]/norm_nor;

    // local tangent unit vector
    float tanl[3] = {0.0f, 0.0f, 0.0f};

    // this%ver(:,nsides) + this%ver(:,1)
    tanl[0] = 0.5f*(vert[9 ] + vert[0]) - cen[0]; 
    tanl[1] = 0.5f*(vert[10] + vert[1]) - cen[1];
    tanl[2] = 0.5f*(vert[11] + vert[2]) - cen[2];

    float norm_tanl = normf(3, tanl);
    tang_1[0] = tanl[0] / norm_tanl;
    tang_1[1] = tanl[1] / norm_tanl;
    tang_1[2] = tanl[2] / norm_tanl;
    cross(nor, tang_1, tang_2);

    // vector connecting two consecutive vertices
    for (int i1 = 0; i1 < n_ver; i1++)
    {
        int indp1 = next_quad[i1];
        float curr_ver[3] = {vert[i1 * 3], vert[i1 * 3 + 1], vert[i1 * 3 + 2]}; 
        float curr_vec[3] = {0.0f, 0.0f, 0.0f};
        float curr_uni[3] = {0.0f, 0.0f, 0.0f}; 
        float dist[3] = {0.0f, 0.0f, 0.0f};

        curr_vec[0] = vert[indp1 * 3] - vert[i1 * 3];
        curr_vec[1] = vert[indp1 * 3 + 1] - vert[i1 * 3 + 1];
        curr_vec[2] = vert[indp1 * 3 + 2] - vert[i1 * 3 + 2];
        // length of the edge
        edge_len[i1] = normf(3, curr_vec);
        // vector of the edge
        edge_vec[i1 * 3] = curr_vec[0];
        edge_vec[i1 * 3 + 1] = curr_vec[1];
        edge_vec[i1 * 3 + 2] = curr_vec[2];
        // unit vector of the edge
        curr_uni[0] = curr_vec[0] / edge_len[i1];
        curr_uni[1] = curr_vec[1] / edge_len[i1];
        curr_uni[2] = curr_vec[2] / edge_len[i1];
        edge_uni[i1 * 3] = curr_uni[0];
        edge_uni[i1 * 3 + 1] = curr_uni[1];
        edge_uni[i1 * 3 + 2] = curr_uni[2];
        // surface panel own field (only for source)
        dot_product(tang_1, curr_uni, &cosTi[i1]);
        dot_product(tang_2, curr_uni, &sinTi[i1]);
        // project the vertex to the plane
        dist[0] = curr_ver[0] - cen[0];
        dist[1] = curr_ver[1] - cen[1];
        dist[2] = curr_ver[2] - cen[2];
        // projected vertex on mean plane
        float res_dot = 0.0f;
        dot_product(dist, nor, &res_dot);
        verp[i1 * 3]     = curr_ver[0] - nor[0] * res_dot; 
        verp[i1 * 3 + 1] = curr_ver[1] - nor[1] * res_dot;
        verp[i1 * 3 + 2] = curr_ver[2] - nor[2] * res_dot;
    }
}

__device__ void calc_geo_data_tri(float *vert, float *verp,
                                   float *cen, float *nor, float *area,
                                   float *tang_1, float *tang_2,
                                   float *edge_vec, float *edge_uni, float *edge_len,
                                   float *cosTi, float *sinTi)
{

    int n_ver = 3;
    
    for (int i1 = 0; i1 < n_ver; i1++)
    {
        cen[0] += vert[i1 * 3];
        cen[1] += vert[i1 * 3 + 1];
        cen[2] += vert[i1 * 3 + 2];
    }
    
    // calculate center of the panel
    cen[0] = cen[0] / n_ver;
    cen[1] = cen[1] / n_ver;
    cen[2] = cen[2] / n_ver;

    // calculate normal of the panel
    
    float diag_1[3] = {0.0f, 0.0f, 0.0f};
    float diag_2[3] = {0.0f, 0.0f, 0.0f};
    // this%ver(:,3) - this%ver(:,2)
    // diagonal vector of the panel
    diag_1[0] = vert[6] - vert[3];
    diag_1[1] = vert[7] - vert[4];
    diag_1[2] = vert[8] - vert[5];
    // this%ver(:,1) - this%ver(:,2)
    diag_2[0] = vert[0] - vert[3];
    diag_2[1] = vert[1] - vert[4];
    diag_2[2] = vert[2] - vert[5];

    cross(diag_1, diag_2, nor);

    // area of the panel
    area[0] = 0.5f*normf(3, nor);

    // normalize normal vector
    float norm_nor = normf(3, nor);
    nor[0] = nor[0] / norm_nor;
    nor[1] = nor[1] / norm_nor;
    nor[2] = nor[2] / norm_nor;

    // local tangent unit vector
    float tanl[3] = {0.0f, 0.0f, 0.0f};

    tanl[0] = 0.5f * (vert[6] + vert[0]) - cen[0];
    tanl[1] = 0.5f * (vert[7] + vert[1]) - cen[1];
    tanl[2] = 0.5f * (vert[8] + vert[2]) - cen[2];

    float norm_tanl = normf(3, tanl);
    tang_1[0] = tanl[0] / norm_tanl;
    tang_1[1] = tanl[1] / norm_tanl;
    tang_1[2] = tanl[2] / norm_tanl;
    cross(nor, tang_1, tang_2);

    // vector connecting two consecutive vertices
    for (int i1 = 0; i1 < n_ver; i1++)
    {
        int indp1 = next_tri[i1];
        float curr_ver[3] = {vert[i1 * 3], vert[i1 * 3 + 1], vert[i1 * 3 + 2]};
        float curr_vec[3] = {0.0f, 0.0f, 0.0f};
        float curr_uni[3] = {0.0f, 0.0f, 0.0f};
        float dist[3] = {0.0f, 0.0f, 0.0f};

        curr_vec[0] = vert[indp1 * 3] - vert[i1 * 3];
        curr_vec[1] = vert[indp1 * 3 + 1] - vert[i1 * 3 + 1];
        curr_vec[2] = vert[indp1 * 3 + 2] - vert[i1 * 3 + 2];
        // length of the edge
        edge_len[i1] = normf(3, curr_vec);
        // vector of the edge
        edge_vec[i1 * 3] = curr_vec[0];
        edge_vec[i1 * 3 + 1] = curr_vec[1];
        edge_vec[i1 * 3 + 2] = curr_vec[2];
        // unit vector of the edge
        curr_uni[0] = curr_vec[0] / edge_len[i1];
        curr_uni[1] = curr_vec[1] / edge_len[i1];
        curr_uni[2] = curr_vec[2] / edge_len[i1];
        edge_uni[i1 * 3] = curr_uni[0];
        edge_uni[i1 * 3 + 1] = curr_uni[1];
        edge_uni[i1 * 3 + 2] = curr_uni[2];
        // surface panel own field (only for source)
        dot_product(tang_1, curr_uni, &cosTi[i1]);
        dot_product(tang_2, curr_uni, &sinTi[i1]);
        // project the vertex to the plane
        dist[0] = curr_ver[0] - cen[0];
        dist[1] = curr_ver[1] - cen[1];
        dist[2] = curr_ver[2] - cen[2];
        // projected vertex on mean plane
        float res_dot = 0.0f;
        dot_product(dist, nor, &res_dot);
        verp[i1 * 3] = curr_ver[0] - nor[0] * res_dot;
        verp[i1 * 3 + 1] = curr_ver[1] - nor[1] * res_dot;
        verp[i1 * 3 + 2] = curr_ver[2] - nor[2] * res_dot;
    }
}

