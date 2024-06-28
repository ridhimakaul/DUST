#include <iostream>
#include <cuda.h>
#include <math.h>
#include "cuda_math.cuh"
#include "cuda_geo.cuh"
#include "cuda_doublet.cuh"
#include "cuda_source.cuh"
#include "cuda_surfpan.cuh"
#include "cuda_vortlatt.cuh"
#include "cuda_interface.cuh"

__device__ __constant__ float r_cutoff = 0.001f; // add to input (but they nerver change)
__device__ __constant__ float r_Rankine = 0.1f;

__device__ void get_pan_data_j1(float cen_pan[], float vert[], float verp[], float normal[], 
                                float tang_1[], float tang_2[], float edge_vec[], float edge_uni[], 
                                float edge_len[], float sinTi[], float cosTi[], int n_ver[], int j1,
                                float cen_j1[], float vert_j1[], float verp_j1[], float normal_j1[],
                                float tang_1_j1[], float tang_2_j1[], float edge_vec_j1[], float edge_uni_j1[],
                                float edge_len_j1[], float sinTi_j1[], float cosTi_j1[], int n_ver_j1)
{
    //;
    //cen_j1[1] = cen_pan[j1 * 3 + 1];
    //cen_j1[2] = cen_pan[j1 * 3 + 2];

    n_ver_j1 = n_ver[j1];
    for (int i = 0; i< 12; i++)
    {
        vert_j1[i] = vert[j1 * 12 + i];
        verp_j1[i] = verp[j1 * 12 + i];
        edge_vec_j1[i] = edge_vec[j1 * 12 + i];
        edge_uni_j1[i] = edge_uni[j1 * 12 + i];
        if (i < 3)
        {
            cen_j1[0] = cen_pan[j1 * 3 + i];
            normal_j1[i] = normal[j1 * 3 + i];
            tang_1_j1[i] = tang_1[j1 * 3 + i];
            tang_2_j1[i] = tang_2[j1 * 3 + i];
        }
        if (i < 4)
        {
            edge_len_j1[i] = edge_len[j1 * 4 + i];
            sinTi_j1[i] = sinTi[j1 * 4 + i];
            cosTi_j1[i] = cosTi[j1 * 4 + i];
        }
    }
};

__global__ void ker_cuda_build_row_surfpan(int nrows, int ncol_sp, int ncol_vl, int nstatic, int ntot,
                                            int row_start, int row_end, int col_start, int col_end,
                                            int *id_sp, int *id_vl, int *n_ver,
                                            float vert[], float verp[],
                                            float cen_pan[], float area[],
                                            float uvort[], float ub[], float wind[],
                                            float tang_1[], float tang_2[], float normal[],
                                            float edge_vec[], float edge_uni[], float edge_len[],
                                            float sinTi[], float cosTi[],
                                            float b_vec_static[], float b_vec_gpu[], float A_mat_gpu[])
{
    // data init 
    float cen_j1[3] = {0.0f, 0.0f, 0.0f};
    float vert_j1[12] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 
                        0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f}; 
    float verp_j1[12] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 
                        0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
    float normal_j1[3] = {0.0f, 0.0f, 0.0f};
    float tang_1_j1[3] = {0.0f, 0.0f, 0.0f};
    float tang_2_j1[3] = {0.0f, 0.0f, 0.0f};
    float edge_vec_j1[12] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f,
                            0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
    float edge_uni_j1[12] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f,
                            0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
    float edge_len_j1[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    float sinTi_j1[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    float cosTi_j1[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    int n_ver_j1 = 0;
    int col_start_sp = col_start;
    int col_end_sp = col_start + ncol_sp - 1;
    int col_start_vl = col_end_sp;
    int col_end_vl = col_end;

    int row = blockIdx.x * blockDim.x + threadIdx.x;
    // data of id panel 
    if (row < nrows) // row index 
    {   
        int ie = row_start + row; // global row index
        float cen_ie[3] = {cen_pan[ie * 3], cen_pan[ie * 3 + 1], cen_pan[ie * 3 + 2]};
        //float normal_ie[3] = {normal[ie * 3], normal[ie * 3 + 1], normal[ie * 3 + 2]};
        // ** Static Surface panels elements**
        for (int j1 = 0; j1 <  nstatic - 1; j1++) // col index (global)
        {
            float normal_j1[3] = {normal[j1*3], normal[j1*3 + 1], normal[j1*3 + 2]};
            float rel_vel[3] = {0.0f, 0.0f, 0.0f};

            rel_vel[0] = -wind[j1*3] - uvort[j1*3]; 
            rel_vel[1] = -wind[j1*3 + 1] - uvort[j1*3 + 1];
            rel_vel[2] = -wind[j1*3 + 2] - uvort[j1*3 + 2]; 

            float non_penetration = 0.0f;
            dot_product(normal_j1, rel_vel, &non_penetration);
            b_vec_gpu[ie] += non_penetration * b_vec_static[ie * ntot + j1];
        }

        // ** Dynamic Surface panels elements ** [A_pp]
        for (int j1 = col_start_sp; j1 < col_end_sp; j1++) // index of the panel (global)
        {
            // data of id panel            
            get_pan_data_j1(cen_pan,     vert,      verp,         normal, 
                            tang_1,      tang_2,    edge_vec,     edge_uni, 
                            edge_len,    sinTi,     cosTi,        n_ver, j1,
                            cen_j1,      vert_j1,   verp_j1,      normal_j1,
                            tang_1_j1,   tang_2_j1, edge_vec_j1,  edge_uni_j1,
                            edge_len_j1, sinTi_j1,  cosTi_j1,     n_ver_j1);
            float b1 = 0.0f;
            // surface panel 
            cuda_compute_pot_surfpan(n_ver_j1, cen_j1, normal_j1, 
                                    vert_j1, verp_j1, edge_vec_j1, edge_len_j1, 
                                    A_mat_gpu[ie * ntot + j1], b1, cen_ie, ie, j1); 
            float rel_vel[3] = {0.0f, 0.0f, 0.0f};
            float dot_prod = 0.0f;
            rel_vel[0] = ub[j1*3 + 0] -wind[j1*3 + 0] - uvort[j1*3 + 0]; 
            rel_vel[1] = ub[j1*3 + 1] -wind[j1*3 + 1] - uvort[j1*3 + 1];
            rel_vel[2] = ub[j1*3 + 2] -wind[j1*3 + 2] - uvort[j1*3 + 2];

            dot_product(normal_j1, rel_vel, &dot_prod);
            b_vec_gpu[ie] += b1 * dot_prod; 

        } 

        // ** Dynamic Surface panels elements ** [A_pv]
        for (int j1 = col_start_vl; j1 < col_end_vl; j1++) // index of the vortex lattice (global)  
        {
            // data of id panel            
            get_pan_data_j1(cen_pan,     vert,      verp,         normal, 
                            tang_1,      tang_2,    edge_vec,     edge_uni, 
                            edge_len,    sinTi,     cosTi,        n_ver, j1,
                            cen_j1,      vert_j1,   verp_j1,      normal_j1,
                            tang_1_j1,   tang_2_j1, edge_vec_j1,  edge_uni_j1,
                            edge_len_j1, sinTi_j1,  cosTi_j1,     n_ver_j1);
            float b1 = 0.0f;

            // vortex lattice panel
            cuda_compute_pot_vortlatt(n_ver_j1, cen_j1, normal_j1, 
                                    vert_j1, verp_j1, edge_vec_j1, edge_len_j1, 
                                    A_mat_gpu[ie * ntot + j1], b1, cen_ie, ie, j1); 
            float rel_vel[3] = {0.0f, 0.0f, 0.0f};
            float dot_prod = 0.0f;
            rel_vel[0] = ub[j1*3 + 0] -wind[j1*3 + 0] - uvort[j1*3 + 0]; 
            rel_vel[1] = ub[j1*3 + 1] -wind[j1*3 + 1] - uvort[j1*3 + 1];
            rel_vel[2] = ub[j1*3 + 2] -wind[j1*3 + 2] - uvort[j1*3 + 2];

            dot_product(normal_j1, rel_vel, &dot_prod);
            b_vec_gpu[ie] += b1 * dot_prod; 

        } 

    }
};

__global__ void ker_cuda_build_row_vortlatt(int nrows, int ncol_sp, int ncol_vl, int nstatic, int ntot, 
                                            int row_start, int row_end, int col_start, int col_end,
                                            int *id_sp, int *id_vl, int *n_ver,
                                            float vert[], float verp[],
                                            float cen_pan[], float area[],
                                            float uvort[], float ub[], float wind[],
                                            float tang_1[], float tang_2[], float normal[],
                                            float edge_vec[], float edge_uni[], float edge_len[],
                                            float sinTi[], float cosTi[],
                                            float b_vec_static[], float b_vec_gpu[], float A_mat_gpu[])
{
    // data init 
    float cen_j1[3] = {0.0f, 0.0f, 0.0f};
    float vert_j1[12] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 
                        0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f}; 
    float verp_j1[12] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 
                        0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
    float normal_j1[3] = {0.0f, 0.0f, 0.0f};
    float tang_1_j1[3] = {0.0f, 0.0f, 0.0f};
    float tang_2_j1[3] = {0.0f, 0.0f, 0.0f};
    float edge_vec_j1[12] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f,
                            0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
    float edge_uni_j1[12] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f,
                            0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
    float edge_len_j1[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    float sinTi_j1[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    float cosTi_j1[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    int n_ver_j1 = 0; 
    float non_penetration = 0.0f;
    int col_start_sp = col_start;
    int col_end_sp = col_start + ncol_sp - 1;  
    int col_start_vl = col_end_sp;
    int col_end_vl = col_end; 
    
    int row = blockIdx.x * blockDim.x + threadIdx.x;
    
    // data of id panel 
    
    if (row < nrows)
    {
        int ie = row_start + row; // global row index 
        float cen_ie[3] = {cen_pan[ie * 3], cen_pan[ie * 3 + 1], cen_pan[ie * 3 + 2]};
        float normal_ie[3] = {normal[ie * 3], normal[ie * 3 + 1], normal[ie * 3 + 2]}; 

        // ** Static Surface panels elements**
        for (int j1 = 0; j1 < nstatic - 1; j1++) 
        {
            float normal_j1[3] = {normal[j1*3], normal[j1*3 + 1], normal[j1*3 + 2]};
            float rel_vel[3] = {0.0f, 0.0f, 0.0f};

            rel_vel[0] = -wind[j1*3] - uvort[j1*3]; 
            rel_vel[1] = -wind[j1*3 + 1] - uvort[j1*3 + 1];
            rel_vel[2] = -wind[j1*3 + 2] - uvort[j1*3 + 2]; 

            dot_product(normal_j1, rel_vel, &non_penetration);
            b_vec_gpu[ie] += non_penetration * b_vec_static[ie * ntot + j1];
        }

        // ** Dynamic Vortex lattice elements ** [Avp]
        for (int j1 = col_start_sp; j1 < col_end_sp; j1++)
        {
            // data of id panel
            get_pan_data_j1(cen_pan,     vert,      verp,         normal, 
                            tang_1,      tang_2,    edge_vec,     edge_uni, 
                            edge_len,    sinTi,     cosTi,        n_ver, j1,
                            cen_j1,      vert_j1,   verp_j1,      normal_j1,
                            tang_1_j1,   tang_2_j1, edge_vec_j1,  edge_uni_j1,
                            edge_len_j1, sinTi_j1,  cosTi_j1,     n_ver_j1);
            float b1 = 0.0f;
            // surface panel
            cuda_compute_psi_surfpan(n_ver_j1, cen_j1, normal_j1, tang_1_j1, tang_2_j1,
                                    edge_uni_j1, vert_j1, verp_j1, edge_vec_j1, edge_len_j1,
                                    r_cutoff, r_Rankine, cosTi_j1, sinTi_j1,
                                    A_mat_gpu[ie * ntot + j1], b1, cen_ie, normal_ie, ie, j1);

            float rel_vel[3] = {0.0f, 0.0f, 0.0f};
            if (ie == j1) 
            {
                rel_vel[0] = ub[ie*3 + 0] -wind[j1*3 + 0] - uvort[j1*3 + 0]; 
                rel_vel[1] = ub[ie*3 + 1] -wind[j1*3 + 1] - uvort[j1*3 + 1];
                rel_vel[2] = ub[ie*3 + 2] -wind[j1*3 + 2] - uvort[j1*3 + 2];

                dot_product(normal_ie, rel_vel, &non_penetration);
                b_vec_gpu[row] += b1 * non_penetration;
            }
            else
            {
                rel_vel[0] = ub[j1*3 + 0] -wind[j1*3 + 0] - uvort[j1*3 + 0]; 
                rel_vel[1] = ub[j1*3 + 1] -wind[j1*3 + 1] - uvort[j1*3 + 1];
                rel_vel[2] = ub[j1*3 + 2] -wind[j1*3 + 2] - uvort[j1*3 + 2];

                dot_product(normal_j1, rel_vel, &non_penetration);
                b_vec_gpu[row] += b1 * non_penetration;
            }
        }
        // ** Dynamic Vortex lattice elements ** [Avv] 
        for (int j1 = col_start_vl; j1 < col_end_vl; j1++)
        {
            // data of id panel
            get_pan_data_j1(cen_pan,     vert,      verp,         normal, 
                            tang_1,      tang_2,    edge_vec,     edge_uni, 
                            edge_len,    sinTi,     cosTi,        n_ver, j1,
                            cen_j1,      vert_j1,   verp_j1,      normal_j1,
                            tang_1_j1,   tang_2_j1, edge_vec_j1,  edge_uni_j1,
                            edge_len_j1, sinTi_j1,  cosTi_j1,     n_ver_j1);
            float b1 = 0.0f;
            // surface panel
            cuda_compute_psi_vortlatt(n_ver_j1, cen_j1, normal_j1, tang_1_j1, tang_2_j1,
                                    edge_uni_j1, cen_ie, normal_ie, vert_j1, verp_j1, edge_vec_j1,
                                    edge_len_j1, r_cutoff, r_Rankine, cosTi_j1, sinTi_j1,
                                    A_mat_gpu[ie * ntot + j1], b1, ie, j1);

            float rel_vel[3] = {0.0f, 0.0f, 0.0f};
            
            if (ie == j1) 
            {
                rel_vel[0] = ub[ie*3 + 0] -wind[j1*3 + 0] - uvort[j1*3 + 0]; 
                rel_vel[1] = ub[ie*3 + 1] -wind[j1*3 + 1] - uvort[j1*3 + 1];
                rel_vel[2] = ub[ie*3 + 2] -wind[j1*3 + 2] - uvort[j1*3 + 2];

                dot_product(normal_ie, rel_vel, &non_penetration);
                b_vec_gpu[ie] += b1 * non_penetration;
            }
            else
            {
                rel_vel[0] = ub[j1*3 + 0] -wind[j1*3 + 0] - uvort[j1*3 + 0]; 
                rel_vel[1] = ub[j1*3 + 1] -wind[j1*3 + 1] - uvort[j1*3 + 1];
                rel_vel[2] = ub[j1*3 + 2] -wind[j1*3 + 2] - uvort[j1*3 + 2];

                dot_product(normal_j1, rel_vel, &non_penetration);
                b_vec_gpu[ie] += b1 * non_penetration;
            }
        }
    }
};






/*
__global__ void ker_cuda_build_row(int ntot, 
                                    int *id_sp, int *id_vl,
                                    float vert[], float verp[],
                                    float cen_pan[], float area[],
                                    float uvort[], float ub[], float wind[],
                                    float tang_1[], float tang_2[], float normal[],
                                    float edge_vec[], float edge_uni[], float edge_len[],
                                    float sinTi[], float cosTi[],
                                    float b_vec_static[], float b_vec_gpu[], float A_mat_gpu[]) 
{

    // ** Static Surface panels elements** 
    for (int i = 0; i < nst_sp; i++) 
    {   
        int id = id_sp[i]-1;
        b_vec_gpu[id] = 0.0f;
    
        //  ** Static part inside the row ** (Checked consistency with cpu)
        for (int j = 0; j < nst; j++)
        {
            float sum_result[1] = {0.0f};
            float normal_pan[3] = {normal[(j) * 3 + 0], 
                                normal[(j) * 3 + 1], 
                                normal[(j) * 3 + 2]};

            float wind_uvort_pan[3]  = {-wind[(j)*3 + 0]-uvort[(j)*3 + 0], 
                                        -wind[(j)*3 + 1]-uvort[(j)*3 + 1], 
                                        -wind[(j)*3 + 2]-uvort[(j)*3 + 2]};

            dot_product(normal_pan, wind_uvort_pan, sum_result); // ** Scalar product **

            b_vec_gpu[id] =  b_vec_gpu[id] + b_vec_static[ (id) * ntot + j ] * sum_result[0];
        }

        ///  ** Moving part inside the row ** 
        for (int j = nst; j < ntot; j++)
        {
            float dou = 0.0f;
            if (id != j) 
            {
            //  cuda_potential_calc_doublet(n_ver, cen, nor, pos, 
            //                                ver, edge_vec, dou);                                          
            } 
            else 
            {
                dou = -2.0 * M_PI;
            }

            A_mat_gpu[id*3 + j] = -dou;

            float sou = 0.0f;
            cuda_potential_calc_sou(n_ver, cen, nor, edge_len,  
                                        pos, ver, verp, 
                                        edge_vec, dou, sou)
            float b1 =  sou;

            float sum_result[1] = {0.0f};
            float normal_pan[3] = {normal[(j-1)*3 + 0], 
                                    normal[(j-1)*3 + 1], normal[(j-1)*3 + 2]};
            float ub_wind_uvort_pan[3] = {ub[(j-1)*3 + 0]-wind[(j-1)*3 + 0]-uvort[(j-1)*3 + 0], 
                                        ub[(j-1)*3 + 0]-wind[(j-1)*3 + 1]-uvort[(j-1)*3 + 1], 
                                        ub[(j-1)*3 + 0]-wind[(j-1)*3 + 2]-uvort[(j-1)*3 + 2]};

            prod_sum(normal_pan,(ub_wind_uvort_pan), sum_result);
            
            b_vec_gpu[id] = b_vec_gpu[id] + b1 * sum_result[0] ;

        }

    }

    // ** Static Vortex Lattice elements ** 
    for (int i = 0; i < (nst-nst_sp); i++) 
    {   
        int id = idvortlatt[i]-1;
        b_vec_gpu[id] = 0.0f;
        
        // Static part inside the loop (Checked consistency with cpu)
        for (int j = 0; j < nst; j++)
        {
            float sum_result[1] = {0.0f};
            float normal_pan[3] = {normal[(j)*3 + 0], 
                                normal[(j)*3 + 1], 
                                normal[(j)*3 + 2]};
            float wind_uvort_pan[3]  =   {-wind[(j)*3 + 0]-uvort[(j)*3 + 0], 
                                        -wind[(j)*3 + 1]-uvort[(j)*3 + 1], 
                                        -wind[(j)*3 + 2]-uvort[(j)*3 + 2]};

            prod_sum(normal_pan, wind_uvort_pan, sum_result);

            b_vec_gpu[id] =  b_vec_gpu[id] + b_vec_static[ (id) * ntot + j ] * sum_result[0];
        }

        // Moving part inside the loop
    }

    // ** Dynamic Surface panels elements ** 
    for (int i = 0; i < (size_sp-nst_sp); i++) 
    {   
        // ** the same of the upper but substituting nst with "1" **
    }

    // ** Dynamic Vortex Lattice elements ** 
    for (int i = 0; i < (ntot-nst-(size_sp-nst_sp)); i++) 
    {   
        // ** the same of the upper but substituting nst with "1" **
    }
}
*/

void cuda_build_row(int nstatic_sp, int nstatic_vl, int ndynamic_sp, int ndynamic_vl,
                    int n_ver[], int id_sp[], int id_vl[],
                    float vert[],
                    float uvort[], float ub[], float wind[],
                    float *A_mat, float *b_vec, float *b_vec_static)
{
    int   *d_id_sp, *d_id_vl, *d_n_ver; 
    float *d_vert;  
    float *d_uvort, *d_ub, *d_wind;
    float *d_A_mat_gpu, *d_b_vec_gpu, *d_b_vec_static;

    float *d_verp, *d_cen_pan, *d_area;
    float *d_tang_1, *d_tang_2, *d_normal;
    float *d_edge_vec, *d_edge_len, *d_edge_uni;
    float *d_sinTi, *d_cosTi;
    
    int size_sp = nstatic_sp + ndynamic_sp;
    int size_vl = nstatic_vl + ndynamic_vl;
    int ntot = size_sp + size_vl;
    int nstatic = nstatic_sp + nstatic_vl;
    cudaError_t cudaStatus; 
    //allocate memory on the device (GPU)
    cudaMalloc(&d_id_sp,                  sizeof(int) * 1 * size_sp);
    cudaMalloc(&d_id_vl,                  sizeof(int) * 1 * size_vl);
    cudaMalloc(&d_n_ver,                  sizeof(int) * 1 * ntot);
    cudaMalloc(&d_vert,                   sizeof(float) * 12 * ntot);
    
    cudaMalloc(&d_ub,                     sizeof(float) * 3 * ntot);
    cudaMalloc(&d_wind,                   sizeof(float) * 3 * ntot);
    cudaMalloc(&d_uvort,                  sizeof(float) * 3 * ntot);

    cudaMalloc(&d_b_vec_gpu,              sizeof(float) * 1 * ntot);
    cudaMalloc(&d_A_mat_gpu,              sizeof(float) * ntot * ntot);
    cudaMalloc(&d_b_vec_static,           sizeof(float) * ntot * ntot);

    // allocate output of build geo 
    cudaMalloc(&d_verp,                   sizeof(float) * 12 * ntot);
    cudaMalloc(&d_normal,                 sizeof(float) * 3 * ntot);
    cudaMalloc(&d_cen_pan,                sizeof(float) * 3 * ntot);
    cudaMalloc(&d_area,                   sizeof(float) * 1 * ntot);
    cudaMalloc(&d_tang_1,                 sizeof(float) * 3 * ntot);
    cudaMalloc(&d_tang_2,                 sizeof(float) * 3 * ntot);
    cudaMalloc(&d_edge_vec,               sizeof(float) * 12 * ntot);
    cudaMalloc(&d_edge_uni,               sizeof(float) * 12 * ntot); 
    cudaMalloc(&d_edge_len,               sizeof(float) * 4 * ntot);
    cudaMalloc(&d_sinTi,                  sizeof(float) * ntot);
    cudaMalloc(&d_cosTi,                  sizeof(float) * ntot);

    // Copy the data from the host to the device (input)
    cudaMemcpy(d_id_sp,      id_sp,       sizeof(int) * size_sp,  cudaMemcpyHostToDevice);
    cudaMemcpy(d_id_vl,      id_vl,       sizeof(int) * size_vl,  cudaMemcpyHostToDevice);
    cudaMemcpy(d_n_ver,      n_ver,       sizeof(int) * ntot,  cudaMemcpyHostToDevice);
    cudaMemcpy(d_vert,       vert,        sizeof(float) * 12 * ntot,  cudaMemcpyHostToDevice);

    cudaMemcpy(d_b_vec_static, b_vec_static, sizeof(float) * ntot * ntot,  cudaMemcpyHostToDevice);
    cudaMemcpy(d_uvort,        uvort,        sizeof(float) * 3 * ntot,  cudaMemcpyHostToDevice);
    cudaMemcpy(d_ub,           ub,           sizeof(float) * 3 * ntot,  cudaMemcpyHostToDevice);
    cudaMemcpy(d_wind,         wind,         sizeof(float) * 3 * ntot,  cudaMemcpyHostToDevice);

    // Define the number of threads and blocks
    int threadsPerBlock = 256;
    int max_size = ntot; 
    int blocksPerGrid = (max_size + threadsPerBlock - 1) / threadsPerBlock;
    // call the kernel to build the geometry
    cudaStatus = cudaGetLastError();
    if (cudaStatus != cudaSuccess)
    {
        fprintf(stderr, "1---kernel launch failed: %s\n", cudaGetErrorString(cudaStatus));
    }

    ker_cuda_build_geo<<<blocksPerGrid, threadsPerBlock>>>(ntot, d_n_ver, d_vert, d_verp, 
                                                            d_cen_pan, d_area, 
                                                            d_tang_1, d_tang_2, d_normal, 
                                                            d_edge_vec, d_edge_uni, d_edge_len, 
                                                            d_sinTi, d_cosTi);
    
    // Call the kernel

    // Idea: split matrix in four submatrices :[ [A_pp, A_pv]    | [A_pp, A_pv]     ] = [b]_s
    //                                         [ [A_vp, A_vv]_ss | [A_vp, A_vv]_sd  ] = [b]_s 
    //                                         [ [A_pp, A_pv]    | [A_pp, A_pv]     ] = [b]_d
    //                                         [ [A_vp, A_vv]_ds | [A_vp, A_vv ]_dd ] = [b]_d
    // the first block is the influece of the static panels on the static panels (it is computed once in CPU) 
    // the second block is the influece of the static panels on the dynamic panels  (rows 1:nst, cols nst+1:ntot)
    // the third block is the influece of the dynamic panels on the static panels   (rows nst+1:ntot, cols 1:nst)
    // the fourth block is the influece of the dynamic panels on the dynamic panels (rows nst+1:ntot, cols nst+1:ntot)

    // compute static panels rows: nstatic_panels [A_pp Apv]_sd
    // int row_start = 0;
    // int row_end = nstatic_sp - 1;
    // int col_start = nstatic_sp;
    // int col_end = ntot - 1;
    // Define the number of threads and blocks
    threadsPerBlock = 256;
    max_size = nstatic_sp;
    blocksPerGrid = (max_size + threadsPerBlock - 1) / threadsPerBlock; 
    ker_cuda_build_row_surfpan<<<blocksPerGrid, threadsPerBlock>>>(nstatic_sp, ndynamic_sp, ndynamic_vl, nstatic, ntot,
                                                                    0, nstatic_sp - 1, nstatic, ntot - 1,
                                                                    id_sp, id_vl, n_ver,
                                                                    d_vert, d_verp,
                                                                    d_cen_pan, d_area,
                                                                    uvort, ub, wind,
                                                                    d_tang_1, d_tang_2, d_normal,
                                                                    d_edge_vec, d_edge_uni, d_edge_len,
                                                                    d_sinTi, d_cosTi,
                                                                    b_vec_static, d_b_vec_gpu, d_A_mat_gpu);
    cudaDeviceSynchronize();
    // compute static vortex lattice rows: nstatic_vortlatt [A_vp Avv]_sd
    // int row_start = nstatic_sp;
    // int row_end = nstatic - 1;
    // int col_start = nstatic;
    // int col_end = ntot;
    threadsPerBlock = 256;
    max_size = nstatic_vl;
    blocksPerGrid = (max_size + threadsPerBlock - 1) / threadsPerBlock;
    ker_cuda_build_row_vortlatt<<<blocksPerGrid, threadsPerBlock>>>(nstatic_vl, ndynamic_sp, ndynamic_vl, nstatic, ntot,
                                                                    nstatic_sp, nstatic - 1, nstatic, ntot - 1,
                                                                    id_sp, id_vl, n_ver,
                                                                    d_vert, d_verp,
                                                                    d_cen_pan, d_area,
                                                                    uvort, ub, wind,
                                                                    d_tang_1, d_tang_2, d_normal,
                                                                    d_edge_vec, d_edge_uni, d_edge_len,
                                                                    d_sinTi, d_cosTi,
                                                                    b_vec_static, d_b_vec_gpu, d_A_mat_gpu);
    cudaDeviceSynchronize();
    // compute dynamic panels rows: ndynamic_panels [App Apv]_ds
    // int row_start = nstatic;
    // int row_end = nstatic + ndynamic_sp - 1;
    // int col_start = 0;
    // int col_end = nstatic - 1;
    threadsPerBlock = 256;
    max_size = ndynamic_sp;
    blocksPerGrid = (max_size + threadsPerBlock - 1) / threadsPerBlock;
    ker_cuda_build_row_surfpan<<<blocksPerGrid, threadsPerBlock>>>(ndynamic_sp, nstatic_sp, nstatic_vl, nstatic, ntot,
                                                                    nstatic, nstatic + ndynamic_sp - 1, 0, nstatic - 1,
                                                                    id_sp, id_vl, n_ver,
                                                                    d_vert, d_verp,
                                                                    d_cen_pan, d_area,
                                                                    uvort, ub, wind,
                                                                    d_tang_1, d_tang_2, d_normal,
                                                                    d_edge_vec, d_edge_uni, d_edge_len,
                                                                    d_sinTi, d_cosTi,
                                                                    b_vec_static, d_b_vec_gpu, d_A_mat_gpu);
    cudaDeviceSynchronize();
    // compute dynamic vortex lattice rows: ndynamic_vortlatt [Avp Avv]_ds
    // int row_start = nstatic;
    // int row_end = nstatic + ndynamic_sp - 1;
    // int col_start = nstatic;
    // int col_end = ntot;
    threadsPerBlock = 256;
    max_size = ndynamic_vl;
    blocksPerGrid = (max_size + threadsPerBlock - 1) / threadsPerBlock;
    ker_cuda_build_row_vortlatt<<<blocksPerGrid, threadsPerBlock>>>(ndynamic_vl, nstatic_sp, nstatic_vl, nstatic, ntot,
                                                                    nstatic + ndynamic_sp, ntot - 1, 0, nstatic - 1,
                                                                    id_sp, id_vl, n_ver,
                                                                    d_vert, d_verp,
                                                                    d_cen_pan, d_area,
                                                                    uvort, ub, wind,
                                                                    d_tang_1, d_tang_2, d_normal,
                                                                    d_edge_vec, d_edge_uni, d_edge_len,
                                                                    d_sinTi, d_cosTi,
                                                                    b_vec_static, d_b_vec_gpu, d_A_mat_gpu);
    cudaDeviceSynchronize();
    // compute dynamic panels rows: ndynamic_panels [App Apv]_dd
    // int row_start = nstatic;
    // int row_end = nstatic + ndynamic_sp - 1;
    // int col_start = nstatic;
    // int col_end = ntot;
    threadsPerBlock = 256;
    max_size = ndynamic_sp;
    blocksPerGrid = (max_size + threadsPerBlock - 1) / threadsPerBlock;
    ker_cuda_build_row_surfpan<<<blocksPerGrid, threadsPerBlock>>>(ndynamic_sp, ndynamic_sp, ndynamic_vl, nstatic, ntot,
                                                                    nstatic, nstatic + ndynamic_sp - 1, nstatic, ntot - 1,
                                                                    id_sp, id_vl, n_ver,
                                                                    d_vert, d_verp,
                                                                    d_cen_pan, d_area,
                                                                    uvort, ub, wind,
                                                                    d_tang_1, d_tang_2, d_normal,
                                                                    d_edge_vec, d_edge_uni, d_edge_len,
                                                                    d_sinTi, d_cosTi,
                                                                    b_vec_static, d_b_vec_gpu, d_A_mat_gpu);
    cudaDeviceSynchronize();
    // compute dynamic vortex lattice rows: ndynamic_vortlatt [Avp Avv]_dd
    // int row_start = nstatic;
    // int row_end = ntot - 1;
    // int col_start = nstatic;
    // int col_end = ntot - 1;
    threadsPerBlock = 256;
    max_size = ndynamic_vl;
    blocksPerGrid = (max_size + threadsPerBlock - 1) / threadsPerBlock;
    ker_cuda_build_row_vortlatt<<<blocksPerGrid, threadsPerBlock>>>(ndynamic_vl, ndynamic_sp, ndynamic_vl, nstatic, ntot,
                                                                    nstatic + ndynamic_sp, ntot - 1, nstatic, ntot - 1,
                                                                    id_sp, id_vl, n_ver,
                                                                    d_vert, d_verp,
                                                                    d_cen_pan, d_area,
                                                                    uvort, ub, wind,
                                                                    d_tang_1, d_tang_2, d_normal,
                                                                    d_edge_vec, d_edge_uni, d_edge_len,
                                                                    d_sinTi, d_cosTi,
                                                                    b_vec_static, d_b_vec_gpu, d_A_mat_gpu);
    cudaDeviceSynchronize();
    // Copy the result back to the host (CPU)
    cudaMemcpy(A_mat, d_A_mat_gpu,           sizeof(float) * ntot * ntot, cudaMemcpyDeviceToHost);
    cudaMemcpy(b_vec, d_b_vec_gpu,           sizeof(float) * ntot,        cudaMemcpyDeviceToHost);
    //printf("A_mat[0] = %f\n", A_mat[0]); 
    // Cleanup memory              
    cudaFree(d_cen_pan);              
    cudaFree(d_id_sp); 
    cudaFree(d_id_vl);           
    cudaFree(d_b_vec_static);        
    cudaFree(d_normal);                
    cudaFree(d_uvort);        
    cudaFree(d_edge_len);  
    cudaFree(d_area);  
    cudaFree(d_n_ver);  
    cudaFree(d_verp);  
    cudaFree(d_tang_1);
    cudaFree(d_tang_2);  
    cudaFree(d_edge_uni);  
    cudaFree(d_sinTi);  
    cudaFree(d_cosTi);            
    cudaFree(d_wind);                
    cudaFree(d_b_vec_gpu);           
    cudaFree(d_A_mat_gpu);            
}
