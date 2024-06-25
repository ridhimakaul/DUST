#include <iostream>
#include <cuda.h>
#include <math.h>
#include "cuda_math.cuh"
#include "cuda_doublet.cuh"
#include "cuda_interface.cuh"

__global__ void ker_cuda_build_row(float *sp_cen, float *vl_cen, int *idsurfpan, int *idvortlatt,
                                   float *b_vec_static, float *normal,
                                   float *uvort, float *edge_len, float *area,
                                   float *n_ver, float *verp, float *tang,
                                   float *edge_uni, float *sinTi, float *cosTi,
                                   float *bernoulli_source_id, float *bernoulli_source,
                                   float *ub, float *wind,
                                    int ntot, int nst, int nst_sp, int size_sp,
                                   float *b_vec_gpu, float *A_mat_gpu)
{

    // ** Static Surface panels elements** 
    for (int i = 0; i < nst_sp; i++) 
    {   
        int id = idsurfpan[i]-1;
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

            prod_sum(normal_pan, wind_uvort_pan, sum_result);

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

            A_mat_gpu[(id)*3 + j] = -dou;

            float sou = 0.0f;
            // cuda_potential_calc_sou(n_ver, cen, nor, edge_len,  
            //                            pos, ver, verp, 
            //                            edge_vec, dou, sou)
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


void cuda_build_row(float sp_cen[], float vl_cen[], int idsurfpan[], int idvortlatt[],
                    float b_vec_static[], float normal[], 
                    float uvort[], float  edge_len[], float  area[],
                    float n_ver[], float verp[], float tang[],
                    float edge_uni[], float sinTi[], float cosTi[], 
                    float bernoulli_source_id[], float bernoulli_source[], 
                    float ub[], float wind[], 
                    int ntot, int nst, int nst_sp, int size_sp, 
                    float* b_vec, float* A_mat)
{
                
    float *d_sp_cen, *d_vl_cen, *d_b_vec_static, *d_normal;
    float *d_uvort, *d_edge_len, *d_area, *d_n_ver, *d_verp, *d_tang, *d_edge_uni, *d_sinTi, *d_cosTi;
    float *d_bernoulli_source_id, *d_bernoulli_source, *d_ub, *d_wind;
    float *d_b_vec_gpu, *d_A_mat_gpu;
    int   *d_idsurfpan, *d_idvortlatt;

    //allocate memory on the device (GPU)
    cudaMalloc(&d_sp_cen,                 sizeof(float) * 3 * size_sp);
    cudaMalloc(&d_vl_cen,                 sizeof(float) * 3 * (ntot-size_sp));
    cudaMalloc(&d_idsurfpan,              sizeof(float) * size_sp);
    cudaMalloc(&d_idvortlatt,             sizeof(float) * (ntot-size_sp));
    cudaMalloc(&d_b_vec_static,           sizeof(float) * ntot * ntot);
    cudaMalloc(&d_normal,                 sizeof(float) * 3 * ntot);
    cudaMalloc(&d_uvort,                  sizeof(float) * 3 * ntot);
    cudaMalloc(&d_edge_len,               sizeof(float) * 4 * ntot);
    cudaMalloc(&d_area,                   sizeof(float) * ntot);
    cudaMalloc(&d_n_ver,                  sizeof(float) * ntot);
    cudaMalloc(&d_verp,                   sizeof(float) * 12 * ntot);
    cudaMalloc(&d_tang,                   sizeof(float) * 6 * ntot);
    cudaMalloc(&d_edge_uni,               sizeof(float) * 12 * ntot);
    cudaMalloc(&d_sinTi,                  sizeof(float) * ntot);
    cudaMalloc(&d_cosTi,                  sizeof(float) * ntot);
    cudaMalloc(&d_bernoulli_source_id,    sizeof(float) * size_sp);
    cudaMalloc(&d_bernoulli_source,       sizeof(float) * size_sp);
    cudaMalloc(&d_ub,                     sizeof(float) * 3 * ntot);
    cudaMalloc(&d_wind,                   sizeof(float) * 3 * ntot);
    cudaMalloc(&d_b_vec_gpu,              sizeof(float) * ntot);
    cudaMalloc(&d_A_mat_gpu,              sizeof(float) * ntot * ntot);

    // Copy the data from the host to the device (input)
    cudaMemcpy(d_sp_cen,               sp_cen,               sizeof(float) * 3 * size_sp,  cudaMemcpyHostToDevice);
    cudaMemcpy(d_vl_cen,               vl_cen,               sizeof(float) * 3 * (ntot-size_sp),  cudaMemcpyHostToDevice);
    cudaMemcpy(d_idsurfpan,            idsurfpan,            sizeof(float) * size_sp,  cudaMemcpyHostToDevice);
    cudaMemcpy(d_idvortlatt,           idvortlatt,           sizeof(float) * (ntot-size_sp),  cudaMemcpyHostToDevice);
    cudaMemcpy(d_b_vec_static,         b_vec_static,         sizeof(float) * ntot * ntot,  cudaMemcpyHostToDevice);
    cudaMemcpy(d_normal,               normal,               sizeof(float) * 3 * ntot,  cudaMemcpyHostToDevice);
    cudaMemcpy(d_uvort,                uvort,                sizeof(float) * 3 * ntot,  cudaMemcpyHostToDevice);
    cudaMemcpy(d_edge_len,             edge_len,             sizeof(float) * 4 * ntot,  cudaMemcpyHostToDevice);
    cudaMemcpy(d_area,                 area,                 sizeof(float) * ntot,  cudaMemcpyHostToDevice);
    cudaMemcpy(d_n_ver,                n_ver,                sizeof(float) * ntot,  cudaMemcpyHostToDevice);
    cudaMemcpy(d_verp,                 verp,                 sizeof(float) * 12 * ntot,  cudaMemcpyHostToDevice);
    cudaMemcpy(d_tang,                 tang,                 sizeof(float) * 6 * ntot,  cudaMemcpyHostToDevice);
    cudaMemcpy(d_edge_uni,             edge_uni,             sizeof(float) * 12 * ntot,  cudaMemcpyHostToDevice);
    cudaMemcpy(d_sinTi,                sinTi,                sizeof(float) * ntot,  cudaMemcpyHostToDevice);
    cudaMemcpy(d_cosTi,                cosTi,                sizeof(float) * ntot,  cudaMemcpyHostToDevice);
    cudaMemcpy(d_bernoulli_source_id,  bernoulli_source_id,  sizeof(float) * size_sp,  cudaMemcpyHostToDevice);
    cudaMemcpy(d_bernoulli_source,     bernoulli_source,     sizeof(float) * size_sp,  cudaMemcpyHostToDevice);
    cudaMemcpy(d_ub,                   ub,                   sizeof(float) * 3 * ntot,  cudaMemcpyHostToDevice);
    cudaMemcpy(d_wind,                 wind,                 sizeof(float) * 3 * ntot,  cudaMemcpyHostToDevice);
    cudaMemcpy(d_b_vec_gpu,            d_b_vec_gpu,          sizeof(float) * ntot,  cudaMemcpyHostToDevice);
    cudaMemcpy(d_A_mat_gpu,            d_A_mat_gpu,          sizeof(float) * ntot * ntot,  cudaMemcpyHostToDevice);
    
    // Define the number of threads and blocks
    int threadsPerBlock = 256;
    int max_size = ntot; 
    int blocksPerGrid = (max_size + threadsPerBlock - 1) / threadsPerBlock;
    
    // Call the kernel
    ker_cuda_build_row<<<blocksPerGrid, threadsPerBlock>>>(d_sp_cen, d_vl_cen, d_idsurfpan, d_idvortlatt, 
                                                            d_b_vec_static, d_normal, d_uvort, d_edge_len, 
                                                            d_area, d_n_ver, d_verp, d_tang, d_edge_uni,  
                                                            d_sinTi, d_cosTi, d_bernoulli_source_id, d_bernoulli_source, 
                                                            d_ub, d_wind, ntot, nst, nst_sp, size_sp, d_b_vec_gpu, d_A_mat_gpu);

    // Copy the result back to the host (CPU)
    cudaMemcpy(A_mat, d_A_mat_gpu,           sizeof(float) * ntot * ntot, cudaMemcpyDeviceToHost);
    cudaMemcpy(b_vec, d_b_vec_gpu,           sizeof(float) * ntot,        cudaMemcpyDeviceToHost);

    // Cleanup memory
    cudaFree(d_sp_cen);              
    cudaFree(d_vl_cen);              
    cudaFree(d_idsurfpan); 
    cudaFree(d_idvortlatt);           
    cudaFree(d_b_vec_static);        
    cudaFree(d_normal);                
    cudaFree(d_uvort);        
    cudaFree(d_edge_len);  
    cudaFree(d_area);  
    cudaFree(d_n_ver);  
    cudaFree(d_verp);  
    cudaFree(d_tang);  
    cudaFree(d_edge_uni);  
    cudaFree(d_sinTi);  
    cudaFree(d_cosTi);         
    cudaFree(d_bernoulli_source_id); 
    cudaFree(d_bernoulli_source);    
    cudaFree(d_wind);                
    cudaFree(d_b_vec_gpu);           
    cudaFree(d_A_mat_gpu);           
}
