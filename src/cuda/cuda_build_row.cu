#include <iostream>
#include <cuda.h>
#include <math.h>


extern "C" 
{
    void cuda_build_row(float sp_cen[], float vl_cen[], int idsurfpan[], int idvortlatt[],
                       float b_vec_static[], float norm[], 
                       float uvort[], float  edge_len[], float  area[],
                       float n_ver[], float verp[], float tang[],
                       float edge_uni[], float sinTi[], float cosTi[], 
                       float bernoulli_source_id[], float bernoulli_source[], 
                       float ub[], float wind[], 
                       int ntot, int nst, int nst_sp, int size_sp, 
                       float* b_vec, float* A_mat);
}


__constant__ float const_one_4pi = 1.0f/(4.0f*M_PI);

//  ** Cross product ** 
__device__ void cross_prod(const float* a, const float* b, float* cross_v) 
{
    cross_v[0] = a[1] * b[2] - a[2] * b[1];
    cross_v[1] = a[2] * b[0] - a[0] * b[2];
    cross_v[2] = a[0] * b[1] - a[1] * b[0];
}

//  ** Dot product ** 
__device__ void dot_product(const float* a, const float* b, float* prod_v) {
    prod_v[0] =  a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

//  ** Element per element product and sum ** 
__device__ void prod_sum(const float* a, const float* b, float* sum_result) 
{
    float cross_v[3]; 

    cross_v[0] = a[0] * b[0];
    cross_v[1] = a[1] * b[1];
    cross_v[2] = a[2] * b[2];

    *sum_result = cross_v[0] + cross_v[1] + cross_v[2];
}

//  ** Vector norm ** 
__device__ float norm(const float* vec, int n) {
    float sum = 0.0f;
    for (int i = 0; i < n; ++i) {
        sum += vec[i] * vec[i];
    }
    return sqrtf(sum);
}


// __device__ void cuda_potential_calc_doublet(float* cen, float* nor, 
//                                             float* pos, int* nver, float* ver, 
//                                             float* edge_vec, int* prev_tri, int* prev_quad) 
// {
// 
//     float zQ[1] = {0.0f};
//     float ei[3] = {0.0f, 0.0f, 0.0f};
//     float ap1[3] = {0.0f, 0.0f, 0.0f};
//     float am1[3] = {0.0f, 0.0f, 0.0f};
//     float diff[3] = {pos[0] - cen[0], pos[1] - cen[1], pos[2] - cen[2]};
//     float radius = norm(diff, 3);
// 
//     //Control point(Q) : distance(normal proj) of the point<pos> from the panel<this>
//     dot_product(nor, diff, zQ); 
// 
//     float dou = 0.0f; 
//     for (int i1 = 0; i1 < *nver; i1++)
//     {
//         if (*nver == 3) // maybe it is usefull to sepate the two voids 
//             {
//             int indm1 = prev_tri[i1];
//             } 
//         else if (*nver == 4)
//             {
//             int indm1 = prev_quad[i1];
//             };
//             
//         ei[0] = pos[0] - ver[i1*3  ]; 
//         ei[1] = pos[1] - ver[i1*3+1];
//         ei[2] = pos[2] - ver[i1*3+2];
// 
//         float norm_ei = 0.0f; 
//         norm_ei = norm(ei,3); 
//         ei[0] = ei[0]/norm_ei;
//         ei[1] = ei[1]/norm_ei;
//         ei[2] = ei[2]/norm_ei;
// 
//         float edge[3] = {0.0f, 0.0f, 0.0f};
//         edge[0] = edge_vec[i1*3  ];
//         edge[1] = edge_vec[i1*3+1];
//         edge[2] = edge_vec[i1*3+2];
// 
//         float result_dot_prod[1] = {0.0f}
// 
//         ap1[0] = edge_vec[i1*3  ] - ei[0]*dot_product(edge, ei); 
//         ap1[1] = edge_vec[i1*3+1] - ei[1]*dot_product(edge, ei);
//         ap1[2] = edge_vec[i1*3+2] - ei[2]*dot_product(edge, ei);
//         am1[0] = edge_vec[indm1*3  ] + ei[0]*dot_product(edge_vec[indm1*3  ], ei);
//         am1[1] = edge_vec[indm1*3+1] + ei[1]*dot_product(edge_vec[indm1*3+1], ei);
//         am1[2] = edge_vec[indm1*3+2] + ei[2]*dot_product(edge_vec[indm1*3+2], ei);
// 
// 
//         float ap1nxam1n = 0.0f;
//         float ap1n = 0.0f;
//         float am1n = 0.0f;
//         ap1n = norm(ap1); 
//         am1n = norm(am1); 
//         ap1nxam1n = ap1n*am1n; 
// 
//         if (ap1nxam1n < const_eps) 
//         {
//             sinB = 0.0f;
//             cosB = 1.0f;
//         }
//         else
//         {
//             cross_a = cross_product(am1, ap1);
//             sinB = dot_product(ei, cross_a)/ap1nxam1n;
//             cosB = dot_product(am1, ap1)/ap1nxam1n;
//         };
//         
//     }; 
// 
// };

// ** to be added:
// ** compute pot surf pan  -> potential calc doublet(to be debugged), potential calc sou surfpan
// ** compute pot vort latt -> potential calc doublet(to be debugged)
// ** compute psi surf pan  -> velocity calc doublet, velocity calc sou surfpan
// ** compute psi vort latt -> velocity calc doublet 


    __global__ void BuildRowGPU(float* sp_cen, float* vl_cen, int* idsurfpan, int* idvortlatt, 
                               float* b_vec_static, float* norm, 
                               float* uvort, float*  edge_len, float*  area,
                               float* n_ver, float* verp, float* tang,
                               float* edge_uni, float* sinTi, float* cosTi, 
                               float* bernoulli_source_id, float* bernoulli_source, 
                               float* ub, float* wind, 
                               int ntot, int nst, int nst_sp, int size_sp, 
                               float* b_vec_gpu, float* A_mat_gpu) 
{
    

    //// ** Static Surface panels elements** 
    for (int i = 0; i < nst_sp; i++) 
    {   
        int id = idsurfpan[i]-1;
        b_vec_gpu[id] = 0.0f;
    
        ///  ** Static part inside the row ** (Checked consistency with cpu)
        for (int j = 0; j < nst; j++)
        {
            float sum_result[1] = {0.0f};
            float norm_row[3]  =         {norm[(j)*3 + 0], norm[(j)*3 + 1], norm[(j)*3 + 2]};
            float wind_uvort_row[3]  =   {-wind[(j)*3 + 0]-uvort[(j)*3 + 0], -wind[(j)*3 + 1]-uvort[(j)*3 + 1], -wind[(j)*3 + 2]-uvort[(j)*3 + 2]};

            prod_sum(norm_row, wind_uvort_row, sum_result);

            b_vec_gpu[id] =  b_vec_gpu[id] + b_vec_static[ (id) * ntot + j ] * sum_result[0];
        }

        ///  ** Moving part inside the row ** 
        for (int j = nst; j < ntot; j++)
        {
            //  ** Call cuda_compute_pot for A(i,j) and b(i) update -> get b1 ** 

            float sum_result[1] = {0.0f};
            float norm_row[3]  =         {norm[(j-1)*3 + 0], norm[(j-1)*3 + 1], norm[(j-1)*3 + 2]};
            float ub_wind_uvort_row[3]  =   {ub[(j-1)*3 + 0]-wind[(j-1)*3 + 0]-uvort[(j-1)*3 + 0], ub[(j-1)*3 + 0]-wind[(j-1)*3 + 1]-uvort[(j-1)*3 + 1], ub[(j-1)*3 + 0]-wind[(j-1)*3 + 2]-uvort[(j-1)*3 + 2]};

            prod_sum(norm_row,(ub_wind_uvort_row), sum_result);
            
            // b_vec_gpu[id] = b_vec_gpu[id] + b1 * sum_result[0] ;

        }

    }

    //// ** Static Vortex Lattice elements ** 
    for (int i = 0; i < (nst-nst_sp); i++) 
    {   
        int id = idvortlatt[i]-1;
        b_vec_gpu[id] = 0.0f;
        
        /// Static part inside the loop (Checked consistency with cpu)
        for (int j = 0; j < nst; j++)
        {
            float sum_result[1] = {0.0f};
            float norm_row[3]  =         {norm[(j)*3 + 0], norm[(j)*3 + 1], norm[(j)*3 + 2]};
            float wind_uvort_row[3]  =   {-wind[(j)*3 + 0]-uvort[(j)*3 + 0], -wind[(j)*3 + 1]-uvort[(j)*3 + 1], -wind[(j)*3 + 2]-uvort[(j)*3 + 2]};

            prod_sum(norm_row, wind_uvort_row, sum_result);

            b_vec_gpu[id] =  b_vec_gpu[id] + b_vec_static[ (id) * ntot + j ] * sum_result[0];
        }

        // Moving part inside the loop

        

    }

    //// ** Dynamic Surface panels elements ** 
    for (int i = 0; i < (size_sp-nst_sp); i++) 
    {   
        // ** the same of the upper but substituting nst with "1" **
    }

    //// ** Dynamic Vortex Lattice elements ** 
    for (int i = 0; i < (ntot-nst-(size_sp-nst_sp)); i++) 
    {   
        // ** the same of the upper but substituting nst with "1" **
    }
}


void cuda_build_row(float sp_cen[], float vl_cen[], int idsurfpan[], int idvortlatt[],
                   float b_vec_static[], float norm[], 
                   float uvort[], float  edge_len[], float  area[],
                   float n_ver[], float verp[], float tang[],
                   float edge_uni[], float sinTi[], float cosTi[], 
                   float bernoulli_source_id[], float bernoulli_source[], 
                   float ub[], float wind[], 
                   int ntot, int nst, int nst_sp, int size_sp, 
                   float* b_vec, float* A_mat)
{
                
    float *d_sp_cen, *d_vl_cen, *d_b_vec_static, *d_norm;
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
    cudaMalloc(&d_norm,                   sizeof(float) * 3 * ntot);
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
    cudaMemcpy(d_norm,                 norm,                 sizeof(float) * 3 * ntot,  cudaMemcpyHostToDevice);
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
    BuildRowGPU<<<blocksPerGrid, threadsPerBlock>>>(d_sp_cen, d_vl_cen, d_idsurfpan, d_idvortlatt, d_b_vec_static, d_norm, d_uvort, d_edge_len, d_area, d_n_ver, d_verp, d_tang, d_edge_uni,  d_sinTi, d_cosTi, d_bernoulli_source_id, d_bernoulli_source, d_ub, d_wind, ntot, nst, nst_sp, size_sp, d_b_vec_gpu, d_A_mat_gpu);

    // Copy the result back to the host (CPU)
    cudaMemcpy(A_mat, d_A_mat_gpu,           sizeof(float) * ntot * ntot, cudaMemcpyDeviceToHost);
    cudaMemcpy(b_vec, d_b_vec_gpu,           sizeof(float) * ntot,        cudaMemcpyDeviceToHost);


    // Cleanup memory
    cudaFree(d_sp_cen);              
    cudaFree(d_vl_cen);              
    cudaFree(d_idsurfpan); 
    cudaFree(d_idvortlatt);           
    cudaFree(d_b_vec_static);        
    cudaFree(d_norm);                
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
