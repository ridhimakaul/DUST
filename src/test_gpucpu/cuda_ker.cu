#include <cuda_runtime.h>
#include <stdio.h>
#include <stdlib.h>


__global__ void myKernel(float* A, float* B, float* C, int N) {
    int row = blockIdx.y * blockDim.y + threadIdx.y;
    int col = blockIdx.x * blockDim.x + threadIdx.x;
    if (row < N && col < N) {
        float value = 0.0f;
        for (int k = 0; k < N; ++k) {
            value += A[row * N + k] * B[k * N + col];
        }
        C[row * N + col] = value; 
    }
}

extern "C" void my_kernel_launch(float* A, float* B, float* C, int N, cudaStream_t stream) {
    //float *d_C;
    
    //cudaMallocAsync(&d_C, N*N * sizeof(float), stream); 

    
    dim3 blockSize(16, 16);
    dim3 numBlocks((N + blockSize.x - 1) / blockSize.x, (N + blockSize.y - 1) / blockSize.y);
    myKernel<<<numBlocks, blockSize, 0, stream>>>(A, B, C, N); 
    //cudaMemcpyAsync(C, d_C, N*N * sizeof(float), cudaMemcpyDeviceToHost, stream); 
    

}

