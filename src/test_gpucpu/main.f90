! Example Fortran program that demonstrates how to use CUDA Fortran interoperability with C++.
! The program performs matrix multiplication on the GPU using a CUDA kernel and on the CPU 
! using an OpenMP parallel loop at the same time.

program main
    use iso_c_binding, only: & 
        c_intptr_t, c_float, c_int
    use cuda_bind, only: & 
        cuda_stream_create, cuda_stream_destroy, &
        cuda_stream_synchronize, cuda_memcpy_async, &
        cuda_malloc, my_kernel_launch 

    implicit none 

    integer(c_intptr_t) :: stream
    real(c_float), allocatable :: d_A(:,:), d_B(:,:), d_C(:,:)
    real(c_float), allocatable :: h_A(:,:), h_B(:,:), h_C(:,:)
    integer(c_int) :: ierr, N, i, j, k

    N = 5000! Number of elements
    ! Allocate memory on the device and host
    allocate(d_A(N, N), d_B(N, N), d_C(N, N))
    allocate(h_A(N, N), h_B(N, N), h_C(N, N))
    call cuda_malloc(d_C, N*N) ! Allocate memory on the device  
    ! Initialize matrices A and B
    d_A = reshape([ (i, i=1, N*N) ], shape(d_A))  ! Example values for A
    d_B = reshape([ (i, i=1, N*N) ], shape(d_B))  ! Example values for B
    h_C = 0.0
    ! Initialize host data
    h_A = 1.0  ! Example initialization
    h_B = 1.0  ! Example initialization
    d_A = 1.0  ! Initialize device data to zero
    d_B = 1.0  ! Initialize device data to zero

    ! Create CUDA stream
    ierr = cuda_stream_create(stream)
    if (ierr /= 0) then
        print *, "Error creating CUDA stream: ", ierr
        stop
    end if
    call cuda_memcpy_async(d_A, h_A, N*N, 1, stream) 
    call cuda_memcpy_async(d_B, h_B, N*N, 1, stream) 
    
    ! Call C++ function to perform memory copy, kernel launch, and copy back
    call my_kernel_launch(d_A, d_B, d_C, N, stream)

    ! Run OpenMP parallel loop concurrently
    !$omp parallel do private(i, j, k) shared(h_A, h_B, h_C)
    do i = 1, N
        do j = 1, N
            do k = 1, N
                h_C(i, j) = h_C(i, j) + h_A(i, k) * h_B(k, j)
            end do
        end do
    end do
    !$omp end parallel do

    call cuda_memcpy_async(h_C, d_C, N*N, 2, stream) ! Copy data back to host 

    ! Synchronize CUDA stream to ensure GPU work is complete
    ierr = cuda_stream_synchronize(stream)
    if (ierr /= 0) then
        print *, 'ERROR in "main": cudaStreamSynchronize failed after memcpy'
        print *, 'CUDA Error'
        return
    else
        print *, 'CUDA Stream Synchronized'
    end if
    
    ! Clean up
    deallocate(d_A)
    deallocate(d_B)
    deallocate(d_C)
    deallocate(h_A)
    deallocate(h_B)
    deallocate(h_C)
    ierr = cuda_stream_destroy(stream)

end program main
