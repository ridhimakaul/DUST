module cuda_bind

    use iso_c_binding, only: &  
    c_double, c_int, c_float, c_bool, c_intptr_t

implicit none
public ::   cuda_stream_create, cuda_stream_destroy,   &
            cuda_stream_synchronize, cuda_memcpy_async, & 
            my_kernel_launch, cuda_malloc 
private 

interface
    integer(c_int) function cuda_stream_create(stream) bind(C, name="cudaStreamCreate")
        use iso_c_binding
        integer(c_intptr_t), intent(inout) :: stream
    end function cuda_stream_create

    integer(c_int) function cuda_stream_synchronize(stream) bind(C, name="cudaStreamSynchronize")
        use iso_c_binding
        integer(c_intptr_t), value, intent(in) :: stream
    end function cuda_stream_synchronize

    integer(c_int) function cuda_stream_destroy(stream) bind(C, name="cudaStreamDestroy")
        use iso_c_binding
        integer(c_intptr_t), value, intent(in) :: stream
    end function cuda_stream_destroy

    subroutine cuda_memcpy_async(dst, src, count, kind, stream) bind(C, name="cudaMemcpyAsync")
        use iso_c_binding
        real(c_float), intent(inout) :: dst(*)
        real(c_float), intent(in) :: src(*)
        integer(c_int), value, intent(in) :: kind
        integer(c_int), value, intent(in) :: count
        integer(c_intptr_t), value, intent(in) :: stream
    end subroutine cuda_memcpy_async 

    subroutine cuda_malloc(matrix,  N) bind(C, name="cudaMalloc")
        use iso_c_binding
        real(c_float), intent(in) :: matrix(*)
        integer(c_int), value, intent(in) :: N
    end subroutine cuda_malloc
    
    subroutine my_kernel_launch(A, B, C, N, stream) bind(C, name="my_kernel_launch")
        use iso_c_binding
        real(c_float), intent(in), dimension(N, N) ::  A, B  ! Device array
        real(c_float), intent(out), dimension(N, N) :: C     ! Device array
        integer(c_int), value :: N           ! Number of elements
        integer(c_intptr_t), value, intent(in) :: stream ! CUDA stream
    end subroutine my_kernel_launch
end interface


end module cuda_bind