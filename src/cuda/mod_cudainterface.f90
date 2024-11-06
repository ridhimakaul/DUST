module mod_cudainterface

use iso_c_binding, only: &  
  c_double, c_int, c_float, c_bool, c_intptr_t, c_ptr

implicit none 

public :: cuda_direct_sum, cuda_update_vel, cuda_update_vel_async,        &  
          cuda_build_row, cuda_apply_multipole, cuda_calculate_multipole, & 
          cuda_stream_create, cuda_stream_synchronize, cuda_stream_destroy, &
          cuda_memcpy_async_real, cuda_memcpy_async_int, cuda_malloc_real, cuda_malloc_int, &
          cuda_free_real, cuda_free_int

private 

integer(c_int), parameter :: cudaMemcpyHostToDevice = 1
integer(c_int), parameter :: cudaMemcpyDeviceToHost = 2 

interface 

  integer(c_int) function cuda_stream_create(stream) bind(C, name = "cudaStreamCreate")
    use iso_c_binding
    integer(c_intptr_t), intent(inout) :: stream
  end function cuda_stream_create

  integer(c_int) function cuda_stream_synchronize(stream) bind(C, name = "cudaStreamSynchronize")
    use iso_c_binding
    integer(c_intptr_t), value, intent(in) :: stream
  end function cuda_stream_synchronize

  integer(c_int) function cuda_stream_destroy(stream) bind(C, name = "cudaStreamDestroy")
    use iso_c_binding
    integer(c_intptr_t), value, intent(in) :: stream
  end function cuda_stream_destroy

  subroutine cuda_memcpy_async_real(dst, src, N, dir, stream) bind(C, name="cudaMemcpyAsync")
    use iso_c_binding
    real(c_float), intent(inout) :: dst(*) !> Destination array
    real(c_float), intent(in) :: src(*)    !> Source array
    integer(c_int), value, intent(in) :: N !> Number of elements to copy
    integer(c_int), value, intent(in) :: dir  !> Direction of the copy (cudaMemcpyHostToDevice, cudaMemcpyDeviceToHost)
    integer(c_intptr_t), value, intent(in) :: stream !> Stream to use
  end subroutine cuda_memcpy_async_real

  subroutine cuda_memcpy_async_int(dst, src, N, dir, stream) bind(C, name="cudaMemcpyAsync")
    use iso_c_binding
    integer(c_int), intent(inout) :: dst(*) !> Destination array
    integer(c_int), intent(in) :: src(*)    !> Source array
    integer(c_int), value, intent(in) :: N !> Number of elements to copy
    integer(c_int), value, intent(in) :: dir  !> Direction of the copy (cudaMemcpyHostToDevice, cudaMemcpyDeviceToHost)
    integer(c_intptr_t), value, intent(in) :: stream !> Stream to use
  end subroutine cuda_memcpy_async_int

  integer(c_int) function cuda_malloc_real(ptr, size) bind(C, name="cudaMalloc")
    use iso_c_binding
    type(c_ptr), intent(out) :: ptr
    integer(c_int), value, intent(in) :: size
  end function cuda_malloc_real

  subroutine cuda_malloc_int(array,  N) bind(C, name="cudaMalloc")
    use iso_c_binding
    integer(c_int), intent(in) :: array(*) !> Matrix to allocate
    integer(c_int), value, intent(in) :: N !> Number of elements to allocate
  end subroutine cuda_malloc_int 

  subroutine cuda_free_real(array) bind(C, name="cudaFree")
    use iso_c_binding
    real(c_float), intent(in) :: array(*) !> Matrix to free
  end subroutine cuda_free_real 

  subroutine cuda_free_int(array) bind(C, name="cudaFree")
    use iso_c_binding
    integer(c_int), intent(in) :: array(*) !> Matrix to free
  end subroutine cuda_free_int 

  subroutine cuda_direct_sum(n_prt, max_prt, id_part, cen,  dir, mag, rVortex, vol,  &
                            use_vs,use_divfilt, use_vd, two_nu_inf,                  & 
                            result_vel, result_rotu, result_stretch, result_diff)    &
                            bind(C, name = "cuda_direct_sum")
    use iso_c_binding
    integer(c_int),              value,  intent(in)  :: n_prt
    integer(c_int),              value,  intent(in)  :: max_prt
    integer(c_int),    dimension(n_prt), intent(in)  :: id_part 
    real(c_float), dimension(3*max_prt), intent(in)  :: cen 
    real(c_float), dimension(3*max_prt), intent(in)  :: dir
    real(c_float), dimension(max_prt),   intent(in)  :: mag
    real(c_float), dimension(max_prt),   intent(in)  :: rVortex
    real(c_float), dimension(max_prt),   intent(in)  :: vol
    logical(c_bool),              value, intent(in)  :: use_vs
    logical(c_bool),              value, intent(in)  :: use_divfilt
    logical(c_bool),              value, intent(in)  :: use_vd
    real(c_float),                value, intent(in)  :: two_nu_inf
    real(c_float), dimension(3*max_prt), intent(out) :: result_vel
    real(c_float), dimension(3*max_prt), intent(out) :: result_rotu
    real(c_float), dimension(3*max_prt), intent(out) :: result_stretch
    real(c_float), dimension(3*max_prt), intent(out) :: result_diff
  end subroutine cuda_direct_sum

  subroutine cuda_update_vel(n_prt, max_prt, n_elems, id_part,  &
                            cen, elem_cen,                      &
                            dir, mag, rVortex,                  &
                            result_vel)                         & 
                            bind(C, name = "cuda_update_vel")
    use iso_c_binding
    integer(c_int),                            value :: n_prt, max_prt, n_elems
    integer(c_int), dimension(*),         intent(in) :: id_part
    real(c_float), dimension(*),          intent(in) :: elem_cen, cen, dir, mag, rVortex
    real(c_float), dimension(n_elems*3), intent(out) :: result_vel
  end subroutine cuda_update_vel

  subroutine cuda_update_vel_async(n_prt, max_prt, n_elems, id_part,  &
                            cen, elem_cen,                            &
                            dir, mag, rVortex,                        &
                            result_vel, stream)                       & 
                            bind(C, name = "cuda_update_vel_async")
    use iso_c_binding
    integer(c_int),                            value :: n_prt, max_prt, n_elems
    integer(c_int), dimension(*),         intent(in) :: id_part
    real(c_float), dimension(*),          intent(in) :: elem_cen, cen, dir, mag, rVortex
    real(c_float), dimension(n_elems*3), intent(out) :: result_vel
    integer(c_intptr_t),                       value :: stream
  end subroutine cuda_update_vel_async 


  subroutine cuda_build_row(nstatic_sp, nstatic_vl, ndynamic_sp, ndynamic_vl,  &
                            n_ver, id_sp, id_vl,                               &
                            vert,                                              &
                            uvort, ub, wind,                                   &
                            A_mat, b_vec, b_vec_static)                        &
                            bind(C, name = "cuda_build_row")
    use iso_c_binding
    integer(c_int), value,                intent(in) :: nstatic_sp, nstatic_vl
    integer(c_int), value,                intent(in) :: ndynamic_sp, ndynamic_vl
    integer(c_int), dimension(*),         intent(in) :: n_ver, id_sp, id_vl
    real(c_float), dimension(*),          intent(in) :: vert
    real(c_float), dimension(*),          intent(in) :: uvort, ub, wind
    real(c_float), dimension(*),         intent(out) :: A_mat, b_vec_static
    real(c_float), dimension(*),         intent(out) :: b_vec
  end subroutine cuda_build_row

  subroutine cuda_apply_multipole(n_prt, max_prt, n_interaction, size_exp_octree, part_idx_unsorted, &
                                part_idx_start, part_intlist_npart, part_intlist_idx,                &
                                octree_leaf_cen,                                                     &
                                p_mp_b, p_mp_c, p_pexp_pwr,                                          &
                                cen, dir, rVortex, mag, vol,                                         &
                                use_vs, use_divfilt, use_vd, two_nu_inf,                             & 
                                result_vel, result_rotu, result_stretch, result_diff)                & 
                                bind(C, name = "cuda_apply_multipole")
    use iso_c_binding
    !> octree data 
    integer(c_int),        value, intent(in) :: n_prt, max_prt, n_interaction, size_exp_octree 
    integer(c_int), dimension(*), intent(in) :: part_idx_start, part_idx_unsorted
    integer(c_int), dimension(*), intent(in) :: part_intlist_npart, part_intlist_idx
    real(c_float),  dimension(*), intent(in) :: octree_leaf_cen      
    !> multipole expansion data 
    integer(c_int), dimension(*), intent(in) :: p_pexp_pwr
    real(c_float),  dimension(*), intent(in) :: p_mp_b, p_mp_c
    !> particle data 
    real(c_float),  dimension(*), intent(in) :: cen, dir, rVortex, mag, vol
    !> boolean flags
    logical(c_bool),       value, intent(in) :: use_vs, use_divfilt, use_vd
    real(c_float),         value, intent(in) :: two_nu_inf
    ! output
    real(c_float), dimension(*), intent(out) :: result_vel, result_rotu, result_stretch, result_diff
  end subroutine cuda_apply_multipole

  subroutine cuda_calculate_multipole(octree_cell_numb,idx_diff_active, idx_diff_global, a_vel, &
    n_prt, p_mp_b, p_mp_c, p_pexp_pwr, size_exp_octree,                        &
    n_mon, degree, n_mon_d, idx, pwr, fact, nfact, &
    multipole_use_vs,D,Dc, result_mp_b, result_mp_c)                             & 
    bind(C, name = "cuda_calculate_multipole")
    use iso_c_binding
    !> Number of monomials, at all the different degrees
    integer(c_int),  dimension(*), intent(in) :: n_mon_d, idx
    integer(c_int),  dimension(*), intent(in) :: pwr, fact, nfact
    !> octree data
    integer(c_int),        value, intent(in) :: n_mon, degree,octree_cell_numb
    integer(c_int),        value, intent(in) :: n_prt, size_exp_octree 
    !> multipole expansion data 
    integer(c_int), dimension(*), intent(in) :: p_pexp_pwr
    real(c_float),  dimension(*), intent(in) :: p_mp_b, p_mp_c
    integer(c_int),  dimension(*), intent(in) :: idx_diff_global
    real(c_float),  dimension(*), intent(in) :: a_vel, D,Dc
    !> boolean flags
    logical(c_bool),       value, intent(in) :: multipole_use_vs
    logical(c_bool), dimension(*), intent(in):: idx_diff_active
    ! output
    real(c_float), dimension(*), intent(out) :: result_mp_b, result_mp_c
    end subroutine cuda_calculate_multipole
end interface 

contains 


end module mod_cudainterface 
