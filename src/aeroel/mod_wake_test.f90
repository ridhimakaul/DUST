!./\\\\\\\\\\\...../\\\......./\\\..../\\\\\\\\\..../\\\\\\\\\\\\\.
!.\/\\\///////\\\..\/\\\......\/\\\../\\\///////\\\.\//////\\\////..
!..\/\\\.....\//\\\.\/\\\......\/\\\.\//\\\....\///.......\/\\\......
!...\/\\\......\/\\\.\/\\\......\/\\\..\////\\.............\/\\\......
!....\/\\\......\/\\\.\/\\\......\/\\\.....\///\\...........\/\\\......
!.....\/\\\......\/\\\.\/\\\......\/\\\.......\///\\\........\/\\\......
!......\/\\\....../\\\..\//\\\...../\\\../\\\....\//\\\.......\/\\\......
!.......\/\\\\\\\\\\\/....\///\\\\\\\\/..\///\\\\\\\\\/........\/\\\......
!........\///////////........\////////......\/////////..........\///.......
!!=========================================================================
!!
!! Copyright (C) 2018-2024 Politecnico di Milano,
!!                           with support from A^3 from Airbus
!!                    and  Davide   Montagnani,
!!                         Matteo   Tugnoli,
!!                         Federico Fonte
!!
!! This file is part of DUST, an aerodynamic solver for complex
!! configurations.
!!
!! Permission is hereby granted, free of charge, to any person
!! obtaining a copy of this software and associated documentation
!! files (the "Software"), to deal in the Software without
!! restriction, including without limitation the rights to use,
!! copy, modify, merge, publish, distribute, sublicense, and/or sell
!! copies of the Software, and to permit persons to whom the
!! Software is furnished to do so, subject to the following
!! conditions:
!!
!! The above copyright notice and this permission notice shall be
!! included in all copies or substantial portions of the Software.
!!
!! THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
!! EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES
!! OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
!! NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT
!! HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY,
!! WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING
!! FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR
!! OTHER DEALINGS IN THE SOFTWARE.
!!
!! Authors: 
!!          Federico Gentile
!!          Matteo Dall'Ora
!!          Alessandro Cocco
!!=========================================================================


!> Module to treat the whole wake
module mod_wake_test

use mod_param, only: &
  wp, nl, pi, one_4pi, max_char_len, eps

use mod_math, only: &
  cross, infinite_plate_spline, tessellate

use mod_sim_param, only: &
  sim_param

use mod_handling, only: &
  error, warning, info, printout, dust_time, t_realtime

use mod_aeroel, only: &
  c_elem, c_vort_elem, &
  t_elem_p, t_vort_elem_p

use mod_vortpart, only: &
  t_vortpart, t_vortpart_p

use mod_hdf5_io, only: &
  h5loc, &
  new_hdf5_file, &
  open_hdf5_file, &
  close_hdf5_file, &
  new_hdf5_group, &
  open_hdf5_group, &
  close_hdf5_group, &
  write_hdf5, &
  write_hdf5_attr, &
  read_hdf5, &
  read_hdf5_al, &
  check_dset_hdf5

use mod_wind, only: &
  variable_wind

use mod_octree_test, only: &
  t_octree, sort_particles, calculate_multipole, &
  apply_multipole_optimized_CPU, &
  unpack_particles, unpack_multipole 

#if defined(USE_CUDA)
use mod_cudainterface, only: &
  cuda_stream_create, cuda_stream_synchronize, cuda_stream_destroy, cuda_free, & 
  alloc_dev_ptr, async_memcpy, cuda_memcpy_to_symbol_async,                    & 
  cuda_direct_sum, cuda_apply_multipole
#endif

use iso_c_binding, only: &
  c_intptr_t, c_float, c_int, c_ptr, c_sizeof, c_loc, c_bool, c_size_t
!----------------------------------------------------------------------

implicit none

public :: t_wake, initialize_wake, update_wake_CPU, update_wake_GPU, &
          prepare_wake, complete_wake
private 


!> Type containing wake panels information
type :: t_wake

  !! Particles data

  !> Maximum number of particles
  integer :: nmax_prt

  !> Actual number of particles
  integer :: n_prt

  !> Wake particles
  type(t_vortpart), allocatable :: wake_parts(:)

  !> Magnitude of particles vorticity
  real(wp), allocatable :: prt_ivort(:)

  !> Wake particles pointer
  type(t_vortpart_p), allocatable :: part_p(:)

  !> Bounding box
  real(wp) :: part_box_min(3), part_box_max(3)

  type(t_vort_elem_p), allocatable :: vort_p(:)

end type

!> Class to change methods from different wake implementations
type, abstract :: c_wake_mov
  contains
  procedure(i_get_vel), deferred, pass(this) :: get_vel
end type

abstract interface
  subroutine i_get_vel(this, wake, pos, vel)
    import                                :: c_wake_mov, wp, t_wake
    class(c_wake_mov)                     :: this
    type(t_wake), intent(in)              :: wake
    real(wp), intent(in)                  :: pos(3)
    real(wp), intent(out)                 :: vel(3)
  end subroutine
end interface

type, extends(c_wake_mov) :: t_free_wake
contains
  procedure, pass(this) :: get_vel => get_vel_free
end type

class(c_wake_mov), allocatable  :: wake_movement
character(len=max_char_len)     :: msg
real(t_realtime)                :: t1 , t0
character(len=*), parameter     :: this_mod_name='mod_wake_test'


!----------------------------------------------------------------------
contains
!----------------------------------------------------------------------


!> Initialize the particle wake
subroutine initialize_wake(wake)
  type(t_wake), intent(out),target     :: wake
  integer                              :: ip


  allocate(t_free_wake::wake_movement)

  !>Particles

  wake%nmax_prt = sim_param%part_n0
  allocate(wake%wake_parts(wake%nmax_prt))
  allocate(wake%prt_ivort(wake%nmax_prt))

  wake%n_prt = wake%nmax_prt
  allocate(wake%part_p(wake%n_prt))


  do ip = 1,wake%n_prt
    wake%wake_parts(ip)%id       = ip
    wake%wake_parts(ip)%mag      => wake%prt_ivort(ip)
    wake%wake_parts(ip)%cen      = sim_param%part_pos0(ip,:)
    wake%wake_parts(ip)%dir      = sim_param%part_vort0_dir(ip,:)
    wake%wake_parts(ip)%mag      = sim_param%part_vort0_mag(ip)
    wake%wake_parts(ip)%vol      = sim_param%part_vol(ip)
    wake%wake_parts(ip)%r_Vortex = sim_param%VortexRad
    wake%wake_parts(ip)%free     = .false.
    wake%part_p(ip)%p            => wake%wake_parts(ip)
  enddo

  wake%part_box_min = sim_param%particles_box_min
  wake%part_box_max = sim_param%particles_box_max
  allocate(wake%vort_p(wake%n_prt))

end subroutine initialize_wake

!----------------------------------------------------------------------


!----------------------------------------------------------------------

!> Prepare the wake before the timestep
!!
!! Mainly prepare all the structures for the octree
subroutine prepare_wake(wake, octree)
  type(t_wake), intent(inout), target   :: wake
  type(t_octree), intent(inout)         :: octree
  integer                               :: k, ip, ir, iw, ie, n_end_vort


  if (sim_param%use_fmm) then
    call sort_particles(wake%wake_parts, wake%n_prt, octree)
    call calculate_multipole(wake%part_p, octree, wake%n_prt)
  endif

  !==>Recreate structures and pointers, if particles are present
  if( wake%n_prt.gt.0 ) then

    !Recreate the pointer vector
    if(allocated(wake%part_p)) then 
      deallocate(wake%part_p)
    endif

    allocate(wake%part_p(wake%n_prt))

    
    k = 1
    do ip = 1, wake%n_prt
      do ir = k,wake%nmax_prt
        if(.not. wake%wake_parts(ir)%free) then
          k = ir + 1
          wake%part_p(ip)%p => wake%wake_parts(ir)
          wake%vort_p(ip)%p => wake%wake_parts(ir)
          exit
        endif
      enddo
    enddo
  endif
end subroutine prepare_wake

!----------------------------------------------------------------------

subroutine update_wake_cpu(wake, octree)
  type(t_wake), intent(inout), target :: wake
  type(t_octree), intent(inout)       :: octree

  integer                             :: iw, ipan, ie, ip, np, iq
  integer                             :: id, ir
  real(wp)                            :: pos_p(3), vel_p(3)
  real(wp)                            :: str(3), stretch(3)
  real(wp)                            :: ru(3), rotu(3)
  real(wp)                            :: df(3), diff(3)
  real(wp)                            :: hcas_vel(3)
  real(wp), allocatable               :: point_old(:,:,:)
  real(wp), allocatable               :: points(:,:,:)
  logical                             :: increase_wake
  integer                             :: size_old
  character(len=*), parameter         :: this_sub_name='update_wake'

  !==>    Particles: evolve the position in time
  if (.not. sim_param%use_fmm) then 
  !calculate the velocities at the points
!$omp parallel do private(pos_p, vel_p, ip, iq,  stretch, diff, df, str, ru, rotu)
  do ip = 1, wake%n_prt
    wake%part_p(ip)%p%stretch = 0.0_wp
    wake%part_p(ip)%p%rotu = 0.0_wp

    !If not using the fast multipole, update particles position now
    if (.not.sim_param%use_fmm) then
      pos_p = wake%part_p(ip)%p%cen

      call wake_movement%get_vel(wake, pos_p, vel_p)

      wake%part_p(ip)%p%vel =  vel_p
      !if (ip .eq. 1) then
      !write(*,*) 'Velocities: ', ip , vel_p(1), vel_p(2), vel_p(3)
      !endif
      !if using vortex stretching, calculate it now
      if(sim_param%use_vs) then
        stretch = 0.0_wp
        rotu = 0.0_wp
        do iq = 1, wake%n_prt
          if (ip .ne. iq) then
            call wake%part_p(iq)%p%compute_stretch(wake%part_p(ip)%p%cen, &
                  wake%part_p(ip)%p%dir*wake%part_p(ip)%p%mag, wake%part_p(ip)%p%r_Vortex, str)
            stretch = stretch + str*one_4pi
            if(sim_param%use_divfilt) then
              call wake%part_p(iq)%p%compute_rotu(wake%part_p(ip)%p%cen, &
                    wake%part_p(ip)%p%dir*wake%part_p(ip)%p%mag, wake%part_p(ip)%p%r_Vortex, ru)
              rotu = rotu + ru*one_4pi
            endif
          endif
        enddo
        wake%part_p(ip)%p%stretch = wake%part_p(ip)%p%stretch + stretch
        wake%part_p(ip)%p%stretch_alone = wake%part_p(ip)%p%stretch ! Used in reformulated
        !write(*,*) 'stretch_alone: ', ip , wake%part_p(ip)%p%stretch_alone(1), &
        !                                  wake%part_p(ip)%p%stretch_alone(2), & 
        !                                  wake%part_p(ip)%p%stretch_alone(3)
        if(sim_param%use_divfilt) then 
          wake%part_p(ip)%p%rotu = wake%part_p(ip)%p%rotu + rotu
        endif
        !write(*,*) 'rotu: ', ip , wake%part_p(ip)%p%rotu(1), &
        !                          wake%part_p(ip)%p%rotu(2), & 
        !                          wake%part_p(ip)%p%rotu(3)
      
      endif !use_vs

      !> if using the vortex diffusion, calculate it now
      if(sim_param%use_vd) then
        diff = 0.0_wp

        do iq = 1, wake%n_prt

          if (ip .ne. iq) then
            call wake%part_p(iq)%p%compute_diffusion(wake%part_p(ip)%p%cen, &
                  wake%part_p(ip)%p%dir*wake%part_p(ip)%p%mag, &
                  wake%part_p(ip)%p%r_Vortex, wake%part_p(ip)%p%vol, df)
            if ( (norm2(wake%part_p(ip)%p%mag*wake%part_p(ip)%p%dir + 2.0_wp*df*sim_param%nu_inf*sim_param%dt)) .le. &
                1.05_wp*max( wake%part_p(ip)%p%mag, wake%part_p(iq)%p%mag)) then
                diff = diff + 2.0_wp*df*sim_param%nu_inf    ! 21/12/2023 Added factor 2 (see Winckelmans)
            else
              ! write(*,*) 'Unphysical diffusion'
            endif
          endif

        enddo !iq
        wake%part_p(ip)%p%stretch = wake%part_p(ip)%p%stretch + diff
        !write(*,*) 'diffusion: ', ip , diff(1), diff(2), diff(3) 
      endif !use_vd
    end if ! not use_fmm
  enddo
!$omp end parallel do

  else
    t0 = dust_time()
      if (sim_param%use_vs .and. sim_param%use_divfilt .and. sim_param%use_vd) then 
        call apply_multipole_optimized_CPU(wake%part_p, octree)  
    else 
      !call apply_multipole(wake%part_p, octree) (no longer used)
    endif 
    t1 = dust_time()
    write(msg,'(A,F9.3,A)') 'Multipoles calculation: ' , t1 - t0,' s.'
    if(sim_param%debug_level.ge.3) call printout(msg)
    write(msg,'(A,I0)') 'Number of particles: ' , wake%n_prt
    if(sim_param%debug_level.ge.1) call printout(msg)
  endif

end subroutine update_wake_cpu

subroutine update_wake_gpu(wake, octree)
  type(t_wake), intent(inout), target :: wake
  type(t_octree), intent(inout)       :: octree
  
  !> host array 
  logical(c_bool)                     :: logical_var
  integer(c_int)                      :: n_prt, max_prt
  integer(c_size_t)                   :: offset 
  integer(c_int),allocatable,  target :: id_part(:)
  real(c_float), allocatable,  target :: cen(:), dir(:), vol(:), rVortex(:), mag(:)        
  real(c_float), allocatable,  target :: part_vel(:), part_rotu(:), part_stretch(:), part_diff(:) 
  !> FMM host array 
  real(c_float),  allocatable, target :: octree_leaf_cen(:) 
  real(c_float),  allocatable, target :: p_mp_b(:), p_mp_c(:)
  integer(c_int), allocatable, target :: part_idx_unsorted(:), part_idx_start(:)
  integer(c_int), allocatable, target :: part_intlist_npart(:), part_intlist_idx(:) 
  integer(c_int), allocatable, target :: p_pexp_pwr(:) 
  integer(c_int),              target :: size_exp_octree, n_interaction
  !> host pointers (Particles)
  type(c_ptr)                         :: h_id_part_ptr
  type(c_ptr)                         :: h_cen_ptr, h_dir_ptr, h_mag_ptr, h_vol_ptr, h_rVortex_ptr
  !> host pointers (FMM)
  type(c_ptr)                         :: h_octree_leaf_cen_ptr
  type(c_ptr)                         :: h_p_mp_b_ptr, h_p_mp_c_ptr 
  type(c_ptr)                         :: h_part_idx_unsorted_ptr, h_part_idx_start_ptr 
  type(c_ptr)                         :: h_part_intlist_npart_ptr, h_part_intlist_idx_ptr
  type(c_ptr)                         :: h_p_pexp_pwr_ptr
  !> host pointers (Output)
  type(c_ptr)                         :: h_part_vel_ptr, h_part_rotu_ptr, h_part_stretch_ptr, h_part_diff_ptr  
  !> device pointers (Particles) 
  type(c_ptr)                         :: d_id_part
  type(c_ptr)                         :: d_cen, d_dir, d_mag, d_vol, d_rVortex
  !> device pointers (FMM)
  type(c_ptr)                         :: d_part_idx_unsorted, d_part_idx_start 
  type(c_ptr)                         :: d_part_intlist_npart, d_part_intlist_idx
  type(c_ptr)                         :: d_p_mp_b, d_p_mp_c, d_p_pexp_pwr 
  type(c_ptr)                         :: d_octree_leaf_cen
  !> device pointers (Output) 
  type(c_ptr)                         :: d_part_vel, d_part_rotu, d_part_stretch, d_part_diff

  !> cuda stream
  integer(c_intptr_t)                 :: stream
  integer(c_int)                      :: ierr
  
  real(wp)                            :: two_nu_inf 
  integer                             :: ip, id  
  real(wp)                            :: hcas_vel(3), pos_p(3), vel_p(3)
  character(len=*), parameter         :: this_sub_name = 'update_particles_GPU' 
  
  n_prt = wake%n_prt
  max_prt = wake%nmax_prt  
  two_nu_inf = 2.0_wp*sim_param%nu_inf 

  ! Allocate memory for input arrays 
  allocate(cen(3*max_prt));   cen = 0.0_wp      
  allocate(dir(3*max_prt));   dir = 0.0_wp
  allocate(mag(max_prt));     mag = 0.0_wp
  allocate(vol(max_prt));     vol = 0.0_wp
  allocate(rVortex(max_prt)); rVortex = 0.0_wp
  allocate(id_part(n_prt));   id_part = 0

  ! Allocate memory for output arrays (can be done only once, since the size is fixed) 
  allocate(part_vel(max_prt*3));     part_vel = 0.0_wp
  allocate(part_rotu(max_prt*3));    part_rotu = 0.0_wp
  allocate(part_stretch(max_prt*3)); part_stretch = 0.0_wp
  allocate(part_diff(max_prt*3));    part_diff = 0.0_wp  

  !> Unpack the wake data into the arrays
  do ip = 1, n_prt
    id_part(ip)                = wake%part_p(ip)%p%id  
    cen((id_part(ip)-1)*3 + 1) = real(wake%part_p(ip)%p%cen(1),   kind=4)   
    cen((id_part(ip)-1)*3 + 2) = real(wake%part_p(ip)%p%cen(2),   kind=4)   
    cen((id_part(ip)-1)*3 + 3) = real(wake%part_p(ip)%p%cen(3),   kind=4)   
    dir((id_part(ip)-1)*3 + 1) = real(wake%part_p(ip)%p%dir(1),   kind=4)   
    dir((id_part(ip)-1)*3 + 2) = real(wake%part_p(ip)%p%dir(2),   kind=4)   
    dir((id_part(ip)-1)*3 + 3) = real(wake%part_p(ip)%p%dir(3),   kind=4)   
    rVortex(id_part(ip))       = real(wake%part_p(ip)%p%r_Vortex, kind=4) 
    mag(id_part(ip))           = real(wake%part_p(ip)%p%mag,      kind=4)  
    vol(id_part(ip))           = real(wake%part_p(ip)%p%vol,      kind=4)  
  end do 

  !> FMM P2P 
  if (sim_param%use_fmm) then 
    call unpack_particles(octree, n_prt, n_interaction, octree_leaf_cen, part_idx_unsorted, &
                          part_idx_start, part_intlist_idx, part_intlist_npart) 
    call unpack_multipole(octree, n_prt, p_mp_b, p_mp_c, p_pexp_pwr, size_exp_octree)
  endif 

#if defined(USE_CUDA)
  !> Allocate memory on the device (Particles)
  call alloc_dev_ptr(d_id_part,  int(n_prt,      c_intptr_t), c_sizeof(int(c_int)),    ierr) 
  call alloc_dev_ptr(d_cen,      int(3*max_prt,  c_intptr_t), c_sizeof(real(c_float)), ierr)
  call alloc_dev_ptr(d_dir,      int(3*max_prt,  c_intptr_t), c_sizeof(real(c_float)), ierr)
  call alloc_dev_ptr(d_mag,      int(max_prt,    c_intptr_t), c_sizeof(real(c_float)), ierr)
  call alloc_dev_ptr(d_rVortex,  int(max_prt,    c_intptr_t), c_sizeof(real(c_float)), ierr) 
  call alloc_dev_ptr(d_vol,      int(max_prt,    c_intptr_t), c_sizeof(real(c_float)), ierr) 

  !> Allocate memory on the device (FMM) 
  if (sim_param%use_fmm) then 
    call alloc_dev_ptr(d_part_idx_unsorted,  int(n_prt, c_intptr_t),             c_sizeof(int(c_int)),    ierr) 
    call alloc_dev_ptr(d_part_idx_start,     int(n_prt, c_intptr_t),             c_sizeof(int(c_int)),    ierr) 
    call alloc_dev_ptr(d_part_intlist_npart, int(n_prt, c_intptr_t),             c_sizeof(int(c_int)),    ierr) 
    call alloc_dev_ptr(d_part_intlist_idx,   int(n_interaction, c_intptr_t),     c_sizeof(int(c_int)),    ierr) 
    call alloc_dev_ptr(d_octree_leaf_cen,    int(3*n_prt, c_intptr_t),           c_sizeof(real(c_float)), ierr)
    call alloc_dev_ptr(d_p_mp_b,             int(3*size_exp_octree, c_intptr_t), c_sizeof(real(c_float)), ierr)
    call alloc_dev_ptr(d_p_mp_c,             int(9*size_exp_octree, c_intptr_t), c_sizeof(real(c_float)), ierr)
    call alloc_dev_ptr(d_p_pexp_pwr,         int(3*size_exp_octree, c_intptr_t), c_sizeof(int(c_int)),    ierr)  
  endif 
  
  !> Allocate memory on the device (output: velocity, stretch, rotu, diff) 
  call alloc_dev_ptr(d_part_vel,     int(3*max_prt,  c_intptr_t), c_sizeof(real(c_float)), ierr)
  call alloc_dev_ptr(d_part_rotu,    int(3*max_prt,  c_intptr_t), c_sizeof(real(c_float)), ierr)
  call alloc_dev_ptr(d_part_stretch, int(3*max_prt,  c_intptr_t), c_sizeof(real(c_float)), ierr)
  call alloc_dev_ptr(d_part_diff,    int(3*max_prt,  c_intptr_t), c_sizeof(real(c_float)), ierr)  
  if (ierr .ne. 0) then
    call error('update_particles_gpu', 'alloc_dev_ptr failed')
    return
  end if 

  !> Obtain the host pointers
  !> input particles 
  h_id_part_ptr      = c_loc(id_part)
  h_cen_ptr          = c_loc(cen)
  h_dir_ptr          = c_loc(dir)
  h_mag_ptr          = c_loc(mag)
  h_rVortex_ptr      = c_loc(rVortex)
  h_vol_ptr          = c_loc(vol) 
  !> input FMM
  if (sim_param%use_fmm) then 
    h_part_idx_unsorted_ptr  = c_loc(part_idx_unsorted)
    h_part_idx_start_ptr     = c_loc(part_idx_start)
    h_part_intlist_npart_ptr = c_loc(part_intlist_npart)
    h_part_intlist_idx_ptr   = c_loc(part_intlist_idx)
    h_octree_leaf_cen_ptr    = c_loc(octree_leaf_cen)
    h_p_mp_b_ptr             = c_loc(p_mp_b)
    h_p_mp_c_ptr             = c_loc(p_mp_c)
    h_p_pexp_pwr_ptr         = c_loc(p_pexp_pwr)
  endif
  !> output particles   
  h_part_vel_ptr     = c_loc(part_vel)  
  h_part_rotu_ptr    = c_loc(part_rotu)
  h_part_stretch_ptr = c_loc(part_stretch)
  h_part_diff_ptr    = c_loc(part_diff) 
  !> Create a CUDA stream 
  ierr = cuda_stream_create(stream) 
  if (ierr .ne. 0) then
    call error('update_particles_gpu', 'cuda_stream_create failed')
    return
  end if 

  !> Copy the arrays to the device (particles) 
  call async_memcpy(d_id_part,  h_id_part_ptr,  int(n_prt, c_intptr_t),     c_sizeof(int(c_int)),     1, stream, ierr) 
  call async_memcpy(d_cen,      h_cen_ptr,      int(3*max_prt, c_intptr_t), c_sizeof(real(c_float)),  1, stream, ierr) 
  call async_memcpy(d_dir,      h_dir_ptr,      int(3*max_prt, c_intptr_t), c_sizeof(real(c_float)),  1, stream, ierr) 
  call async_memcpy(d_mag,      h_mag_ptr,      int(max_prt, c_intptr_t),   c_sizeof(real(c_float)),  1, stream, ierr)
  call async_memcpy(d_rVortex,  h_rVortex_ptr,  int(max_prt, c_intptr_t),   c_sizeof(real(c_float)),  1, stream, ierr) 
  call async_memcpy(d_vol,      h_vol_ptr,      int(max_prt, c_intptr_t),   c_sizeof(real(c_float)),  1, stream, ierr)
  !> Copy the arrays to the device (FMM) 
  if (sim_param%use_fmm) then 
    call async_memcpy(d_part_idx_unsorted,  h_part_idx_unsorted_ptr,  int(n_prt, c_intptr_t),                       &            
                                                                            c_sizeof(int(c_int)),    1, stream, ierr) 
    call async_memcpy(d_part_idx_start,     h_part_idx_start_ptr,     int(n_prt, c_intptr_t),                       &             
                                                                            c_sizeof(int(c_int)),    1, stream, ierr) 
    call async_memcpy(d_part_intlist_npart, h_part_intlist_npart_ptr, int(n_prt, c_intptr_t),                       &            
                                                                            c_sizeof(int(c_int)),    1, stream, ierr) 
    call async_memcpy(d_part_intlist_idx,   h_part_intlist_idx_ptr,   int(n_interaction, c_intptr_t),               &   
                                                                            c_sizeof(int(c_int)),    1, stream, ierr) 
    call async_memcpy(d_octree_leaf_cen,    h_octree_leaf_cen_ptr,    int(3*n_prt, c_intptr_t),                     &   
                                                                            c_sizeof(real(c_float)), 1, stream, ierr) 
    call async_memcpy(d_p_mp_b,             h_p_mp_b_ptr,             int(3*size_exp_octree, c_intptr_t),           &
                                                                            c_sizeof(real(c_float)), 1, stream, ierr) 
    call async_memcpy(d_p_mp_c,             h_p_mp_c_ptr,             int(9*size_exp_octree, c_intptr_t),           &
                                                                            c_sizeof(real(c_float)), 1, stream, ierr) 
    call async_memcpy(d_p_pexp_pwr,         h_p_pexp_pwr_ptr,         int(3*size_exp_octree, c_intptr_t),           &
                                                                            c_sizeof(int(c_int)),    1, stream, ierr) 
  end if

  if (ierr .ne. 0) then
    call error('update_particles_gpu', 'async_memcpy failed')
    return
  end if
  
  !> Call external function to update the wake (C-CUDA GPU kernel)
  if (.not.sim_param%use_fmm) then 
    call cuda_direct_sum(n_prt, max_prt, d_id_part,                                   & 
                        d_cen, d_dir, d_mag, d_rVortex, d_vol,                        & 
                        d_part_vel, d_part_rotu, d_part_stretch, d_part_diff, stream) 
  else 
    call cuda_apply_multipole(n_prt, max_prt, n_interaction, size_exp_octree,              &
                              d_part_idx_unsorted, d_part_idx_start, d_part_intlist_npart, &
                              d_part_intlist_idx,  d_octree_leaf_cen,                      &
                              d_p_mp_b, d_p_mp_c, d_p_pexp_pwr,                            &
                              d_cen, d_dir, d_mag, d_rVortex, d_vol,                       &
                              d_part_vel, d_part_rotu, d_part_stretch, d_part_diff, stream) 
  endif 

  !> 3) close gpu stream  
  ierr = cuda_stream_synchronize(stream)
  if (ierr .ne. 0) then
    call error('update_particles_gpu', 'cuda_stream_synchronize failed')
    return
  end if 

  !> Copy the results back to the host 
  call async_memcpy(h_part_vel_ptr,     d_part_vel,     int(3*max_prt, c_intptr_t), c_sizeof(real(c_float)), 2, stream, ierr) 
  call async_memcpy(h_part_rotu_ptr,    d_part_rotu,    int(3*max_prt, c_intptr_t), c_sizeof(real(c_float)), 2, stream, ierr)
  call async_memcpy(h_part_stretch_ptr, d_part_stretch, int(3*max_prt, c_intptr_t), c_sizeof(real(c_float)), 2, stream, ierr)
  call async_memcpy(h_part_diff_ptr,    d_part_diff,    int(3*max_prt, c_intptr_t), c_sizeof(real(c_float)), 2, stream, ierr)
  if (ierr .ne. 0) then
    call error('update_particles_gpu', 'async_memcpy failed')
    return
  end if 

  !> Free the device memory
  ierr = cuda_free(d_id_part)
  ierr = cuda_free(d_cen)
  ierr = cuda_free(d_dir)
  ierr = cuda_free(d_mag)
  ierr = cuda_free(d_rVortex)
  ierr = cuda_free(d_vol)
  !> Free the device memory (FMM)
  if (sim_param%use_fmm) then 
    ierr = cuda_free(d_part_idx_unsorted)
    ierr = cuda_free(d_part_idx_start)
    ierr = cuda_free(d_part_intlist_npart)
    ierr = cuda_free(d_part_intlist_idx)
    ierr = cuda_free(d_octree_leaf_cen)
    ierr = cuda_free(d_p_mp_b)
    ierr = cuda_free(d_p_mp_c)
    ierr = cuda_free(d_p_pexp_pwr)
  end if 
  !> Free the device memory (output) 
  ierr = cuda_free(d_part_vel)
  ierr = cuda_free(d_part_rotu)
  ierr = cuda_free(d_part_stretch)
  ierr = cuda_free(d_part_diff) 
  if (ierr .ne. 0) then
    call error('update_particles_gpu', 'cuda_free failed')
    return
  end if 

  !> Destroy the stream
  ierr = cuda_stream_destroy(stream)
  if (ierr .ne. 0) then
    call error('update_particles_gpu', 'cuda_stream_destroy failed')
    return
  end if 

#endif 
  
  !> Update the wake data with the results from the GPU kernel
  do ip = 1, n_prt 
    id = wake%part_p(ip)%p%id
    wake%part_p(ip)%p%stretch = 0.0_wp
    wake%part_p(ip)%p%rotu = 0.0_wp

    wake%part_p(ip)%p%vel(1) = part_vel((id-1)*3 + 1) ! X component
    wake%part_p(ip)%p%vel(2) = part_vel((id-1)*3 + 2) ! Y component
    wake%part_p(ip)%p%vel(3) = part_vel((id-1)*3 + 3) ! Z component

    if(sim_param%use_vs) then 
      wake%part_p(ip)%p%stretch(1) = part_stretch((id-1)*3 + 1) ! X component
      wake%part_p(ip)%p%stretch(2) = part_stretch((id-1)*3 + 2) ! Y component
      wake%part_p(ip)%p%stretch(3) = part_stretch((id-1)*3 + 3) ! Z component
      wake%part_p(ip)%p%stretch_alone = wake%part_p(ip)%p%stretch ! Used in reformulated 
    endif 
      
    if (sim_param%use_divfilt) then 
      wake%part_p(ip)%p%rotu(1) = part_rotu((id-1)*3 + 1) ! X component
      wake%part_p(ip)%p%rotu(2) = part_rotu((id-1)*3 + 2) ! Y component
      wake%part_p(ip)%p%rotu(3) = part_rotu((id-1)*3 + 3) ! Z component
    endif 
      
    if(sim_param%use_vd) then 
      wake%part_p(ip)%p%stretch(1) = wake%part_p(ip)%p%stretch(1) + part_diff((id-1)*3 + 1)*two_nu_inf 
      wake%part_p(ip)%p%stretch(2) = wake%part_p(ip)%p%stretch(2) + part_diff((id-1)*3 + 2)*two_nu_inf 
      wake%part_p(ip)%p%stretch(3) = wake%part_p(ip)%p%stretch(3) + part_diff((id-1)*3 + 3)*two_nu_inf 
    endif 
  end do 

  !> deallocate memory
  deallocate(cen, dir, mag, vol, rVortex, id_part)
  deallocate(part_vel, part_rotu, part_stretch, part_diff) 
  !> deallocate memory (FMM)
  if (sim_param%use_fmm) then 
    deallocate(part_idx_unsorted, part_idx_start, part_intlist_npart, part_intlist_idx)
    deallocate(octree_leaf_cen, p_mp_b, p_mp_c, p_pexp_pwr)
  end if 

end subroutine update_wake_gpu



!> Prepare the first row of panels to be inserted inside the linear system
!! Completes the updating to the next time step begun in update_wake
!! first and second row are updated to the next step and new particles are
!! created if necessary; they will appear at the save_date in the next time step
subroutine complete_wake(wake, octree)
  type(t_wake), target, intent(inout)   :: wake
  type(t_octree), intent(inout)         :: octree
  integer                               :: p1, p2
  integer                               :: ip, iw, id, is, nprev
  real(wp)                              :: dist(3) , vel_te(3), pos_p(3)
  real(wp)                              :: dir(3), partvec(3), ave, alpha_p(3), alpha_p_n
  real(wp)                              :: q_1(3), q_2(3), q_3(3)
  real(wp)                              :: alpha_q_1(3), alpha_q_2(3), alpha_q_3(3)
  real(wp)                              :: alpha_p_1(3), alpha_p_2(3), alpha_p_3(3)
  real(wp)                              :: alpha_p_1_mag, alpha_p_2_mag, alpha_p_3_mag
  real(wp)                              :: alpha_p_1_dir(3), alpha_p_2_dir(3), alpha_p_3_dir(3)
  real(wp)                              :: r_Vortex_q_1, r_Vortex_q_2, r_Vortex_q_3 
  real(wp)                              :: r_Vortex_p_1, r_Vortex_p_2, r_Vortex_p_3, r_Vortex 
  integer                               :: n_part, count_free
  real(wp)                              :: vel_in(3), vel_out(3), wind(3), filt_eta
  real(wp)                              :: sigma_dot
  real(wp), allocatable                 :: alpha_pedrizzetti(:,:)

  character(len=max_char_len)           :: msg
  character(len=*), parameter           :: this_sub_name='complete_wake'

!==> Particles: update the position and intensity in time, avoid penetration
!               and chech if remain into the boundaries
  n_part = wake%n_prt
  filt_eta = sim_param%alpha_divfilt/sim_param%dt
select case (sim_param%integrator)
  case('euler') ! Explicit Euler
!$omp parallel do schedule(dynamic,4) private(ip,pos_p,alpha_p,alpha_p_n,vel_in,vel_out, sigma_dot, r_Vortex)
  do ip = 1, n_part

    if(.not. wake%part_p(ip)%p%free) then 
      if( wake%part_p(ip)%p%mag .ge. sim_param%mag_threshold) then ! to avoid negative magnitudes (and too small)

        pos_p = wake%part_p(ip)%p%cen + wake%part_p(ip)%p%vel* &
                sim_param%dt*real(sim_param%ndt_update_wake,wp)

        if(all(pos_p .ge. wake%part_box_min) .and. &
            all(pos_p .le. wake%part_box_max)) then
          wake%part_p(ip)%p%cen = pos_p

          if(sim_param%use_vs .or. sim_param%use_vd) then

            ! add reformulated contribution (Alvarez rVPM 2023)
            sigma_dot = 0.0_wp
            if(sim_param%use_reformulated) then
              wake%part_p(ip)%p%stretch = wake%part_p(ip)%p%stretch & 
                                          - (sim_param%g + sim_param%f)/(1.0_wp/3.0_wp + sim_param%f) & 
                                          * sum(wake%part_p(ip)%p%stretch_alone*wake%part_p(ip)%p%dir) * wake%part_p(ip)%p%dir

              sigma_dot = - (sim_param%g + sim_param%f)/(1.0_wp + 3.0_wp*sim_param%f) &
                          * wake%part_p(ip)%p%r_Vortex/wake%part_p(ip)%p%mag & 
                          * sum(wake%part_p(ip)%p%stretch_alone*wake%part_p(ip)%p%dir)
            endif

            !add divergence filtering (Pedrizzetti Relaxation)
            if(sim_param%use_divfilt .and. norm2(wake%part_p(ip)%p%rotu) .ge. 1.0e-9_wp) then
              wake%part_p(ip)%p%stretch = wake%part_p(ip)%p%stretch - &
                filt_eta/real(sim_param%ndt_update_wake,wp)*( wake%part_p(ip)%p%dir*wake%part_p(ip)%p%mag - &
                wake%part_p(ip)%p%rotu*wake%part_p(ip)%p%mag/norm2(wake%part_p(ip)%p%rotu))
            endif

            !Explicit Euler
            alpha_p = wake%part_p(ip)%p%dir*wake%part_p(ip)%p%mag + &
                            wake%part_p(ip)%p%stretch* &
                            sim_param%dt*real(sim_param%ndt_update_wake,wp)
            alpha_p_n = norm2(alpha_p)

            if(sim_param%use_reformulated) then
              !r_Vortex update
              r_Vortex = wake%part_p(ip)%p%r_Vortex &
                        + sigma_dot * sim_param%dt*real(sim_param%ndt_update_wake,wp)
            else 
              r_Vortex = wake%part_p(ip)%p%r_Vortex
            endif
            
            !Magnitude check to avoid division by zero and negative magnitudes
            if(alpha_p_n .ge. sim_param%mag_threshold .and. r_Vortex .ge. sim_param%mag_threshold) then
              wake%part_p(ip)%p%dir = alpha_p/alpha_p_n
              wake%part_p(ip)%p%mag = alpha_p_n 
              if(sim_param%use_reformulated) then
                wake%part_p(ip)%p%r_Vortex = r_Vortex
              endif
            else
              wake%part_p(ip)%p%free = .true.
!$omp atomic update
              wake%n_prt = wake%n_prt -1
!$omp end atomic
            endif !magnitude check
          endif !use_vs 
        else !part_box
          wake%part_p(ip)%p%free = .true.
!$omp atomic update
          wake%n_prt = wake%n_prt -1
!$omp end atomic
        endif !part box  
      else !magnitude
        wake%part_p(ip)%p%free = .true.
!$omp atomic update
        wake%n_prt = wake%n_prt -1
!$omp end atomic       
      endif !magnitude
    endif ! not free
  enddo
!$omp end parallel do

  case('low_storage') ! Low storage Runge-Kutta 
    !> 1st stage
    count_free = 0
    if(sim_param%use_divfilt) then 
      allocate(alpha_pedrizzetti(n_part,3)); alpha_pedrizzetti = 0.0_wp
    endif
!$omp parallel do schedule(dynamic,4) private(ip, q_1, alpha_q_1, alpha_p_1, sigma_dot, r_Vortex_q_1, r_Vortex_p_1)
    do ip = 1, n_part
      if ( .not. wake%part_p(ip)%p%free) then
        if( wake%part_p(ip)%p%mag .ge. sim_param%mag_threshold) then ! to avoid negative magnitudes (and too small)

          if(sim_param%use_divfilt .and. norm2(wake%part_p(ip)%p%rotu) .ge. 1.0e-9_wp) then 
            ! In this case (low_storage) the contribution to alpha is calculated
            ! directly, instead of acting on stretch. Added to alpha_p_3 after 3rd stage
            alpha_pedrizzetti(ip,:) = (1.0_wp-sim_param%alpha_divfilt)*wake%part_p(ip)%p%mag*wake%part_p(ip)%p%dir &
                                    + sim_param%alpha_divfilt*wake%part_p(ip)%p%mag &
                                    * wake%part_p(ip)%p%rotu/norm2(wake%part_p(ip)%p%rotu) &
                                    - wake%part_p(ip)%p%mag*wake%part_p(ip)%p%dir ! Only the increment is considered
          endif

          q_1 = wake%part_p(ip)%p%vel*sim_param%dt*real(sim_param%ndt_update_wake,wp)
          wake%part_p(ip)%p%cen = wake%part_p(ip)%p%cen + 1.0_wp/3.0_wp*q_1 
          
          sigma_dot = 0.0_wp
          if(sim_param%use_reformulated) then
            wake%part_p(ip)%p%stretch = wake%part_p(ip)%p%stretch & 
                                        - (sim_param%g + sim_param%f)/(1.0_wp/3.0_wp + sim_param%f) & 
                                        * sum(wake%part_p(ip)%p%stretch_alone*wake%part_p(ip)%p%dir) * wake%part_p(ip)%p%dir
            sigma_dot = - (sim_param%g + sim_param%f)/(1.0_wp + 3.0_wp*sim_param%f) &
                        * wake%part_p(ip)%p%r_Vortex/wake%part_p(ip)%p%mag & 
                        * sum(wake%part_p(ip)%p%stretch_alone*wake%part_p(ip)%p%dir)
          endif        

          alpha_q_1 = wake%part_p(ip)%p%stretch*sim_param%dt*real(sim_param%ndt_update_wake,wp) 
          alpha_p_1 = wake%part_p(ip)%p%dir*wake%part_p(ip)%p%mag + 1.0_wp/3.0_wp*alpha_q_1  
          if(sim_param%use_reformulated) then
            !> r_Vortex update
            r_Vortex_q_1 = sigma_dot * sim_param%dt*real(sim_param%ndt_update_wake,wp)
            r_Vortex_p_1 = wake%part_p(ip)%p%r_Vortex & 
                                        + 1.0_wp/3.0_wp*r_Vortex_q_1
          else 
            r_Vortex_p_1 = wake%part_p(ip)%p%r_Vortex
          endif
          if(norm2(alpha_p_1) .ge. sim_param%mag_threshold .and. r_Vortex_p_1 .ge. sim_param%mag_threshold) then 
            wake%part_p(ip)%p%mag = norm2(alpha_p_1) !> mag
            wake%part_p(ip)%p%dir = alpha_p_1/(wake%part_p(ip)%p%mag) !> direction 

            if(sim_param%use_reformulated) then
              wake%part_p(ip)%p%r_Vortex = r_Vortex_p_1 
            endif
            !> assign old values
            wake%part_p(ip)%p%cen_prev = wake%part_p(ip)%p%cen
            wake%part_p(ip)%p%dir_prev = wake%part_p(ip)%p%dir
            wake%part_p(ip)%p%mag_prev = wake%part_p(ip)%p%mag
            wake%part_p(ip)%p%vel_prev = q_1 !> velocity*dt
            wake%part_p(ip)%p%stretch_prev = alpha_q_1 !> stretch*dt
            wake%part_p(ip)%p%r_Vortex_prev = r_Vortex_q_1 !> sigma_dot*dt
          else !mag check
            wake%part_p(ip)%p%free = .true.
!$omp atomic update
            count_free = count_free + 1
!$omp end atomic   
          endif !mag check
        else !magnitude
          wake%part_p(ip)%p%free = .true.
!$omp atomic update
          count_free = count_free + 1
!$omp end atomic     
        endif !magnitude
      endif !not free
    enddo
!$omp end parallel do
    
    !> 2nd stage 
    if (sim_param%use_vs .and. sim_param%use_divfilt .and. sim_param%use_vd) then 
      if (.not. sim_param%use_gpu) then 
        call apply_multipole_optimized_CPU(wake%part_p, octree)   
      else
        !call apply_multipole_optimized_GPU(wake%part_p, octree)   
      end if
    else 
      !call apply_multipole(wake%part_p, octree)
    endif 
!$omp parallel do schedule(dynamic,4) private(ip, q_2, alpha_q_2, alpha_p_2, sigma_dot, r_Vortex_q_2, r_Vortex_p_2)                        
    do ip = 1, n_part
      if ( .not. wake%part_p(ip)%p%free) then 
        if( wake%part_p(ip)%p%mag .ge. sim_param%mag_threshold) then ! to avoid negative magnitudes (and too small) 
          q_2 = wake%part_p(ip)%p%vel*sim_param%dt*real(sim_param%ndt_update_wake,wp) - &
                5.0_wp/9.0_wp*wake%part_p(ip)%p%vel_prev  
          wake%part_p(ip)%p%cen = wake%part_p(ip)%p%cen_prev + 15.0_wp/16.0_wp*q_2 

          sigma_dot = 0.0_wp
          if(sim_param%use_reformulated) then
            wake%part_p(ip)%p%stretch = wake%part_p(ip)%p%stretch & 
                                        - (sim_param%g + sim_param%f)/(1.0_wp/3.0_wp + sim_param%f) & 
                                        * sum(wake%part_p(ip)%p%stretch_alone*wake%part_p(ip)%p%dir) * wake%part_p(ip)%p%dir

            sigma_dot = - (sim_param%g + sim_param%f)/(1.0_wp + 3.0_wp*sim_param%f) &
                        * wake%part_p(ip)%p%r_Vortex/wake%part_p(ip)%p%mag & 
                        * sum(wake%part_p(ip)%p%stretch_alone*wake%part_p(ip)%p%dir)
          endif
          alpha_q_2 = wake%part_p(ip)%p%stretch*sim_param%dt*real(sim_param%ndt_update_wake,wp) - &
                      5.0_wp/9.0_wp*wake%part_p(ip)%p%stretch_prev 
          alpha_p_2 = wake%part_p(ip)%p%dir_prev*wake%part_p(ip)%p%mag_prev + 15.0_wp/16.0_wp*alpha_q_2 
          !> r_Vortex update
          if(sim_param%use_reformulated) then
            r_Vortex_q_2 = sigma_dot * sim_param%dt*real(sim_param%ndt_update_wake,wp) - &
                            5.0_wp/9.0_wp*wake%part_p(ip)%p%r_Vortex_prev
            r_Vortex_p_2 = wake%part_p(ip)%p%r_Vortex + 15.0_wp/16.0_wp*r_Vortex_q_2
          else
            r_Vortex_p_2 = wake%part_p(ip)%p%r_Vortex
          endif
          if(norm2(alpha_p_2) .ge. sim_param%mag_threshold .and. r_Vortex_p_2 .ge. sim_param%mag_threshold) then 
            wake%part_p(ip)%p%mag = norm2(alpha_p_2)
            wake%part_p(ip)%p%dir = alpha_p_2/(wake%part_p(ip)%p%mag)  

            if(sim_param%use_reformulated) then
              wake%part_p(ip)%p%r_Vortex = r_Vortex_p_2
            endif
            !> assign old values
            wake%part_p(ip)%p%cen_prev = wake%part_p(ip)%p%cen
            wake%part_p(ip)%p%dir_prev = wake%part_p(ip)%p%dir
            wake%part_p(ip)%p%mag_prev = wake%part_p(ip)%p%mag
            wake%part_p(ip)%p%vel_prev = q_2 !> velocity*dt
            wake%part_p(ip)%p%stretch_prev = alpha_q_2 !> stretch*dt
            wake%part_p(ip)%p%r_Vortex_prev = r_Vortex_q_2 !> sigma_dot*dt
          else !mag check
            wake%part_p(ip)%p%free = .true.
!$omp atomic update
            count_free = count_free + 1
!$omp end atomic    
          endif !mag check
        else !magnitude
          wake%part_p(ip)%p%free = .true.
!$omp atomic update
          count_free = count_free + 1
!$omp end atomic    
        endif !magnitude
      endif !not free
    enddo
!$omp end parallel do

    !> 3rd stage 
    if (sim_param%use_vs .and. sim_param%use_divfilt .and. sim_param%use_vd) then 
      if (.not. sim_param%use_gpu) then 
        call apply_multipole_optimized_CPU(wake%part_p, octree)   
      else
    !   call apply_multipole_optimized_GPU(wake%part_p, octree)   
      end if
    else 
      !call apply_multipole(wake%part_p, octree)
    endif 
  
!$omp parallel do schedule(dynamic,4) private(ip, pos_p, vel_in,vel_out, q_3, &
!$omp& alpha_q_3, alpha_p_3_mag, alpha_p_3_dir, alpha_p_3, sigma_dot, r_Vortex_q_3, r_Vortex_p_3)         
    do ip = 1, n_part 
    
      if ( .not. wake%part_p(ip)%p%free) then
        if( wake%part_p(ip)%p%mag .ge. sim_param%mag_threshold) then ! to avoid negative magnitudes (and too small) 
          q_3 = wake%part_p(ip)%p%vel*sim_param%dt*real(sim_param%ndt_update_wake,wp) - &
                153.0_wp/128.0_wp*wake%part_p(ip)%p%vel_prev 
          pos_p = wake%part_p(ip)%p%cen_prev + 8.0_wp/15.0_wp*q_3 
          sigma_dot = 0.0_wp
          if(sim_param%use_reformulated) then
            wake%part_p(ip)%p%stretch = wake%part_p(ip)%p%stretch & 
                                      - (sim_param%g + sim_param%f)/(1.0_wp/3.0_wp + sim_param%f) & 
                                      * sum(wake%part_p(ip)%p%stretch_alone*wake%part_p(ip)%p%dir) * wake%part_p(ip)%p%dir

            sigma_dot = - (sim_param%g + sim_param%f)/(1.0_wp + 3.0_wp*sim_param%f) &
                      * wake%part_p(ip)%p%r_Vortex/wake%part_p(ip)%p%mag & 
                      * sum(wake%part_p(ip)%p%stretch_alone*wake%part_p(ip)%p%dir)
          endif
          alpha_q_3 = wake%part_p(ip)%p%stretch*sim_param%dt - 153.0_wp/128.0_wp*wake%part_p(ip)%p%stretch_prev  
          alpha_p_3 = wake%part_p(ip)%p%dir_prev*wake%part_p(ip)%p%mag_prev + 8.0_wp/15.0_wp*alpha_q_3

          !add Pedrizzetti contribution
          if(sim_param%use_divfilt) then 
            alpha_p_3 = alpha_p_3 + alpha_pedrizzetti(ip,:)
          endif
          if (sim_param%use_reformulated) then
            !r_Vortex update
            r_Vortex_q_3 = sigma_dot * sim_param%dt*real(sim_param%ndt_update_wake,wp) - &
                            153.0_wp/128.0_wp*wake%part_p(ip)%p%r_Vortex_prev
            r_Vortex_p_3 = wake%part_p(ip)%p%r_Vortex + 8.0_wp/15.0_wp*r_Vortex_q_3
          else 
            r_Vortex_p_3 = wake%part_p(ip)%p%r_Vortex
          endif
          if(norm2(alpha_p_3) .ge. sim_param%mag_threshold .and. r_Vortex_p_3 .ge. sim_param%mag_threshold) then
            alpha_p_3_mag = norm2(alpha_p_3)
            alpha_p_3_dir = alpha_p_3/(alpha_p_3_mag)
              
            if(all(pos_p .ge. wake%part_box_min) .and. &
                all(pos_p .le. wake%part_box_max)) then
              wake%part_p(ip)%p%cen = pos_p
              wake%part_p(ip)%p%dir = alpha_p_3_dir
              wake%part_p(ip)%p%mag = alpha_p_3_mag
              if (sim_param%use_reformulated) then
                wake%part_p(ip)%p%r_Vortex = r_Vortex_p_3
              endif
            else !part_box
              wake%part_p(ip)%p%free = .true.
!$omp atomic update
              count_free = count_free + 1
!$omp end atomic
            endif !part_box
          else !mag check
            wake%part_p(ip)%p%free = .true.
!$omp atomic update
            count_free = count_free + 1
!$omp end atomic
          endif !mag check
        else !magnitude
          wake%part_p(ip)%p%free = .true.
!$omp atomic update
          count_free = count_free + 1
!$omp end atomic
        endif !magnitude
      endif !not free
    enddo
!$omp end parallel do

wake%n_prt = wake%n_prt - count_free
if(sim_param%use_divfilt) then
  deallocate(alpha_pedrizzetti)
endif 
end select 

end subroutine complete_wake

!----------------------------------------------------------------------

subroutine compute_vel_from_all(wake, pos, vel)
  type(t_wake), intent(in)        :: wake
  real(wp), intent(in)            :: pos(3)
  real(wp), intent(out)           :: vel(3)

  integer                         :: ie
  real(wp)                        :: v(3)

  vel = 0.0_wp

  !calculate the influence of particles
  do ie=1,size(wake%part_p)
    call wake%part_p(ie)%p%compute_vel(pos, v)
    vel = vel + v*one_4pi
  enddo

end subroutine compute_vel_from_all

!----------------------------------------------------------------------

subroutine get_vel_free(this, wake, pos, vel)
  class(t_free_wake)                    :: this
  type(t_wake), intent(in)              :: wake
  real(wp), intent(in)                  :: pos(3)
  real(wp), intent(out)                 :: vel(3)

  call compute_vel_from_all(wake, pos, vel)

  !vel = vel + sim_param%u_inf
  vel = vel + variable_wind(pos, sim_param%time) 

end subroutine get_vel_free

!---------------------------------------------------------------------

end module mod_wake_test
