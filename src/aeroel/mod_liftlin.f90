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
!!          Federico Fonte
!!          Davide Montagnani
!!          Matteo Tugnoli
!!          Alessandro Cocco
!!          Alberto Savino
!!=========================================================================

!> Module containing the specific subroutines for the lifting line
!! type of aerodynamic elements
module mod_liftlin

use mod_param, only: &
  wp, pi, one_4pi, max_char_len, prev_tri, next_tri, prev_qua, next_qua

use mod_handling, only: &
  error, warning, printout

use mod_doublet, only: &
  potential_calc_doublet , &
  velocity_calc_doublet  , &
  gradient_calc_doublet

use mod_linsys_vars, only: &
  t_linsys

use mod_sim_param, only: &
  sim_param

use mod_math, only: &
  cross

use mod_c81, only: &
  t_aero_tab, interp_aero_coeff

use mod_aeroel, only: &
  c_elem, c_pot_elem, c_vort_elem, c_impl_elem, c_expl_elem, &
  t_elem_p, t_pot_elem_p, t_vort_elem_p, t_impl_elem_p, t_expl_elem_p

use mod_vortpart, only: &
  t_vortpart_p

use mod_vortline, only: &
  t_vortline

use mod_wind, only: &
  variable_wind

  use iso_c_binding, only:  &
  c_intptr_t, c_float, c_int, c_ptr, c_sizeof, c_loc

#if defined(USE_CUDA)
use mod_cudainterface, only: &
  cuda_stream_create, cuda_stream_synchronize, cuda_stream_destroy, &
  async_memcpy, alloc_dev_ptr, cuda_free, cuda_update_vel_async 
#endif 


!----------------------------------------------------------------------

implicit none

public :: t_liftlin, t_liftlin_p, update_liftlin,  &
          solve_liftlin, solve_liftlin_GPU

!----------------------------------------------------------------------

type :: t_liftlin_p
  type(t_liftlin), pointer :: p
end type

type, extends(c_expl_elem) :: t_liftlin
  real(wp), allocatable :: tang_cen(:)
  real(wp), allocatable :: bnorm_cen(:)
  real(wp)              :: csi_cen
  integer               :: i_airfoil(2)
  real(wp)              :: chord
  real(wp)              :: ac_points(3,2) 
  real(wp)              :: ctr_pt(3)
  real(wp)              :: d_2pi_coslambda
  real(wp)              :: nor_zeroLift(3)
  real(wp)              :: twist
  real(wp)              :: eta 
  real(wp)              :: alpha
  real(wp)              :: alpha_ll
  real(wp)              :: vel_2d
  real(wp)              :: up_x
  real(wp)              :: up_y
  real(wp)              :: up_z
  real(wp)              :: vel_outplane
  real(wp)              :: aero_coeff(3)
  real(wp)              :: alpha_unsteady
  real(wp)              :: Gamma_old
  real(wp)              :: Gamma_old_old
  !> new field for load computations
  real(wp) :: vel_ctr_pt(3)
  real(wp) ::  al_ctr_pt

  !> time derivative of the LL intensity (for unsteady loads)
  real(wp) :: dGamma_dt

  

contains

  procedure, pass(this) :: compute_pot      => compute_pot_liftlin
  procedure, pass(this) :: compute_linear_pot      => compute_linear_pot_liftlin
  procedure, pass(this) :: compute_vel      => compute_vel_liftlin
  procedure, pass(this) :: compute_grad     => compute_grad_liftlin
  procedure, pass(this) :: compute_psi      => compute_psi_liftlin
  procedure, pass(this) :: compute_pres     => compute_pres_liftlin
  procedure, pass(this) :: compute_dforce   => compute_dforce_liftlin
  procedure, pass(this) :: calc_geo_data    => calc_geo_data_liftlin

end type

character(len=*), parameter :: this_mod_name='mod_liftlin'

integer :: it = 0

!----------------------------------------------------------------------
contains
!----------------------------------------------------------------------

!> Compute the potential due to a lifting line
!!
!! this subroutine employs doublets  to calculate
!! the AIC of a lifting line on a surface panel, adding the contribution
!! to an equation for the potential.
subroutine compute_pot_liftlin (this, A, b, pos,i,j)
  class(t_liftlin), intent(inout) :: this
  real(wp), intent(out) :: A
  real(wp), intent(out) :: b
  real(wp), intent(in) :: pos(:)
  integer , intent(in) :: i,j

  real(wp) :: dou

  if ( i .ne. j ) then
    call potential_calc_doublet(this, dou, pos)
  else
!   AIC (doublets) = 0.0   -> dou = 0
    dou = -2.0_wp*pi
  end if

  A = -dou

  b=0.0_wp

end subroutine compute_pot_liftlin


!> Compute the linear potential due to a lifting line
!! (DUMMY ROUTINE)
!! this subroutine employs doublets  to calculate
!! the AIC of a lifting line on a surface panel, adding the contribution
!! to an equation for the potential.
subroutine compute_linear_pot_liftlin (this, TL, TR, pos,i,j)
  class(t_liftlin), intent(inout) :: this
  real(wp), intent(out) :: TL
  real(wp), intent(out) :: TR
  real(wp), intent(in) :: pos(:)
  integer , intent(in) :: i,j


end subroutine compute_linear_pot_liftlin
!----------------------------------------------------------------------

!> Compute the velocity due to a lifting line
!!
!! This subroutine employs doublets basic subroutines to calculate
!! the AIC coefficients of a lifting line to a vortex ring, adding
!! the contribution to an equation for the velocity
subroutine compute_psi_liftlin (this, A, b, pos, nor, i, j )
  class(t_liftlin), intent(inout) :: this
  real(wp), intent(out) :: A
  real(wp), intent(out) :: b
  real(wp), intent(in) :: pos(:)
  real(wp), intent(in) :: nor(:)
  integer , intent(in) :: i , j

  real(wp) :: vdou(3)

  call velocity_calc_doublet(this, vdou, pos)

  A = dot_product(vdou, nor)


  !  b = ... (from boundary conditions)
  !TODO: consider moving this outside
  if ( i .eq. j ) then
    b =  4.0_wp*pi
  else
    b = 0.0_wp
  end if

end subroutine compute_psi_liftlin

!----------------------------------------------------------------------

!> Compute the velocity induced by a lifting line in a prescribed position
!!
!! WARNING: the velocity calculated, to be consistent with the formulation of
!! the equations is multiplied by 4*pi, to obtain the actual velocity the
!! result of the present subroutine MUST be DIVIDED by 4*pi
subroutine compute_vel_liftlin (this, pos, vel)
  class(t_liftlin), intent(in) :: this
  real(wp), intent(in) :: pos(:)
  real(wp), intent(out) :: vel(3)

  real(wp) :: vdou(3)

  ! 1 - 2
  ! 4 - 3 

  call velocity_calc_doublet(this, vdou, pos) 
  vel = vdou*this%mag 

end subroutine compute_vel_liftlin


!----------------------------------------------------------------------

!> Compute the velocity induced by a lifting line in a prescribed position
!!
!! WARNING: the velocity calculated, to be consistent with the formulation of
!! the equations is multiplied by 4*pi, to obtain the actual velocity the
!! result of the present subroutine MUST be DIVIDED by 4*pi
subroutine compute_grad_liftlin (this, pos, grad)
  class(t_liftlin), intent(in) :: this
  real(wp), intent(in) :: pos(:)

  real(wp), intent(out) :: grad(3,3)

  real(wp) :: grad_dou(3,3)

  ! doublet ---
  call gradient_calc_doublet(this, grad_dou, pos)

  grad = grad_dou*this%mag


end subroutine compute_grad_liftlin

!----------------------------------------------------------------------

subroutine compute_cp_liftlin (this, elems)
  class(t_liftlin), intent(inout) :: this
  type(t_elem_p), intent(in) :: elems(:)

  character(len=*), parameter      :: this_sub_name='compute_cp_liftlin'

  call error(this_sub_name, this_mod_name, 'This was not supposed to &
  &happen, a team of professionals is underway to remove the evidence')

end subroutine compute_cp_liftlin

!----------------------------------------------------------------------

!> The computation of the pressure in the lifting line is not meant to
!! happen, loads are retrieved from the tables
subroutine compute_pres_liftlin (this, R_g)
  class(t_liftlin) , intent(inout) :: this
  real(wp)         , intent(in)    :: R_g(3,3)

  character(len=*), parameter      :: this_sub_name='compute_pres_liftlin'

  call error(this_sub_name, this_mod_name, 'This was not supposed to &
  &happen, a team of professionals is underway to remove the evidence')

end subroutine compute_pres_liftlin

!----------------------------------------------------------------------

!> The computation of loads happens in solve_liftlin and not in
!! this subroutine, which is not used
subroutine compute_dforce_liftlin (this)
  class(t_liftlin), intent(inout) :: this
  !type(t_elem_p), intent(in) :: elems(:)

  character(len=*), parameter      :: this_sub_name='compute_dforce_liftlin'

  call error(this_sub_name, this_mod_name, 'This was not supposed to &
  &happen, a team of professionals is underway to remove the evidence')


end subroutine compute_dforce_liftlin

!----------------------------------------------------------------------

!> Update of the solution of the lifting line.
!!
!! Here the extrapolation of the lifting line solution is performed
subroutine update_liftlin(elems_ll, linsys)
  type(t_liftlin_p), intent(inout)  :: elems_ll(:)
  type(t_linsys), intent(inout)     :: linsys

  real(wp), allocatable             :: res_temp(:)

  it = it + 1

  !HERE extrapolate the solution before the linear system
  if (it .gt. 2) then
    allocate(res_temp(size(linsys%res_expl,1)))
    res_temp = linsys%res_expl(:,1)
    ! no extrapolation ---
    linsys%res_expl(:,1) = res_temp
    linsys%res_expl(:,2) = res_temp
    deallocate(res_temp)
  else
    linsys%res_expl(:,2) = linsys%res_expl(:,1)
  endif

end subroutine update_liftlin


!> Solve the lifting line, in an iterative way
!!
!! The lifting line solution is not obtained from the solution of the linear
!! system. It is fully explicit, but by being nonlinear requires an
!! iterative solution.
subroutine solve_liftlin(elems_ll, elems_tot, &
                          elems_impl, elems_ad, &
                          elems_wake, elems_vort, &
                          airfoil_data, it)
  type(t_liftlin_p), intent(inout)   :: elems_ll(:)
  type(t_pot_elem_p),  intent(in)    :: elems_tot(:)
  type(t_impl_elem_p), intent(in)    :: elems_impl(:)
  type(t_expl_elem_p), intent(in)    :: elems_ad(:)
  type(t_pot_elem_p),  intent(in)    :: elems_wake(:)
  type(t_vort_elem_p), intent(in)    :: elems_vort(:)
  type(t_aero_tab),    intent(in)    :: airfoil_data(:)
  
  real(wp)                           :: wind(3)
  integer                            :: i_l, j, ic, ie, ie_i, ip
  real(wp)                           :: vel(3), v(3), up(3), pos(3) 
  real(wp), allocatable              :: vel_w(:,:) , vel_w_vort(:,:) 
  real(wp)                           :: unorm, alpha, alpha_2d
  real(wp), allocatable              :: aero_coeff(:)
  real(wp)                           :: mean_gamma 
  logical                            :: convergence 
  real(wp), allocatable              :: vel_constant(:,:)

  !> sim_param
  ! fixed point algorithm for ll
  real(wp)                          :: fp_tol , fp_damp , diff, diff_alpha
  integer                           :: fp_maxIter
  

  integer, intent(in)               :: it

  real(wp) , allocatable            :: diff_v(:)
  character(len=max_char_len)       :: msg
  character(len=*), parameter       :: this_sub_name = 'solve_liftlin'

  allocate( diff_v(sim_param%llMaxIter+1) ) ; diff_v = 0.0_wp

  ! params of the fixed point iterations
  fp_tol     = sim_param%llTol
  fp_damp    = sim_param%llDamp
  fp_maxIter = sim_param%llMaxIter
  
  !=== Compute the velocity from all the elements except for liftling elems ===
  ! and store it outside the loop, since it is constant
  allocate(vel_w     (3,size(elems_ll))) ; vel_w      = 0.0_wp
  allocate(vel_w_vort(3,size(elems_ll))) ; vel_w_vort = 0.0_wp
  allocate(vel_constant(3, size(elems_ll))); vel_constant = 0.0_wp 

!$omp parallel do private(i_l, j, v) schedule(dynamic)
  do i_l = 1,size(elems_ll)
    do j = 1,size(elems_impl) ! body panels: implicit
      call elems_impl(j)%p%compute_vel(elems_ll(i_l)%p%cen,v)
      vel_w(:,i_l) = vel_w(:,i_l) + v
    enddo
    do j = 1,size(elems_ad) ! actuator disks
      call elems_ad(j)%p%compute_vel(  elems_ll(i_l)%p%cen,v)
      vel_w(:,i_l) = vel_w(:,i_l) + v
    enddo
    do j = 1,size(elems_wake) ! wake panels
      call elems_wake(j)%p%compute_vel(elems_ll(i_l)%p%cen,v)
      vel_w(:,i_l) = vel_w(:,i_l) + v
    enddo
    do j = 1,size(elems_vort) ! wake vort: particles + end_vort 
      call elems_vort(j)%p%compute_vel(elems_ll(i_l)%p%cen,v)
      vel_w     (:,i_l) = vel_w(:,i_l) + v
      vel_w_vort(:,i_l) = vel_w_vort(:,i_l) + v
    enddo
    elems_ll(i_l)%p%uvort = vel_w_vort(:,i_l) * one_4pi
  enddo
!$omp end parallel do
  
  !> store the constant part of the velocity 
  do i_l = 1, size(elems_ll)
    wind = variable_wind(elems_ll(i_l)%p%cen, sim_param%time) 
    vel_constant(:,i_l) = vel_w(:,i_l)*one_4pi + wind - elems_ll(i_l)%p%ub 
  enddo  


  call calculate_liftlin(elems_ll, airfoil_data, vel_constant)  
  !clean up ---
  deallocate(vel_w, vel_w_vort)

end subroutine solve_liftlin


subroutine solve_liftlin_GPU(elems_ll, elems_tot, &
                              elems_impl, elems_ad, &
                              elems_wake, part, end_vorts, &
                              n_prt, max_prt, airfoil_data, it)

  type(t_liftlin_p), intent(inout)   :: elems_ll(:)
  type(t_pot_elem_p),  intent(in)    :: elems_tot(:)
  type(t_impl_elem_p), intent(in)    :: elems_impl(:)
  type(t_expl_elem_p), intent(in)    :: elems_ad(:)
  type(t_pot_elem_p),  intent(in)    :: elems_wake(:)
  type(t_vortpart_p),  intent(in)    :: part(:)
  class(t_vortline),   intent(in)    :: end_vorts(:)
  integer,             intent(in)    :: n_prt, max_prt 
  type(t_aero_tab),    intent(in)    :: airfoil_data(:)
  integer, intent(in)                :: it

  !> host array for the GPU 
  integer(c_int), allocatable, target :: id_part(:)               
  real(c_float), allocatable, target  :: cen(:), elem_cen(:), dir(:), rVortex(:), mag(:)                      
  real(c_float), allocatable, target  :: vel_part(:)               
  !> host pointers 
  type(c_ptr)                         :: h_id_part_ptr
  type(c_ptr)                         :: h_cen_ptr, h_elem_cen_ptr, h_dir_ptr, h_rVortex_ptr, h_mag_ptr 
  type(c_ptr)                         :: h_vel_part_ptr 
  !> device pointers
  type(c_ptr)                         :: d_id_part
  type(c_ptr)                         :: d_cen, d_elem_cen, d_dir, d_rVortex, d_mag
  type(c_ptr)                         :: d_vel_part 
  !> cuda streams
  integer(c_intptr_t)                 :: stream
  integer(c_int)                      :: ierr 

  real(wp)                           :: wind(3)
  integer                            :: i_l, j, ic, ie, ie_i, ip
  real(wp)                           :: vel(3), v(3), up(3), pos(3) 
  real(wp), allocatable              :: vel_w(:,:) , vel_w_vort(:,:), vel_constant(:,:) 
  ! sizes
  integer                            :: n_elems
  type(t_liftlin), pointer          :: el

  real(wp) , allocatable            :: diff_v(:)
  character(len=max_char_len)       :: msg
  character(len=*), parameter       :: this_sub_name = 'solve_liftlin_GPU'

  ! params for GPU acceleration 
  n_elems = size(elems_ll) ! center control points on explicit elements panels

  !> 1.1) Allocate memory for the arrays needed to CUDA
  allocate(id_part(n_prt));            id_part = 0
  allocate(cen(3*max_prt));            cen = 0.0_wp
  allocate(dir(3*max_prt));            dir = 0.0_wp
  allocate(mag(max_prt));              mag = 0.0_wp
  allocate(rVortex(max_prt));          rVortex = 0.0_wp
  allocate(elem_cen(3*n_elems));       elem_cen = 0.0_wp         
  !> allocate result_vel array  
  allocate(vel_part(3*n_elems));       vel_part = 0.0_wp
  allocate(vel_w     (3,n_elems)) ; vel_w      = 0.0_wp
  allocate(vel_w_vort(3,n_elems)) ; vel_w_vort = 0.0_wp

  ! Arrays definition
  do ip = 1, n_prt
    id_part(ip)                = part(ip)%p%id  
    cen((id_part(ip)-1)*3 + 1) = real(part(ip)%p%cen(1),   kind=4)   
    cen((id_part(ip)-1)*3 + 2) = real(part(ip)%p%cen(2),   kind=4)   
    cen((id_part(ip)-1)*3 + 3) = real(part(ip)%p%cen(3),   kind=4)   
    dir((id_part(ip)-1)*3 + 1) = real(part(ip)%p%dir(1),   kind=4)   
    dir((id_part(ip)-1)*3 + 2) = real(part(ip)%p%dir(2),   kind=4)   
    dir((id_part(ip)-1)*3 + 3) = real(part(ip)%p%dir(3),   kind=4)   
    rVortex(id_part(ip))       = real(part(ip)%p%r_Vortex, kind=4) 
    mag(id_part(ip))           = real(part(ip)%p%mag,      kind=4)  
  end do

  ! Lifting line control points definition
  do ie = 1, n_elems 
    elem_cen((ie-1)*3 + 1) = elems_ll(ie)%p%cen(1)
    elem_cen((ie-1)*3 + 2) = elems_ll(ie)%p%cen(2)
    elem_cen((ie-1)*3 + 3) = elems_ll(ie)%p%cen(3)
  end do

#if defined(USE_CUDA)

  !> 1.2) Allocate memory on the device
  call alloc_dev_ptr(d_id_part,  int(n_prt,      c_intptr_t), c_sizeof(int(c_int)),    ierr) 
  call alloc_dev_ptr(d_cen,      int(3*max_prt,  c_intptr_t), c_sizeof(real(c_float)), ierr)
  call alloc_dev_ptr(d_dir,      int(3*max_prt,  c_intptr_t), c_sizeof(real(c_float)), ierr)
  call alloc_dev_ptr(d_mag,      int(max_prt,    c_intptr_t), c_sizeof(real(c_float)), ierr)
  call alloc_dev_ptr(d_rVortex,  int(max_prt,    c_intptr_t), c_sizeof(real(c_float)), ierr) 
  call alloc_dev_ptr(d_elem_cen, int(3*n_elems,  c_intptr_t), c_sizeof(real(c_float)), ierr)
  call alloc_dev_ptr(d_vel_part, int(3*n_elems,  c_intptr_t), c_sizeof(real(c_float)), ierr) 
  if (ierr .ne. 0) then
    call error('assemble_linsys_GPU', 'alloc_dev_ptr failed')
    return
  end if 

  !> Obtain the host pointers
  h_id_part_ptr = c_loc(id_part)
  h_cen_ptr     = c_loc(cen)
  h_dir_ptr     = c_loc(dir)
  h_mag_ptr     = c_loc(mag)
  h_rVortex_ptr = c_loc(rVortex)
  h_elem_cen_ptr = c_loc(elem_cen)
  h_vel_part_ptr = c_loc(vel_part) 

  !> Create a CUDA stream 
  ierr = cuda_stream_create(stream) 
  if (ierr .ne. 0) then
    call error('assemble_linsys_GPU', 'cuda_stream_create failed')
    return
  end if

  !> Copy the arrays to the device 
  call async_memcpy(d_id_part,  h_id_part_ptr,  int(n_prt, c_intptr_t),     c_sizeof(int(c_int)),     1, stream, ierr) 
  call async_memcpy(d_cen,      h_cen_ptr,      int(3*max_prt, c_intptr_t), c_sizeof(real(c_float)),  1, stream, ierr) 
  call async_memcpy(d_dir,      h_dir_ptr,      int(3*max_prt, c_intptr_t), c_sizeof(real(c_float)),  1, stream, ierr) 
  call async_memcpy(d_mag,      h_mag_ptr,      int(max_prt, c_intptr_t),   c_sizeof(real(c_float)),  1, stream, ierr)
  call async_memcpy(d_rVortex,  h_rVortex_ptr,  int(max_prt, c_intptr_t),   c_sizeof(real(c_float)),  1, stream, ierr) 
  call async_memcpy(d_elem_cen, h_elem_cen_ptr, int(3*n_elems, c_intptr_t), c_sizeof(real(c_float)),  1, stream, ierr)  

  if (ierr .ne. 0) then
    call error('compute_velocity_GPU', 'async_memcpy failed')
    return
  end if

  !> Call the GPU function to obtain the velocity induced by particles 
  call cuda_update_vel_async(n_prt, max_prt, n_elems, d_id_part,           &
                            d_cen, d_elem_cen, d_dir, d_mag, d_rVortex,    &  
                            d_vel_part, stream)     

  !=== Compute the velocity from all the elements except for liftling elems ===
  ! and store it outside the loop, since it is constant

  !$omp parallel do private(i_l, j, v) schedule(dynamic)
  do i_l = 1,size(elems_ll)

    do j = 1,size(elems_impl) ! body panels: implicit 
      call elems_impl(j)%p%compute_vel(elems_ll(i_l)%p%cen,v)
      vel_w(:,i_l) = vel_w(:,i_l) + v
    enddo
    do j = 1,size(elems_ad) ! actuator disks
      call elems_ad(j)%p%compute_vel(  elems_ll(i_l)%p%cen,v)
      vel_w(:,i_l) = vel_w(:,i_l) + v
    enddo
    do j = 1,size(elems_wake) ! wake panels
      call elems_wake(j)%p%compute_vel(elems_ll(i_l)%p%cen,v)
      vel_w(:,i_l) = vel_w(:,i_l) + v
    enddo 

    ! Add end-vortex contributions
    do ie_i=1,size(end_vorts)
      call end_vorts(ie_i)%compute_vel(elems_ll(i_l)%p%cen,  v)
      vel_w     (:,i_l) = vel_w(:,i_l) + v
      vel_w_vort(:,i_l) = vel_w_vort(:,i_l) + v
    enddo
  enddo
!$omp end parallel do 


  !> 3) close gpu stream  
  ierr = cuda_stream_synchronize(stream)
  if (ierr .ne. 0) then
    call error('compute_velocity_GPU', 'cudaStreamSynchronize failed')
    return
  end if
  !> Copy the results back to the host
  call async_memcpy(h_vel_part_ptr, d_vel_part, int(3*n_elems, c_intptr_t), c_sizeof(real(c_float)), 2, stream, ierr)
  if (ierr .ne. 0) then
    call error('compute_velocity_GPU', 'async_memcpy failed')
    return
  end if 

  !> clean up
  ierr = cuda_free(d_id_part)
  ierr = cuda_free(d_cen)
  ierr = cuda_free(d_dir)
  ierr = cuda_free(d_mag)
  ierr = cuda_free(d_rVortex)
  ierr = cuda_free(d_elem_cen)
  ierr = cuda_free(d_vel_part) 
  if (ierr .ne. 0) then
    call error('compute_velocity_GPU', 'cudaFree failed')
    return
  end if 

  ! Destroy the CUDA stream
  ierr = cuda_stream_destroy(stream)
  if (ierr .ne. 0) then
    call error('compute_velocity_GPU', 'cudaStreamDestroy failed')
    return
  end if 

  ! Update induced velocity by vortex elements 
!$omp parallel do private(i_l) schedule(dynamic)
  do i_l = 1, n_elems 
    !> total velocity = particles + end-vortices + wake panels + body panels + actuator disks  
    vel_w(1,i_l) = vel_part((i_l-1)*3 + 1) + vel_w(1,i_l)*one_4pi  
    vel_w(2,i_l) = vel_part((i_l-1)*3 + 2) + vel_w(2,i_l)*one_4pi  
    vel_w(3,i_l) = vel_part((i_l-1)*3 + 3) + vel_w(3,i_l)*one_4pi  
    ! particles + end-vortices 
    elems_ll(i_l)%p%uvort(1) =  vel_part((i_l-1)*3 + 1) + vel_w_vort(1,i_l) * one_4pi 
    elems_ll(i_l)%p%uvort(2) =  vel_part((i_l-1)*3 + 2) + vel_w_vort(2,i_l) * one_4pi
    elems_ll(i_l)%p%uvort(3) =  vel_part((i_l-1)*3 + 3) + vel_w_vort(3,i_l) * one_4pi 
  enddo 
!$omp end parallel do  
#endif 

  !> store the constant part of the velocity 
  allocate(vel_constant(3, n_elems)); vel_constant = 0.0_wp
  do i_l = 1, n_elems 
    wind = variable_wind(elems_ll(i_l)%p%cen, sim_param%time) 
    vel_constant(:,i_l) = vel_w(:,i_l)*one_4pi + wind - elems_ll(i_l)%p%ub 
  enddo  

  call calculate_liftlin(elems_ll, airfoil_data, vel_constant) 
  !> deallocate temporary arrays  
  deallocate(cen, elem_cen, dir, rVortex, mag, vel_part, id_part, vel_w, vel_w_vort, vel_constant) 

end subroutine solve_liftlin_GPU

subroutine calculate_liftlin(elems_ll, airfoil_data, vel_constant) 
  type(t_liftlin_p), intent(inout) :: elems_ll(:) 
  type(t_aero_tab), intent(in)     :: airfoil_data(:) 
  real(wp), intent(in)             :: vel_constant(3, size(elems_ll)) 
  type(t_liftlin), pointer         :: el 
  integer  :: fp_maxIter, ic, i_l, j
  real(wp), allocatable :: aero_coeff(:)  
  real(wp) :: vel_self(3, size(elems_ll)), vel_total(3, size(elems_ll)), v(3) 
  real(wp) :: ver_1(3), ver_2(3) 
  real(wp) :: vel(3), nor(3), tang(3), dl(3), vel_nt(3), vel_joukowski(3), vel_joukowski_nt(3)  
  real(wp) :: vel_norm, vel_nt_norm, vel_joukowski_nt_norm, u_v(size(elems_ll))
  real(wp) :: alpha, mach, reynolds, c_m(size(elems_ll),3), a_v(size(elems_ll)) 
  real(wp) :: numerator, denominator
  real(wp) :: gamma_ll(size(elems_ll)), gamma_ll_prev(size(elems_ll)), mean_gamma
  real(wp) :: residual_ll(size(elems_ll)), residual_ll_old(size(elems_ll)), residual_ll_delta(size(elems_ll)) 
  real(wp) :: rel_aitken  
  real(wp) :: e_d(3), e_l(3), fp_tol 
  logical  :: convergence 
  character(len=max_char_len)       :: msg
  character(len=*), parameter       :: this_sub_name = 'calculate_liftlin'

  fp_tol     = sim_param%llTol 
  fp_maxIter = sim_param%llMaxIter  

  do i_l = 1, size(elems_ll)
    gamma_ll_prev(i_l) = elems_ll(i_l)%p%mag  
  enddo 
  residual_ll = 0.0_wp
  residual_ll_old = 0.0_wp 
  residual_ll_delta = 0.0_wp 
  !> start fixed point iterations 
  do ic = 1, fp_maxIter 
    !> compute the velocity induced by the lifting line on itself
    vel_self = 0.0_wp ! Reset the velocity induced by the lifting line on itself  
!$omp parallel do private(i_l, j, v, ver_1, ver_2) schedule(dynamic) 
    do i_l = 1, size(elems_ll) 
      do j = 1, size(elems_ll)
          ver_1 = elems_ll(j)%p%ver(:,1) ! store the original values
          ver_2 = elems_ll(j)%p%ver(:,2) 
          ! replace the LE with the ac points  
          elems_ll(j)%p%ver(:,2) = elems_ll(j)%p%ac_points(:,1) 
          elems_ll(j)%p%ver(:,1) = elems_ll(j)%p%ac_points(:,2) 
          call elems_ll(j)%p%compute_vel(elems_ll(i_l)%p%cen, v) 
          vel_self(:, i_l) = vel_self(:, i_l) + v 
          elems_ll(j)%p%ver(:,1) = ver_1 
          elems_ll(j)%p%ver(:,2) = ver_2
      enddo  
      ! update the velocity with the constant part 
      vel_total(:, i_l) = vel_self(:, i_l)*one_4pi + vel_constant(:, i_l) 
    enddo 
!$omp end parallel do 

!$omp parallel do private(i_l, vel, nor, tang, dl, vel_norm, vel_nt, vel_nt_norm, &
!$omp      vel_joukowski, vel_joukowski_nt, vel_joukowski_nt_norm, alpha, mach, reynolds, &
!$omp      aero_coeff, numerator, denominator) schedule(dynamic) 
    do i_l = 1,size(elems_ll) ! todo parallelize 
      !> store relevant data for the lifting line i_l 
      vel = vel_total(:,i_l) 
      nor = elems_ll(i_l)%p%nor
      tang  = elems_ll(i_l)%p%tang_cen 
      dl = elems_ll(i_l)%p%ac_points(:,2) - elems_ll(i_l)%p%ac_points(:,1) 

      vel_norm = norm2(vel)

      ! compute velocity in the plane of the lifting line (n-t) 
      vel_nt =  dot_product(vel, tang)*tang + dot_product(vel, nor)*nor  
      vel_nt_norm = norm2(vel_nt) 

      ! compute joukowski velocity vel x dl 
      vel_joukowski = cross(vel, dl) 
      vel_joukowski_nt = dot_product(vel_joukowski, tang)*tang + dot_product(vel_joukowski, nor)*nor 
      vel_joukowski_nt_norm = norm2(vel_joukowski_nt) 
      u_v(i_l) = vel_nt_norm 

      !> compute the angle of attack  
      alpha = atan2(dot_product(vel, nor), dot_product(vel, tang)) ! [rad]
      alpha = alpha * 180.0_wp / pi ! [deg] 
      !> mach and reynolds number 
      mach     = vel_norm / sim_param%a_inf
      reynolds = sim_param%rho_inf * vel_norm * &
                  elems_ll(i_l)%p%chord / sim_param%mu_inf

      ! Read the aero coeff from .c81 tables REMOVE comments!! 
      call interp_aero_coeff ( airfoil_data,  elems_ll(i_l)%p%csi_cen, elems_ll(i_l)%p%i_airfoil , &
                                (/alpha, mach, reynolds/), aero_coeff ) 
      ! Just to test  
      !aero_coeff(1) = 2.0_wp*pi*alpha*pi/180.0_wp ! CL = 2*pi*alpha 
      !aero_coeff(2) = 0.0_wp                      ! CD = 0.0         
      !aero_coeff(3) = 0.0_wp                      ! CM = 0.0

      ! dL = 1/2 * rho * v^2 * A * cl 
      numerator = 0.5_wp * vel_nt_norm**2.0_wp * elems_ll(i_l)%p%area * aero_coeff(1)  
      ! dL = rho * Gamma * (v x dl) 
      denominator = vel_joukowski_nt_norm  
      gamma_ll(i_l) = - numerator / denominator   
    
      c_m(i_l,:) = aero_coeff
      a_v(i_l)   = alpha * pi/180.0_wp ! [rad]
    enddo  
!$omp end parallel do  

    ! difference between current iteration and previous one 
    residual_ll = gamma_ll - gamma_ll_prev 
    ! differenece between the
    residual_ll_delta = residual_ll - residual_ll_old 
    !> update solution with aitken's acceleration 
    if (sim_param%rel_aitken .and. ic .gt. 2) then  
      rel_aitken = -rel_aitken * dot_product(residual_ll_old, residual_ll_delta) / &
                                (dot_product(residual_ll_delta, residual_ll_delta))                          
      gamma_ll_prev = gamma_ll_prev + rel_aitken*residual_ll
    else
      gamma_ll_prev = gamma_ll_prev + 0.05_wp*residual_ll 
      rel_aitken = -0.05_wp * dot_product(residual_ll, residual_ll) / &
                                (dot_product(residual_ll, residual_ll_delta))
    endif  

    residual_ll_old = residual_ll 

    mean_gamma = sum(abs(gamma_ll_prev))/size(gamma_ll_prev) 
    convergence = maxval(abs(residual_ll))/mean_gamma < fp_tol 

    do i_l = 1, size(elems_ll)
      elems_ll(i_l)%p%mag = gamma_ll_prev(i_l)
    enddo     
    if (convergence) then 
      write(*,*) 'Convergence reached after ', ic, ' iterations' 
      exit  
    endif 
  enddo !solver iterations

  !debug 
  !do i_l = 1, size(elems_ll) 
  !  write(*,*) 'i_l', i_l, c_m(i_l,1)
  !enddo 

  if(sim_param%debug_level .ge. 3) then
    if(ic .ge. fp_maxIter) then
      write(msg,'(A,I0,A)') 'Lifting lines iterative solution NOT CONVERGED &
                              &after ',fp_maxIter,' iterations'
      call warning(this_sub_name, this_mod_name, msg)
    endif
  endif 

  ! store the last value of the intensity 
  do i_l = 1, size(elems_ll)
    elems_ll(i_l)%p%mag = gamma_ll(i_l)
    elems_ll(i_l)%p%vel_outplane = dot_product(elems_ll(i_l)%p%bnorm_cen, vel_total(:,i_l)) 
    ! === Update dGamma_dt field ===
    elems_ll(i_l)%p%dGamma_dt = ( elems_ll(i_l)%p%mag - elems_ll(i_l)%p%Gamma_old) / &
                                  sim_param%dt
  enddo

  ! === Loads computation ===
  ! compute LL sectional loads from singularity intensities.
  do i_l = 1, size(elems_ll)

    el => elems_ll(i_l)%p
    ! avg delta_p = \vec{F}.\vec{n} / A = ( L*cos(al)+D*sin(al) ) / A
    !> steady pressure contribution ( overwritten below )
    el%pres   = 0.5_wp * sim_param%rho_inf * u_v(i_l)**2.0_wp * &
               (c_m(i_l,1) * cos(a_v(i_l)) +  c_m(i_l,2) * sin(a_v(i_l)))
    
    ! === elementary force = p*n + tangential contribution from L,D ===
    el%dforce = ( el%nor * el%pres + &
                  el%tang_cen * &
                  0.5_wp * sim_param%rho_inf * u_v(i_l)**2.0_wp * ( &
                 -c_m(i_l,1) * sin(a_v(i_l)) + c_m(i_l,2) * cos(a_v(i_l)) &
                 ) ) * el%area
  
    ! === Update AOAs and aerodynamic coefficients ===
    !> unit vector in the direction of the relative velocity (_d for drag)
    !  and in the direction of the lift (_l for lift)
    e_l = el%nor * cos( a_v(i_l) ) - el%tang_cen * sin( a_v(i_l) )
    e_d = el%nor * sin( a_v(i_l) ) + el%tang_cen * cos( a_v(i_l) )
    e_l = e_l / norm2(e_l)
    e_d = e_d / norm2(e_d)

    !> Unsteady contribution
    el%dforce = el%dforce &
                - sim_param%rho_inf * el%area * ( &
                el%dGamma_dt  * el%nor) ! + el%mag * el%dn_dt )
  
    !> Update aerodynamic coefficients and AOA, and pressure
    c_m(i_l,1) = dot_product(el%dforce, e_l) / &
      ( 0.5_wp * sim_param%rho_inf * u_v(i_l) ** 2.0_wp * el%area )
    c_m(i_l,2) = dot_product(el%dforce, e_d) / &
      ( 0.5_wp * sim_param%rho_inf * u_v(i_l) ** 2.0_wp * el%area )

    !> overwrite pressure field to take into account unsteady contributions
    el%pres = dot_product(el%dforce, el%nor) / el%area

    ! elementary pitching moment = 0.5 * rho * v^2 * A * c * -cm,
    ! minus sign b/c bnorm is in -y direction
    ! positive mom ->  nose up
    ! - referred to the ref.point of the elem,
    !   ( here, cen of the elem = cen of the liftlin (for liftlin elems) )
    el%dmom = 0.5_wp * sim_param%rho_inf * u_v(i_l)**2.0_wp * &
                   el%chord * el%area * (-c_m(i_l,3)) * el%bnorm_cen

    el%alpha = a_v(i_l) * 180_wp/pi
    el%vel_2d = u_v(i_l)
    el%up_x = 0.0_wp
    el%up_y = 0.0_wp    
    el%up_z = 0.0_wp !?? this is not the inflow.. consider removing it 
    el%aero_coeff = c_m(i_l,:)
  end do

endsubroutine calculate_liftlin
!----------------------------------------------------------------------

! Refers to Van-Gallic 2003 
! 
!             |
!             v U_inf 
!
!LE x_1 o-----x_8----o x_4
!    |                  | 
!   x_9       cen      x_10
!    |                  |  
!   x_5                x_7
!    |                  |
!    |       ctr_pt     |
!    |                  |           
!TE x_2 o-----x_6----o x_3
!

subroutine calc_geo_data_liftlin(this, vert) 
  class(t_liftlin), intent(inout) :: this
  real(wp)        ,    intent(in) :: vert(:,:)
  real(wp)                        :: x_1(3), x_2(3), x_3(3), x_4(3) 
  real(wp)                        :: x_5(3), x_6(3), x_7(3), x_8(3)
  real(wp)                        :: x_9(3), x_10(3), dl(3)  
  integer                         :: is
  
  this%ver = vert 

  x_1 = this%ver(:,2)
  x_2 = this%ver(:,3)
  x_3 = this%ver(:,4)
  x_4 = this%ver(:,1) 

  x_5 = 0.5_wp*(x_1 + x_2) 
  x_6 = 0.5_wp*(x_2 + x_3)
  x_7 = 0.5_wp*(x_3 + x_4)
  x_8 = 0.5_wp*(x_4 + x_1) 

  x_9 = 0.5_wp*(x_1 + x_5)
  x_10 = 0.5_wp*(x_4 + x_7) 

  this%ac_points(:,1) = x_9
  this%ac_points(:,2) = x_10 
  dl = (this%ac_points(:,2) - this%ac_points(:,1))

  !this%cen = x_9 + this%eta * dl !0.5_wp*(x_9 + x_10) ! center located at mid point of 1/4 chord 
  this%cen = 0.5_wp*(x_9 + x_10) ! center located at mid point of 1/4 chord  

  this%area = norm2(cross((x_6 - x_8), (x_7 - x_5))) 

  this%tang(:,1) = (x_6 - x_8)/norm2(x_6 - x_8)  
  this%nor       = (cross(this%tang(:,1), (x_10 - x_9)))
  this%nor       = this%nor/norm2(this%nor) 
  this%tang(:,2) = cross(this%nor, this%tang(:,1)) 
  this%chord     = norm2(x_6 - x_8) 

  ! ll should always have 4 sides
  do is = 1, 4
    this%edge_vec(:,is) = this%ver(:,next_qua(is)) - this%ver(:,is)
  end do

  ! edge: edge_len(:)
  do is = 1, 4
    this%edge_len(is) = norm2(this%edge_vec(:,is))
  end do

  ! unit vector
  do is = 1, 4
    this%edge_uni(:,is) = this%edge_vec(:,is) / this%edge_len(is)
  end do 

  this%tang_cen = this%tang(:,1) 
  this%bnorm_cen = cross(this%tang_cen, this%nor)  

  ! compute point at 3/4 chord (for unsteady models only) 
  this%ctr_pt = this%cen + this%tang_cen*this%chord/2.0_wp  

  ! Initialize the force and moment
  this%dforce = 0.0_wp
  this%dmom   = 0.0_wp 

end subroutine calc_geo_data_liftlin


end module mod_liftlin
