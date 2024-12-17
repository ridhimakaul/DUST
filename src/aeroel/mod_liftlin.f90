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
          build_ll_kernel, solve_liftlin, solve_liftlin_GPU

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

  !> new routines for load computations
  procedure, pass(this) :: get_vel_ctr_pt   => get_vel_ctr_pt_liftlin
  procedure, pass(this) :: compute_dforce_jukowski => &
                          compute_dforce_jukowski_liftlin
  !procedure, pass(this) :: compute_vel_self => compute_vel_self_liftlin 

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

  A = sum(vdou * nor)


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

  real(wp) :: r1(3), r2(3), r1_norm, r2_norm, l0, numerator(3), denominator
  real(wp) :: vdou(3), cross_prod(3)
  real(wp) :: delta = 0.05_wp 
  
  ! 1 - 2
  ! 4 - 3 

  vel = 0.0_wp 
  l0 = norm2(this%ac_points(:,2) - this%ac_points(:,1)) 

  !> leading edge 
  r1 = pos - this%ac_points(:,1) 
  r2 = pos - this%ac_points(:,2)
  cross_prod = cross(r1,r2) 
  if (norm2(cross_prod) .le. 1e-6_wp) then 
    vel = vel + 0.0_wp 
  else 
    r1_norm = norm2(r1)
    r2_norm = norm2(r2) 
    numerator = (r1_norm + r2_norm)*cross_prod  
    denominator = r1_norm*r2_norm*(r1_norm*r2_norm + dot_product(r1,r2)) + (delta*l0)**2.0_wp 
    vel = vel + numerator/denominator 
  end if
  
  !> right side 
  r1 = pos - this%ac_points(:,2) 
  r2 = pos - this%ver(:,4) 
  cross_prod = cross(r1,r2) 
  if (norm2(cross_prod) .le. 1e-6_wp) then 
    vel = vel + 0.0_wp  
  else 
    r1_norm = norm2(r1)
    r2_norm = norm2(r2)    
    numerator = (r1_norm + r2_norm)*cross_prod  
    denominator = r1_norm*r2_norm*(r1_norm*r2_norm + dot_product(r1,r2)) + (delta*l0)**2.0_wp 
    vel = vel + numerator/denominator 
  end if

  !> trailing edge 
  r1 = pos - this%ver(:,4)
  r2 = pos - this%ver(:,3)
  cross_prod = cross(r1,r2)
  if (norm2(cross_prod) .le. 1e-6_wp) then 
    vel = vel + 0.0_wp  
  else 
    r1_norm = norm2(r1)
    r2_norm = norm2(r2) 
    numerator = (r1_norm + r2_norm)*cross_prod  
    denominator = r1_norm*r2_norm*(r1_norm*r2_norm + dot_product(r1,r2)) + (delta*l0)**2.0_wp 
    vel = vel + numerator/denominator 
  end if
  

  r1 = pos - this%ver(:,3)
  r2 = pos - this%ac_points(:,1)
  cross_prod = cross(r1,r2)
  if (norm2(cross_prod) .le. 1e-6_wp) then 
    vel = vel + 0.0_wp  
  else 
    r1_norm = norm2(r1)
    r2_norm = norm2(r2) 
    numerator = (r1_norm + r2_norm)*cross_prod  
    denominator = r1_norm*r2_norm*(r1_norm*r2_norm + dot_product(r1,r2)) + (delta*l0)**2.0_wp 
    vel = vel + numerator/denominator 
  end if

  vel = vel*this%mag 

  !write(*,*) 'Lifting line velocity: ', vel 

end subroutine compute_vel_liftlin

!subroutine compute_vel_liftlin (this, pos, vel)
!  class(t_liftlin), intent(in) :: this
!  real(wp), intent(in) :: pos(:)
!  real(wp), intent(out) :: vel(3)
!  real(wp) :: vdou(3) 
!  
!  call velocity_calc_doublet(this, vdou, pos) 
!  vel = vdou*this%mag ! then divide by 4*pi 
!
!end subroutine compute_vel_liftlin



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

!----------------------------------------------------------------------
subroutine build_ll_kernel( elems_ll, kernel )
  type(t_liftlin_p)    , intent(in)    :: elems_ll(:)
  real(wp), allocatable, intent(inout) :: kernel(:,:)

  real(wp) :: v_rad, cen_1(3), cen_2(3), z 
  integer :: i_l, j_l  
  !$f(z) = \frac{e^{-z^2/v_{rad}^2}}{v_{rad}^2} + 
  !        \frac{e^{-z^2/v_{rad}^2} - 1}{2(z + \epsilon)^2}$
  allocate(kernel(size(elems_ll),size(elems_ll))); kernel = 0.0_wp 
  !> Normal distribution  
  do i_l = 1 , size(elems_ll) 
    do j_l = 1 , size(elems_ll) 
        v_rad = 0.25_wp * elems_ll(j_l)%p%chord ! check if it is j_l or i_l  
        cen_1 = 0.5_wp*(elems_ll(i_l)%p%ver(:,1) + elems_ll(i_l)%p%ver(:,2)) ! center of LE i_l 
        cen_2 = 0.5_wp*(elems_ll(j_l)%p%ver(:,1) + elems_ll(j_l)%p%ver(:,2)) ! center of LE j_l
        z = norm2(cen_1 - cen_2) ! distance between the two centers 
        if (.not. z .eq. 0.0_wp) then 
          kernel(i_l,j_l) = exp(-z**2/v_rad**2) / v_rad**2 + &
                            (exp(-z**2/v_rad**2) - 1.0_wp) / (2.0_wp*(z + 1e-16_wp)**2)
        else 
          kernel(i_l, j_l) = 1/(2.0_wp*v_rad**2) 
        end if 
    end do 
  end do

end subroutine build_ll_kernel

!----------------------------------------------------------------------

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
  real(wp), allocatable              :: dou_temp(:)
  real(wp), allocatable              :: alpha_temp(:)

  ! kernel for the lifting line 
  real(wp), allocatable              :: kernel(:,:) 

  ! mach and reynolds number for each el
  real(wp)                           :: mach , reynolds
  ! arrays used for force projection
  real(wp), allocatable              :: a_v(:)   
  real(wp), allocatable              :: c_m(:,:), cl(:) 
  real(wp), allocatable              :: u_v(:), up_x(:), up_y(:), up_z(:)   

  real(wp)                           :: numerator, denominator 
  real(wp)                           :: vel_norm 
  real(wp), allocatable              :: vel_self(:,:)

  !> sim_param
  ! fixed point algorithm for ll
  real(wp)                          :: fp_tol , fp_damp , diff, diff_alpha
  integer                           :: fp_maxIter
  ! stall regularisation: params read as inputs
  logical                           :: stall_regularisation
  real(wp)                          :: al_stall
  integer                           :: i_do , i , nn_stall , n_stall
  integer                           :: n_iter_reg
  ! load computation
  logical                           :: load_avl
  real(wp)                          :: e_l(3) , e_d(3)
  real(wp)                          :: max_mag_ll

  type(t_liftlin), pointer          :: el

  integer, intent(in)               :: it

  real(wp) , allocatable            :: diff_v(:)
  character(len=max_char_len)       :: msg
  character(len=*), parameter       :: this_sub_name = 'solve_liftlin'

  allocate( diff_v(sim_param%llMaxIter+1) ) ; diff_v = 0.0_wp

  ! params of the fixed point iterations
  fp_tol     = sim_param%llTol
  fp_damp    = sim_param%llDamp
  fp_maxIter = sim_param%llMaxIter
  ! params for stall regularisation
  stall_regularisation = sim_param%llStallRegularisation
  n_stall    = sim_param%llStallRegularisationNelems
  n_iter_reg = sim_param%llStallRegularisationNiters
  al_stall   = sim_param%llStallRegularisationAlphaStall * pi / 180.0_wp
  ! param for load computation
  load_avl   = sim_param%llLoadsAVL


  !> allocate temporary arrays
  allocate(dou_temp(size(elems_ll))) ; dou_temp = 0.0_wp
  allocate(alpha_temp(size(elems_ll))) ; alpha_temp = 0.0_wp

  !=== Compute the velocity from all the elements except for liftling elems ===
  ! and store it outside the loop, since it is constant
  allocate(vel_w     (3,size(elems_ll))) ; vel_w      = 0.0_wp
  allocate(vel_w_vort(3,size(elems_ll))) ; vel_w_vort = 0.0_wp
!$omp parallel do private(i_l, j, v) schedule(dynamic)
  do i_l = 1,size(elems_ll)
    do j = 1,size(elems_impl) ! body panels: liftlin, 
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
    do j = 1,size(elems_vort) ! wake vort
      call elems_vort(j)%p%compute_vel(elems_ll(i_l)%p%cen,v)
      vel_w     (:,i_l) = vel_w(:,i_l) + v
      vel_w_vort(:,i_l) = vel_w_vort(:,i_l) + v
    enddo
    elems_ll(i_l)%p%uvort = vel_w_vort(:,i_l) / ( 4.0_wp * pi )
  enddo
!$omp end parallel do

  vel_w = vel_w*one_4pi


  ! allocate array containing aoa, aero coeffs and relative velocity
  allocate(a_v(size(elems_ll)));    a_v  = 0.0_wp
  allocate(c_m(size(elems_ll),3));  c_m  = 0.0_wp
  allocate(cl(size(elems_ll)));     cl   = 0.0_wp
  allocate(u_v(size(elems_ll)));    u_v  = 0.0_wp
  allocate(up_x(size(elems_ll)));   up_x = 0.0_wp
  allocate(up_y(size(elems_ll)));   up_y = 0.0_wp
  allocate(up_z(size(elems_ll)));   up_z = 0.0_wp
  allocate(vel_self(3, size(elems_ll))) ; vel_self = 0.0_wp 

  !> start fixed point iterations 
  do ic = 1, fp_maxIter 
    diff = 0.0_wp             ! max diff ("norm \infty")
    max_mag_ll = 0.0_wp
!!$omp parallel do private(i_l, el, j, up, unorm, alpha, mach, reynolds, aero_coeff, wind) schedule(dynamic,4)
    do i_l = 1, size(elems_ll)
      
      vel_self = 0.0_wp 
      !> compute the velocity of the lifting line 
      do j = 1, size(elems_ll)
        call elems_ll(j)%p%compute_vel(elems_ll(i_l)%p%ctr_pt, v) 
        vel_self(:, i_l) = vel_self(:, i_l) + v
      enddo 
      write(*,*) 'Lifting line velocity: ', i_l, vel_self(:,i_l)  
    !enddo 
    
    !do i_l = 1,size(elems_ll)
      
      ! compute wind velocity
      wind = variable_wind(elems_ll(i_l)%p%ctr_pt, sim_param%time)
      ! compute velocity 
      vel = vel_self(:, i_l)*one_4pi + wind - elems_ll(i_l)%p%ub + vel_w(:,i_l) 
      vel_norm =  sqrt(dot_product(vel, elems_ll(i_l)%p%tang_cen)**2.0_wp + &
                      dot_product(vel, elems_ll(i_l)%p%nor)**2.0_wp)
      
      u_v(i_l) = vel_norm 
      !write(*,*) 'Velocity: ', i_l, vel, vel_norm, elems_ll(i_l)%p%tang_cen, elems_ll(i_l)%p%nor 

      alpha = atan2(dot_product(vel, elems_ll(i_l)%p%nor), dot_product(vel, elems_ll(i_l)%p%tang_cen))
      alpha = alpha * 180.0_wp/pi  ! .c81 tables defined with angles in [deg]
      
      mach     = vel_norm / sim_param%a_inf
      reynolds = sim_param%rho_inf * vel_norm * &
                  elems_ll(i_l)%p%chord / sim_param%mu_inf

      ! Read the aero coeff from .c81 tables
      call interp_aero_coeff ( airfoil_data,  elems_ll(i_l)%p%csi_cen, elems_ll(i_l)%p%i_airfoil , &
                                (/alpha, mach, reynolds/), aero_coeff ) 
      ! dL = 1/2 * rho * v^2 * A * cl 
      numerator = 0.5_wp * vel_norm**2.0_wp * elems_ll(i_l)%p%area 
      ! dL = rho * Gamma * (v x dl) 
      denominator = sqrt((dot_product(cross(vel, elems_ll(i_l)%p%edge_vec), elems_ll(i_l)%p%tang_cen))**2.0_wp + &
                          (dot_product(cross(vel, elems_ll(i_l)%p%edge_vec), elems_ll(i_l)%p%nor))**2.0_wp ) 
      dou_temp(i_l) = numerator / denominator * aero_coeff(1) ! aero_coeff(1) = cl 
      diff = dou_temp(i_l) - elems_ll(i_l)%p%mag 
      elems_ll(i_l)%p%mag = elems_ll(i_l)%p%mag + 0.3_wp*diff 
      
      max_mag_ll = max(max_mag_ll, abs(elems_ll(i_l)%p%mag)) + 1.0_wp
    
      !write(*,*) 'Lifting line intensity: ', i_l, dou_temp(i_l)
!!$omp atomic
      diff = max(diff, abs(elems_ll(i_l)%p%mag - dou_temp(i_l)))
!!$omp end atomic
      c_m(i_l,:) = aero_coeff
      a_v(i_l)   = alpha * pi/180.0_wp ! [rad]
      elems_ll(i_l)%p%vel_outplane = dot_product(elems_ll(i_l)%p%bnorm_cen, vel)
    enddo  ! i_l 
!!$omp end parallel do
    !stop 
    ! === Update ll intensity ===
      !elems_ll(i_l)%p%mag = ( dou_temp(i_l) + fp_damp*elems_ll(i_l)%p%mag )&
      !                        /(1.0_wp+fp_damp)
    
    !diff_v(ic) = diff/max(max_mag_ll,1e-6_wp)

    if ( diff/max(max_mag_ll,1e-6_wp) .le. fp_tol ) exit ! convergence

  enddo !solver iterations

  ! debug



  if(sim_param%debug_level .ge.1) then
    if(ic .ge. fp_maxIter) then
      write(msg,'(A,I0,A)') 'Lifting lines iterative solution NOT CONVERGED &
                              &after ',fp_maxIter,' iterations'
      call warning(this_sub_name, this_mod_name, msg)
    endif
  endif

  ! === Update dGamma_dt field ===
  do i_l = 1,size(elems_ll)
    elems_ll(i_l)%p%dGamma_dt = ( elems_ll(i_l)%p%mag - elems_ll(i_l)%p%Gamma_old) / &
                                  sim_param%dt
  end do

  ! === Loads computation ===
  ! compute LL sectional loads from singularity intensities.
  do i_l = 1,size(elems_ll)

    el => elems_ll(i_l)%p
    ! avg delta_p = \vec{F}.\vec{n} / A = ( L*cos(al)+D*sin(al) ) / A
    !> steady pressure contribution ( overwritten below )
    el%pres   = 0.5_wp * sim_param%rho_inf * u_v(i_l)**2.0_wp * &
               (c_m(i_l,1) * cos(a_v(i_l)) +  c_m(i_l,2) * sin(a_v(i_l)))

    if ( load_avl ) then

      ! === Kutta-Joukowski theorem ~ AVL ===
      !> Inviscid contribution ~ AVL
      call el % compute_dforce_jukowski ( elems_tot , elems_wake )

      !> Add viscous contribution
      el % dforce = el % dforce + &
           0.5_wp * sim_param%rho_inf * u_v(i_l)**2.0_wp * el%area * &
           c_m(i_l,2) * ( sin(el%al_ctr_pt) * el%nor      +  &
                          cos(el%al_ctr_pt) * el%tang_cen )

      ! === Update AOAs and aerodynamic coefficients ===
      !> unit vector in the direction of the relative velocity (_d for drag)
      !  and in the direction of the lift (_l for lift)
      e_l = el%nor * cos( el%al_ctr_pt ) - el%tang_cen * sin( el%al_ctr_pt )
      e_d = el%nor * sin( el%al_ctr_pt ) + el%tang_cen * cos( el%al_ctr_pt )
      e_l = e_l / norm2(e_l)
      e_d = e_d / norm2(e_d)

      !> Unsteady contribution
      el%dforce = el%dforce &
                  - sim_param%rho_inf * el%area * ( &
                  el%dGamma_dt  * el%nor + el%mag * el%dn_dt )

      !el%dforce = el%dforce &
      !            + sim_param%rho_inf * el%area * el%dGamma_dt &
      !            * e_l ! lift direction

      !> Update aerodynamic coefficients and AOA, and pressure
      c_m(i_l,1) = sum( el % dforce * e_l ) / &
        ( 0.5_wp * sim_param%rho_inf * u_v(i_l) ** 2.0_wp * el%area )
      c_m(i_l,2) = sum( el % dforce * e_d ) / &
        ( 0.5_wp * sim_param%rho_inf * u_v(i_l) ** 2.0_wp * el%area )
      a_v(i_l) = el % al_ctr_pt

      !> overwrite pressure field to take into account unsteady contributions
      el%pres = sum( el%dforce * el%nor ) / el%area

    else

      ! === elementary force = p*n + tangential contribution from L,D ===
      el%dforce = ( el%nor * el%pres + &
                    el%tang_cen * &
                    0.5_wp * sim_param%rho_inf * u_v(i_l)**2.0_wp * ( &
                   -c_m(i_l,1) * sin(a_v(i_l)) + c_m(i_l,2) * cos(a_v(i_l)) &
                   ) ) * el%area
      !write(*,*) 'Lifting line force: ', i_l, el%dforce 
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
      !write(*,*) 'Lifting line force: ', i_l, el%dforce  
      !> Update aerodynamic coefficients and AOA, and pressure
      c_m(i_l,1) = sum( el % dforce * e_l ) / &
        ( 0.5_wp * sim_param%rho_inf * u_v(i_l) ** 2.0_wp * el%area )
      c_m(i_l,2) = sum( el % dforce * e_d ) / &
        ( 0.5_wp * sim_param%rho_inf * u_v(i_l) ** 2.0_wp * el%area )

      !> overwrite pressure field to take into account unsteady contributions
      el%pres = sum( el%dforce * el%nor ) / el%area

    end if

    ! elementary pitching moment = 0.5 * rho * v^2 * A * c * -cm,
    ! minus sign b/c bnorm is in -y direction
    ! positive mom ->  nose up
    ! - referred to the ref.point of the elem,
    !   ( here, cen of the elem = cen of the liftlin (for liftlin elems) )
    el%dmom = 0.5_wp * sim_param%rho_inf * u_v(i_l)**2.0_wp * &
                   el%chord * el%area * (-c_m(i_l,3)) * el%bnorm_cen

    el%alpha = a_v(i_l) * 180_wp/pi
    el%vel_2d = u_v(i_l)
    el%up_x = up_x(i_l)
    el%up_y = up_y(i_l)    
    el%up_z = up_z(i_l) !?? this is not the inflow.. consider removing it 
    el%aero_coeff = c_m(i_l,:)

  end do

  if(sim_param%debug_level .ge. 3) then
    write(msg,*) 'iterations: ',ic; call printout(trim(msg))
    write(msg,*) 'diff',diff; call printout(trim(msg))
    write(msg,*) 'diff/max_mag_ll:',diff/max(max_mag_ll,1e-9_wp); call printout(trim(msg))
  endif

  !clean up ---
  deallocate(dou_temp, vel_w, vel_w_vort)
  deallocate(a_v,c_m,u_v)
  !deallocate(cl, kernel)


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
  real(wp), allocatable              :: vel_w(:,:) , vel_w_vort(:,:) 
  real(wp)                           :: unorm, alpha, alpha_2d
  real(wp)                           :: cl
  real(wp), allocatable              :: aero_coeff(:)
  real(wp), allocatable              :: dou_temp(:)
  real(wp), allocatable              :: alpha_temp(:)

  ! mach and reynolds number for each el
  real(wp)                           :: mach , reynolds
  ! arrays used for force projection
  real(wp), allocatable              :: a_v(:)   
  real(wp), allocatable              :: c_m(:,:) 
  real(wp), allocatable              :: u_v(:), up_x(:), up_y(:), up_z(:)   

  !> sim_param
  ! fixed point algorithm for ll
  real(wp)                          :: fp_tol , fp_damp , diff, diff_alpha
  integer                           :: fp_maxIter
  ! stall regularisation: params read as inputs
  logical                           :: stall_regularisation
  real(wp)                          :: al_stall
  integer                           :: i_do , i , nn_stall , n_stall
  integer                           :: n_iter_reg
  ! load computation
  logical                           :: load_avl
  real(wp)                          :: e_l(3) , e_d(3)
  real(wp)                          :: max_mag_ll
  ! sizes
  integer                            :: n_elems
  type(t_liftlin), pointer          :: el

  real(wp) , allocatable            :: diff_v(:)
  character(len=max_char_len)       :: msg
  character(len=*), parameter       :: this_sub_name = 'solve_liftlin_GPU'

  allocate( diff_v(sim_param%llMaxIter+1) ) ; diff_v = 0.0_wp

  ! params of the fixed point iterations
  fp_tol     = sim_param%llTol
  fp_damp    = sim_param%llDamp
  fp_maxIter = sim_param%llMaxIter
  ! params for stall regularisation
  stall_regularisation = sim_param%llStallRegularisation
  n_stall    = sim_param%llStallRegularisationNelems
  n_iter_reg = sim_param%llStallRegularisationNiters
  al_stall   = sim_param%llStallRegularisationAlphaStall * pi / 180.0_wp 

  ! param for load computation
  load_avl   = sim_param%llLoadsAVL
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
  
  !> allocate temporary arrays
  allocate(dou_temp(size(elems_ll))) ; dou_temp = 0.0_wp
  allocate(alpha_temp(size(elems_ll))) ; alpha_temp = 0.0_wp 
  allocate(vel_w     (3,size(elems_ll))) ; vel_w      = 0.0_wp
  allocate(vel_w_vort(3,size(elems_ll))) ; vel_w_vort = 0.0_wp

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

    do j = 1,size(elems_impl) ! body panels: liftlin, 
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
  do i_l = 1,size(elems_ll) 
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

  !> deallocate temporary arrays
  deallocate(cen, elem_cen, dir, rVortex, mag, vel_part, id_part)

  ! allocate array containing aoa, aero coeffs and relative velocity
  allocate(a_v(size(elems_ll)));    a_v  = 0.0_wp
  allocate(c_m(size(elems_ll),3));  c_m  = 0.0_wp
  allocate(u_v(size(elems_ll)));    u_v  = 0.0_wp
  allocate(up_x(size(elems_ll)));   up_x = 0.0_wp
  allocate(up_y(size(elems_ll)));   up_y = 0.0_wp
  allocate(up_z(size(elems_ll)));   up_z = 0.0_wp

  do ic = 1, fp_maxIter
    diff = 0.0_wp             ! max diff ("norm \infty")
    diff_alpha = 0.0_wp
    max_mag_ll = 0.0_wp
!$omp parallel do private(i_l, el, j, v, vel, up, unorm, alpha, alpha_2d, mach, &
!$omp& reynolds, aero_coeff, cl, wind) schedule(dynamic,4)
    do i_l = 1,size(elems_ll)

      ! compute velocity
      vel = 0.0_wp
      do j = 1, size(elems_ll)
        if (ic .eq. 1) then
          elems_ll(j)%p%mag = elems_ll(j)%p%Gamma_old
          call elems_ll(j)%p%compute_vel(elems_ll(i_l)%p%cen,v)
        else
          call elems_ll(j)%p%compute_vel(elems_ll(i_l)%p%cen,v)
        endif
        vel = vel + v
      enddo

      !select type(el => elems_ll(i_l)%p) ; type is(t_liftlin)
      el => elems_ll(i_l)%p

      ! overall relative velocity computed in the centre of the ll elem
      wind = variable_wind(el%cen,sim_param%time)
      vel = vel*one_4pi + wind - el%ub + vel_w(:,i_l)

      ! "effective" velocity = proj. of vel in the n-t plane
      up =  el%nor*sum(el%nor*vel) + el%tang_cen*sum(el%tang_cen*vel)
      u_v(i_l) = norm2(up)
      up_x(i_l) = up(1)
      up_y(i_l) = up(2)
      up_z(i_l) = vel_w(3,i_l) !up(3)
      unorm = u_v(i_l)      ! velocity w/o induced velocity
      ! Angle of incidence (full velocity)
      alpha = atan2(sum(up*el%nor), sum(up*el%tang_cen))
      alpha = alpha * 180.0_wp/pi  ! .c81 tables defined with angles in [deg]

      ! === Piszkin, Lewinski (1976) LL model for swept wings ===
      ! the control point is approximately at 3/4 of the chord, but the induced
      ! angle of incidence needs to be modified, introducing a "2D correction"
      !
      !> "2D correction" of the induced angle
      alpha_2d = el%mag / ( pi * el%chord * unorm ) *180.0_wp/pi
      alpha = alpha - alpha_2d

      ! =========================================================
      ! compute local Reynolds and Mach numbers for the section
      ! needed to enter the LUT (.c81) of aerodynamic loads (2d airfoil)
      mach     = unorm / sim_param%a_inf
      reynolds = sim_param%rho_inf * unorm * &
                  el%chord / sim_param%mu_inf

        ! Read the aero coeff from .c81 tables
      call interp_aero_coeff ( airfoil_data,  el%csi_cen, el%i_airfoil , &
                                (/alpha, mach, reynolds/), aero_coeff )
      cl = aero_coeff(1)   ! cl needed for the iterative process

      ! Compute the "equivalent" intensity of the vortex line
      dou_temp(i_l) = - 0.5_wp * unorm * cl * el%chord
      alpha_temp(i_l) = alpha
!$omp atomic
      diff = max(diff,abs(elems_ll(i_l)%p%mag-dou_temp(i_l)))
!$omp end atomic

      c_m(i_l,:) = aero_coeff
      a_v(i_l)   = alpha * pi/180.0_wp ! [rad]

      el%vel_outplane = sum(el%bnorm_cen*vel)
      
    enddo  ! i_l
!$omp end parallel do


    ! === Stall regularisation ===
    ! avoid "unphysical" stall on an elem between 2 elems without stall. Check
    ! ll section of nn_stall elems, with nn_stall \in (1,llRegularisationNelems)
    ! todo:
    !   - read neighbouring elements and not the prev and next elem in ll numbering
    !   - read al_stall from tables (?), now it is an input from the user
    if ( stall_regularisation ) then ! *** stall regularisation ***

      if (  ( mod( ic , n_iter_reg ) .eq. 0 ) .or. &
            ( ic .eq. fp_maxIter ) ) then

        al_stall = al_stall * 180.0_wp / pi
        a_v = a_v * 180.0_wp / pi
        i_l = 2

        nn_stall = 1
        do while( i_l .lt. size(elems_ll) )

          nn_stall = 1 ; i_do = 1

          do while ( ( i_do .eq. 1 ) .and. ( nn_stall .le. n_stall ) .and. &
                    ( i_l + nn_stall .le. size(elems_ll) ) )

            if (( all(a_v(i_l:i_l+nn_stall-1) .ge. al_stall ) ) .and. &
                ( a_v(i_l-1       ) .lt. al_stall )             .and. &
                ( a_v(i_l+nn_stall) .lt. al_stall ) ) then ! correct

              do i = 1 , nn_stall
                a_v(     i_l+i-1) =  real(i,wp)/real(nn_stall+1,wp) &
                        * a_v(i_l+nn_stall) + (real(nn_stall+1-i,wp))/&
                                       real(nn_stall+1,wp) * a_v(i_l-1)

                dou_temp(i_l+i-1) = real(i,wp)/real(nn_stall+1,wp) * &
                      dou_temp(i_l+nn_stall) + (real(nn_stall+1-i,wp))/&
                                  real(nn_stall+1,wp) * dou_temp(i_l-1)
              end do

              i_do = 0 ;  ! update variable for the do while loops

            end if

            nn_stall = nn_stall + 1 ! look for larger ll sections

          end do

          ! update the index of the next elems to analyse for regularisation
          if ( i_do .eq. 0 ) then ;  i_l = i_l + nn_stall-1
          else ;                     i_l = i_l + 1
          end if

        end do ! *** loop over ll elems ***

        a_v = a_v * pi / 180.0_wp
        al_stall = al_stall * pi / 180.0_wp

      end if ! *** if ic/n_iter_reg integer, and ... ***

    end if ! *** stall regularisation ***

    ! === Update ll intensity ===
    do i_l = 1,size(elems_ll)
      elems_ll(i_l)%p%mag = ( dou_temp(i_l)+ fp_damp*elems_ll(i_l)%p%mag )&
                              /(1.0_wp+fp_damp)
      max_mag_ll = max(max_mag_ll,abs(elems_ll(i_l)%p%mag))
    enddo

    diff_v(ic) = diff/max(max_mag_ll,1e-9_wp)

    if ( diff/max(max_mag_ll,1e-9_wp) .le. fp_tol ) exit ! convergence

  enddo !solver iterations
  
  if(sim_param%debug_level .ge.5) then
    if(ic .ge. fp_maxIter) then
      write(msg,'(A,I0,A)') 'Lifting lines iterative solution NOT CONVERGED &
                              &after ',fp_maxIter,' iterations'
      call warning(this_sub_name, this_mod_name, msg)
    endif
  endif
  ! === Update dGamma_dt field ===
  do i_l = 1,size(elems_ll)
    elems_ll(i_l)%p%dGamma_dt = ( elems_ll(i_l)%p%mag - elems_ll(i_l)%p%Gamma_old) / &
                                  sim_param%dt
  end do

  ! === Loads computation ===
  ! compute LL sectional loads from singularity intensities.
  do i_l = 1,size(elems_ll)

    el => elems_ll(i_l)%p
    ! avg delta_p = \vec{F}.\vec{n} / A = ( L*cos(al)+D*sin(al) ) / A
    !> steady pressure contribution ( overwritten below )
    el%pres   = 0.5_wp * sim_param%rho_inf * u_v(i_l)**2.0_wp * &
               ( c_m(i_l,1) * cos(a_v(i_l)) +  c_m(i_l,2) * sin(a_v(i_l)) )

    if ( load_avl ) then

      ! === Kutta-Joukowski theorem ~ AVL ===
      !> Inviscid contribution ~ AVL
      call el % compute_dforce_jukowski ( elems_tot , elems_wake )

      !> Add viscous contribution
      el % dforce = el % dforce + &
           0.5_wp * sim_param%rho_inf * u_v(i_l)**2.0_wp * el%area * &
           c_m(i_l,2) * ( sin(el%al_ctr_pt) * el%nor      +  &
                          cos(el%al_ctr_pt) * el%tang_cen )

      ! === Update AOAs and aerodynamic coefficients ===
      !> unit vector in the direction of the relative velocity (_d for drag)
      !  and in the direction of the lift (_l for lift)
      e_l = el%nor * cos( el%al_ctr_pt ) - el%tang_cen * sin( el%al_ctr_pt )
      e_d = el%nor * sin( el%al_ctr_pt ) + el%tang_cen * cos( el%al_ctr_pt )
      e_l = e_l / norm2(e_l)
      e_d = e_d / norm2(e_d)

      !> Unsteady contribution
      el%dforce = el%dforce &
                  - sim_param%rho_inf * el%area * ( &
                  el%dGamma_dt  * el%nor + el%mag * el%dn_dt )

      !el%dforce = el%dforce &
      !            + sim_param%rho_inf * el%area * el%dGamma_dt &
      !            * e_l ! lift direction

      !> Update aerodynamic coefficients and AOA, and pressure
      c_m(i_l,1) = sum( el % dforce * e_l ) / &
        ( 0.5_wp * sim_param%rho_inf * u_v(i_l) ** 2.0_wp * el%area )
      c_m(i_l,2) = sum( el % dforce * e_d ) / &
        ( 0.5_wp * sim_param%rho_inf * u_v(i_l) ** 2.0_wp * el%area )
      a_v(i_l) = el % al_ctr_pt

      !> overwrite pressure field to take into account unsteady contributions
      el%pres = sum( el%dforce * el%nor ) / el%area

    else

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
                  el%dGamma_dt  * el%nor + el%mag * el%dn_dt )
      
      !> Update aerodynamic coefficients and AOA, and pressure
      c_m(i_l,1) = sum( el % dforce * e_l ) / &
        ( 0.5_wp * sim_param%rho_inf * u_v(i_l) ** 2.0_wp * el%area )
      c_m(i_l,2) = sum( el % dforce * e_d ) / &
        ( 0.5_wp * sim_param%rho_inf * u_v(i_l) ** 2.0_wp * el%area )

      !> overwrite pressure field to take into account unsteady contributions
      el%pres = sum( el%dforce * el%nor ) / el%area

    end if

    ! elementary pitching moment = 0.5 * rho * v^2 * A * c * -cm,
    ! minus sign b/c bnorm is in -y direction
    ! positive mom ->  nose up
    ! - referred to the ref.point of the elem,
    !   ( here, cen of the elem = cen of the liftlin (for liftlin elems) )
    el%dmom = 0.5_wp * sim_param%rho_inf * u_v(i_l)**2.0_wp * &
                   el%chord * el%area * (-c_m(i_l,3)) * el%bnorm_cen

    el%alpha = a_v(i_l) * 180_wp/pi
    el%vel_2d = u_v(i_l)
    el%up_x = up_x(i_l)
    el%up_y = up_y(i_l)    
    el%up_z = up_z(i_l) !?? this is not the inflow.. consider removing it 
    el%aero_coeff = c_m(i_l,:)

  end do

  if(sim_param%debug_level .ge. 3) then
    write(msg,*) 'iterations: ',ic; call printout(trim(msg))
    write(msg,*) 'diff',diff; call printout(trim(msg))
    write(msg,*) 'diff/max_mag_ll:',diff/max(max_mag_ll,1e-9_wp); call printout(trim(msg))
  endif

  ! useful arrays ---
  deallocate(dou_temp, vel_w, vel_w_vort)
  deallocate(a_v,c_m,u_v)


end subroutine solve_liftlin_GPU

!----------------------------------------------------------------------
!> Compute the inviscid contribution of the elementary force on the on
! the actual element using Kutta-Jukowski theorem as implemented in AVL,
! using the velocity computed at the ctr_pt on the LL, in the subroutine
! get_vel_ctr_cp_liftlin. The viscous contribution is performed in
! the subroutine solve_liftlin
!
subroutine compute_dforce_jukowski_liftlin(this, elems, wake_elems)
  class(t_liftlin), intent(inout) :: this
  type(t_pot_elem_p),intent(in):: elems(:)
  type(t_pot_elem_p),intent(in):: wake_elems(:)

  real(wp) :: gam(3)

  call this%get_vel_ctr_pt( elems , wake_elems )

  gam = cross ( this%vel_ctr_pt, this%edge_vec(:,1) )

  this%dforce = sim_param%rho_inf * gam * this%mag

end subroutine compute_dforce_jukowski_liftlin

!----------------------------------------------------------------------

!> Compute the velocity and the "induced" incidence angle at ctr_pt
! located on the LL. These quantities are used in the inviscid load
! computation, using AVL expression (~ VL elements)
!
subroutine get_vel_ctr_pt_liftlin(this, elems, wake_elems)
  class(t_liftlin), intent(inout) :: this
  type(t_pot_elem_p),intent(in):: elems(:)
  type(t_pot_elem_p),intent(in):: wake_elems(:)

  real(wp) :: v(3),x0(3), wind(3)
  integer :: j

  ! Initialisation to zero
  this%vel_ctr_pt = 0.0_wp

  ! Control point at 1/4-fraction of the chord
  x0 = 0.5_wp*( this%ver(:,1) + this%ver(:,2) )

  !=== Compute the velocity from all the elements === !> make in gpu 
  do j = 1,size(wake_elems)  ! wake panels

    call wake_elems(j)%p%compute_vel(x0,v)
    this%vel_ctr_pt = this%vel_ctr_pt + v

  enddo

  do j = 1,size(elems) ! body elements

    call elems(j)%p%compute_vel(x0,v)
    this%vel_ctr_pt = this%vel_ctr_pt + v

  enddo

  wind = variable_wind(this%ctr_pt, sim_param%time)
  this%vel_ctr_pt = this%vel_ctr_pt*one_4pi &
                + wind + this%uvort - this%ub !> uvort include the particles contribution

  this%al_ctr_pt = atan2(sum(this%vel_ctr_pt * this%nor    ) , &
                         sum(this%vel_ctr_pt * this%tang_cen) )

end subroutine get_vel_ctr_pt_liftlin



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
  real(wp)                        :: x_9(3), x_10(3)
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
  
  !> debug 
  !write(*,*) 'cen: ', this%cen
  !write(*,*) 'tang_cen: ', this%tang_cen
  !write(*,*) 'bnorm_cen: ', this%bnorm_cen
  !write(*,*) 'chord: ', this%chord
  !write(*,*) 'ctr_pt: ', this%ctr_pt
  !write(*,*) 'area: ', this%area
  !write(*,*) 'nor: ', this%nor
  !write(*,*) 'tang: ', this%tang
  !write(*,*) 'edge_vec: ', this%edge_vec
  !write(*,*) 'edge_len: ', this%edge_len
  !write(*,*) 'edge_uni: ', this%edge_uni
  !write(*,*) 'ac_points: ', this%ac_points
  !write(*,*) 'ver: ', this%ver
  
  
end subroutine calc_geo_data_liftlin




!subroutine calc_geo_data_liftlin_old(this, vert)
!  class(t_liftlin), intent(inout) :: this
!  real(wp), intent(in) :: vert(:,:)
!
!  integer  :: is, nsides
!  real(wp) :: rm(3,3), nor(3), tanl(3) , cen(3)
!  real(wp) :: cos_lambda, st, ct, mc
!
!  this%ver = vert
!  nsides = this%n_ver
!
!  ! center, for the lifting line is the mid-point
!  this%cen =  sum ( this%ver(:,1:2), 2 ) / 2.0_wp
!
!  ! unit normal and area, ll should always have 4 sides
!  nor = cross(this%ver(:,3) - this%ver(:,1), &
!              this%ver(:,4) - this%ver(:,2)  )
!
!  ! -- 0.75 chord -- look for other "0.75 chord" tag
!! this%area = 0.5_wp * norm2(nor) / 0.75_wp
!  this%area = 0.5_wp * norm2(nor)
!  this%nor = nor / norm2(nor)   ! then overwritten
!
!  ! ll should always have 4 sides
!  do is = 1 , nsides
!    this%edge_vec(:,is) = this%ver(:,next_qua(is)) - this%ver(:,is)
!  end do
!
!  ! edge: edge_len(:)
!  do is = 1 , nsides
!    this%edge_len(is) = norm2(this%edge_vec(:,is))
!  end do
!
!  ! unit vector
!  do is = 1 , nSides
!    this%edge_uni(:,is) = this%edge_vec(:,is) / this%edge_len(is)
!  end do
!
!  ! ll-specific fields
!  this%tang_cen = this%edge_vec(:,2) - this%edge_vec(:,4)
!  this%tang_cen = this%tang_cen / norm2(this%tang_cen)
!
!  this%bnorm_cen = cross(this%tang_cen, this%nor)  ! old
!  this%bnorm_cen = this%bnorm_cen / norm2(this%bnorm_cen)
!
!  ! correct the chord value ----
!  this%chord = sum(this%edge_len((/2,4/)))*0.5_wp
!
!  ! === Piszkin, Lewinski (1976) LL model for swept wings ===
!  ! - cos_lambda = cos(lambda) , where lambda is the local sweep angle
!  ! - %cen is overwritten and set = to %cen, because the fmm routines
!  !   compute velocity on the %cen of the elems, so far.
!  ! - %d_2pi_coslambda = x_CP - x_{1/4*c} * 2*pi * cos(lambda)
!  !
!  !> sweep angle
!  cos_lambda  = norm2( cross( this%tang_cen , -this%edge_uni(:,1) ) )
!
!  !> modified ~3/4 control point
!  this%ctr_pt = this%cen + this%tang_cen * this%chord / 2.0_wp
!
!  !> 2 * pi * | x_CP - x{1/4*c} | * cos(lambda)
!  this%d_2pi_coslambda = norm2( this%cen - this%ctr_pt ) * &
!                         2.0_wp * pi * cos_lambda
!  ! !> overwrite centre
!  this%cen    = this%ctr_pt
!  ! === Piszkin, Lewinski (1976) LL model for swept wings ===
!
!  ! overwrite nor
!  this%nor = cross( this%bnorm_cen , this%tang_cen )
!  this%nor = this%nor / norm2(this%nor)
!
!  ! *** 2019-02-27 ***
!  ! ...before 2019-02-27 at the beginning of the routine
!  ! local tangent unit vector as in PANAIR
!  cen =  sum ( this%ver,2 ) / real(nsides,wp)
!  tanl = 0.5_wp * ( this%ver(:,nsides) + this%ver(:,1) ) - cen
!
!  ! they should not be used, but ...
!  this%tang(:,1) = tanl / norm2(tanl)                   
!  this%tang(:,2) = cross( this%nor, this%tang(:,1)  )   
!  ! *** 2019-02-27 ***
!
!  !TODO: is it necessary to initialize it here?
!  this%dforce = 0.0_wp
!  this%dmom   = 0.0_wp
!
!  ! Apply twist (for non flat elements)
!  !
!  ! For flat elements the wing panels are not twisted, only account for
!  ! sweep and dihedral angles. In order to account for twist the normal
!  ! and tangential vectors are rotated with the input twist angle.
!  !
!  ! NOTE Rotations prescribed in the Reference file (e.g. Angle of Attack)
!  ! are not included in this
!
!  ct = cos(-this%twist)
!  st = sin(-this%twist)
!  mc = 1.0_wp - ct
!
!  rm(2,1) = this%bnorm_cen(1)*this%bnorm_cen(2)*mc
!  rm(3,1) = this%bnorm_cen(1)*this%bnorm_cen(3)*mc
!  rm(3,2) = this%bnorm_cen(2)*this%bnorm_cen(3)*mc
!
!  rm(1,2) = rm(2,1) - this%bnorm_cen(3)*st
!  rm(2,1) = rm(2,1) + this%bnorm_cen(3)*st
!  rm(1,3) = rm(3,1) + this%bnorm_cen(2)*st
!  rm(3,1) = rm(3,1) - this%bnorm_cen(2)*st
!  rm(2,3) = rm(3,2) - this%bnorm_cen(1)*st
!  rm(3,2) = rm(3,2) + this%bnorm_cen(1)*st
!
!  rm(1,1) = this%bnorm_cen(1)*this%bnorm_cen(1)*mc + ct
!  rm(2,2) = this%bnorm_cen(2)*this%bnorm_cen(2)*mc + ct
!  rm(3,3) = this%bnorm_cen(3)*this%bnorm_cen(3)*mc + ct
!
!  this%nor = matmul ( rm, this%nor )
!  this%tang_cen = matmul ( rm, this%tang_cen )
!  
!end subroutine calc_geo_data_liftlin_old


end module mod_liftlin
