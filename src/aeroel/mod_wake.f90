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
!! Copyright (C) 2018-2020 Davide   Montagnani, 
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
!!          Federico Fonte             <federico.fonte@outlook.com>
!!          Davide Montagnani       <davide.montagnani@gmail.com>
!!          Matteo Tugnoli                <tugnoli.teo@gmail.com>
!!=========================================================================


!> Module to treat the whole wake
module mod_wake

use mod_param, only: &
  wp, nl, pi, max_char_len

use mod_sim_param, only: &
  sim_param

use mod_handling, only: &
  error, warning, info, printout, dust_time, t_realtime

use mod_geometry, only: &
  t_geo, t_tedge, calc_geo_data_pan, calc_node_vel

use mod_aeroel, only: &
  c_elem, c_pot_elem, c_vort_elem, c_impl_elem, c_expl_elem, &
  t_elem_p, t_pot_elem_p, t_vort_elem_p, t_impl_elem_p, t_expl_elem_p

use mod_surfpan, only: &
  t_surfpan

use mod_vortlatt, only: &
  t_vortlatt

use mod_liftlin, only: &
  t_liftlin

use mod_vortline, only: &
  t_vortline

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

use mod_octree, only: &
  t_octree, sort_particles, calculate_multipole, apply_multipole, &
  apply_multipole_panels

!$ use omp_lib, only: &
!$   omp_get_thread_num, omp_get_num_threads

use mod_wake_vars, only: &
  t_wake, add_panel, remove_panel, add_point, remove_point, add_to_list, &
  remove_from_list, purge_free, add_line, remove_line

use mod_le_separation, only: &
  identify_le_seplines, generate_le_separation, generate_le_panels, &
  join_le_te
!----------------------------------------------------------------------

implicit none

public :: initialize_wake, update_wake, &
          prepare_wake, complete_wake, set_kutta_wake, load_wake, destroy_wake

private

!module variables to share among the different subroutines
 real(wp), allocatable :: points_end(:,:)

!> Class to change methods from different wake implementations
type, abstract :: c_wake_mov
  contains
  procedure(i_get_vel), deferred, pass(this) :: get_vel
end type

abstract interface 
 subroutine i_get_vel(this, elems, wake, pos, vel_hcas, vel)
   import :: c_wake_mov, wp, t_pot_elem_p, t_wake
   class(c_wake_mov) :: this
   type(t_pot_elem_p), intent(in) :: elems(:)
   type(t_wake), intent(in) :: wake
   real(wp), intent(in) :: pos(3)
   real(wp), intent(in) :: vel_hcas(3)
   real(wp), intent(out) :: vel(3)
 end subroutine
end interface

type, extends(c_wake_mov) :: t_free_wake
contains
  procedure, pass(this) :: get_vel => get_vel_free
end type

type, extends(c_wake_mov) :: t_rigid_wake
contains
  procedure, pass(this) :: get_vel => get_vel_rigid
end type

class(c_wake_mov), allocatable :: wake_movement
character(len=max_char_len) :: msg
real(t_realtime) :: t1 , t0
character(len=*), parameter :: this_mod_name='mod_wake'

!----------------------------------------------------------------------
contains
!----------------------------------------------------------------------

!> Initialize the panel wake
subroutine initialize_wake(wake, geo, te,  npan, nrings, nparts)
 type(t_wake), intent(out),target :: wake
 type(t_geo), intent(in), target :: geo
 type(t_tedge), intent(in) :: te
 integer, intent(in) :: npan
 integer, intent(in) :: nrings
 integer, intent(in) :: nparts

 integer  :: iw, ip, ie, nend, p1, p2

  if (sim_param%rigid_wake) then
    allocate(t_rigid_wake::wake_movement)
  else
    allocate(t_free_wake::wake_movement)
  endif
  !panel wake: set and allocate all the relevant variables
  wake%nmax_pan = npan
  wake%n_pan_stripes = size(te%e,2)
  wake%n_pan_points  = size(te%i,2)
  !Trailing edge variables
  allocate(wake%pan_gen_elems(2,wake%n_pan_stripes))
  allocate(wake%pan_gen_elems_id(2,wake%n_pan_stripes))
  allocate(wake%pan_gen_points(2,wake%n_pan_points))
  allocate(wake%pan_gen_dir(3,wake%n_pan_points))
  allocate(wake%pan_gen_ref(wake%n_pan_points))
  allocate(wake%pan_gen_scaling(wake%n_pan_points))
  allocate(wake%w_start_points(3,wake%n_pan_points))
  allocate(wake%i_start_points(2,wake%n_pan_stripes))
  allocate(wake%pan_neigh(2,wake%n_pan_stripes))
  allocate(wake%pan_neigh_o(2,wake%n_pan_stripes))
  
  !Panel wake variables
  !start by allocating all necessary for the standard panel wake,
  !can be expanded
  allocate(wake%pan_points(3,wake%n_pan_points*(npan+1)))
  allocate(wake%pan_points_vel(3,wake%n_pan_points*(npan+1)))
  allocate(wake%free_pan_points(wake%n_pan_points*(npan+1)))
  allocate(wake%panels(wake%n_pan_stripes*npan))
  allocate(wake%trailing_panels_p(wake%n_pan_stripes))
  ! at the beginning all the panels are free, and there are no panels
  do ip = 1,wake%n_pan_stripes*npan
    wake%panels(ip)%free = .true.
  enddo
  wake%free_pan_points = .true.
  wake%n_pan = 0
  wake%n_points = 0
  wake%i_start_point = 1
  wake%i_start_linvort = 1
  wake%i_start_pan = 1
  allocate(wake%panels_p(0))
  allocate(wake%free_upd_pan_points(0))
  allocate(wake%fix_upd_pan_points(wake%n_pan_points))

  !Line vortices
  allocate(wake%line_vorts(wake%n_pan_stripes))
  wake%line_vorts%free=.true.
  allocate(wake%line_vorts_p(0))
  wake%n_line_vorts = 0

  !panel wake: set the trailing edge variables
  wake%pan_gen_elems  = te%e
  wake%pan_gen_points = te%i
  wake%pan_gen_dir = te%t
  wake%pan_gen_ref = te%ref
  wake%pan_gen_scaling = te%scaling
  wake%i_start_points = te%ii
  wake%pan_neigh = te%neigh
  wake%pan_neigh_o = te%o
  nend = 0
  do iw=1,wake%n_pan_stripes
    wake%pan_gen_elems_id(1,iw) = wake%pan_gen_elems(1,iw)%p%id
    if(associated(wake%pan_gen_elems(2,iw)%p)) then
      wake%pan_gen_elems_id(2,iw) = wake%pan_gen_elems(2,iw)%p%id
    else
      wake%pan_gen_elems_id(2,iw) = 0
    endif
    if(any(wake%pan_neigh(:,iw).eq.0)) nend = nend+1
  enddo
  
  if (sim_param%join_te .or. sim_param%use_lesep) then
    !Store the indices of the ends of the panel wakes
    allocate(wake%pan_i_ends(nend))
    ie = 1
    do iw=1,wake%n_pan_stripes
      if(any(wake%pan_neigh(:,iw).eq.0)) then
        wake%pan_i_ends(ie) = iw
        ie = ie+1
      endif
    enddo
  endif

  

  !initialize the first fixed points at t.e., in set first points
  !will be pushed forward one row
  do ip=1,wake%n_pan_points
    call add_point(wake, wake%w_start_points(:,ip), &
                  (/0.0_wp, 0.0_wp, 0.0_wp/), wake%fix_upd_pan_points(ip))
  enddo

  allocate(wake%pan_p(0))
   
  !If using leading edge separation, identify now the potential separation
  !lines
  if(sim_param%use_lesep) call identify_le_seplines(geo, te, wake)
  
  !panel wake: The whole first line of (implicit) panels is initialized 
  !here to be used during linear system initialization
  call set_first_points(wake, geo, .true.)

  !Set the geometrical quantities of the first (implicit) panels set
  do iw = 1,wake%n_pan
    !accessing directly since they should be the first and only
    p1 = wake%i_start_points(1,iw)
    p2 = wake%i_start_points(2,iw)
    call wake%panels(iw)%calc_geo_data &
                      (wake%pan_points(:,wake%panels(iw)%points_id))
  enddo

  !Particles
  wake%nmax_prt = nparts
  allocate(wake%wake_parts(wake%nmax_prt))
  allocate(wake%prt_ivort(wake%nmax_prt))
  wake%n_prt = 0
  allocate(wake%part_p(0))
  do ip = 1,wake%nmax_prt
    wake%wake_parts(ip)%mag => wake%prt_ivort(ip)
  enddo
  wake%part_box_min = sim_param%particles_box_min
  wake%part_box_max = sim_param%particles_box_max

  allocate(wake%vort_p(0))
  !=allocate(wake%last_pan_idou(wake%n_pan_stripes))
  !=wake%last_pan_idou = 0.0_wp

end subroutine initialize_wake

!----------------------------------------------------------------------

!> Destroy a wake panels type by simply passing it as intent(out)
subroutine destroy_wake(wake)
 type(t_wake), intent(out) :: wake

 !dummy to avoid compiler warnings
 wake%nmax_pan = -1
 if(allocated(points_end)) deallocate(points_end)

end subroutine

!----------------------------------------------------------------------

!> Load the wake panels solution from a previous result
!!
!!HIC SUNT LEONES
!!Need to rewrite all
subroutine load_wake(filename, wake, elems)
 character(len=*), intent(in) :: filename
 type(t_wake), intent(inout), target :: wake
 type(t_pot_elem_p), intent(inout) :: elems(:)

 integer(h5loc) :: floc, gloc
 real(wp), allocatable :: wpoints(:,:), wvels(:,:), wvort(:)
 integer, allocatable  :: wpan_conn(:,:), wpan_age(:), wpan_neigh(:,:)
 integer, allocatable  :: wpan_first(:), wpoints_fix(:)
 integer, allocatable  :: wpoints_key(:), wpan_key(:)
 integer,allocatable :: wpan_deployed(:), wpoints_deployed(:)
 real(wp), allocatable :: vppoints(:,:), vpvort(:,:) , vpvels(:,:)
 integer, allocatable :: conn_pe(:)
 integer :: ipan, iw, p1, p2, ipt, j
 integer :: id, ir, ip, np, il, points_id(4)
 real(wp), allocatable :: line_points(:,:,:), line_vels(:,:,:), line_mags(:)
 integer, allocatable :: line_lid(:)
 character, allocatable :: line_ltype(:)
 character(len=*), parameter :: this_sub_name = 'load_wake'
  
  !First, erease all the present panels and points
  do ip = 1,size(wake%panels)
    if(.not. wake%panels(ip)%free) call remove_panel(wake, wake%panels(ip))
  enddo
  do ip = 1,size(wake%pan_points,2)
    if(.not. wake%free_pan_points(ip)) call remove_point(wake, ip)
  enddo
  !reset counters
  wake%i_start_point = 1
  wake%i_start_linvort = 1
  wake%i_start_pan = 1
  !reset the lists
  deallocate(wake%free_upd_pan_points)
  allocate(wake%free_upd_pan_points(0))


  call open_hdf5_file(filename, floc)

  !=== Panels ===
  !Read the past results
  call open_hdf5_group(floc, 'PanelWake', gloc)
  call read_hdf5_al(wpoints,'WakePoints',gloc)
  call read_hdf5_al(wvels  ,'WakeVels'  ,gloc)
  call read_hdf5_al(wpan_conn,'WakePanConn',gloc)
  call read_hdf5_al(wvort,'WakeVort',gloc)
  call read_hdf5_al(wpan_age,'WakeAge',gloc)
  call read_hdf5_al(wpan_neigh,'WakeNeigh',gloc)
  call read_hdf5_al(wpan_first,'WakeFirst',gloc)
  call read_hdf5_al(wpoints_fix,'WakePointsRigid',gloc)
  
  allocate(wpoints_key(0:size(wpoints,2))); wpoints_key(0) = 0
  allocate(wpan_key(0:size(wpan_conn,2))); wpan_key(0) = 0

  !add all the panels points
  do ip = 1,size(wpoints,2)
    call add_point(wake, wpoints(:,ip), wvels(:,ip),id)
    wpoints_key(ip) = id
  enddo
  !all the panel points set to evolve free
  call add_to_list(wake%free_upd_pan_points, wpoints_key(1:size(wpoints,2)))

  !add all the panels with their points id, and add some values
  do ip = 1,size(wpan_conn,2)
    points_id = wpoints_key(wpan_conn(:,ip))
    call add_panel(wake, points_id, id)
    wpan_key(ip) = id
    wake%panels(id)%mag = wvort(ip)
    wake%panels(id)%age = wpan_age(ip)
    call wake%panels(id)%calc_geo_data(wake%pan_points(:,points_id))
  enddo

  !add the panels neighbours
  do ip = 1,size(wpan_conn,2)
    id = wpan_key(ip)
    wake%panels(id)%neigh_id(1) = wpan_key(wpan_neigh(1,ip))
    wake%panels(id)%neigh_id(2) = wpan_key(wpan_neigh(2,ip))
    wake%panels(id)%prev_id     = wpan_key(wpan_neigh(3,ip))
  enddo

  !add the trailing edge panels vector
  if(size(wpan_first) .ne. wake%n_pan_stripes) call error(this_sub_name, &
    this_mod_name,'Number of trailing edge panels loaded different from the &
    &built one, incompatible geometries')
  do ip=1,wake%n_pan_stripes
    wake%trailing_panels_p(ip)%p => wake%panels(wpan_key(wpan_first(ip)))
  enddo

  !get the fixed point list
  if(size(wpoints_fix) .ne. size(wake%fix_upd_pan_points)) &
    call error(this_sub_name, this_mod_name,'Number of trailing edge points&
    & loaded different from the built one, incompatible geometries')
  wake%fix_upd_pan_points = wpoints_key(wpoints_fix)

  !remove them from the free update list
  call remove_from_list(wake%free_upd_pan_points, wake%fix_upd_pan_points)

  !recreate the pointer vector pan_p
  deallocate(wake%pan_p); allocate(wake%pan_p(wake%n_pan))
  do ip = 1, wake%n_pan
    wake%pan_p(ip)%p => wake%panels(wpan_key(ip))
  enddo

  if(sim_param%use_lesep) then
    if(check_dset_hdf5('WakePanDeployed',gloc)) then
      call read_hdf5_al(wpan_deployed,'WakePanDeployed',gloc)
      call read_hdf5_al(wpoints_deployed,'WakePtsDeployed',gloc)
      wake%pan_sep%pts_deployed = wpoints_key(wpoints_deployed)
      wake%pan_sep%pan_deployed = wpan_key(wpan_deployed)
      
    else
      call warning(this_sub_name, this_mod_name, 'No previous information&
      & on panel separtation found in restart file. No problem if restarted&
      & from a simulation without panel separation, otherwise there might be&
      & unexpected behaviours')
    endif
  endif
  call close_hdf5_group(gloc)
  


  !=== Line Vortices ===
  call open_hdf5_group(floc, 'LinesWake', gloc)
  call read_hdf5_al(line_points,'LinePoints',gloc)
  call read_hdf5_al(line_vels,'LineVels',gloc)
  call read_hdf5_al(line_mags,'LineVort',gloc)
  if(size(line_mags) .gt. 0) then
    call read_hdf5_al(line_ltype,'LineLtype',gloc)
  else
    allocate(line_ltype(0))
  endif
  call read_hdf5_al(line_lid,'LineLid',gloc)
  do il = 1, size(line_mags)
    call add_line(wake, line_ltype(il), line_lid(il), id)
    wake%line_vorts(id)%mag = line_mags(il)
    call wake%line_vorts(id)%calc_geo_data(line_points(:,:,il))
    wake%line_vorts(id)%ver_vel = line_vels(:,:,il)
    select case (line_ltype(il))
     case('f')
      wake%panels(line_lid(il))%line_vort_id(1) = id
     case('r')
      wake%panels(line_lid(il))%line_vort_id(2) = id
     case('p')
      wake%pan_sep%le_lin_vort(line_lid(il)) = id
    end select
  enddo
  call close_hdf5_group(gloc)


  !=== Particles ===
  call open_hdf5_group(floc, 'ParticleWake', gloc)
  call read_hdf5_al(vppoints,'WakePoints',gloc)
  if ( check_dset_hdf5('WakeVels',gloc) ) then
    call read_hdf5_al(vpvels,'WakeVels',gloc) ! <restart with Bernoulli 
                                                 !integral equation
  end if
  call read_hdf5_al(vpvort,'WakeVort',gloc)
  !call read_hdf5(wake%last_pan_idou,'LastPanIdou',gloc)
  call close_hdf5_group(gloc)
  
  if(size(vpvort,2) .gt. wake%nmax_prt) call error(this_sub_name, &
    this_mod_name, 'Loading a number of particles &
    & greater than the maximum allowed for this run: cannot truncate the &
    & particles in a meaningful way. Consider restarting the run with a &
    & higher amount of maximum particles')

  wake%n_prt = size(vpvort,2)
  
  !=== Recreate the Pointers === TODO: really, aren't they recreated at 
  !cycle beginning?
  deallocate(wake%part_p)
  allocate(wake%part_p(wake%n_prt))
  if(wake%n_prt .gt. 0) then
    deallocate(wake%vort_p)
    if(sim_param%use_fmm_pan) then ! particles treated in FMM
      allocate(wake%vort_p(wake%n_pan_stripes))
    else ! particles velocity calculated alongside the end vortices
      allocate(wake%vort_p(wake%n_prt+wake%n_pan_stripes))
    endif

    !=do iw = 1, wake%n_pan_stripes 
    !=  if(sim_param%use_fmm_pan) then
    !=    wake%vort_p(iw)%p => wake%end_vorts(iw)
    !=  else
    !=    wake%vort_p(wake%n_prt+iw)%p => wake%end_vorts(iw)
    !=  endif
    !=enddo
  endif

  do ip = 1,wake%n_prt
    wake%wake_parts(ip)%cen = vppoints(:,ip)
    wake%wake_parts(ip)%vel = vpvels(:,ip)
    wake%wake_parts(ip)%mag = norm2(vpvort(:,ip))
    if(wake%wake_parts(ip)%mag .gt. 1.0e-13_wp) then
      wake%wake_parts(ip)%dir = vpvort(:,ip)/wake%wake_parts(ip)%mag
    else
      wake%wake_parts(ip)%dir = vpvort(:,ip)
    endif
    wake%wake_parts(ip)%free = .false.
    wake%part_p(ip)%p => wake%wake_parts(ip)
    if(.not.sim_param%use_fmm_pan) wake%vort_p(ip)%p => wake%wake_parts(ip)
  enddo
  
  deallocate(vppoints, vpvort, vpvels)
  
  call close_hdf5_file(floc)


  !=if(wake%pan_wake_len .eq. wake%nmax_pan) wake%full_panels=.true.
  !=!If the wake is full, attach the end vortex
  !=if (wake%full_panels) then
  !=  do iw = 1,wake%n_pan_stripes
  !=    wake%end_vorts(iw)%mag => wake%wake_panels(iw,wake%pan_wake_len)%mag
  !=    p1 = wake%i_start_points(1,iw)
  !=    p2 = wake%i_start_points(2,iw)
  !=    call wake%end_vorts(iw)%calc_geo_data( &
  !=        reshape((/wake%pan_w_points(:,p1,wake%pan_wake_len+1),  &
  !=                  wake%pan_w_points(:,p2,wake%pan_wake_len+1)/), (/3,2/)))
  !=  enddo
  !=endif
  
!!!  !If there are particles and the multipole is employed, i
!!!  !need to pre-compute the particles induced velocity now
!!!  if(sim_param%use_fmm .and. wake%n_prt .gt. 0) then
!!!!$omp parallel do private(ie, ip, vel)
!!!    do ie = 1, size(elems)
!!!      elems(ie)%p%uvort = 0.0
!!!      do ip = 1,wake%n_prt
!!!        call wake%part_p(ip)%p%compute_vel(elems(ie)%p%cen, &
!!!                                               sim_param%u_inf, vel)
!!!         elems(ie)%p%uvort = elems(ie)%p%uvort + vel/(4.0_wp*pi)
!!!      enddo
!!!    enddo
!!!!$omp end parallel do
!!!  endif

end subroutine load_wake

!----------------------------------------------------------------------

!> Prepare the wake before the timestep
!!
!! Mainly prepare all the structures for the octree
subroutine prepare_wake(wake, elems, octree)
 type(t_wake), intent(inout), target :: wake
 type(t_pot_elem_p), intent(inout) :: elems(:)
 type(t_octree), intent(inout) :: octree

 integer :: k, ip, ir, ie, n_end_vort, strt
  
  !reset all the vorticity induced velocity
  do ie = 1,size(elems)
    elems(ie)%p%uvort = 0.0_wp
  enddo
  
  !Perform initial octree tasks: 
  !-sort the particles
  !-compute the multipole expansion
  !-apply the multipole to panels
  if (sim_param%use_fmm) then
    call sort_particles(wake%wake_parts, wake%n_prt, elems, octree)
    call calculate_multipole(octree)
    !TODO: this is ok like this or needs an if for fmm_panels?
    if(sim_param%use_fmm_pan) call apply_multipole_panels(octree, elems)
  endif

  !==>Recreate sturctures and pointers, if particles are present
  if( wake%n_prt.gt.0 ) then
    !Recreate the pointer vector
    deallocate(wake%part_p)
    allocate(wake%part_p(wake%n_prt))
    deallocate(wake%vort_p)
    deallocate(wake%line_vorts_p)
    allocate(wake%line_vorts_p(wake%n_line_vorts))
    ! to add or not line vortices at the 
    ! (only when ring or panel wakes are full )
    n_end_vort = wake%n_line_vorts
    if(sim_param%use_fmm_pan) then ! particles vel treated in FMM
      allocate(wake%vort_p( n_end_vort))
    else !particles velocity treated alongside the end vortices
      allocate(wake%vort_p(wake%n_prt + n_end_vort))
    endif
    !TODO: consider inverting these two cycles
    k = 1
    do ip = 1, wake%n_prt
      do ir=k,wake%nmax_prt
        if(.not. wake%wake_parts(ir)%free) then
          k = ir+1
          wake%part_p(ip)%p => wake%wake_parts(ir)
          if(.not.sim_param%use_fmm_pan) wake%vort_p(ip)%p => &
                                                          wake%wake_parts(ir)
          exit
        endif
      enddo
    enddo
    !Add the end vortex to the vortical elements pointer
    k = 0
    if(sim_param%use_fmm_pan) then
      strt = 0
    else
      strt = wake%n_prt
    endif
    do ir=1,size(wake%line_vorts)
      if(.not. wake%line_vorts(ir)%free) then
        k = k+1
        wake%vort_p(strt+k)%p => wake%line_vorts(ir)
        wake%line_vorts_p(k)%p => wake%line_vorts(ir)
      endif
    enddo

  endif

  !create the pointer vector for the panels
  deallocate(wake%panels_p)
  allocate(wake%panels_p(wake%n_pan))
  k = 1
  do ip = 1, wake%n_pan
    do ir=k,size(wake%panels)
      if(.not. wake%panels(ir)%free) then
        k = ir+1
        wake%panels_p(ip)%p => wake%panels(ir)
        exit
      endif
    enddo
  enddo


end subroutine prepare_wake

!----------------------------------------------------------------------

!can this be set sowhere else, kinda at the end of the linear system?
subroutine set_kutta_wake(wake)
 type(t_wake), intent(inout), target :: wake
 integer :: iw

!$omp parallel do private(iw)
  do iw = 1,wake%n_pan_stripes
    if      ( associated(wake%pan_gen_elems(2,iw)%p) ) then
      wake%trailing_panels_p(iw)%p%mag  = wake%pan_gen_elems(1,iw)%p%mag - &
                                          wake%pan_gen_elems(2,iw)%p%mag
    else if ( .not. associated(wake%pan_gen_elems(2,iw)%p) ) then
      wake%trailing_panels_p(iw)%p%mag  = wake%pan_gen_elems(1,iw)%p%mag
    end if
  enddo
!$omp end parallel do

end subroutine set_kutta_wake

!----------------------------------------------------------------------

!> Update the position and the intensities of the wake panels
!!
!! Note: at this subroutine is passed the whole array of elements,
!! comprising both the implicit panels and the explicit (ll)
!! elements
subroutine update_wake(wake, elems, octree)
 type(t_wake), intent(inout), target :: wake
 type(t_pot_elem_p), intent(in) :: elems(:)
 type(t_octree), intent(inout) :: octree

 integer ::  ip, iq, id
 real(wp) :: pos_p(3), vel_p(3)
 real(wp) :: str(3), stretch(3)
 real(wp) :: df(3), diff(3)
 real(wp) :: hcas_vel(3)
 character(len=*), parameter :: this_sub_name='update_wake'

  if(sim_param%HCAS) hcas_vel = get_vel_hcas()
  
  !==>    Panels: update the position of the points
!$omp parallel do private(ip, id, pos_p, vel_p)
  do ip = 1,size(wake%free_upd_pan_points)
    id = wake%free_upd_pan_points(ip)
    pos_p = wake%pan_points(:,id)
    vel_p = 0.0_wp
    call wake_movement%get_vel(elems, wake, pos_p, hcas_vel, vel_p)
    !DEBUG: force rigid movemetn
    !vel_p = sim_param%rigid_wake_vel
    wake%pan_points(:,id) = wake%pan_points(:,id) + vel_p*sim_param%dt
    wake%pan_points_vel(:,id) = vel_p 
  enddo
!$omp end parallel do


  !==>    Particles: evolve the position in time
  allocate(wake%prt_vortevol(3,wake%n_prt))
  wake%prt_vortevol = 0.0_wp

  !calculate the velocities at the points
!$omp parallel do private(pos_p, vel_p, ip, iq,  stretch, diff, df, str)
  do ip = 1, wake%n_prt

    if (sim_param%use_vs .or. sim_param%use_vd) then
      wake%part_p(ip)%p%stretch => wake%prt_vortevol(:,ip)
    endif
    
    !If not using the fast multipole, update particles position now
    if (.not.sim_param%use_fmm) then

      pos_p = wake%part_p(ip)%p%cen
      call wake_movement%get_vel(elems, wake, pos_p, hcas_vel, vel_p)
      wake%part_p(ip)%p%vel     =  vel_p

      !if using vortex stretching, calculate it now
      if(sim_param%use_vs) then
        stretch = 0.0_wp
        do iq = 1, wake%n_prt
        if (ip.ne.iq) then
          call wake%part_p(iq)%p%compute_stretch(wake%part_p(ip)%p%cen, &
               wake%part_p(ip)%p%dir*wake%part_p(ip)%p%mag, str)
! === VORTEX STRETCHING: AVOID NUMERICAL INSTABILITIES ? ===
          stretch = stretch + str/(4.0_wp*pi)
!         !>removed the parallel component
!         stretch = stretch +(str - &
!         sum(str*wake%part_p(ip)%p%dir)*wake%part_p(ip)%p%dir)/(4.0_wp*pi)
! === VORTEX STRETCHING: AVOID NUMERICAL INSTABILITIES ? ===
        endif 
        enddo
        !do ie=1,size(wake%end_vorts)
        !  call wake%end_vorts(ie)%compute_stretch(wake%part_p(ip)%p%cen, &
        !             wake%part_p(ip)%p%dir*wake%part_p(ip)%p%mag, str)
        !  stretch = stretch + str/(4.0_wp*pi)
        !enddo
        wake%prt_vortevol(:,ip) = wake%prt_vortevol(:,ip) + stretch
      endif !use_vs

      !if using the vortex diffusion, calculate it now
      if(sim_param%use_vd) then
        diff = 0.0_wp
        do iq = 1, wake%n_prt
        if (ip.ne.iq) then
          call wake%part_p(iq)%p%compute_diffusion(wake%part_p(ip)%p%cen, &
               wake%part_p(ip)%p%dir*wake%part_p(ip)%p%mag, df)
          diff = diff + df*sim_param%nu_inf
        endif 
        enddo !iq
        wake%prt_vortevol(:,ip) = wake%prt_vortevol(:,ip) + diff
      endif !use_vd
    end if !use_fmm

  enddo
!$omp end parallel do
  
  !if using the fast multipole apply it to get the velocity
  if (sim_param%use_fmm) then
    t0 = dust_time()
    call apply_multipole(wake%part_p, octree, elems, wake%pan_p, &
                         wake%line_vorts_p)
    if (sim_param%HCAS) then
      do ip = 1, wake%n_prt
        wake%part_p(ip)%p%vel = wake%part_p(ip)%p%vel + hcas_vel
      enddo
    endif
    t1 = dust_time()
    write(msg,'(A,F9.3,A)') 'Multipoles calculation: ' , t1 - t0,' s.'
    if(sim_param%debug_level.ge.3) call printout(msg)
    write(msg,'(A,I0)') 'Number of particles: ' , wake%n_prt
    if(sim_param%debug_level.ge.5) call printout(msg)
  endif

end subroutine update_wake

!----------------------------------------------------------------------

!> Prepare the first row of panels to be inserted inside the linear system
!!
subroutine complete_wake(wake, geo, elems)
 type(t_wake), target, intent(inout) :: wake
 type(t_geo), intent(in) :: geo
 type(t_pot_elem_p), intent(in) :: elems(:)

 integer  :: ip, k, n_part
 real(wp) :: alpha_p(3), alpha_p_n, pos_p(3)
 real(wp) :: vel_in(3), vel_out(3)

 ! flow separation variables
 integer :: i_comp , i_elem , n_elem

 character(len=max_char_len) :: msg
 character(len=*), parameter :: this_sub_name='complete_wake'

  !==> Particles: update the position and intensity in time, avoid penetration
  !               and chech if remain into the boundaries
  n_part = wake%n_prt
!$omp parallel do schedule(dynamic,4) private(ip,pos_p,alpha_p,alpha_p_n,vel_in,vel_out)
  do ip = 1, n_part
    !if(sim_param%HCAS) then
    !  hcas_reltime = (sim_param%time-sim_param%t0)/sim_param%hcas_time
    !  if(hcas_reltime .le. 1.0_wp) then
    !    wake%part_p(ip)%p%vel = wake%part_p(ip)%p%vel + &
    !      sim_param%hcas_vel*(1.0_wp-hcas_reltime) !linear reduction
    !  endif
    !endif
    if(sim_param%use_pa) then
      vel_in = wake%part_p(ip)%p%vel
      call avoid_collision_2(elems, wake, &
                        wake%part_p(ip)%p, vel_in, vel_out)
                           !wake%part_p(ip)%p, sim_param, wake%prt_vel(:,ip))
      wake%part_p(ip)%p%vel = vel_out
    endif
    if(.not. wake%part_p(ip)%p%free) then
      !pos_p = wake%part_p(ip)%p%cen + wake%prt_vel(:,ip)*sim_param%dt
      pos_p = wake%part_p(ip)%p%cen + wake%part_p(ip)%p%vel*sim_param%dt
      if(all(pos_p .ge. wake%part_box_min) .and. &
         all(pos_p .le. wake%part_box_max)) then
        !wake%part_p(ip)%p%cen = points_prt(:,ip)
        wake%part_p(ip)%p%cen = pos_p
        if(sim_param%use_vs .or. sim_param%use_vd) then
          alpha_p = wake%part_p(ip)%p%dir*wake%part_p(ip)%p%mag + &
                          wake%prt_vortevol(:,ip)*sim_param%dt
          alpha_p_n = norm2(alpha_p)

! === VORTEX STRETCHING: AVOID NUMERICAL INSTABILITIES ? ===
!         if(alpha_p_n .le. wake%part_p(ip)%p%mag) then
!           wake%part_p(ip)%p%mag = alpha_p_n
!         endif
! === VORTEX STRETCHING: AVOID NUMERICAL INSTABILITIES ? ===
          if(alpha_p_n .ne. 0.0_wp) &
             wake%part_p(ip)%p%dir = alpha_p/alpha_p_n
        endif
      else
        wake%part_p(ip)%p%free = .true.
!$omp atomic update
        wake%n_prt = wake%n_prt -1
!$omp end atomic
      endif
    endif
    if(sim_param%use_vs) nullify(wake%part_p(ip)%p%stretch)
  enddo
!$omp end parallel do
  deallocate(wake%prt_vortevol)


  !==> Panels: update the first rows of panels
  !all the previous panels become older
!$omp parallel do private(ip)
  do ip = 1,wake%n_pan
    wake%panels_p(ip)%p%age = wake%panels_p(ip)%p%age + 1
  enddo
!$omp end parallel do
  call set_first_points(wake, geo, .false.)
  
  
  ! +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  ! Treat flow separations 
  ! HIC SUNT LEONES: all this section is likely to be really outdated
  ! +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  if(sim_param%use_ve) then
    do i_comp = 1 , size( geo%components)! ***** loop #1 over components *****

     if ( k .lt. 1 ) k = 1

     ! flow separation allowed only for surfpan elements -----
      if ( trim( geo%components(i_comp)%comp_el_type ) .eq. 'p' ) then

        n_elem = size( geo%components(i_comp)%el )

        do i_elem = 1 , n_elem     ! ***** loop #2 over elements   *****

          select type( el => geo%components(i_comp)%el(i_elem) ) 
          type is (t_surfpan)

          ! flow separation
          if ( el % al_free .gt. 0.0_wp ) then 
            pos_p = el%cen + el%nor * el%h_bl + & 
                       el % surf_vel * sim_param%dt

            if(all(pos_p .ge. wake%part_box_min) .and. &
               all(pos_p .le. wake%part_box_max)) then
              !Add the particle
              do ip = k, size(wake%wake_parts)

                if (wake%wake_parts(ip)%free) then
                  
                  wake%wake_parts(ip)%free = .false.
                  k = ip+1
                  wake%n_prt = wake%n_prt+1
                  wake%wake_parts(ip)%mag = norm2(el%free_vort)
                  if(wake%wake_parts(ip)%mag .gt. 1.0e-13_wp) then
                    wake%wake_parts(ip)%dir = el%free_vort/wake%wake_parts(ip)%mag
                  else
                    wake%wake_parts(ip)%dir = el%free_vort
                  endif
                  !wake%wake_parts(ip)%cen = el%cen + el%nor * el%h_bl + & 
                  !       el % surf_vel * sim_param%dt
                  wake%wake_parts(ip)%cen = pos_p
                  wake%wake_parts(ip)%vel = el % surf_vel
                  exit 
                endif
              enddo
              if (ip .gt. wake%nmax_prt) then
                write(msg,'(A,I0,A)') 'Exceeding the maximum number of ', &
                  wake%nmax_prt, ' wake particles introduced. Stopping. Consider &
                  &restarting with a higher number of maximum wake particles'
              call error(this_sub_name, this_mod_name, trim(msg))
              endif
            endif !particle in box
          end if !generate the particle
          end select!select panels
        end do ! ***** loop #2 over elements   *****
      end if !if is a 3dp
    end do ! ***** loop #1 over components *****
  endif !calculate the viscous particles detachment


  !Reset the counters since I could have freed some panels and lines
  wake%i_start_point = 1
  wake%i_start_linvort = 1
  wake%i_start_pan = 1

end subroutine complete_wake

!----------------------------------------------------------------------

!> Set the geometry of the first two rows of points of the panel wake, 
!! which are rigid with respect to the solid body
subroutine set_first_points(wake, geo, suppress_first)
 type(t_wake), intent(inout), target :: wake
 type(t_geo), intent(in) :: geo
 logical, intent(in) :: suppress_first
 
 integer :: ip, ipp
 real(wp) :: dist(3), vel_te(3)
 real(wp) :: point(3), vel(3)
 integer :: points_id(4), id, p1, p2, v_ids(2), p_ids(4)
 integer, allocatable :: new_ids(:), old_ids(:)
 integer, allocatable :: te_ids(:), prev_ids(:), pan_ids(:)
 character(len=*), parameter :: this_sub_name = 'set_first_points'

  !first row  of new points comes from geometry
  wake%w_start_points = 0.5_wp * (geo%points(:,wake%pan_gen_points(1,:)) + &
                                  geo%points(:,wake%pan_gen_points(2,:)))
  
  allocate(new_ids(wake%n_pan_points))
  allocate(old_ids(wake%n_pan_points))
  old_ids = wake%fix_upd_pan_points 
  !could get away without this if fix_upd_pan updated after adding panels,
  !but is clearer this way
  if(.not. suppress_first) then
    !save the last row of ids
    allocate(prev_ids(wake%n_pan_stripes))
    do ip=1,wake%n_pan_stripes
      prev_ids(ip) = wake%trailing_panels_p(ip)%p%id
    enddo
  endif

  !1)==== add the old fixed points to the list of the free points
  call add_to_list(wake%free_upd_pan_points, wake%fix_upd_pan_points)



  do ip=1,wake%n_pan_points
    !2)==== update the position of the fixed points
    dist = matmul(geo%refs(wake%pan_gen_ref(ip))%R_g,wake%pan_gen_dir(:,ip))
    call calc_node_vel( wake%w_start_points(:,ip), &
            geo%refs(wake%pan_gen_ref(ip))%G_g, &
            geo%refs(wake%pan_gen_ref(ip))%f_g, &
            vel_te )
    if ( norm2(sim_param%u_inf-vel_te) .gt. sim_param%min_vel_at_te ) then
      vel = norm2(sim_param%u_inf-vel_te)
      point = wake%w_start_points(:,ip) + dist*sim_param%first_panel_scaling &
               * vel*sim_param%dt / norm2(dist)
    else
      vel = sim_param%min_vel_at_te
      point = wake%w_start_points(:,ip) + dist*sim_param%first_panel_scaling &
                * vel*sim_param%dt / norm2(dist)
    end if
    wake%pan_points(:,old_ids(ip)) = point
    wake%pan_points_vel(:,old_ids(ip)) = vel*(/0.0_wp, 0.0_wp, 0.0_wp/)


    !3)==== add all the generating points to the panels points list
    call add_point(wake, wake%w_start_points(:,ip), &
                   vel*(/0.0_wp, 0.0_wp, 0.0_wp/), new_ids(ip))
    ! add the new id to the fixed points ids
    wake%fix_upd_pan_points(ip) = new_ids(ip)
  enddo
  if(.not.suppress_first .and. sim_param%use_lesep)   &
     call generate_le_separation(wake, geo)

  !4)==== compute the geometrical quantities for all the panels
!$omp parallel do private(ip, points_id, p_ids, v_ids)
  do ip=1,wake%n_pan
    points_id = wake%panels_p(ip)%p%points_id
    call wake%panels_p(ip)%p%calc_geo_data(wake%pan_points(:,points_id))
    !if the age is not enough to convert, and if the panel has some
    !line vortices attached, update their position
    if(wake%panels_p(ip)%p%age .le. wake%nmax_pan .and. &
       any(wake%panels_p(ip)%p%line_vort_id .ne. 0)) then
      p_ids = wake%panels_p(ip)%p%points_id
      v_ids = wake%panels_p(ip)%p%line_vort_id
      if(v_ids(1) .ne. 0) then
        call wake%line_vorts(v_ids(1))%calc_geo_data( &
                                            wake%pan_points(:,p_ids(1:2)))
        wake%line_vorts(v_ids(1))%ver_vel = wake%pan_points_vel(:,p_ids(1:2))
      endif
      if(v_ids(2) .ne. 0) then
        call wake%line_vorts(v_ids(2))%calc_geo_data( &
                                            wake%pan_points(:,p_ids(3:4)))
        wake%line_vorts(v_ids(2))%ver_vel = wake%pan_points_vel(:,p_ids(3:4))
      endif
    endif
  enddo
!$omp end parallel do


  !save all the panels ids that are not t.e.
  allocate(pan_ids(wake%n_pan))
  ipp = 1
  do ip=1,size(wake%panels_p)
    if(.not. wake%panels_p(ip)%p%free) then
      pan_ids(ipp) = wake%panels_p(ip)%p%id
      ipp = ipp+1
    endif
  enddo


 
  !5)==== create a new set of panels
  !allocate(te_ids(wake%n_pan_stripes))
  allocate(te_ids(0:wake%n_pan_stripes))
  te_ids(0) = 0 !to index the neighbours correctly
  do ip=1,wake%n_pan_stripes
    p1 = wake%i_start_points(1,ip)
    p2 = wake%i_start_points(2,ip)
    points_id(1) = new_ids(p1)
    points_id(2) = new_ids(p2)
    points_id(3) = old_ids(p2)
    points_id(4) = old_ids(p1)
    
    call add_panel(wake, points_id, id)
    ! wake%trailing_panels_p(ip)%p => wake%panels(id)
    te_ids(ip) = id
    wake%panels(id)%moving = geo%refs(wake%pan_gen_ref(ip))%moving

  enddo
  if(.not.suppress_first .and. sim_param%use_lesep)   &
     call generate_le_panels(wake, geo, pan_ids)

  !6)==== recreate the trailing panels pointer vector (could be broken 
  ! when expanding the panel vector during add phase)
  !add the neighbours and previous panels
  do ip=1,wake%n_pan_stripes
    wake%trailing_panels_p(ip)%p => wake%panels(te_ids(ip))
    wake%panels(te_ids(ip))%neigh_id(1) = te_ids(wake%pan_neigh(1,ip)) *  &
                                          wake%pan_neigh_o(1,ip)
    wake%panels(te_ids(ip))%neigh_id(2) = te_ids(wake%pan_neigh(2,ip)) * &
                                          wake%pan_neigh_o(2,ip)
  enddo

  if (sim_param%join_te) call join_first_panels(wake, new_ids, old_ids, &
                    te_ids, sim_param%join_te_factor)
                    
  if(.not.suppress_first .and. sim_param%use_lesep) call join_le_te(wake)

  if(.not. suppress_first) then
    !add the previous panels 
    do ip=1,wake%n_pan_stripes
      wake%panels(prev_ids(ip))%prev_id = wake%trailing_panels_p(ip)%p%id
      !set the first panels the previous intensity, just in conformity with the old stuff TODO change!!
      !wake%trailing_panels_p(ip)%p%mag = wake%panels(prev_ids(ip))%mag
    enddo
    deallocate(prev_ids)
  endif

  call convert_panels(wake, pan_ids)
  call purge_free(wake%free_upd_pan_points, wake%free_pan_points)

  deallocate(wake%pan_p)
  allocate(wake%pan_p(wake%n_pan))

  
  do ip=1,wake%n_pan_stripes
    wake%pan_p(ip)%p => wake%panels(te_ids(ip))
  enddo
  ipp = 1
  do ip = 1,size(pan_ids)
    if(.not.wake%panels(pan_ids(ip))%free) then
      wake%pan_p(wake%n_pan_stripes+ipp)%p => wake%panels(pan_ids(ip))
      ipp = ipp + 1
    endif
  enddo
  !do ip=wake%n_pan_stripes+1,wake%n_pan
  !  wake%pan_p(ip)%p => wake%panels(pan_ids(ip-wake%n_pan_stripes))
  !enddo

  !7)==== compute the geometrical quantities for the newly added panels
!$omp parallel do private(ip, points_id)
  do ip=1,wake%n_pan_stripes
    points_id = wake%trailing_panels_p(ip)%p%points_id
    call wake%trailing_panels_p(ip)%p%calc_geo_data(wake%pan_points(:,points_id))
  enddo
!$omp end parallel do


  deallocate(new_ids, old_ids, te_ids)

end subroutine set_first_points

!----------------------------------------------------------------------

subroutine convert_panels(wake, pan_ids)
 type(t_wake), intent(inout), target :: wake
 integer, intent(in) :: pan_ids(:)

 integer :: ipw, ip, p_ids(4), neigh, s, k, id, vid
 real(wp) :: dir(3), ave, partvec(3), pos_p(3)
 character(len=*), parameter :: this_sub_name='convert_panels'
  
  k=1
  do ipw = 1,size(pan_ids)!wake%n_pan
    if(wake%panels(pan_ids(ipw))%age .gt. wake%nmax_pan) then
      partvec = 0.0_wp
      p_ids = wake%panels(pan_ids(ipw))%points_id

      !Left side
      dir = wake%pan_points(:,p_ids(1))-wake%pan_points(:,p_ids(4))
      if(wake%panels(pan_ids(ipw))%neigh_id(1) .ne. 0) then
        neigh = abs(wake%panels(pan_ids(ipw))%neigh_id(1))
        s = sign(1,wake%panels(pan_ids(ipw))%neigh_id(1))
        ave = (wake%panels(pan_ids(ipw))%mag - real(s,wp)*wake%panels(neigh)%mag) &
              /2.0_wp
      else
        ave = wake%panels(pan_ids(ipw))%mag
      endif
      partvec = partvec + dir*ave

      !Right side
      dir = wake%pan_points(:,p_ids(3))-wake%pan_points(:,p_ids(2))
      if(wake%panels(pan_ids(ipw))%neigh_id(2) .ne. 0) then
        neigh = abs(wake%panels(pan_ids(ipw))%neigh_id(2))
        s = sign(1,wake%panels(pan_ids(ipw))%neigh_id(2))
        ave = (wake%panels(pan_ids(ipw))%mag - real(s,wp)*wake%panels(neigh)%mag) &
              /2.0_wp
      else
        ave = wake%panels(pan_ids(ipw))%mag
      endif
      partvec = partvec + dir*ave

      !End side
      dir = wake%pan_points(:,p_ids(4))-wake%pan_points(:,p_ids(3))
      !ave = wake%panels(pan_ids(ipw))%mag - wake%panels(pan_ids(ipw))%last_mag
      ave = wake%panels(pan_ids(ipw))%mag
      if(wake%panels(pan_ids(ipw))%line_vort_id(2) .ne. 0) then
        ave = ave - wake%line_vorts(wake%panels(pan_ids(ipw))%line_vort_id(2))%mag
      endif
      partvec = partvec + dir*ave
      neigh = wake%panels(pan_ids(ipw))%prev_id
      !if(neigh.gt.0) wake%panels(neigh)%last_mag = wake%panels(pan_ids(ipw))%mag
      !check if I am the last panel
      if(wake%panels(pan_ids(ipw))%line_vort_id(1) .eq. 0) then
        !I should not be the last panel, pass a vortex to the next
        !== attach an end vortex
        !check if the panel has already a vortex attached
        if(wake%panels(pan_ids(ipw))%line_vort_id(2) .ne. 0) then
          !gather the already present vortex, to change magnitude and 
          !geometrical data
          id = wake%panels(pan_ids(ipw))%line_vort_id(2)
          wake%line_vorts(id)%link_id = neigh
        else
          !create a new one
          call add_line(wake, 'r',neigh, id)
        endif
        !wake%line_vorts(id)%mag = wake%panels(neigh)%last_mag
        wake%line_vorts(id)%mag = wake%panels(pan_ids(ipw))%mag
        call wake%line_vorts(id)%calc_geo_data(wake%pan_points(:,p_ids(1:2)))
        wake%line_vorts(id)%ver_vel = wake%pan_points_vel(:,p_ids(1:2))
        !attach it to the previous panel
        wake%panels(neigh)%line_vort_id(2) = id
      else
        !I am the last panel of this stripe: account also for the first
        !vortex, then cancel both first and last vortex
        !First side
        dir = wake%pan_points(:,p_ids(2))-wake%pan_points(:,p_ids(1))
        vid = wake%panels(pan_ids(ipw))%line_vort_id(1)
        ave = wake%panels(pan_ids(ipw))%mag - wake%line_vorts(vid)%mag
        partvec = partvec + dir*ave
        !eliminate the vortices
        call remove_line(wake, wake%line_vorts(vid))
        vid = wake%panels(pan_ids(ipw))%line_vort_id(2)
        call remove_line(wake, wake%line_vorts(vid))
      endif
      

      !== Calculate the center
      pos_p = (sum(wake%pan_points(:,p_ids),2))/4.0_wp

      !== Add the particle (if it is in the box)
      if(all(pos_p .ge. wake%part_box_min) .and. &
         all(pos_p .le. wake%part_box_max)) then
        do ip = k, size(wake%wake_parts)
          if (wake%wake_parts(ip)%free) then
            
            wake%wake_parts(ip)%free = .false.
            k = ip+1
            wake%n_prt = wake%n_prt+1
            wake%wake_parts(ip)%mag = norm2(partvec)
            if(wake%wake_parts(ip)%mag .gt. 1.0e-13_wp) then
              wake%wake_parts(ip)%dir = partvec/wake%wake_parts(ip)%mag
            else
              wake%wake_parts(ip)%dir = partvec
            endif
            wake%wake_parts(ip)%cen = pos_p

            wake%wake_parts(ip)%vel = 0.5_wp * &
                             ( wake%pan_points_vel(:,p_ids(1)) + &
                               wake%pan_points_vel(:,p_ids(2)) )
                               !FIX THIS: add the contribution of
                               !all the 4 points
            exit
          endif
        enddo
        if (ip .gt. wake%nmax_prt) then
          write(msg,'(A,I0,A)') 'Exceeding the maximum number of ', &
            wake%nmax_prt, ' wake particles introduced. Stopping. Consider &
            &restarting with a higher number of maximum wake particles'
        call error(this_sub_name, this_mod_name, trim(msg))
        endif !max number of particles
      endif !inside the box

      !mark the panel as free
      wake%panels(pan_ids(ipw))%free = .true.

    endif !too old panel
  enddo !panels

  !now remove the free panels (if done before the neighbours will be lost)
  do ipw = 1,size(pan_ids)!wake%n_pan
    if(wake%panels(pan_ids(ipw))%free) then
      p_ids = wake%panels(pan_ids(ipw))%points_id
      call remove_panel(wake, wake%panels(pan_ids(ipw)))
      call remove_point(wake, p_ids(3))
      call remove_point(wake, p_ids(4))
    endif
  enddo

end subroutine convert_panels

!----------------------------------------------------------------------

subroutine compute_vel_from_all(elems, wake, pos, vel)
 type(t_pot_elem_p), intent(in) :: elems(:)
 type(t_wake), intent(in) :: wake
 real(wp), intent(in) :: pos(3)
 real(wp), intent(out) :: vel(3)

 integer :: ie
 real(wp) :: v(3)
  
  vel = 0.0_wp

  !calculate the influence of the solid bodies
  do ie=1,size(elems)
    call elems(ie)%p%compute_vel(pos, sim_param%u_inf, v)
    vel = vel + v/(4*pi)
  enddo

  ! calculate the influence of the wake panels
  do ie=1,size(wake%pan_p)
    call wake%pan_p(ie)%p%compute_vel(pos, sim_param%u_inf, v)
    vel = vel + v/(4*pi)
  enddo

  !calculate the influence of the end vortex
  do ie=1,size(wake%line_vorts_p)
    call wake%line_vorts_p(ie)%p%compute_vel(pos, sim_param%u_inf, v)
    vel = vel+ v/(4*pi)
  enddo

  !calculate the influence of particles
  do ie=1,size(wake%part_p)
    call wake%part_p(ie)%p%compute_vel(pos, sim_param%u_inf, v)
    vel = vel+ v/(4*pi)
  enddo



end subroutine compute_vel_from_all

!----------------------------------------------------------------------

subroutine get_vel_free(this, elems, wake, pos, vel_hcas, vel)
 class(t_free_wake) :: this
 type(t_pot_elem_p), intent(in) :: elems(:)
 type(t_wake), intent(in) :: wake
 real(wp), intent(in) :: pos(3)
 real(wp), intent(in) :: vel_hcas(3)
 real(wp), intent(out) :: vel(3)

  call compute_vel_from_all(elems, wake, pos, vel)
  
  vel = vel + sim_param%u_inf
  if (sim_param%HCAS) vel = vel + vel_hcas
  
end subroutine get_vel_free

!----------------------------------------------------------------------

subroutine get_vel_rigid(this, elems, wake, pos, vel_hcas, vel)
 class(t_rigid_wake) :: this
 type(t_pot_elem_p), intent(in) :: elems(:)
 type(t_wake), intent(in) :: wake
 real(wp), intent(in) :: pos(3)
 real(wp), intent(in) :: vel_hcas(3)
 real(wp), intent(out) :: vel(3)

! vel = sim_param%u_inf
 vel = sim_param%rigid_wake_vel

end subroutine get_vel_rigid

!----------------------------------------------------------------------

function get_vel_hcas() result(vel_hcas)
 real(wp) :: vel_hcas(3)

 real(wp) :: hcas_reltime

  hcas_reltime = (sim_param%time-sim_param%t0)/sim_param%hcas_time
  vel_hcas = sim_param%hcas_vel*max(0.0_wp, (1.0_wp-hcas_reltime)) !linear reduction

end function get_vel_hcas

!----------------------------------------------------------------------

subroutine join_first_panels(wake, id_p1, id_p2, id_pan, te_fact)
 type(t_wake), intent(inout) :: wake
 integer, intent(in)         :: id_p1(:), id_p2(:), id_pan(:)
 real(wp)    , intent(in)    :: te_fact

 real(wp) :: lmin
 integer  :: i, j, iw, ir , i_case
 real(wp) :: sp1(3), sp2(3), sp1_1(3), sp2_1(3), l1, l2, tol, pos_p(3)

!integer :: n_joined_te

!TODO: consider removing the points, and not putting them together

  do i = 1,size(wake%pan_i_ends)
    iw = wake%pan_i_ends(i)
    sp1 = wake%w_start_points(:,wake%i_start_points(1,iw))
    sp2 = wake%w_start_points(:,wake%i_start_points(2,iw))
    l1 = norm2(sp1-sp2)
    do j = i+1,size(wake%pan_i_ends)
      ir = wake%pan_i_ends(j)
      sp1_1 = wake%w_start_points(:,wake%i_start_points(1,ir))
      sp2_1 = wake%w_start_points(:,wake%i_start_points(2,ir))
      l2 = norm2(sp1_1-sp2_1)
      tol = te_fact*min(l1,l2)
      
      !> check which is the pair of nodes to be joined, very rude approach
      i_case = 1
      lmin = norm2(sp1_1-sp1)
      if ( norm2(sp2_1-sp1) .lt. lmin ) then
        lmin = norm2(sp2_1-sp1) ; i_case = 2
      end if 
      if ( norm2(sp1_1-sp2) .lt. lmin ) then
        lmin = norm2(sp1_1-sp2) ; i_case = 3
      end if 
      if ( norm2(sp2_1-sp2) .lt. lmin ) then
        lmin = norm2(sp2_1-sp2) ; i_case = 4
      end if 
      
      select case (i_case)
       case(1)
        if( norm2(sp1-sp1_1).lt.tol) then
 
          pos_p = (sp1+sp1_1)/2.0_wp
          !wake%pan_w_points(:,wake%i_start_points(1,iw),1) = pos_p
          !wake%pan_w_points(:,wake%i_start_points(1,ir),1) = pos_p
          wake%pan_points(:,id_p1(wake%i_start_points(1,iw))) = pos_p
          wake%pan_points(:,id_p1(wake%i_start_points(1,ir))) = pos_p
          !pos_p = (wake%pan_w_points(:,wake%i_start_points(1,iw),2) + &
          !         wake%pan_w_points(:,wake%i_start_points(1,ir),2))/2.0_wp
          !wake%pan_w_points(:,wake%i_start_points(1,iw),2) = pos_p
          !wake%pan_w_points(:,wake%i_start_points(1,ir),2) = pos_p
          pos_p = (wake%pan_points(:,id_p2(wake%i_start_points(1,iw)))+ &
                   wake%pan_points(:,id_p2(wake%i_start_points(1,ir))))/2.0_wp
          wake%pan_points(:,id_p2(wake%i_start_points(1,iw))) = pos_p
          wake%pan_points(:,id_p2(wake%i_start_points(1,ir))) = pos_p
  
          !wake%joined_tes(1,i,1) = ir
          !wake%joined_tes(1,j,1) = iw
          wake%panels(id_pan(iw))%neigh_id(1) = id_pan(ir)
          wake%panels(id_pan(ir))%neigh_id(1) = id_pan(iw)



        end if
       case(2)
        if( norm2(sp1-sp2_1).lt.tol) then 

          pos_p = (sp1+sp2_1)/2.0_wp
          !wake%pan_w_points(:,wake%i_start_points(1,iw),1) = pos_p
          !wake%pan_w_points(:,wake%i_start_points(2,ir),1) = pos_p
          wake%pan_points(:,id_p1(wake%i_start_points(1,iw))) = pos_p
          wake%pan_points(:,id_p1(wake%i_start_points(2,ir))) = pos_p
          !pos_p = (wake%pan_w_points(:,wake%i_start_points(1,iw),2) + &
          !         wake%pan_w_points(:,wake%i_start_points(2,ir),2))/2.0_wp
          !wake%pan_w_points(:,wake%i_start_points(1,iw),2) = pos_p
          !wake%pan_w_points(:,wake%i_start_points(2,ir),2) = pos_p
          pos_p = (wake%pan_points(:,id_p2(wake%i_start_points(1,iw)))+ &
                   wake%pan_points(:,id_p2(wake%i_start_points(2,ir))))/2.0_wp
          wake%pan_points(:,id_p2(wake%i_start_points(1,iw))) = pos_p
          wake%pan_points(:,id_p2(wake%i_start_points(2,ir))) = pos_p
  
          !wake%joined_tes(1,i,1) = ir
          !wake%joined_tes(2,j,1) = iw
          wake%panels(id_pan(iw))%neigh_id(1) = id_pan(ir)
          wake%panels(id_pan(ir))%neigh_id(2) = id_pan(iw)

        end if
       case(3)
        if( norm2(sp2-sp1_1).lt.tol) then 

          pos_p = (sp2+sp1_1)/2.0_wp
          !wake%pan_w_points(:,wake%i_start_points(2,iw),1) = pos_p
          !wake%pan_w_points(:,wake%i_start_points(1,ir),1) = pos_p
          wake%pan_points(:,id_p1(wake%i_start_points(2,iw))) = pos_p
          wake%pan_points(:,id_p1(wake%i_start_points(1,ir))) = pos_p
          !pos_p = (wake%pan_w_points(:,wake%i_start_points(2,iw),2) + &
          !         wake%pan_w_points(:,wake%i_start_points(1,ir),2))/2.0_wp
          !wake%pan_w_points(:,wake%i_start_points(2,iw),2) = pos_p
          !wake%pan_w_points(:,wake%i_start_points(1,ir),2) = pos_p
          pos_p = (wake%pan_points(:,id_p2(wake%i_start_points(2,iw)))+ &
                   wake%pan_points(:,id_p2(wake%i_start_points(1,ir))))/2.0_wp
          wake%pan_points(:,id_p2(wake%i_start_points(2,iw))) = pos_p
          wake%pan_points(:,id_p2(wake%i_start_points(1,ir))) = pos_p
  
          !wake%joined_tes(2,i,1) = ir
          !wake%joined_tes(1,j,1) = iw
          wake%panels(id_pan(iw))%neigh_id(2) = id_pan(ir)
          wake%panels(id_pan(ir))%neigh_id(1) = id_pan(iw)

        end if
       case(4)
        if( norm2(sp2-sp2_1).lt.tol) then 

          pos_p = (sp2+sp2_1)/2.0_wp
          !wake%pan_w_points(:,wake%i_start_points(2,iw),1) = pos_p
          !wake%pan_w_points(:,wake%i_start_points(2,ir),1) = pos_p
          wake%pan_points(:,id_p1(wake%i_start_points(2,iw))) = pos_p
          wake%pan_points(:,id_p1(wake%i_start_points(2,ir))) = pos_p
          !pos_p = (wake%pan_w_points(:,wake%i_start_points(2,iw),2) + &
          !         wake%pan_w_points(:,wake%i_start_points(2,ir),2))/2.0_wp
          !wake%pan_w_points(:,wake%i_start_points(2,iw),2) = pos_p
          !wake%pan_w_points(:,wake%i_start_points(2,ir),2) = pos_p
          pos_p = (wake%pan_points(:,id_p2(wake%i_start_points(2,iw)))+ &
                   wake%pan_points(:,id_p2(wake%i_start_points(2,ir))))/2.0_wp
          wake%pan_points(:,id_p2(wake%i_start_points(2,iw))) = pos_p
          wake%pan_points(:,id_p2(wake%i_start_points(2,ir))) = pos_p
  
          !wake%joined_tes(2,i,1) = ir
          !wake%joined_tes(2,j,1) = iw
          wake%panels(id_pan(iw))%neigh_id(2) = id_pan(ir)
          wake%panels(id_pan(ir))%neigh_id(2) = id_pan(iw)

        end if
      end select
    enddo
  enddo

end subroutine join_first_panels

!----------------------------------------------------------------------
!! DISCONTINUED: from old wake
!!function get_joined_intensity(wake, iw, side) result(ave)
!! type(t_wake), intent(in) :: wake
!! integer, intent(in)      :: iw
!! integer, intent(in)      :: side
!! real(wp)                 :: ave
!!
!! integer :: iend, ineigh
!! real(wp) :: orient
!!
!!  !this is the clean call, but gfortran...
!!  !iend = findloc(wake%pan_i_ends,iw,1)
!!  do iend = 1,size(wake%pan_i_ends)
!!    if(wake%pan_i_ends(iend) .eq. iw) exit
!!  enddo
!!
!!
!!  ineigh = wake%joined_tes(side,iend,wake%nmax_pan+1)
!!  if (ineigh .ne. 0) then
!!    !check orientation
!!    if(sum(wake%wake_panels(iw,1)%nor * wake%wake_panels(ineigh,1)%nor) &
!!       .ge. 0.0_wp) then 
!!      orient = 1.0_wp
!!    else
!!      orient = -1.0_wp
!!    endif
!!    ave = wake%wake_panels(iw,wake%pan_wake_len)%mag - &
!!          orient * wake%wake_panels(ineigh,wake%pan_wake_len)%mag
!!    ave = ave/2.0_wp
!!  else
!!    ave = wake%wake_panels(iw,wake%pan_wake_len)%mag
!!  endif
!!
!!end function get_joined_intensity

!----------------------------------------------------------------------

subroutine avoid_collision(elems, wake, part, vel_in, vel_out)
 type(t_pot_elem_p), intent(in) :: elems(:)
 type(t_wake), intent(inout) :: wake
 type(t_vortpart), intent(inout) :: part
 real(wp), intent(in)  :: vel_in(3)
 real(wp), intent(out) :: vel_out(3)

 real(wp) :: vel(3)

 integer :: ie
 real(wp) :: dist1(3), dist2(3), n(3)
 real(wp) :: pos1(3), pos2(3), relvel(3), newvel(3), nveldiff
 real(wp) :: distn, dist1_nor, dist1_tan, dist2_nor, dist2_tan
 real(wp) :: normvel, normvel_corr, tanvel(3), dt_part, tanvel2
 real(wp) :: check_radius, rad_mult, elrad_mult, r2d2, elrad, tol, blthick
 
  !Multiplication factor for the check radius
  rad_mult = 1000.0_wp
  !rad_mult = 2.0_wp
 
  !Multiplication factor for the element radius
  elrad_mult = 2.0_wp

  ! Thickness of the "surface blocks" 
  ! ( now, HARDCODED. TODO: read as an input: same order of dimension of the blob radius )
  !blthick = 0.05_wp
  blthick = sim_param%VortexRad
 
  !tolerance for the minimum wall distance 
  ! ( now, HARDCODED. TODO: read as an input: same order of dimension of the blob radius )
  tol = 0.025_wp

  r2d2 = sqrt(2.0_wp)/2.0_wp
  
  !starting position
  pos1 = part%cen
  
  vel = vel_in

  !Cycle on all the elements
  do ie=1,size(elems)

    select type( elem => elems(ie)%p )

     class is (t_surfpan) 
      !Get the position of the particle with respect to the element
      dist1 = pos1-(elem%cen + blthick*elem%nor )
      elrad = maxval(elem%edge_len)*r2d2
      check_radius = sim_param%dt*sim_param%u_ref*rad_mult + elrad
      distn = norm2(dist1)

      !if it is in the check radius perform calculations
      if ((distn .lt. check_radius) ) then

        !use the relative velocity to take into account also the element 
        !movement
        relvel = vel - elem%ub
        n = elem%nor
        dist1_nor = sum(dist1 * n) 
        dist1_tan = norm2(dist1-(n*dist1_nor))
        normvel = sum(relvel*n) 
        
        !If it is on the opposite side of the element, or it is moving away, 
        !do not perform any modification
!       if (dist1_nor .lt. 0.0_wp .or. normvel.ge.0.0_wp) cycle
        if (dist1_nor .lt. -blthick .or. normvel.ge.0.0_wp) cycle

        !TEMPORARY CASE: we are inside the boundary layer, the particle somehow
        !should be absorbed if near an element, however not now, just limit ourselves
        !to keep it outside the surface
        if (dist1_nor .ge. -blthick .and. dist1_nor .le. 0.0_wp) then
          dist1 = pos1-(elem%cen)
          dist1_nor = sum(dist1 * n) 
          dist1_tan = norm2(dist1-(n*dist1_nor))
          !make sure not to go back in time
          dt_part = max(-dist1_nor/normvel,0.0_wp) 
          if(dt_part .le. sim_param%dt) then
            
            !Get the position at the time in which the particle hits the 
            !surface plane
            pos2  = part%cen+relvel*dt_part
            dist2 = pos2 - ( elem%cen )
            dist2_nor = sum(dist2 * n)
            dist2_tan = norm2(dist2-(n*dist2_nor))
            
            !If when the particle hits the surface plane it is within the 
            !considered element radius, keep on correcting (otherwise it is not
            !passing from the considered element)
            !if (dist2_tan .lt. elrad_mult*elrad) then
            if (dist2_tan .lt. elrad) then !since it is closer to surface, need
                                           !a smaller radius
              !correct the normal velocity to avoid penetration
!             normvel_corr = -dist1_nor*(1-tol)/sim_param%dt
              normvel_corr = -dist1_nor*(1.0_wp-0.0_wp)/sim_param%dt
               
              ! should be 
              ! vel = relvel + (normvel_corr-normvel)*n + elem%ub
              ! but simplifying
              newvel = vel + (normvel_corr-normvel)*n
              !already without the element motion

              !fix the tangential velocity to keep the magnitude constant
              normvel_corr = sum(newvel*n)
              normvel  = sum(vel*n)
              tanvel   = vel - normvel*n
              tanvel2  = sum(tanvel**2)
              nveldiff = normvel**2-normvel_corr**2+tanvel2
              if(tanvel2.gt.0.0_wp .and. normvel_corr*normvel.ge.0.0_wp .and. &
                                                     nveldiff.ge.0.0_wp) then
                tanvel = tanvel * (sqrt(nveldiff)/sqrt(tanvel2) )
              endif
              !reconstruct the velocity 
              vel = tanvel + normvel_corr*n
            endif
          endif
          cycle
        endif

        
        !get the time at which the particle hits the surface
        !make sure not to go back in time
        dt_part = max(-dist1_nor/normvel,0.0_wp) 
        !if it is lower than the timestep (i.e. the particles hits the surface 
        !within next step) start the correction
        if(dt_part .le. sim_param%dt) then
          
          !Get the position at the time in which the particle hits the 
          !surface plane
          pos2  = part%cen+relvel*dt_part
          dist2 = pos2 - ( elem%cen + blthick*elem%nor )
          dist2_nor = sum(dist2 * n)
          dist2_tan = norm2(dist2-(n*dist2_nor))
          
          !If when the particle hits the surface plane it is within the 
          !considered element radius, keep on correcting (otherwise it is not
          !passing from the considered element)
          if (dist2_tan .lt. elrad_mult*elrad) then
            
            !correct the normal velocity to avoid penetration
!           normvel_corr = -dist1_nor*(1-tol)/sim_param%dt
            normvel_corr = -dist1_nor*(1.0_wp-0.0_wp)/sim_param%dt
             
            ! should be 
            ! vel = relvel + (normvel_corr-normvel)*n + elem%ub
            ! but simplifying
            newvel = vel + (normvel_corr-normvel)*n
            !already without the element motion

            !fix the tangential velocity to keep the magnitude constant
            normvel_corr = sum(newvel*n)
            normvel  = sum(vel*n)
            tanvel   = vel - normvel*n
            tanvel2  = sum(tanvel**2)
            nveldiff = normvel**2-normvel_corr**2+tanvel2
            if(tanvel2.gt.0.0_wp .and. normvel_corr*normvel.ge.0.0_wp .and. &
                                                   nveldiff.ge.0.0_wp) then
              tanvel = tanvel * (sqrt(nveldiff)/sqrt(tanvel2) )
            endif
            !reconstruct the velocity 
            vel = tanvel + normvel_corr*n
          endif
        endif

      endif
   
    class is ( t_vortlatt )

    class is ( t_liftlin ) 

    class default

   end select

  enddo

  vel_out = vel

end subroutine avoid_collision

subroutine avoid_collision_2(elems, wake, part, vel_in, vel_out)
 type(t_pot_elem_p), intent(in) :: elems(:)
 type(t_wake), intent(inout) :: wake
 type(t_vortpart), intent(inout) :: part
 real(wp), intent(in)  :: vel_in(3)
 real(wp), intent(out) :: vel_out(3)

 real(wp) :: vel(3)

 integer :: ie
 real(wp) :: dist1(3), dist2(3), n(3)
 real(wp) :: pos1(3), pos2(3), relvel(3), newvel(3), nveldiff
 real(wp) :: distn, dist1_nor, dist1_tan, dist2_nor, dist2_tan
 real(wp) :: normvel, normvel_corr, tanvel(3), dt_part, tanvel2
 real(wp) :: check_radius, rad_mult, elrad_mult, r2d2, elrad, tol, blthick
 real(wp) :: dampf
 
  !Multiplication factor for the check radius
  rad_mult = sim_param%pa_rad_mult
  !rad_mult = 2.0_wp
 
  !Multiplication factor for the element radius
  elrad_mult = sim_param%pa_elrad_mult

  ! Thickness of the "surface blocks" 
  ! ( now, HARDCODED. TODO: read as an input: same order of dimension of the blob radius )
  !blthick = 0.05_wp
  blthick = sim_param%VortexRad
 
  !tolerance for the minimum wall distance 
  ! ( now, HARDCODED. TODO: read as an input: same order of dimension of the blob radius )
  tol = 0.025_wp

  r2d2 = sqrt(2.0_wp)/2.0_wp
  
  !starting position
  pos1 = part%cen
  
  vel = vel_in

  !Cycle on all the elements
  do ie=1,size(elems)

    select type( elem => elems(ie)%p )

     class is (t_surfpan) 
      !Get the position of the particle with respect to the element
      dist1 = pos1-(elem%cen)
      elrad = maxval(elem%edge_len)*r2d2
      check_radius = sim_param%dt*sim_param%u_ref*rad_mult + elrad
      distn = norm2(dist1)

      !if it is in the check radius perform calculations
      if ((distn .lt. check_radius) ) then

        !use the relative velocity to take into account also the element 
        !movement
        relvel = vel - elem%ub
        n = elem%nor
        dist1_nor = sum(dist1 * n) 
        dist1_tan = norm2(dist1-(n*dist1_nor))
        normvel = sum(relvel*n) 
        
        !If it is on the opposite side of the element, or it is moving away, 
        !do not perform any modification
!       if (dist1_nor .lt. 0.0_wp .or. normvel.ge.0.0_wp) cycle
        if (dist1_nor .lt. 0.0_wp .or. normvel.ge.0.0_wp) cycle
        
        !get the time at which the particle hits the surface
        !make sure not to go back in time
        dt_part = min(max((dist1_nor)/(-normvel),0.0_wp), sim_param%dt)
        !if it is lower than the timestep (i.e. the particles hits the surface 
        !within next step) start the correction
          
        !Get the position at the time in which the particle hits the 
        !surface plane
        pos2  = part%cen+relvel*dt_part
        dist2 = pos2 - ( elem%cen )
        dist2_nor = sum(dist2 * n)
        if(dist2_nor .le. blthick) then
          dist2_tan = norm2(dist2-(n*dist2_nor))
          
          if (dist2_tan .lt. elrad_mult*elrad) then
            
            !correct the normal velocity to avoid penetration
!           normvel_corr = -dist1_nor*(1-tol)/sim_param%dt
            if (dt_part .lt. sim_param%dt) then
              normvel_corr = -dist1_nor/sim_param%dt
            else
              dampf = (dist2_nor/blthick)
              normvel_corr = normvel + (blthick-dist2_nor)/sim_param%dt * dampf
            endif
             
            ! should be 
            ! vel = relvel + (normvel_corr-normvel)*n + elem%ub
            ! but simplifying
            newvel = vel + (normvel_corr-normvel)*n
            !already without the element motion

            !fix the tangential velocity to keep the magnitude constant
            normvel_corr = sum(newvel*n)
            normvel  = sum(vel*n)
            tanvel   = vel - normvel*n
            tanvel2  = sum(tanvel**2)
            nveldiff = normvel**2-normvel_corr**2+tanvel2
            if(tanvel2.gt.0.0_wp .and. normvel_corr*normvel.ge.0.0_wp .and. &
                                                   nveldiff.ge.0.0_wp) then
              tanvel = tanvel * (sqrt(nveldiff)/sqrt(tanvel2) )
            endif
            !reconstruct the velocity 
            vel = tanvel + normvel_corr*n
          endif
        endif

      endif
   
    class is ( t_vortlatt )

    class is ( t_liftlin ) 

    class default

   end select

  enddo

  vel_out = vel

end subroutine avoid_collision_2

end module mod_wake
