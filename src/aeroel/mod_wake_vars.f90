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
!! Copyright (C) 2018-2019 Davide   Montagnani, 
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
!!          Davide Montagnani       <davide.montagnani@gmail.com>
!!          Matteo Tugnoli                <tugnoli.teo@gmail.com>
!!=========================================================================


!> Module containing the definition of the wake types and some minor 
!! implementations
module mod_wake_vars

use mod_param, only: &
  wp, nl, pi, max_char_len

use mod_sim_param, only: &
  sim_param

use mod_handling, only: &
  error, warning, info, printout, dust_time, t_realtime

use mod_geometry, only: &
  t_geo, t_tedge, calc_geo_data_pan, calc_node_vel

!use mod_aero_elements, only: &
!  c_elem, t_elem_p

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
  t_vortline, t_vortline_p

use mod_vortpart, only: &
  t_vortpart, t_vortpart_p

use mod_octree, only: &
  t_octree, sort_particles, calculate_multipole, apply_multipole, &
  apply_multipole_panels

!$ use omp_lib, only: &
!$   omp_get_thread_num, omp_get_num_threads
!----------------------------------------------------------------------

implicit none

public :: t_wake, add_panel, remove_panel, add_point, remove_point, &
          add_to_list, remove_from_list, purge_free, add_line, remove_line

private

!----------------------------------------------------------------------

!> Type containing the specific information for vortex lattices
!! to be used as wake panels
type, extends(t_vortlatt) :: t_wakepan

  !type(t_wakepan), pointer :: neighs(2)

  integer :: age
  
  integer :: points_id(4)

  real(wp) :: mag_pan

  logical :: free

  integer :: neigh_id(2)

  integer :: prev_id

  integer :: line_vort_id(2)


end type

!> Type containing the specific information for line vortices
!! to be used in wake
type, extends(t_vortline) :: t_wakeline
  
  !> Magnitude of the vortex line, to be self-pointed during creation
  real(wp) :: mag_line

  !> Is it free to be assigned?
  logical :: free

  !> Type of link of the vortex line:
  !! * 'f' front of wake panel
  !! * 'r' rear of wake panel
  !! * 'p' panel
  character :: link_type
  
  !> Id of the element to which is linked
  integer :: link_id


end type
!----------------------------------------------------------------------

type :: t_wakepan_p

  type(t_wakepan), pointer :: p

end type

!---------------------------------------------------------------------

type :: t_pan_sep

 type(t_pot_elem_p), allocatable :: sep_gen_elems(:)

 real(wp), allocatable :: s_fact(:)

 integer, allocatable :: i_sep_points(:,:)

 integer, allocatable :: sep_gen_points(:)

 integer, allocatable :: sep_point_elem(:)

 integer, allocatable :: sep_point_dirs(:,:)

 !integer, allocatable :: sep_gen_dirss(:,:)
 
 real(wp), allocatable :: sep_gen_dir(:,:)

 integer, allocatable :: pts_deployed(:)

 integer, allocatable :: pan_deployed(:)

 logical, allocatable :: pts_to_gen(:)

 logical, allocatable :: pan_to_gen(:)

 integer, allocatable :: pan_neigh(:,:)

 integer, allocatable :: pan_neigh_o(:,:)

 integer, allocatable :: le_lin_vort(:)

 integer, allocatable :: gen_pts_id(:,:)

 ! first the l.e. id to be joined to the t.e., second the t.e. stripe to be joined
 integer, allocatable :: joining_pans(:,:)

 ! first the point of the l.e. to be joined, second the t.e. one
 integer, allocatable :: joining_points(:,:)

end type

!----------------------------------------------------------------------

!> Type containing wake panels information
type :: t_wake

 !> Dynamically expandible vortex lines to attach here and there
 type(t_wakeline), allocatable :: line_vorts(:)

 !> Number of vortex lines
 integer :: n_line_vorts

 !> Actual starting position for line vortex addressing
 integer :: i_start_linvort

 !> Pointer to the actual free line vortices
 type(t_vortline_p), allocatable :: line_vorts_p(:)
 
 !> Panels separation (from l.e.)
 type(t_pan_sep) :: pan_sep

 !> Points of the panels
 real(wp), allocatable :: pan_points(:,:)

 !> Velocity of the vertices of the panels
 real(wp), allocatable :: pan_points_vel(:,:)

 !> Is the corresponding point free?
 logical, allocatable  :: free_pan_points(:)

 !> List of free-evolving panels points
 integer, allocatable :: free_upd_pan_points(:)

 !> List of fixed-evolving panels points
 integer, allocatable :: fix_upd_pan_points(:)
  
 !> Index of the first possible free point
 integer :: i_start_point

 !> Number of panels points
 integer :: n_points

 !> Panels wake
 type(t_wakepan), allocatable :: panels(:)
 
 !> Number of panels
 integer :: n_pan

 !> Index of the first possible free panel 
 integer :: i_start_pan

 !> Vector of pointers to the panels
 type(t_wakepan_p), allocatable :: panels_p(:)

 !> Vector of pointers to the trailing edge panels
 type(t_wakepan_p), allocatable :: trailing_panels_p(:)

 !> Number of maximum streamwise panels
 integer :: nmax_pan !=keep!

 !> Number of wake stripes ("spanwise" panels)
 integer :: n_pan_stripes !=keep!

 !> Number of wake points in the "spanwise" direction
 integer :: n_pan_points  !=keep!

 !> Pointer and index of the 2 generating elements of the panel wake
 !! (2 x n_pan_stripes)
 type(t_pot_elem_p), allocatable :: pan_gen_elems(:,:)
 integer, allocatable :: pan_gen_elems_id(:,:)

 !> Index of the 2 generating points of each wake point
 !! (2 x n_pan_points)
 integer, allocatable :: pan_gen_points(:,:)

 !> Direction of the wake at the trailing edge
 !! (3xn_pan_points)
 real(wp), allocatable :: pan_gen_dir(:,:)

 !> Reference frame of the generating points (id)
 !! (n_pan_points)
 integer, allocatable :: pan_gen_ref(:)

  !> Individual scaling of the firs element of the wake
 real(wp), allocatable :: pan_gen_scaling(:)

 !> Panels neighbours in wake numbering
 integer, allocatable :: pan_neigh(:,:)

 !> Relative orientation of neighbours
 integer, allocatable :: pan_neigh_o(:,:)

 !> Index in the stripes of end elements in panel wake
 integer, allocatable :: pan_i_ends(:) !=keep!

 !> Wake starting points: calculated from the 2 (or 1) starting points of the
 !! geometry possibly moved
 real(wp), allocatable :: w_start_points(:,:)

 !> Index of the 2 wake starting points for each wake stripe
 !! (2 x n_pan_stripes)
 integer, allocatable :: i_start_points(:,:)

 !> pointer to the wake elements to be passed to the linsys
 !! solver
 type(t_pot_elem_p), allocatable :: pan_p(:)

 !> Maximum number of particles
 integer :: nmax_prt

 !> Actual number of particles
 integer :: n_prt

 !> Wake particles
 type(t_vortpart), allocatable :: wake_parts(:)

 !> Magnitude of particles vorticity
 real(wp), allocatable :: prt_ivort(:)

 !> Rate of change of the particles vorticity
 real(wp), allocatable :: prt_vortevol(:,:)

 !> Wake particles pointer
 type(t_vortpart_p), allocatable :: part_p(:)

 !> Bounding box
 real(wp) :: part_box_min(3), part_box_max(3)

 type(t_vort_elem_p), allocatable :: vort_p(:)

end type

!----------------------------------------------------------------------
contains
!----------------------------------------------------------------------

subroutine add_panel(wake, vertices, id)
 type(t_wake), intent(inout), target :: wake
 integer, intent(in) :: vertices(4)
 integer, intent(out) :: id

 integer :: i, ii, add
 type(t_wakepan), allocatable, target :: tmp_pans(:)
 integer :: size_now

  size_now = size(wake%panels)
  do i = wake%i_start_pan,size_now
    if(wake%panels(i)%free) then
      !it is free, fill this
      wake%panels(i)%free = .false.
      wake%panels(i)%points_id = vertices
      wake%panels(i)%age = 1
      wake%panels(i)%prev_id = 0
      wake%panels(i)%neigh_id = (/0, 0/)
      wake%panels(i)%line_vort_id = (/0, 0/)
      wake%panels(i)%mag => wake%panels(i)%mag_pan
      wake%panels(i)%mag = 0.0_wp
      wake%n_pan = wake%n_pan + 1
      call wake%panels(i)%allocate_fields(4)
      
      exit
    endif
  enddo

  if(i.gt.size_now) then

    !the array is full, expand it
    add = max(1, size_now/2)
    allocate(tmp_pans(size_now + add))
    tmp_pans(1:size_now) = wake%panels
    do i=size_now+1,size(tmp_pans)
      tmp_pans(i)%free = .true.
    enddo

    !add another one at the beginning 
    !of the free space
    i = size_now+1
    tmp_pans(i)%free = .false.
    tmp_pans(i)%points_id = vertices
    tmp_pans(i)%age = 1
    tmp_pans(i)%prev_id = 0
    tmp_pans(i)%neigh_id = (/0, 0/)
    tmp_pans(i)%line_vort_id = (/0, 0/)
    tmp_pans(i)%mag => tmp_pans(i)%mag_pan
    tmp_pans(i)%mag = 0.0_wp
    wake%n_pan = wake%n_pan + 1
    call tmp_pans(i)%allocate_fields(4)

    !shift it to the original vector
    call move_alloc(tmp_pans, wake%panels)
    !try to re-link all the magnitudes
    do ii=1,i
      wake%panels(ii)%mag => wake%panels(ii)%mag_pan
    enddo

  endif

  wake%i_start_pan = i+1
  id = i
  wake%panels(id)%id = id

end subroutine add_panel

!----------------------------------------------------------------------

subroutine remove_panel(wake, panel)
 type(t_wake), intent(inout) :: wake
 type(t_wakepan), intent(out) :: panel
 
  wake%n_pan = wake%n_pan-1
  panel%free = .true.
  panel%age = -9
  nullify(panel%mag)

 !hopefully using intent out should automatically deallocate the 
 !panel fields

end subroutine remove_panel

!----------------------------------------------------------------------

subroutine add_line(wake, ltype, lid, id)
 type(t_wake), intent(inout), target :: wake
 character, intent(in) :: ltype
 integer, intent(in)   ::lid
 integer, intent(out) :: id

 integer :: i, ii, add
 type(t_wakeline), allocatable, target :: tmp_lines(:)
 integer :: size_now

  size_now = size(wake%line_vorts)
  do i = wake%i_start_linvort,size_now
    if(wake%line_vorts(i)%free) then
      !it is free, fill this
      wake%line_vorts(i)%free = .false.
      wake%line_vorts(i)%mag => wake%line_vorts(i)%mag_line
      wake%line_vorts(i)%mag = 0.0_wp
      wake%line_vorts(i)%link_type = ltype
      wake%line_vorts(i)%link_id = lid
      wake%n_line_vorts = wake%n_line_vorts + 1
      exit
    endif
  enddo

  if(i.gt.size_now) then

    !the array is full, expand it
    add = max(1,size_now/2)
    allocate(tmp_lines(size_now + add))
    tmp_lines(1:size_now) = wake%line_vorts
    do i=size_now+1,size(tmp_lines)
      tmp_lines(i)%free = .true.
    enddo

    !add another one at the beginning 
    !of the free space
    i = size_now+1
    tmp_lines(i)%free = .false.
    tmp_lines(i)%mag => tmp_lines(i)%mag_line
    tmp_lines(i)%mag = 0.0_wp
    tmp_lines(i)%link_type = ltype
    tmp_lines(i)%link_id = lid
    wake%n_line_vorts = wake%n_line_vorts + 1

    !shift it to the original vector
    call move_alloc(tmp_lines, wake%line_vorts)
    !try to re-link all the magnitudes (NECESSARY?)
    do ii=1,i
      wake%line_vorts(ii)%mag => wake%line_vorts(ii)%mag_line
    enddo

  endif

  wake%i_start_linvort = i+1
  id = i
  !wake%panels(id)%id = id

end subroutine add_line

!----------------------------------------------------------------------

subroutine remove_line(wake, line)
 type(t_wake), intent(inout) :: wake
 type(t_wakeline), intent(out) :: line
 
  wake%n_line_vorts = wake%n_line_vorts-1
  line%free = .true.
  nullify(line%mag)

 !hopefully using intent out should automatically deallocate the 
 !line fields

end subroutine remove_line

!----------------------------------------------------------------------

subroutine add_point(wake, coords, vel, id)
 type(t_wake), intent(inout) :: wake
 real(wp), intent(in) :: coords(3)
 real(wp), intent(in) :: vel(3)
 integer, intent(out) :: id

 integer :: i, it
 integer :: size_now
 real(wp), allocatable :: points_tmp(:,:)
 real(wp), allocatable :: points_vel_tmp(:,:)
 logical, allocatable  :: free_tmp(:)

  size_now = size(wake%pan_points,2)
  it = wake%i_start_point
  do i = wake%i_start_point,size_now
    if(wake%free_pan_points(i)) then
      !free, fill the point
      wake%pan_points(:,i) = coords
      wake%pan_points_vel(:,i) = vel
      wake%free_pan_points(i) = .false.
      wake%n_points = wake%n_points + 1
      exit
    endif
    it = it+1
  enddo

  if(i.gt.size_now) then
    allocate(points_tmp(3,size_now + size_now/2))
    allocate(points_vel_tmp(3,size_now + size_now/2))
    allocate(  free_tmp(size_now + size_now/2))
    points_tmp(:,1:size_now) = wake%pan_points
    points_vel_tmp(:,1:size_now) = wake%pan_points_vel
    free_tmp(1:size_now) = wake%free_pan_points
    free_tmp(size_now+1:size(free_tmp)) = .true.
    i = size_now + 1 
    points_tmp(:,i) = coords
    points_vel_tmp(:,i) = vel
    free_tmp(i) = .false.
    wake%n_points = wake%n_points + 1
    call move_alloc(points_tmp, wake%pan_points)
    call move_alloc(points_vel_tmp, wake%pan_points_vel)
    call move_alloc(free_tmp, wake%free_pan_points)
  endif

  wake%i_start_point = i+1
  id = i
end subroutine add_point

!----------------------------------------------------------------------

subroutine remove_point(wake, id)
 type(t_wake), intent(inout) :: wake
 integer, intent(in) :: id
 if(.not. wake%free_pan_points(id)) then
   wake%free_pan_points(id) = .true.
   wake%n_points = wake%n_points - 1
 endif
end subroutine remove_point

!----------------------------------------------------------------------

subroutine add_to_list(list, add)
 integer, allocatable, intent(inout) :: list(:)
 integer, intent(in) :: add(:)

 integer, allocatable :: tmp(:)

  allocate(tmp(size(list)+size(add)))
  tmp(1:size(add)) = add
  tmp(size(add)+1:) = list
  call move_alloc(tmp, list)

end subroutine add_to_list

!----------------------------------------------------------------------

subroutine remove_from_list(list, remove)
 integer, allocatable, intent(inout) :: list(:)
 integer, intent(in) :: remove(:)

 !logical, allocatable :: to_remove(:)
 integer, allocatable :: tmp(:)
 integer :: i, j, nremove

 !allocate(to_remove(size(list))); to_remove = .false.
  allocate(tmp(size(list)-size(remove)))
  j=1
  do i = 1, size(list)
    if(.not. any(list(i) .eq. remove)) then
      tmp(j) = list(i)
      j = j + 1
    endif
  enddo

  call move_alloc(tmp, list)
 
end subroutine remove_from_list

!----------------------------------------------------------------------

subroutine purge_free(list, free)
 integer, allocatable, intent(inout) :: list(:)
 logical, intent(in) :: free(:)

 integer, allocatable :: tmp(:)
 integer :: npurge, i, j

  !check how many to purge
  npurge = 0
  do i = 1,size(list)
    if( free(list(i)))  npurge = npurge + 1
  enddo

  !create the purged vector
  allocate(tmp(size(list)-npurge))
  j = 1
  do i = 1,size(list)
    if( .not. free(list(i))) then 
      tmp(j) = list(i)
      j = j +1
    endif
  enddo

  call move_alloc(tmp, list)

end subroutine

!----------------------------------------------------------------------

end module mod_wake_vars

