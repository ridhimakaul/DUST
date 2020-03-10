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
!!          Davide Montagnani       <davide.montagnani@gmail.com>
!!          Matteo Tugnoli                <tugnoli.teo@gmail.com>
!!=========================================================================

module mod_le_separation

use mod_param, only: &
  wp , &
  pi, max_char_len

use mod_math, only: &
  cross

use mod_sim_param, only: &
  sim_param

use mod_geometry, only: &
  t_geo, t_tedge

use mod_aeroel, only: &
  t_pot_elem_p

use mod_vortlatt, only: &
  t_vortlatt

use mod_wake_vars, only: &
  t_wake, add_panel, add_point, remove_point, add_line, add_to_list, &
  remove_from_list

!----------------------------------------------------------------------

implicit none

public :: identify_le_seplines, generate_le_separation, generate_le_panels, &
          join_le_te

private

character(len=*), parameter :: this_mod_name = 'mod_le_separation'

!----------------------------------------------------------------------

contains 

!----------------------------------------------------------------------
!> Subroutine to to identify all the leading edge separation lines
subroutine identify_le_seplines(geo, te, wake)
 type(t_geo), intent(in) :: geo
 type(t_tedge), intent(in) :: te
 type(t_wake), intent(inout) :: wake

 integer :: i_te, i_sep, i, j, n_sep_points, ind, is, iend
 integer :: inds(2), indn(2), idir(2), icorr
 integer :: n_sep
 type(t_pot_elem_p) :: te_el
 integer, allocatable :: sep_points(:), te_key(:), sep_elems(:), sep_dir(:,:)
 real(wp) :: chord, dx

  !count the number of releasing elements
  n_sep = 0
  do i_te = 1, size(te%comp_id)
    !work only on vortex lattices
    select type(els => geo%components(te%comp_id(i_te))%el) 
    type is(t_vortlatt)
      n_sep = n_sep + 1
      !check if it is an end, if so add also all the side stripe
      if(any(te%neigh(:,i_te) .eq. 0)) then
        n_sep = n_sep + & 
        size(te%e(1,i_te)%p%stripe_elem) * count(te%neigh(:,i_te) .eq. 0)
      endif
    end select
  enddo

  allocate(wake%pan_sep%sep_gen_elems(n_sep))
  allocate(wake%pan_sep%s_fact(n_sep))
  allocate(wake%pan_sep%i_sep_points(2,n_sep))
  allocate(sep_points(2*n_sep)); sep_points = 0; n_sep_points = 0
  allocate(sep_elems(2*n_sep), sep_dir(2,2*n_sep))
  allocate(wake%pan_sep%pan_to_gen(n_sep))
  allocate(wake%pan_sep%pan_deployed(n_sep))
  wake%pan_sep%pan_deployed = 0
  allocate(wake%pan_sep%pan_neigh(2,n_sep))
  wake%pan_sep%pan_neigh = 0
  allocate(wake%pan_sep%le_lin_vort(n_sep))
  wake%pan_sep%le_lin_vort = 0
  allocate(wake%pan_sep%pan_neigh_o(2,n_sep))
  allocate(te_key(0:size(te%comp_id))); te_key = 0;

  allocate(wake%pan_sep%joining_pans(2,size(wake%pan_i_ends)))
  allocate(wake%pan_sep%joining_points(2,size(wake%pan_i_ends)))

  i_sep = 1
  do i_te = 1, size(te%comp_id)
    !work only on vortex lattices
    select type(els => geo%components(te%comp_id(i_te))%el) 
    type is(t_vortlatt)
      te_key(i_te) = i_sep
      !get the element at the beginning of the strip
      te_el%p => te%e(1,i_te)%p
      wake%pan_sep%sep_gen_elems(i_sep)%p => te_el%p%stripe_elem(1)%p
      
      !compute the chord and the length of the single panel
      chord = (norm2(te_el%p%stripe_elem(1)%p%ver(:,1) -te_el%p%ver(:,4))+&
              norm2(te_el%p%stripe_elem(1)%p%ver(:,2) -te_el%p%ver(:,3)))/2.0_wp
      dx = (norm2(te_el%p%stripe_elem(1)%p%ver(:,1) - &
                  te_el%p%stripe_elem(1)%p%ver(:,4)) + &
            norm2(te_el%p%stripe_elem(1)%p%ver(:,2) - &
                  te_el%p%stripe_elem(1)%p%ver(:,3)) )/2.0_wp
      wake%pan_sep%s_fact(i_sep) = 1.13_wp/(norm2(sim_param%u_inf)*( &
                                   acos(1.0_wp - 2.0_wp*dx/chord) + &
                                   sin(acos(1.0_wp - 2.0_wp*dx/chord)) ))

      !add the points of the elements at the l.e.
      do j = 1,2
        if(j .eq. 1) then
          ind = te_el%p%stripe_elem(1)%p%i_ver(2)
        else
          ind = te_el%p%stripe_elem(1)%p%i_ver(1)
        endif
        do i = 1,size(sep_points)
          if(sep_points(i) .eq. ind) then
            wake%pan_sep%i_sep_points(j,i_sep) = i
            exit
          elseif(sep_points(i) .eq. 0) then
            wake%pan_sep%i_sep_points(j,i_sep) = i
            sep_points(i) = ind
            sep_elems(i) = i_sep
            if (j .eq. 1) then
              sep_dir(:,i) = (/-2, -2/)
            else
              sep_dir(:,i) = (/4, 4/)
            endif
            n_sep_points = n_sep_points + 1
            exit
          endif
        enddo
      enddo
      i_sep = i_sep+1
    end select
  enddo

  !set the neighbours of the leading edge
  i_sep = 1
  do i_te = 1, size(te%comp_id)
    !work only on vortex lattices
    select type(els => geo%components(te%comp_id(i_te))%el) 
    type is(t_vortlatt)
      !take the neighbours and orientations exactly from the trailing edge, flipped
      wake%pan_sep%pan_neigh(1,i_sep) = te_key(te%neigh(2,i_te))
      wake%pan_sep%pan_neigh_o(1,i_sep) = te%o(2,i_te)
      wake%pan_sep%pan_neigh(2,i_sep) = te_key(te%neigh(1,i_te))
      wake%pan_sep%pan_neigh_o(2,i_sep) = te%o(1,i_te)
      i_sep = i_sep+1
    end select
  enddo

  !cycle again to catch the sides
  iend = 1
  do i_te = 1, size(te%comp_id)
    !work only on vortex lattices
    select type(els => geo%components(te%comp_id(i_te))%el) 
    type is(t_vortlatt)
      if(any(te%neigh(:,i_te).eq.0)) then

        !select the orientation of the side
        if(te%neigh(1,i_te) .eq. 0) then
          inds = (/1,4/)
          indn = (/1,2/)
          idir = (/-1, 3/)
        else
          !inds = (/3,2/)
          inds = (/2,3/)
          indn = (/2,1/)
          idir = (/-3, 1/)
        endif

        !set the first neighbour of the list
        wake%pan_sep%pan_neigh(indn(1),i_sep) = te_key(i_te) 
        wake%pan_sep%pan_neigh_o(indn(1),i_sep) = 1

        !set also the neighbour at the end of the l.e.
        wake%pan_sep%pan_neigh(indn(2),te_key(i_te)) = i_sep
        wake%pan_sep%pan_neigh_o(indn(2),te_key(i_te)) = 1

        !correct the l.e. corner points directions
        if(te%neigh(1,i_te) .eq. 0) then
          sep_dir(:,wake%pan_sep%i_sep_points(2,te_key(i_te))) = (/-1, 4/)
        else
          sep_dir(:,wake%pan_sep%i_sep_points(1,te_key(i_te))) = (/-2, 1/)
        endif

        
        do is = 1, size(te%e(1,i_te)%p%stripe_elem)
          te_el%p => te%e(1,i_te)%p
          wake%pan_sep%sep_gen_elems(i_sep)%p => te_el%p%stripe_elem(is)%p
          chord = (norm2(te_el%p%stripe_elem(1)%p%ver(:,1) -te_el%p%ver(:,4))+&
                   norm2(te_el%p%stripe_elem(1)%p%ver(:,2) -te_el%p%ver(:,3)))/2.0_wp
          dx = (norm2(te_el%p%stripe_elem(is)%p%ver(:,1) - &
                      te_el%p%stripe_elem(is)%p%ver(:,4)) + &
                norm2(te_el%p%stripe_elem(is)%p%ver(:,2) - &
                      te_el%p%stripe_elem(is)%p%ver(:,3)) )/2.0_wp
          wake%pan_sep%s_fact(i_sep) = 1.13_wp/(norm2(sim_param%u_inf)*( &
                                       acos(1.0_wp - 2.0_wp*dx/chord) + &
                                       sin(acos(1.0_wp - 2.0_wp*dx/chord)) ))
          if (is .lt. size(te%e(1,i_te)%p%stripe_elem)) then
            wake%pan_sep%pan_neigh(indn(2),i_sep) = i_sep + 1
            wake%pan_sep%pan_neigh(indn(1),i_sep+1) = i_sep
            wake%pan_sep%pan_neigh_o(indn(1),i_sep+1) = 1
          endif
          wake%pan_sep%pan_neigh_o(indn(2),i_sep) = 1
          !add the points of the elements at the l.e.
          do j = 1,2
            ind = te_el%p%stripe_elem(is)%p%i_ver(inds(j))
            do i = 1,size(sep_points)
              if(sep_points(i) .eq. ind) then
                wake%pan_sep%i_sep_points(indn(j),i_sep) = i
                exit
              elseif(sep_points(i) .eq. 0) then
                wake%pan_sep%i_sep_points(indn(j),i_sep) = i
                sep_points(i) = ind
                sep_elems(i) = i_sep
                sep_dir(:,i) = (/idir(j), idir(j)/)
                n_sep_points = n_sep_points + 1
                exit
              endif
            enddo
          enddo

          i_sep = i_sep+1
        enddo !is stripe
        !correct the t.e. corner points directions
        wake%pan_sep%joining_pans(1,iend) = i_sep-1
        wake%pan_sep%joining_pans(2,iend) = i_te
        if(te%neigh(1,i_te) .eq. 0) then
          sep_dir(:,i) = (/-1, -4/)
          wake%pan_sep%joining_points(1,iend) = 3
          wake%pan_sep%joining_points(2,iend) = 4
        else
          sep_dir(:,i) = (/2, 1/)
          wake%pan_sep%joining_points(1,iend) = 4
          wake%pan_sep%joining_points(2,iend) = 3
        endif
        iend = iend + 1
      endif !end 
    end select
  enddo

  allocate(wake%pan_sep%sep_gen_points(n_sep_points))
  wake%pan_sep%sep_gen_points = sep_points(1:n_sep_points)
  allocate(wake%pan_sep%sep_point_elem(n_sep_points))
  wake%pan_sep%sep_point_elem = sep_elems(1:n_sep_points)
  allocate(wake%pan_sep%sep_point_dirs(2,n_sep_points))
  wake%pan_sep%sep_point_dirs = sep_dir(:,1:n_sep_points)
  allocate(wake%pan_sep%sep_gen_dir(3,n_sep_points))
  allocate(wake%pan_sep%pts_deployed(n_sep_points))
  wake%pan_sep%pts_deployed = 0
  allocate(wake%pan_sep%pts_to_gen(n_sep_points))
  allocate(wake%pan_sep%gen_pts_id(2,n_sep_points))

  
  deallocate(sep_points, te_key)

end subroutine identify_le_seplines

!----------------------------------------------------------------------

!> Create the panels if leading edge separation occur
!!
!! Checks if the conditions for separation occur, then 
!! release the panel
!!
!! TODO: set a better condition for the first panel, and a better velocity
subroutine generate_le_separation(wake, geo)
 type(t_wake), intent(inout) :: wake
 type(t_geo), intent(in) :: geo

 integer  :: i_sep, ir, i_npt, i_pt(2), dirs(2)
 real(wp) :: pt(3), magvort, tol, dirs_sign(2)
 integer, allocatable :: new_pts(:)

  
  tol = sim_param%lesep_tol
  !allocate(pts_id(2,size(wake%pan_sep%sep_gen_points)))
  wake%pan_sep%pan_to_gen = .false.
  wake%pan_sep%pts_to_gen = .false.
  wake%pan_sep%sep_gen_dir = 0.0_wp

  !== Check which panels need to be released, and as a consequence which
  !points need to be generated
  do i_sep = 1, size(wake%pan_sep%sep_gen_elems)
    magvort = wake%pan_sep%sep_gen_elems(i_sep)%p%mag
    !if there is a vortex at the l.e. consider it
    if(wake%pan_sep%le_lin_vort(i_sep) .ne. 0) then
      ir = wake%pan_sep%le_lin_vort(i_sep)
      magvort = magvort + wake%line_vorts(ir)%mag
    endif

    i_pt = wake%pan_sep%i_sep_points(:,i_sep)
    if (abs(magvort*wake%pan_sep%s_fact(i_sep)) .gt. tol) then
      wake%pan_sep%pan_to_gen(i_sep) = .true.
      if(.not. wake%pan_sep%pts_to_gen(i_pt(1))) then
        wake%pan_sep%pts_to_gen(i_pt(1)) = .true.
        wake%pan_sep%sep_gen_dir(:,i_pt(1)) = &
          wake%pan_sep%sep_gen_elems(i_sep)%p%edge_vec(:,4)
      endif
      if(.not. wake%pan_sep%pts_to_gen(i_pt(2))) then
        wake%pan_sep%pts_to_gen(i_pt(2)) = .true.
        wake%pan_sep%sep_gen_dir(:,i_pt(2)) = &
          -wake%pan_sep%sep_gen_elems(i_sep)%p%edge_vec(:,2)
      endif
    endif

    !set the direction anyway, might be needed for the previous panel
    !wake%pan_sep%sep_gen_dir(:,i_pt(1)) = &
    !  wake%pan_sep%sep_gen_elems(i_sep)%p%edge_vec(:,4)
    !wake%pan_sep%sep_gen_dir(:,i_pt(2)) = &
    !  -wake%pan_sep%sep_gen_elems(i_sep)%p%edge_vec(:,2)
  enddo

  !== Generate the points and update the previous ones
  allocate(new_pts(4*size(wake%pan_sep%sep_gen_elems)))
    !allocate the maximum amount of possible points, 
    ! will be filled from beginning
  i_npt = 0
  do i_sep = 1,size(wake%pan_sep%sep_gen_points)
    dirs = abs(wake%pan_sep%sep_point_dirs(:,i_sep))
    dirs_sign = real(sign((/1,1/),wake%pan_sep%sep_point_dirs(:,i_sep)),wp)
    if(wake%pan_sep%pts_to_gen(i_sep)) then
      !generate first point
      pt = geo%points(:,wake%pan_sep%sep_gen_points(i_sep))
      call add_point(wake, pt, sim_param%u_inf, &
                     wake%pan_sep%gen_pts_id(1,i_sep) )
      i_npt = i_npt+1
      new_pts(i_npt) = wake%pan_sep%gen_pts_id(1,i_sep)

      !next point position:
      wake%pan_sep%sep_gen_dir(:,i_sep) = &
        (wake%pan_sep%sep_gen_elems(wake%pan_sep%sep_point_elem(i_sep))%p%&
         edge_vec(:,dirs(1))*dirs_sign(1) + &
        wake%pan_sep%sep_gen_elems(wake%pan_sep%sep_point_elem(i_sep))%p%&
         edge_vec(:,dirs(2))*dirs_sign(2))/2.0_wp
      call updated_point(geo%points(:,wake%pan_sep%sep_gen_points(i_sep)),&
            wake%pan_sep%sep_gen_dir(:,i_sep), pt)
      if(wake%pan_sep%pts_deployed(i_sep).gt.0) then
        !point already present, update position
        wake%pan_sep%gen_pts_id(2,i_sep) = wake%pan_sep%pts_deployed(i_sep)
        wake%pan_points(:,wake%pan_sep%gen_pts_id(2,i_sep)) = pt
        wake%pan_points_vel(:,wake%pan_sep%gen_pts_id(2,i_sep)) = &
                                                              sim_param%u_inf
      else
        !point not already present, generate updated
        call add_point(wake, pt, sim_param%u_inf, &
                       wake%pan_sep%gen_pts_id(2,i_sep) )
        i_npt = i_npt+1
        new_pts(i_npt) = wake%pan_sep%gen_pts_id(2,i_sep)
      endif

    else if(wake%pan_sep%pts_deployed(i_sep).gt.0)then
      !the point is not needed in this step, first will not be generated,
      !but on the same stripe was generated at last timestep, and must 
      !be updated
      wake%pan_sep%sep_gen_dir(:,i_sep) = &
        (wake%pan_sep%sep_gen_elems(wake%pan_sep%sep_point_elem(i_sep))%p%&
         edge_vec(:,dirs(1))*dirs_sign(1) + &
        wake%pan_sep%sep_gen_elems(wake%pan_sep%sep_point_elem(i_sep))%p%&
         edge_vec(:,dirs(2))*dirs_sign(2))/2.0_wp
      call updated_point(geo%points(:,wake%pan_sep%sep_gen_points(i_sep)), &
            wake%pan_sep%sep_gen_dir(:,i_sep), pt)
      wake%pan_sep%gen_pts_id(2,i_sep) = wake%pan_sep%pts_deployed(i_sep)
      wake%pan_points(:,wake%pan_sep%gen_pts_id(2,i_sep)) = pt
    endif
    
    !Update the list of deployed points for next iteration
    wake%pan_sep%pts_deployed(i_sep) = 0
    if(wake%pan_sep%pts_to_gen(i_sep)) &
            wake%pan_sep%pts_deployed(i_sep) = wake%pan_sep%gen_pts_id(1,i_sep)

  enddo
  !add the generated and updated points to the free update list
  !TODO: this should be only the second row of points, need to discriminate
  !them somehow (two lists?)
  call add_to_list(wake%free_upd_pan_points, new_pts(1:i_npt))

end subroutine generate_le_separation

!----------------------------------------------------------------------

subroutine generate_le_panels(wake, geo, pan_ids)
 type(t_wake), intent(inout) :: wake
 type(t_geo), intent(in) :: geo
 integer, allocatable, intent(inout)  :: pan_ids(:)

 integer  :: i_sep, ir, sp(2), ilv
 real(wp) ::  tol
 integer  :: new_pt_ids(4), p_ids(4), id
 integer  :: neigh
 integer, allocatable :: new_pans(:)

  tol = sim_param%lesep_tol
  !== Generate the panels
  ir=0
  allocate(new_pans(size(wake%pan_sep%sep_gen_elems)))
  do i_sep = 1, size(wake%pan_sep%sep_gen_elems)
    if(wake%pan_sep%pan_to_gen(i_sep)) then
      !panels point
      sp = wake%pan_sep%i_sep_points(:,i_sep)
      new_pt_ids(1) = wake%pan_sep%gen_pts_id(1,sp(1))
      new_pt_ids(2) = wake%pan_sep%gen_pts_id(1,sp(2))
      new_pt_ids(3) = wake%pan_sep%gen_pts_id(2,sp(2))
      new_pt_ids(4) = wake%pan_sep%gen_pts_id(2,sp(1))

      !add panel into list
      call add_panel(wake, new_pt_ids, id)

      !compute its geometrical data
      call wake%panels(id)%calc_geo_data(wake%pan_points(:,new_pt_ids))

      !Assign magnitude
      wake%panels(id)%mag = wake%pan_sep%sep_gen_elems(i_sep)%p%mag - &
                        sign(tol/wake%pan_sep%s_fact(i_sep), &
                        wake%pan_sep%sep_gen_elems(i_sep)%p%mag)

      !Assign the l.e. magnitude at the generating element
      select type(el=>wake%pan_sep%sep_gen_elems(i_sep)%p); type is(t_vortlatt)
        el%le_mag = wake%panels(id)%mag
      end select

      !If there was a vortex at the trailing edge attach it to the
      ! generated panel
      if(wake%pan_sep%le_lin_vort(i_sep) .ne. 0) then
        ilv = wake%pan_sep%le_lin_vort(i_sep)
        call wake%line_vorts(ilv)%&
          calc_geo_data(wake%pan_points(:,new_pt_ids(3:4)))
        wake%line_vorts(ilv)%ver_vel = wake%pan_points_vel(:,new_pt_ids(3:4))
        wake%panels(id)%line_vort_id(2) = ilv
        wake%pan_sep%le_lin_vort(i_sep) = 0
        wake%line_vorts(ilv)%link_type = 'r'
        wake%line_vorts(ilv)%link_id = id
      endif

      !add my id to the last generated panel if exists
      if(wake%pan_sep%pan_deployed(i_sep).gt.0) then
        wake%panels(wake%pan_sep%pan_deployed(i_sep))%prev_id = id
      endif
      wake%pan_sep%pan_deployed(i_sep) = id

      ir = ir +1
      new_pans(ir) = id
    else
      !panels not generated
      !check that there wasnt a panel generated past step
      if(wake%pan_sep%pan_deployed(i_sep).ne.0) then
        !Generate double line vortices
        !at panel:
        call add_line(wake,'f',wake%pan_sep%pan_deployed(i_sep),id)
        p_ids = wake%panels(wake%pan_sep%pan_deployed(i_sep))%points_id
        call wake%line_vorts(id)%calc_geo_data(wake%pan_points(:,p_ids(1:2)))
        wake%line_vorts(id)%ver_vel = wake%pan_points_vel(:,p_ids(1:2))
        wake%line_vorts(id)%mag = &
        -  wake%panels(wake%pan_sep%pan_deployed(i_sep))%mag
        !opposite magnitude to neutralize the first segment of the 
        !panel
        wake%panels(wake%pan_sep%pan_deployed(i_sep))%line_vort_id(1) = id

        !at l.e.
        call add_line(wake,'p',i_sep,id)
        sp = wake%pan_sep%i_sep_points(:,i_sep)
        call wake%line_vorts(id)%calc_geo_data( &
         geo%points(:,wake%pan_sep%sep_gen_points(sp)))
        !TODO: assign velocity
        !wake%line_vorts(id)%mag = wake%pan_sep%sep_gen_elems(i_sep)%p%mag
        wake%line_vorts(id)%mag = &
          wake%panels(wake%pan_sep%pan_deployed(i_sep))%mag
        wake%line_vorts(id)%ver_vel(:,1) = sim_param%u_inf
        wake%line_vorts(id)%ver_vel(:,2) = sim_param%u_inf
        wake%pan_sep%le_lin_vort(i_sep) = id
      
      endif

      !chech that there wasn't an old l.e. vortex to update
      if(wake%pan_sep%le_lin_vort(i_sep).ne.0) then
        id = wake%pan_sep%le_lin_vort(i_sep)
        sp = wake%pan_sep%i_sep_points(:,i_sep)
        call wake%line_vorts(id)%calc_geo_data( &
         geo%points(:,wake%pan_sep%sep_gen_points(sp)))
        wake%line_vorts(id)%ver_vel(:,1) = sim_param%u_inf
        wake%line_vorts(id)%ver_vel(:,2) = sim_param%u_inf
      endif

      !set deployed to null for next step
      wake%pan_sep%pan_deployed(i_sep) = 0
    endif
  enddo
  call add_to_list(pan_ids, new_pans(1:ir))

  !re-run the cycle to set the neighbours
  do i_sep = 1, size(wake%pan_sep%pan_deployed)
    if(wake%pan_sep%pan_deployed(i_sep) .ne. 0) then! the panel was deployed
      id = wake%pan_sep%pan_deployed(i_sep)
      !add the neighbours if they exist
      !with the sign according to orientation
      wake%panels(id)%neigh_id = 0
      neigh = wake%pan_sep%pan_neigh(1,i_sep)
      if(neigh .ne.0) then !it might have a neighbour
        if(wake%pan_sep%pan_to_gen(neigh)) then
          wake%panels(id)%neigh_id(1) = &
            wake%pan_sep%pan_deployed(neigh)*wake%pan_sep%pan_neigh_o(1,i_sep)
        endif
      endif
      neigh = wake%pan_sep%pan_neigh(2,i_sep)
      if(neigh .ne.0) then
        if(wake%pan_sep%pan_to_gen(neigh)) then
          wake%panels(id)%neigh_id(2) = &
            wake%pan_sep%pan_deployed(neigh)*wake%pan_sep%pan_neigh_o(2,i_sep)
        endif
      endif
    endif
  enddo


end subroutine generate_le_panels

!----------------------------------------------------------------------

subroutine join_le_te(wake)
 type(t_wake), intent(inout) :: wake

 integer :: iend, ile, ite, ipte, iple, id

 do iend = 1, size(wake%pan_sep%joining_pans,2)
  ile = wake%pan_sep%joining_pans(1,iend) 
  ite = wake%pan_sep%joining_pans(2,iend) 
  iple = wake%pan_sep%joining_points(1,iend) 
  ipte = wake%pan_sep%joining_points(2,iend) 
  
  id = wake%pan_sep%pan_deployed(ile)
  if(id .ne. 0) then
    !change the value of the point on the t.e.
    wake%pan_points(:,wake%trailing_panels_p(ite)%p%points_id(ipte)) = &
    wake%pan_points(:,wake%panels(id)%points_id(iple))
    !assign the appropriate neighbours
    if(iple .eq. 3) then
      wake%panels(id)%neigh_id(2) = wake%trailing_panels_p(ite)%p%id
      wake%trailing_panels_p(ite)%p%neigh_id(1) = id
    else if(iple .eq. 4) then
      wake%panels(id)%neigh_id(1) = wake%trailing_panels_p(ite)%p%id
      wake%trailing_panels_p(ite)%p%neigh_id(2) = id
    endif
  endif
 enddo


end subroutine join_le_te
!----------------------------------------------------------------------

subroutine updated_point(start, dir, point)
 real(wp), intent(in)  :: start(:)
 real(wp), intent(in)  :: dir(:)
 real(wp), intent(out) :: point(:)

  point = start + dir/norm2(dir) * norm2(sim_param%u_inf) * sim_param%dt * 1.0_wp

end subroutine updated_point

end module mod_le_separation
