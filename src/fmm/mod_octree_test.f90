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


!> Module to handle the octree grid
module mod_octree_test

use mod_param, only: &
  wp, nl, pi, one_4pi, max_char_len

use mod_math, only: &
  cross

use mod_sim_param, only: &
  sim_param

use mod_handling, only: &
  error, warning, info, printout, dust_time, t_realtime, internal_error

use mod_aeroel, only: &
  t_elem_p, t_pot_elem_p, c_pot_elem, c_elem

use mod_vortpart, only: &
  t_vortpart, t_vortpart_p, compute_quantities_vortpart_test

use mod_multipole, only: &
  t_multipole, t_polyexp, t_ker_der, set_multipole_param

use mod_wind, only: &
  variable_wind

use iso_c_binding, only: & 
  c_double, c_int, c_float, c_bool
  
!----------------------------------------------------------------------

implicit none

public :: initialize_octree, destroy_octree, sort_particles, t_octree, &
          calculate_multipole, apply_multipole_optimized_CPU, &
          apply_multipole_optimized_GPU 

          

private

!> Pointer to a cell
type :: t_cell_p
  type(t_cell), pointer :: p => null()
end type

!----------------------------------------------------------------------

!> Type containing all the data relative to a single octree cell
type :: t_cell

  !> Is the cell a leaf?
  logical :: leaf

  !> Is the cell a branch (active and not a leaf)
  logical :: branch

  !> Is the cell active?
  logical :: active

  !> Pointer to the parent cell
  type(t_cell_p) :: parent

  !> Pointers to the children cells
  type(t_cell_p) :: children(8)

  !> Pointers to the neighbouring cells
  type(t_cell_p) :: neighbours(-1:1,-1:1,-1:1)

  !> Pointers to far leaf neighbours
  type(t_cell_p), allocatable :: leaf_neigh(:) 

  !> Pointers to the cells in the interaction list
  !! (i.e. child of the parent siblings which are not neighbouring)
  type(t_cell_p), allocatable :: interaction_list(:)

  
  !> Indices in the implicit cartesian frame of the cell inside the layer
  integer :: cart_index(3)

  !> Level of the cell in the layers
  !integer :: level

  !> Number of particles contained in each cell
  integer :: npart

  !> Pointers to all the particles contained in the cell
  type(t_vortpart_p), allocatable :: cell_parts(:)

  !> Number of panels (centres) contained in the cell
  integer :: npan 

  !> idx cell 
  integer :: idx_cell

  !> id leaf
  integer :: idx_leaf 

  !> Poiners to all the panels contained in the cell
  type(t_pot_elem_p), allocatable :: cell_pans(:)

  !> Is it near to a solid wall?
  logical :: near_wall

  !> Center of the cell
  real(wp) :: cen(3)

  !> Multipole data relative to the cell
  type(t_multipole) :: mp

  !> Average vorticity magnitude
  real(wp) :: ave_vortmag

end type

!----------------------------------------------------------------------

!> Type containing the pointers to a layer in the octree
type :: t_cell_layer

  !> Size of all the cubic cells in the layer
  real(wp) :: cell_size

  !> All the cells contained in the layer, the main allocation happens here
  type(t_cell), allocatable :: lcells(:,:,:)

  !> All the possible derivatives of the kernel among all the possible
  !! different relative locations for interaction at the current level
  type(t_ker_der), allocatable :: ker_der(:,:,:)

  !length (positive and negative) of kernel derivatives in each direction
  integer :: ker_der_len(3)

end type


!----------------------------------------------------------------------

!> Type containing the whole octree structure
type :: t_octree

 !> maximum and minimum of the coordinates of the whole octree
 real(wp) :: xmin(3), xmax(3)

 !> number of level 1 cubic boxes in each direction
 integer :: nbox(3)

 !> number of levels of octree division
 integer :: nlevels

 !> Level at which the solid walls are considered (for particles redistribution)
 integer :: lvl_solid

 !> total number of cells (sum of cells at each level)
 integer :: ncells_tot

 !> number of cells in each direction, at each level
 integer, allocatable :: ncl(:,:)

 !> all the actual cells, in a 1d array
 !type(t_cell), allocatable :: cells(:)

 !> cell pointers organized in layers, each layer corresponding to
 !! a level of the octree
 type(t_cell_layer), allocatable :: layers(:)

 !> pointer array to all the leaves
 type(t_cell_p), allocatable :: leaves(:)

 !> number of leaves
 integer :: nleaves

 !> Degree of multipole expansion
 integer :: degree

 !> Polynomial expansion tools
 type(t_polyexp) :: pexp
 type(t_polyexp) :: pexp_der

 !> Regularized kernel radius
 real(wp) :: delta

 !> Time spent in multipole calculations
 real(t_realtime) :: t_mp

 !> Time spent in leaves calculations
 real(t_realtime) :: t_lv
  

end type

!----------------------------------------------------------------------
! Interfaces
interface push_ptr
  module procedure push_cell_ptr_scalar, push_cell_ptr_vec
  module procedure push_part_ptr_scalar, push_part_ptr_vec
  module procedure push_pan_ptr_scalar,  push_pan_ptr_vec
end interface

interface pull_ptr
  module procedure pull_part_ptr_scalar
end interface

!----------------------------------------------------------------------
character(len=*), parameter :: this_mod_name='mod_octree_test'
character(len=max_char_len) :: msg
real(t_realtime) :: t1 , t0
real(t_realtime) :: t11, t00

integer :: min_part_4_cell 

integer, parameter :: allocation_block = 32
!----------------------------------------------------------------------
contains
!----------------------------------------------------------------------

!> Initialize the octree
subroutine initialize_octree(box_length, nbox, origin, nlevels, min_part, &
                            degree, delta, octree)
  real(wp),                intent(in) :: box_length
  integer,                 intent(in) :: nbox(3)
  real(wp),                intent(in) :: origin(3)
  integer,                 intent(in) :: nlevels
  integer,                 intent(in) :: min_part
  integer,                 intent(in) :: degree
  real(wp),                intent(in) :: delta
  type(t_octree), intent(out), target :: octree

  type(t_cell_p)              :: inter_list(208) !all the possible interactions
  integer                     :: l, i,j,k, ic,jc,kc, ip_list
  integer                     :: imax, jmax, kmax
  integer                     :: p, child
  integer                     :: indx(3)
  character(len=*), parameter :: this_sub_name = 'initialize_octree'
  real(wp),  allocatable      :: octree_cen(:,:) 
  integer,  allocatable       :: octree_children(:, :)
  integer,  allocatable       :: octree_parents(:)
  integer, allocatable        :: octree_neighbours(:,:) 
  integer, allocatable        :: octree_interaction_list(:,:) 
  integer                     :: nofcell 
  octree%xmin = origin
  octree%xmax = origin + real(nbox,wp)*box_length
  octree%nbox = nbox
  octree%nlevels = nlevels
  octree%delta = delta

  !Check the particles bounding
  if (any(octree%xmax-sim_param%particles_box_max .lt. 0.0_wp) .or. &
      any(sim_param%particles_box_min-octree%xmin .lt. 0.0_wp)) then
    where(sim_param%particles_box_max .gt. octree%xmax) &
          sim_param%particles_box_max  =   octree%xmax
    where(sim_param%particles_box_min .lt. octree%xmin) &
          sim_param%particles_box_min  =   octree%xmin
    call warning(this_sub_name, this_mod_name, 'Particles box bigger than octree box, particles box resized to the octree box')
  endif

  call set_multipole_param(sim_param%use_vs)

  min_part_4_cell = min_part

  octree%degree = degree
  !polynomial tools at the multipole degree 
  call octree%pexp%set_degree(degree) 

  ! for the derivatives is needed 2*degree + 2 degree
  call octree%pexp_der%set_degree(2*degree+2)
 
  !Count all the cells contained in the octree
  octree%ncells_tot = product(nbox)
  do l = 2,nlevels
    octree%ncells_tot = octree%ncells_tot + product(nbox)*8**(l-1)
  enddo

  !Allocate all the possible leaves (to avoid pushing the pointer vector many
  ! times), then only the first nleaves will be employed
  allocate(octree%leaves(product(nbox)*8**(nlevels-1)))


  allocate(octree%layers(nlevels))


  !compute the number of cells in each direction, for each layer
  allocate(octree%ncl(3,sim_param%NMaxOctreeLevels))
  do l=1,nlevels
    octree%ncl(1,l) = nbox(1)*2**(l-1);
    octree%ncl(2,l) = nbox(2)*2**(l-1);
    octree%ncl(3,l) = nbox(3)*2**(l-1);
  enddo

  ! == Prepare the hierarchical tree

  !first level
  octree%layers(1)%cell_size = box_length
  allocate(octree%layers(1)%lcells(nbox(1),nbox(2),nbox(3)))
  nofcell = 0 !initialize the counter of the cells 

  !cycle on all the cells on the first level
  do k = 1, nbox(3); do j = 1, nbox(2); do i = 1, nbox(1)
    !Set the quantities for each cell 
    octree%layers(1)%lcells(i,j,k)%cart_index = (/i,j,k/)
    !Set the global index of the cell 
    nofcell = nofcell + 1 
    octree%layers(1)%lcells(i,j,k)%idx_cell = nofcell 
    !Set the center of the cell 
    octree%layers(1)%lcells(i,j,k)%cen = octree%xmin + &
                (real((/i,j,k/),wp)-0.5_wp)*(octree%xmax-octree%xmin) &
                /real(nbox,wp)
  enddo; enddo; enddo

  !dive down  all the other levels
  do l = 2, nlevels
    !Set the quantities for the layer
    octree%layers(l)%cell_size = box_length/real((2**(l-1)),wp)
    allocate(octree%layers(l)%&
                        lcells(octree%ncl(1,l),octree%ncl(2,l),octree%ncl(3,l)))
    !cycle on the parents (i.e. all the cells at the upper level)
    do k = 1,octree%ncl(3,l-1)
    do j = 1,octree%ncl(2,l-1)
    do i = 1,octree%ncl(1,l-1)

      p = 1 !reset the counter for the parent to set the children
      do kc = 1,2; do jc = 1,2; do ic = 1,2
        !point the cell in the ordered layer
        octree%layers(l)%lcells(2*(i-1)+ic,2*(j-1)+jc,2*(k-1)+kc)%cart_index &
                              = (/2*(i-1)+ic, 2*(j-1)+jc, 2*(k-1)+kc/)
        !set the global index of the cell
        nofcell = nofcell + 1
        octree%layers(l)%lcells(2*(i-1)+ic,2*(j-1)+jc,2*(k-1)+kc)%idx_cell = nofcell 

        !set the parent
        octree%layers(l)%lcells(2*(i-1)+ic,2*(j-1)+jc,2*(k-1)+kc)%parent%p &
                                     => octree%layers(l-1)%lcells(i,j,k)
    !    octree%layers(l)%lcells(i,j,k)%level = l
        !set the present cell as children of the parent
        octree%layers(l-1)%lcells(i,j,k)%children(p)%p => &
        octree%layers(l)%lcells(2*(i-1)+ic,2*(j-1)+jc,2*(k-1)+kc)

        octree%layers(l)%lcells(2*(i-1)+ic,2*(j-1)+jc,2*(k-1)+kc)%cen = &
                octree%xmin + &
                (real((/2*(i-1)+ic,2*(j-1)+jc,2*(k-1)+kc/),wp)-0.5_wp)* &
                (octree%xmax-octree%xmin)/real(nbox*2**(l-1),wp)

        !update the counters
        p = p + 1

      enddo; enddo; enddo !children ic,jc,kc
    enddo; enddo; enddo !parents i,j,k
  enddo

  !PROFILE
  t0 = dust_time()
  ! == Set the neighbours and perform initializations
  do l = 1,nlevels

    imax=octree%ncl(1,l); jmax=octree%ncl(2,l); kmax=octree%ncl(3,l);
    !cycle on the elements on the level
    do k = 1,kmax; do j = 1,jmax; do i = 1,imax
      !cycle on all the possible neighbours
      do kc = -1,1; do jc = -1,1; do ic = -1,1

        if( ((i+ic).ge.1 .and. (i+ic).le.imax) .and. &
            ((j+jc).ge.1 .and. (j+jc).le.jmax) .and. &
            ((k+kc).ge.1 .and. (k+kc).le.kmax) .and. &
            .not.(ic.eq.0 .and. jc.eq.0 .and. kc.eq.0) ) then
          !if it is inside the domain, set the pointer to the neighbour
          octree%layers(l)%lcells(i,j,k)%neighbours(ic,jc,kc)%p =>  &
             octree%layers(l)%lcells(i+ic,j+jc,k+kc)
        endif

      enddo; enddo; enddo !neighbours ic,jc,kc

      !initialize few things for each cell
      !(most of these actions are performed at the beginning of each timestep
      ! however rely on de-allocating and re-allocating without check for
      ! speed, so things are allocated to zero here)
      allocate(octree%layers(l)%lcells(i,j,k)%cell_parts(0))
      allocate(octree%layers(l)%lcells(i,j,k)%leaf_neigh(0))
      octree%layers(l)%lcells(i,j,k)%npart = 0
      allocate(octree%layers(l)%lcells(i,j,k)%cell_pans(0))
      octree%layers(l)%lcells(i,j,k)%npan = 0
      octree%layers(l)%lcells(i,j,k)%active = .false.
      octree%layers(l)%lcells(i,j,k)%leaf = .false.
      allocate(octree%layers(l)%lcells(i,j,k)%interaction_list(0) )
      !call octree%layers(l)%lcells(i,j,k)%mp%init(octree%pexp)

    enddo; enddo; enddo !layer cells i,j,k
  enddo
  !PROFILE
  t1 = dust_time()
  write(msg,'(A,F9.3,A)') 'Initialized neighbours in: ' , t1 - t0,' s.'
  if(sim_param%debug_level.ge.5) call printout(msg) 


  ! == Set the interaction list
  !first level: interaction list is all the elements which are not neighbours
  imax=nbox(1); jmax=nbox(2); kmax=nbox(3);
  !cycle on the elements on the level
  do k = 1,kmax; do j = 1,jmax; do i = 1,imax
    !cycle again on all the cells on first level
    do kc = 1,kmax; do jc = 1,jmax; do ic = 1,imax
      indx = (/ic,jc,kc/)
      if(any(abs(indx - octree%layers(1)%lcells(i,j,k)%cart_index)&
                                                              .gt.1)) then
        !If it is not a neighbour, push it in the interaction list
        call push_ptr(octree%layers(1)%lcells(i,j,k)%interaction_list, &
        octree%layers(1)%lcells(ic,jc,kc))
      endif
    enddo; enddo; enddo !layer cells i,j,k
  enddo; enddo; enddo !layer cells i,j,k
 

  !PROFILE
  t0 = dust_time()
  !second level and downwards: the interaction list are all the children of
  !parent which are not a neighbour of the cell
  do l = 2,nlevels
    !cycle on the elements on the level
    do k=1,octree%ncl(3,l); do j=1,octree%ncl(2,l); do i = 1,octree%ncl(1,l)
      !cycle on all the neighbours of the parent
      ip_list = 0
!DIR$ IVDEP
      do kc = -1,1; do jc = -1,1; do ic = -1,1
        if (associated(octree%layers(l)%lcells(i,j,k)%parent%p%&
                                                  neighbours(ic,jc,kc)%p)) then
          ! if the neighbour of the parent exists, cycle on all the childs
          do child = 1, 8
            !Index of the child of the parent neighbour
            indx = octree%layers(l)%lcells(i,j,k)%parent%p%&
                            neighbours(ic,jc,kc)%p%children(child)%p%cart_index
            if(any(abs(indx - octree%layers(l)%lcells(i,j,k)%cart_index)&
                                                                  .gt.1)) then
              !If the parent neighbour child is not a neighbour =)
              !push it in the interaction list
              !call push_ptr(octree%layers(l)%lcells(i,j,k)%interaction_list, &
              !       octree%layers(l)%lcells(i,j,k)%parent%p%&
              !       neighbours(ic,jc,kc)%p%children(child)%p)
              ip_list = ip_list + 1
              inter_list(ip_list)%p => octree%layers(l)%lcells(i,j,k)%parent%p%&
                                      neighbours(ic,jc,kc)%p%children(child)%p
              !> write cell and interaction cells 
            endif
          enddo !child
        endif
      enddo; enddo; enddo !parents neighbours ic,jc,kc

        call push_ptr(octree%layers(l)%lcells(i,j,k)%interaction_list, &
              inter_list(1:ip_list))

    enddo; enddo; enddo !layer cells i,j,k
  enddo
  
  !PROFILE
  t1 = dust_time()
  write(msg,'(A,F9.3,A)') 'Initialized interaction lists in: ' , t1 - t0,' s.'
  if(sim_param%debug_level.ge.5) call printout(msg)


  !pre-build all the kernel derivatives for cell-cell interactions
  !first level can have many cells, must be treated separately

  octree%layers(1)%ker_der_len = max(octree%nbox,(/3,3,3/))
  allocate(octree%layers(1)%ker_der&
      ( -octree%layers(1)%ker_der_len(1):octree%layers(1)%ker_der_len(1),&
        -octree%layers(1)%ker_der_len(2):octree%layers(1)%ker_der_len(2),&
        -octree%layers(1)%ker_der_len(3):octree%layers(1)%ker_der_len(3)))

  do k=-octree%layers(1)%ker_der_len(3), octree%layers(1)%ker_der_len(3)
  do j=-octree%layers(1)%ker_der_len(2), octree%layers(1)%ker_der_len(2)
  do i=-octree%layers(1)%ker_der_len(1), octree%layers(1)%ker_der_len(1)
    if(any(abs((/i,j,k/)) .ge. 2)) then 
      call octree%layers(1)%ker_der(i,j,k)%&
        compute_der(octree%layers(1)%cell_size*real((/-i,-j,-k/),wp), &
        octree%delta, octree%pexp_der)
      !write(*,*) 'ker_der', i,j,k, octree%layers(1)%ker_der(i,j,k)%D(1,:)
    endif 
  enddo; enddo; enddo


  ! In all the other levels there can't be more than +-3 cells of distance
  ! in the interaction list
  do l=2, nlevels
    allocate(octree%layers(l)%ker_der(-3:3,-3:3,-3:3)) !> 7 7 7
    !write(*,*) 'shape', l, shape(octree%layers(l)%ker_der)
    !cycle on all the possible interactions (interaction list cannot go farther
    !than +-3 cells in the same layer)
    do k=-3,3; do j=-3,3; do i=-3,3
      !> check if any of |i|, |j| or |k| are greater then 2 -> belongs to the interaction list 
      if(any(abs((/i,j,k/)) .ge. 2)) then 
        !> create idx to ker_der

        call octree%layers(l)%ker_der(i,j,k)%&    ! distance from previous cell 
        compute_der(octree%layers(l)%cell_size*real((/-i,-j,-k/),wp), &
        octree%delta, octree%pexp_der) 
        
        !write(*,*) 'ker_der', i , j, k, octree%layers(l)%ker_der(i,j,k)%Dc(1,1,:)
      endif
    enddo; enddo; enddo
  enddo

  !unpack (just to test) 
  !call unpack_octree(octree, octree_cen, octree_children, octree_parents, & 
  !                  octree_neighbours, octree_interaction_list, nofcell) 
  !stop 
end subroutine initialize_octree

!> Unpack the octree structure in array form for the GPU kernel 
subroutine unpack_octree(octree, octree_cen, octree_children, octree_parents, & 
                        octree_neighbours, octree_interaction_list, ncells_tot)

  type(t_octree),          intent(inout) :: octree 
  !real(wp), allocatable,  intent(out) :: octree_cell_size(:) 
  ! maybe it is better to add the matrix to the octree structure (clean code)
  real(wp), allocatable,  intent(out) :: octree_cen(:,:) 
  integer,  allocatable,  intent(out) :: octree_children(:, :)  
  integer,  allocatable,  intent(out) :: octree_parents(:)
  integer,  allocatable,  intent(out) :: octree_neighbours(:,:)
  integer,  allocatable,  intent(out) :: octree_interaction_list(:,:)  
  integer,                intent(out) :: ncells_tot

  integer :: l, i, j, k, ic, jc, kc, p, icc, icp, jj, idx_cell
  integer :: imax, jmax, kmax, icn, jcn, indx(3)
  integer :: nlevels, nbox(3)

  ncells_tot = octree%ncells_tot
  nbox = octree%nbox 
  nlevels = octree%nlevels
  allocate(octree_cen(ncells_tot,                       3)); octree_cen = 0.0_wp 
  allocate(octree_parents(ncells_tot                     )); octree_parents = 0
  allocate(octree_children(ncells_tot,                  8)); octree_children = 0 
  allocate(octree_neighbours(octree%nleaves,               27)); octree_neighbours = 0 
  !> just to stay safe 

  !allocate(octree_interaction_list(ncells_tot, ncells_tot)); octree_interaction_list = 0
  !> first level 
  icc = 0 
  icp = 0 
  do k = 1, nbox(3); do j = 1, nbox(2); do i = 1, nbox(1) 
    icc = icc + 1
    ! idx_cell
    octree%layers(1)%lcells(i,j,k)%idx_cell = icc 
    octree_cen(icc, :) = octree%layers(1)%lcells(i,j,k)%cen 
  enddo; enddo; enddo 

  do l = 2, nlevels 
    do k = 1,octree%ncl(3,l-1)
      do j = 1,octree%ncl(2,l-1)
        do i = 1,octree%ncl(1,l-1)
          do kc = 1,2; do jc = 1,2; do ic = 1,2
            icc = icc + 1
            !> center 
            octree_cen(icc, :) = &
            octree%layers(l)%lcells(2*(i-1)+ic,2*(j-1)+jc,2*(k-1)+kc)%cen
            !> idx_cell
            octree%layers(l)%lcells(2*(i-1)+ic,2*(j-1)+jc,2*(k-1)+kc)%idx_cell = icc 
            !> parent 
            octree_parents(icc) = octree%layers(l-1)%lcells(i,j,k)%idx_cell 
          enddo; enddo; enddo 
          icp = icp + 1 
          !> children: each parent has 8 children 
          do jj = 1, 8 
            octree_children(icp, jj) = octree%layers(l-1)%lcells(i,j,k)%children(jj)%p%idx_cell
          enddo 
        enddo 
      enddo
    enddo
  enddo

  !> neighbours
  !icn = 0  
  !jcn = 0 
  !do l = 1, nlevels 
  !  imax=octree%ncl(1,l); jmax=octree%ncl(2,l); kmax=octree%ncl(3,l);
  !  !cycle on the elements on the level
  !  do k = 1,kmax; do j = 1, jmax; do i = 1,imax
  !    !cycle on all the possible neighbours
  !    icn = icn + 1
  !    do kc = -1, 1; do jc = -1, 1; do ic = -1, 1; 
  !      jcn = jcn + 1 
  !      if( ((i+ic).ge.1 .and. (i+ic).le.imax) .and. &
  !          ((j+jc).ge.1 .and. (j+jc).le.jmax) .and. &
  !          ((k+kc).ge.1 .and. (k+kc).le.kmax) .and. &
  !          .not.(ic.eq.0 .and. jc.eq.0 .and. kc.eq.0) ) then 
  !        octree_neighbours(icn, jcn) = octree%layers(l)%lcells(i+ic,j+jc,k+kc)%idx_cell 
  !      endif 
  !    enddo; enddo; enddo
  !    !> reset jcn 
  !    jcn = 0 
  !  enddo; enddo; enddo
  !enddo 

  
  !> interaction list 
  !idx_cell = 0 
  !do l = 1,nlevels      
  !  do k= 1, octree%ncl(3,l); do j=1,octree%ncl(2,l); do i = 1,octree%ncl(1,l)
  !    idx_cell = idx_cell + 1
  !    do  jj = 1, size(octree%layers(l)%lcells(i,j,k)%interaction_list) 
  !      octree_interaction_list(idx_cell,jj) = &
  !          octree%layers(l)%lcells(i,j,k)%interaction_list(jj)%p%idx_cell
  !    enddo
  !  enddo; enddo; enddo
  !enddo

  !> kernel derivatives 


  !> debug  
  !write(*,*) 'ncells_tot', ncells_tot 
  !!> print cen (ok)
  !do i = 1, ncells_tot
  !  write(*,*) 'cen', i, octree_cen(i, :)
  !enddo
  
  !> print parent (ok)
  !do i = 1, ncells_tot
  !  write(*,*) 'parent', i, octree_parents(i)
  !enddo
  
  !> print children (ok)
  !do i = 1, ncells_tot
  !  write(*,*) 'children', i, octree_children(i, :) 
  !enddo 

  !> print neighbours (seems ok)
  !do i = 1, octree%nleaves
  !  write(*,*) 'neighbours', i, octree_neighbours(i, :)
  !enddo

  !> print interaction list (seems ok)
  !do i = 1, ncells_tot
  !  write(*,*) 'interaction list', i, octree_interaction_list(i, :)
  !enddo


end subroutine unpack_octree

!----------------------------------------------------------------------
!> Destroy a wake panels type by simply passing it as intent(out)
subroutine destroy_octree(octree)
  type(t_octree), intent(out) :: octree


end subroutine

!> Sort particles inside the octree grid
subroutine sort_particles(wparts, n_prt, octree)
 type(t_vortpart), intent(inout), target :: wparts(:)
 integer, intent(inout) :: n_prt
 type(t_octree), intent(inout), target :: octree

 integer :: ip, ipp
 integer :: idx(3)
 real(wp) :: csize
 integer :: l, i,j,k, child, ic,jc,kc
 integer :: ll, nl
 logical :: got_leaves, got_branches
 integer :: nprt, iq
 real(wp) :: redistr(3), vort(3)
 character(len=*), parameter :: this_sub_name = 'sort_particles'

  !PROFILE
  t0 = dust_time()

  ll = octree%nlevels
  csize = octree%layers(ll)%cell_size


  !set all the cells to empty
  do l = 1,ll
    !cycle on the elements on the level
!$omp parallel do collapse(3) private(i,j,k) schedule(dynamic)
    do k=1,octree%ncl(3,l); do j=1,octree%ncl(2,l); do i = 1,octree%ncl(1,l)
      call reset_cell(octree%layers(l)%lcells(i,j,k))
    enddo; enddo; enddo !layer cells i,j,k
!$omp end parallel do
  enddo

  !to stay on the safe side, nullify all the leaves pointers
!$omp parallel do private(l)
  do l=1,size(octree%leaves)
    nullify(octree%leaves(l)%p)
  enddo
!$omp end parallel do

  !cycle on all the particles
  !TODO: make this parallel too, but pay attention to the race conditions
  ipp = 0
  do ip=1,n_prt
    ipp = ipp + 1
    do while(wparts(ipp)%free)
        ipp = ipp +1
        if(ipp .gt. size(wparts)) &
        call internal_error(this_sub_name, this_mod_name, &
        'not enough non-free particles while sorting')
    enddo
    !check in which cell at the lowest level it is located
    idx = ceiling((wparts(ipp)%cen-octree%xmin)/csize)

    !check that we are not sorting things outside the octree
    if(any(idx.le.0).or.any(idx.gt.shape(octree%layers(ll)%lcells))) then
      write(msg,*) 'Sorted particle resulted outside octree box at: ',&
                    wparts(ipp)%cen
      call error(this_sub_name, this_mod_name, msg)
    endif

    !add the particle to the lowest level
    octree%layers(ll)%lcells(idx(1),idx(2),idx(3))%npart = &
                    octree%layers(ll)%lcells(idx(1),idx(2),idx(3))%npart + 1
    call push_ptr(octree%layers(ll)%lcells(idx(1),idx(2),idx(3))%cell_parts, &
                  wparts(ipp))
    octree%layers(ll)%lcells(idx(1),idx(2),idx(3))%ave_vortmag =  &
      octree%layers(ll)%lcells(idx(1),idx(2),idx(3))%ave_vortmag + &
      wparts(ipp)%mag

  enddo

  nl = 0 !initialize the counter of the leaves
  !Bottom level: just check if are leaves
!$omp parallel do collapse(3) private(i,j,k)
  do k=1,octree%ncl(3,ll); do j=1,octree%ncl(2,ll); do i = 1,octree%ncl(1,ll)
    if( (octree%layers(ll)%lcells(i,j,k)%npart .ge. min_part_4_cell) .or. &
        ll .eq. 1) then !if last level is first, all are leaves
      !mark as leaf
      call set_leaf(octree%layers(ll)%lcells(i,j,k), octree%leaves, nl, &
                                                            octree%pexp)
    endif
  enddo; enddo; enddo !layer cells i,j,k
!$omp end parallel do


  !From the second to last level upwards
  do l = ll-1,1,-1
    !cycle on the elements on the level
!$omp parallel do collapse(3) private(i,j,k,got_leaves, got_branches, child)
    do k=1,octree%ncl(3,l); do j=1,octree%ncl(2,l); do i = 1,octree%ncl(1,l)

      !cycle on the children, gather the number of particles and if are
      !leaves
      got_leaves = .false.
      got_branches = .false.
      do child = 1,8
        if(octree%layers(l)%lcells(i,j,k)%children(child)%p%leaf) &
                                                          got_leaves = .true.
        if(octree%layers(l)%lcells(i,j,k)%children(child)%p%branch) &
                                                        got_branches = .true.
        octree%layers(l)%lcells(i,j,k)%npart = &
              octree%layers(l)%lcells(i,j,k)%npart + &
              octree%layers(l)%lcells(i,j,k)%children(child)%p%npart
        !push all the particles pointers
        call push_ptr(octree%layers(l)%lcells(i,j,k)%cell_parts, &
        octree%layers(l)%lcells(i,j,k)%children(child)%p%cell_parts)
      enddo !child

      !check how we need to flag the cell
      if(got_leaves .or. got_branches) then
        !Some of the children are leaves or branches, all which is not
        !set becomes leaf, the cell becomes branch
        do child = 1,8
          if(.not. octree%layers(l)%lcells(i,j,k)%children(child)%p%leaf &
          .and. .not. octree%layers(l)%lcells(i,j,k)%children(child)&
                                                          %p%branch) then
            call set_leaf(octree%layers(l)%lcells(i,j,k)%children(child)%p, &
                      octree%leaves, nl, octree%pexp)
          endif
        enddo
        call set_branch(octree%layers(l)%lcells(i,j,k), octree%pexp)
      else
        !None of the children are leaves nor branches
        !Particles have alerady been inherited, just flag the rest inactive
        do child = 1,8
          call set_inactive(octree%layers(l)%lcells(i,j,k)%children(child)%p)
        enddo
        !then check if itself it is a leaf
        if( (octree%layers(l)%lcells(i,j,k)%npart .ge. min_part_4_cell) &
        .or. l .eq. 1) then !if last level is first, all are leaves
          if (octree%layers(l)%lcells(i,j,k)%idx_cell .eq. 359) then 
              write(*,*) 'leaf_3'
            endif
          call set_leaf(octree%layers(l)%lcells(i,j,k), &
                      octree%leaves, nl, octree%pexp)
        endif
      endif
    enddo; enddo; enddo !layer cells i,j,k
!$omp end parallel do
  enddo

  !Last dive down the levels to set the leaf neighbours
  do l = 2,ll
    !cycle on the elements on the level
!$omp parallel do collapse(3) private(i,j,k,ic,kc,jc) schedule(dynamic)
    do k=1,octree%ncl(3,l); do j=1,octree%ncl(2,l); do i = 1,octree%ncl(1,l)
    if(octree%layers(l)%lcells(i,j,k)%active) then
      !1) get the leaf neighbours from the parent if it exists
      !if(associated(octree%layers(l)%lcells(i,j,k)%parent%p)) then
        call push_ptr(octree%layers(l)%lcells(i,j,k)%leaf_neigh, &
                      octree%layers(l)%lcells(i,j,k)%parent%p%leaf_neigh, nl)
      !endif
      !2) If one of my parent neighbours is a leaf, push it into my leaf neigh
      do kc = -1,1; do jc = -1,1; do ic = -1,1
        if(associated(octree%layers(l)%lcells(i,j,k)%parent%p%&
                                              neighbours(ic,jc,kc)%p)) then
          if(octree%layers(l)%lcells(i,j,k)%parent%p%&
                                            neighbours(ic,jc,kc)%p%leaf) then
            call push_ptr(octree%layers(l)%lcells(i,j,k)%leaf_neigh, &
              octree%layers(l)%lcells(i,j,k)%parent%p%neighbours(ic,jc,kc)%p, nl)
          endif
        endif
      enddo; enddo; enddo !neighbour cells ic,jc,kc
    endif !active
    enddo; enddo; enddo !layer cells i,j,k
!$omp end parallel do
  enddo

  octree%nleaves = nl

  !PROFILE
  t1 = dust_time()
  
end subroutine sort_particles


!----------------------------------------------------------------------



!----------------------------------------------------------------------

!> Calculate the multipole and local expansion in all the cells
subroutine calculate_multipole(part,octree)
  type(t_vortpart_p), intent(in), target :: part(:)
  type(t_octree), intent(inout) :: octree

  integer :: i, j, k, lv, l, child, il
  integer :: ll, n_mp
  integer :: idx_diff(3)
  real(t_realtime) :: tsta , tend

  tsta = dust_time()
  ll = octree%nlevels
  
  !For all the leaves, calculate the multipole coefficients
  !PROFILE
  t0 = dust_time()
!$omp parallel do private(lv) schedule(guided)
  do lv = 1, octree%nleaves
    call octree%leaves(lv)%p%mp%leaf_M(&
              octree%leaves(lv)%p%cen, &
              octree%leaves(lv)%p%cell_parts, &
              octree%leaves(lv)%p%npart, &
              octree%pexp  )
  enddo
!$omp end parallel do
  !PROFILE
  t1 = dust_time()
  write(msg,'(A,F9.3,A)') 'Calculated multipoles in leaves in: ' , t1 - t0,' s.'
  call printout(msg)


  !layer by layer (except the last, in which are only leaves or inactive)
  !perform multipole to multipole
  !PROFILE
  t00 = dust_time()
  do l = ll-1,1,-1
    !cycle on the elements on the level
    !PROFILE
    t0 = dust_time()
!$omp parallel do collapse(3) private(i,j,k,child)
    do k=1,octree%ncl(3,l); do j=1,octree%ncl(2,l); do i = 1,octree%ncl(1,l)
      if(octree%layers(l)%lcells(i,j,k)%active .and. &
        octree%layers(l)%lcells(i,j,k)%branch) then
        !if it is active and is a branch perform the M2M from all the
        !children
        do child = 1,8
          call octree%layers(l)%lcells(i,j,k)%mp%M2M(&
              octree%layers(l)%lcells(i,j,k)%cen, &
              octree%layers(l)%lcells(i,j,k)%children(child)%p%mp, &
              octree%layers(l)%lcells(i,j,k)%children(child)%p%cen, &
              octree%pexp )
        enddo !child
      endif
    enddo; enddo; enddo !layer cells i,j,k
!$omp end parallel do
  enddo !l
  !PROFILE
  t1 = dust_time()
  write(msg,'(A,F9.3,A)') 'Calculated M2M in: ' , t1 - t0,' s.'
  call printout(msg)


  !from the top, interact in the interaction list, then pass to the children
  !(if not already at the lowest level)
  t0 = dust_time()
  do l = 1, ll

  !PROFILE
!$omp parallel do collapse(3) private(i,j,k,il,idx_diff) schedule(dynamic,16)
    do k=1,octree%ncl(3,l); do j=1,octree%ncl(2,l); do i = 1,octree%ncl(1,l)
      if(octree%layers(l)%lcells(i,j,k)%active) then
        !> if it is active perform M2L with all the interaction list
        do il = 1, size(octree%layers(l)%lcells(i,j,k)%interaction_list)
          idx_diff = octree%layers(l)%lcells(i,j,k)%interaction_list(il)%p%cart_index - &
                    (/i,j,k/)
          
          !write(*,*) 'idx_diff', idx_diff
          if(octree%layers(l)%lcells(i,j,k)%interaction_list(il)%p%active) then
          call octree%layers(l)%lcells(i,j,k)%mp%M2L(&
              octree%layers(l)%ker_der(idx_diff(1), idx_diff(2), idx_diff(3)), &
              octree%pexp, &
              octree%pexp_der, &
              octree%layers(l)%lcells(i,j,k)%interaction_list(il)%p%mp)
              !write(*,*) 'mp%b', il, i, j, k, octree%layers(l)%lcells(i,j,k)%mp%b(:,1)
          endif
        enddo !il
      endif
    enddo; enddo; enddo !layer cells i,j,k
    
!$omp end parallel do
  !PROFILE
  enddo 

  t1 = dust_time()
  write(msg,'(A, F9.3,A)') 'Calculated M2L layer in: ' , t1 - t0,' s.'
  !if(sim_param%debug_level.ge.5) 
  call printout(msg)

  t0 = dust_time()
  !PROFILE
  do l = 1, ll
!$omp parallel do collapse(3) private(i,j,k,child) schedule(dynamic)
    do k=1,octree%ncl(3,l); do j=1,octree%ncl(2,l); do i = 1,octree%ncl(1,l)
      if(octree%layers(l)%lcells(i,j,k)%active .and. l.lt. ll) then
        !if active and not in the bottom layer, bring down the local expansion
        ! to the children
        do child = 1,8
          if(octree%layers(l)%lcells(i,j,k)%children(child)%p%active) then
            call octree%layers(l)%lcells(i,j,k)%children(child)%p%mp%L2L(&
                  octree%layers(l)%lcells(i,j,k)%children(child)%p%cen, &
                  octree%layers(l)%lcells(i,j,k)%mp, &
                  octree%layers(l)%lcells(i,j,k)%cen, &
                  octree%pexp )
          endif

        enddo !child
        !write(*,*) 'octree%layers(l)%lcells(i,j,k)%p%mp%c(:,1)', & 
        !    octree%layers(l)%lcells(i,j,k)%idx_cell, & 
        !    octree%layers(l)%lcells(i,j,k)%mp%b(2, :) 
      endif
    enddo; enddo; enddo !layer cells i,j,k
!$omp end parallel do
  
  !PROFILE
  enddo ! layers  
  t1 = dust_time()
  write(msg,'(A,F9.3,A)') 'Calculated L2L layer  in: ' , t1 - t0,' s.'
  call printout(msg)
  
  
  ! here the output is b, c for all leaves  todo unpack them 
  tend = dust_time()
  octree%t_mp = tend-tsta
  !PROFILE
  t11 = dust_time()
  write(msg,'(A,F9.3,A)') 'Calculated Multipole in all layers in: ' , t11 - t00,' s.'
  if(sim_param%debug_level.ge.5) call printout(msg)

end subroutine calculate_multipole

!----------------------------------------------------------------------

subroutine apply_multipole_optimized_CPU(part, octree)
  type(t_vortpart_p), intent(in), target :: part(:)
  type(t_octree), intent(inout)          :: octree

  integer               :: i, j, k, lv, ip, ipp, m, ie, iln
  real(wp)              :: Rnorm2, vel(3), pos(3), v(3) 
  real(wp)              :: stretch(3), stretch_alone(3), str(3), alpha(3), dir(3)
  real(wp), allocatable :: velv(:,:), stretchv(:,:), rotuv(:,:)
  real(wp)              :: grad(3,3)
  real(t_realtime)      :: tsta , tend
  real(wp)              :: turbvisc, ave_ros
  real(wp)              :: rotu(3), ru(3)

  real(wp)              :: grad_elem(3,3) , stretch_elem(3)

  tsta = dust_time()
  !for all the leaves apply the local expansion and then local interactions
  t0 = dust_time()

!$omp parallel do private(lv, ip, ie, vel, pos, m, i, j, k, ipp, Rnorm2, &
!$omp& v, stretch, stretch_alone, str, grad, alpha, dir, velv, stretchv, ave_ros, &
!$omp& grad_elem, stretch_elem, iln, rotuv, rotu, ru) schedule(dynamic)
  do lv = 1, octree%nleaves
    !I am on a leaf, cycle on all the particles inside the leaf
    allocate(velv(3,octree%leaves(lv)%p%npart),&
              stretchv(3,octree%leaves(lv)%p%npart), &
              rotuv(3,octree%leaves(lv)%p%npart))

    ave_ros = 0.0_wp

!$omp simd private(vel, stretch, stretch_alone, str, grad, pos, alpha, dir, m) reduction(+:ave_ros)
  do ip = 1, octree%leaves(lv)%p%npart
    if(.not. octree%leaves(lv)%p%cell_parts(ip)%p%free) then
      vel = 0.0_wp
      stretch = 0.0_wp
      stretch_alone = 0.0_wp
      grad = 0.0_wp
      rotu = 0.0_wp
      pos = octree%leaves(lv)%p%cell_parts(ip)%p%cen 
      alpha = octree%leaves(lv)%p%cell_parts(ip)%p%mag * &
              octree%leaves(lv)%p%cell_parts(ip)%p%dir
      dir = octree%leaves(lv)%p%cell_parts(ip)%p%dir
      ! first apply the local multipole expansion
      do m = 1, size(octree%leaves(lv)%p%mp%b,2)
        
        vel = vel + &
              octree%leaves(lv)%p%mp%b(:,m)* &
              product((pos-octree%leaves(lv)%p%cen)**octree%pexp%pwr(:,m))
        !if (lv .eq. 1 .and. ip .eq. 1 ) then
!
        !  write(*,*) 'm                   ', m
        !  write(*,*) 'pwr                 ', octree%pexp%pwr(:,m)
        !  write(*,*) 'p_mp_b              ', octree%leaves(lv)%p%mp%b(:,m)
        !  write(*,*) 'dist                ', pos - octree%leaves(lv)%p%cen
        !  write(*,*) 'product_multipole   ', &
        !  product((pos-octree%leaves(lv)%p%cen)**octree%pexp%pwr(:,m))
        !  write(*,*) 'vel                 ', vel
        !endif 
        !stretching: grad_ij = d u_j / d x_i (transpose) 
        grad = grad + octree%leaves(lv)%p%mp%c(:,:,m)* &
                product((pos-octree%leaves(lv)%p%cen)**octree%pexp%pwr(:,m)) 
      enddo
      
      velv(:,ip) = vel
      
      str = matmul(alpha, transpose(grad))
      !if (lv .eq. 1 .and. ip .eq. 1) then 
      !  write(*,*) 'str', str
      !endif 
      stretch = stretch + str
      stretchv(:,ip) = stretch
      rotu(1) = grad(2,3) - grad(3,2)
      rotu(2) = grad(3,1) - grad(1,3)
      rotu(3) = grad(1,2) - grad(2,1) 
      !if (lv .eq. 1 .and. ip .eq. 1) then 
      !  write(*,*) 'rotu', rotu
      !endif

      rotuv(:,ip) = rotu
      !> not needed (used just for turbvisc) 
      ave_ros = ave_ros + sum((0.5_wp*(grad+transpose(grad)))**2)
    endif
  enddo !ip in the leave 
!$omp end simd

    if(sim_param%use_vd)  then
      if(octree%leaves(lv)%p%npart .gt. 0) then
        ave_ros = ave_ros/real(octree%leaves(lv)%p%npart,wp)
      endif
    endif

    do ip = 1, octree%leaves(lv)%p%npart
      if(.not. octree%leaves(lv)%p%cell_parts(ip)%p%free) then
!
      vel = velv(:,ip)
      stretch = stretchv(:,ip)
      stretch_alone = stretchv(:,ip)
      grad = 0.0_wp
      rotu  = rotuv(:,ip)
      pos = octree%leaves(lv)%p%cell_parts(ip)%p%cen
      alpha = octree%leaves(lv)%p%cell_parts(ip)%p%mag * &
              octree%leaves(lv)%p%cell_parts(ip)%p%dir
      dir = octree%leaves(lv)%p%cell_parts(ip)%p%dir
      !if(sim_param%use_tv) then
      !  !turbvisc = (0.11_wp*sim_param%VortexRad)**2 * &
      !  !           sqrt(2.0_wp*ave_ros)
      !  octree%leaves(lv)%p%cell_parts(ip)%p%turbvisc = &
      !                (0.11_wp*octree%leaves(lv)%p%cell_parts(ip)%p%r_Vortex)**2 * &
      !                sqrt(2.0_wp*ave_ros)
      !else
      octree%leaves(lv)%p%cell_parts(ip)%p%turbvisc = 0.0_wp
      !endif
      !octree%leaves(lv)%p%cell_parts(ip)%p%turbvisc = ! turbvisc
!
!
      !! then interact with all the neighbouring cell particles
      do k=-1,1; do j=-1,1; do i=-1,1
        if(associated(octree%leaves(lv)%p%neighbours(i,j,k)%p)) then
          if(octree%leaves(lv)%p%neighbours(i,j,k)%p%active) then
            
            do ipp = 1, octree%leaves(lv)%p%neighbours(i,j,k)%p%npart 
              call octree%leaves(lv)%p%neighbours(i,j,k)%p%cell_parts(ipp)%p&
                    %compute_quantities(pos, alpha,  octree%leaves(lv)%p%cell_parts(ip)%p%r_Vortex , &
                                        v, str, ru)
              vel = vel + v * one_4pi
              stretch = stretch + str*one_4pi
              stretch_alone = stretch_alone + str*one_4pi
              rotu = rotu + ru*one_4pi
              
              !> diffusion 
              call octree%leaves(lv)%p%neighbours(i,j,k)%p%cell_parts(ipp)%p&
                    %compute_diffusion(pos, alpha, octree%leaves(lv)%p%cell_parts(ip)%p%r_Vortex, &
                    octree%leaves(lv)%p%cell_parts(ip)%p%vol, str)
              !write(*,*) 'diff', str!*2.0_wp*sim_param%nu_inf
              stretch = stretch +str*(2.0_wp*sim_param%nu_inf + octree%leaves(lv)%p%cell_parts(ip)%p%turbvisc)
            enddo
          endif
        endif
      enddo; enddo; enddo
!
    !  !interact with the leaf neighbours
      do iln = 1,size(octree%leaves(lv)%p%leaf_neigh)
        do ipp = 1,octree%leaves(lv)%p%leaf_neigh(iln)%p%npart
          call  octree%leaves(lv)%p%leaf_neigh(iln)%p%cell_parts(ipp)%p&
                  %compute_quantities(pos, alpha,  octree%leaves(lv)%p%cell_parts(ip)%p%r_Vortex, &
                                      v, str, ru)
          vel = vel + v*one_4pi
          stretch = stretch + str*one_4pi
          stretch_alone = stretch_alone + str*one_4pi
          rotu = rotu + ru*one_4pi
          
          !> diffusion 
          call octree%leaves(lv)%p%leaf_neigh(iln)%p%cell_parts(ipp)%p&
                %compute_diffusion(pos, alpha, octree%leaves(lv)%p%cell_parts(ip)%p%r_Vortex, &
                octree%leaves(lv)%p%cell_parts(ip)%p%vol, str)
          !write(*,*) 'diff', str ! *2.0_wp*sim_param%nu_inf
          stretch = stretch + str*(2.0_wp*sim_param%nu_inf+octree%leaves(lv)%p%cell_parts(ip)%p%turbvisc)
        enddo
      enddo
!
      !finally interact with the particles inside the cell
      do ipp = 1, octree%leaves(lv)%p%npart
        if (ipp .ne. ip) then
          call octree%leaves(lv)%p%cell_parts(ipp)%p%&
                compute_quantities(pos, alpha,  octree%leaves(lv)%p%cell_parts(ip)%p%r_Vortex, &
                                  v, str, ru) 
          vel = vel + v*one_4pi
          stretch = stretch + str*one_4pi
          stretch_alone = stretch_alone + str*one_4pi
          rotu = rotu + ru*one_4pi
          !write(*,*) 'ru', ru*one_4pi
          !> diffusion 
          call octree%leaves(lv)%p%cell_parts(ipp)%p%compute_diffusion(pos, &
                alpha, octree%leaves(lv)%p%cell_parts(ip)%p%r_Vortex,&
                octree%leaves(lv)%p%cell_parts(ip)%p%vol, str)
          !write(*,*) 'diff', str !*2.0_wp*sim_param%nu_inf
          stretch = stretch + str*(2.0_wp*sim_param%nu_inf+octree%leaves(lv)%p%cell_parts(ip)%p%turbvisc)
        endif
      enddo
!
    !  !at last, add the free stream velocity
      vel = vel + variable_wind(pos, sim_param%time)
      octree%leaves(lv)%p%cell_parts(ip)%p%vel = vel
      !evolve the intensity in time
      octree%leaves(lv)%p%cell_parts(ip)%p%stretch = stretch
      octree%leaves(lv)%p%cell_parts(ip)%p%stretch_alone = stretch_alone
      octree%leaves(lv)%p%cell_parts(ip)%p%rotu = rotu
!
    endif
    enddo
    deallocate(velv, stretchv, rotuv)
  enddo
!$omp end parallel do
  t1 = dust_time()
  write(msg,'(A,F9.3,A)') 'Calculated leaves interactions in: ' , t1 - t0,' s.'
  if(sim_param%debug_level.ge.5) call printout(msg)
  tend = dust_time()
  octree%t_lv = tend-tsta
  if(sim_param%use_dyn_layers) then
    if(real(octree%t_lv/octree%t_mp, wp) .gt. sim_param%LeavesTimeRatio .and. &
        octree%nlevels .lt. sim_param%NMaxOctreeLevels) then
      !call add_layer(octree)
    endif
  endif

end subroutine apply_multipole_optimized_CPU

subroutine unpack_particles(octree, n_prt, n_interaction, octree_leaf_cen, part_idx_unsorted, &
                            part_idx_start, part_intlist_idx, part_intlist_npart)

  type(t_octree), intent(inout), target     :: octree
  integer,               intent(in)         :: n_prt
  integer,               intent(out)        :: n_interaction         
  real(c_float),   allocatable, intent(out) :: octree_leaf_cen(:) 
  integer(c_int),  allocatable, intent(out) :: part_idx_unsorted(:), part_idx_start(:)
  integer(c_int),  allocatable, intent(out) :: part_intlist_idx(:), part_intlist_npart(:)

  integer :: lv, idx_start, ip, ipp, idx_p, idx_q, npart_interact, i, j, k, iln
  integer :: ntot_interaction 
  character(len=*), parameter :: this_sub_name = 'unpack_sorted_particles'
  

  !> array where the first column is the leaf index, the second is the cell associated to the leaf
  !> and the third is the number of particles in the cell
  !allocate(octree_leaves(octree%nleaves, 3)); octree_leaves = 0  
  !allocate(octree_neighbours(octree%nleaves, 27)); octree_neighbours = 0
  !npart_max = -1
  !nleaf_neigh_max = -1 
  !do lv = 1, octree%nleaves
  !  octree_leaves_idx_cell(lv) = octree%leaves(lv)%p%idx_cell
  !  octree_leaves_npart(lv) = octree%leaves(lv)%p%npart 
  !enddo

  !> leaves centers
  
!!$omp parallel do private(lv)
!  do lv = 1, octree%nleaves
!    octree_leaf_cen((lv-1)*3 + 1) = octree%leaves(lv)%p%cen(1) !real(octree%leaves(lv)%p%cen, kind=4) 
!    octree_leaf_cen((lv-1)*3 + 2) = octree%leaves(lv)%p%cen(2) !real(octree%leaves(lv)%p%cen, kind=4) 
!    octree_leaf_cen((lv-1)*3 + 3) = octree%leaves(lv)%p%cen(3) !real(octree%leaves(lv)%p%cen, kind=4) 
!  enddo
!!$omp end parallel do 

  ! get the particles id of each cell
  ! to save memory we create three arrays:
  ! 1) octree_cell_particles_id: constains the id of the particles in the cell 
  !       form by a series of arrays (tmp) each of them has the length of npart in the cell.
  !       in the end we move all the particles id in a single array (move_alloc) 
  ! 2) octree_cell_npart: contains the number of particles in the cell; has length ncells_tot 
  ! 3) octree_cell_start: contains the starting index (in vector octree_cell_particles_id) 
  !    of first particle in the cell; has length ncells_tot  
  
  idx_start = 1
  idx_p = 1 
  npart_interact = 0 
  n_interaction = 0
  allocate(part_idx_unsorted(n_prt)); part_idx_unsorted = 0 
  allocate(part_idx_start(n_prt));    part_idx_start = 0 
  allocate(part_intlist_npart(n_prt)); part_intlist_npart = 0 
  allocate(octree_leaf_cen(n_prt*3)); octree_leaf_cen = 0.0_wp 

  do lv = 1, octree%nleaves

    do ip = 1, octree%leaves(lv)%p%npart
      if(.not. octree%leaves(lv)%p%cell_parts(ip)%p%free) then

      part_idx_unsorted(idx_p) = octree%leaves(lv)%p%cell_parts(ip)%p%id 
      part_idx_start(idx_p) = idx_start
      octree_leaf_cen((idx_p-1)*3 + 1) = octree%leaves(lv)%p%cen(1)
      octree_leaf_cen((idx_p-1)*3 + 2) = octree%leaves(lv)%p%cen(2)
      octree_leaf_cen((idx_p-1)*3 + 3) = octree%leaves(lv)%p%cen(3) 

      !> then interact with all the neighbouring cell particles
      do k=-1,1; do j=-1,1; do i=-1,1
        if(associated(octree%leaves(lv)%p%neighbours(i,j,k)%p)) then
          if(octree%leaves(lv)%p%neighbours(i,j,k)%p%active) then
            do ipp = 1, octree%leaves(lv)%p%neighbours(i,j,k)%p%npart 
              npart_interact = npart_interact + 1
            enddo
          endif
        endif
      enddo; enddo; enddo

      !interact with the leaf neighbours
      do iln = 1,size(octree%leaves(lv)%p%leaf_neigh)
        do ipp = 1,octree%leaves(lv)%p%leaf_neigh(iln)%p%npart
          npart_interact = npart_interact + 1
        enddo
      enddo

      !finally interact with the particles inside the cell
      do ipp = 1, octree%leaves(lv)%p%npart
        if (ipp .ne. ip) then
          npart_interact = npart_interact + 1
        endif
      enddo
      part_intlist_npart(idx_p) = npart_interact 
      idx_p = idx_p + 1 !> idx_p is the index of the particle in the unsorted array  
      n_interaction = idx_start + npart_interact 
      idx_start = n_interaction 
      npart_interact = 0 !> reset the number of particles to interact with 
    endif
    enddo
  enddo

  allocate(part_intlist_idx(n_interaction-1)); part_intlist_idx = 0
  idx_q = 1
  !> repeat cycle to fill the part_intlist_idx
  do lv = 1, octree%nleaves
    do ip = 1, octree%leaves(lv)%p%npart
      if(.not. octree%leaves(lv)%p%cell_parts(ip)%p%free) then

      ! then interact with all the neighbouring cell particles
      do k=-1,1; do j=-1,1; do i=-1,1
        if(associated(octree%leaves(lv)%p%neighbours(i,j,k)%p)) then
          if(octree%leaves(lv)%p%neighbours(i,j,k)%p%active) then
            do ipp = 1, octree%leaves(lv)%p%neighbours(i,j,k)%p%npart 
              part_intlist_idx(idx_q) = octree%leaves(lv)%p%neighbours(i,j,k)%p%cell_parts(ipp)%p%id
              idx_q = idx_q + 1   
            enddo
          endif
        endif
      enddo; enddo; enddo

      !> interact with the leaf neighbours
      do iln = 1,size(octree%leaves(lv)%p%leaf_neigh)
        do ipp = 1,octree%leaves(lv)%p%leaf_neigh(iln)%p%npart
          part_intlist_idx(idx_q) = octree%leaves(lv)%p%leaf_neigh(iln)%p%cell_parts(ipp)%p%id
          idx_q = idx_q + 1
        enddo
      enddo

      !finally interact with the particles inside the cell
      do ipp = 1, octree%leaves(lv)%p%npart
        if (ipp .ne. ip) then
          part_intlist_idx(idx_q) = octree%leaves(lv)%p%cell_parts(ipp)%p%id
          idx_q = idx_q + 1 
        endif
      enddo 
    endif
    enddo
  enddo


end subroutine unpack_particles


!----------------------------------------------------------------------
subroutine unpack_multipole(octree, n_prt, p_mp_b, p_mp_c, p_pexp_pwr, size_exp_octree) 
  type(t_octree), intent(in) :: octree
  integer,               intent(in) :: n_prt
  real(c_float), allocatable, intent(out) :: p_mp_b(:)
  real(c_float), allocatable, intent(out) :: p_mp_c(:)
  integer(c_int),  allocatable, intent(out) :: p_pexp_pwr(:)
  integer(c_int),               intent(out) :: size_exp_octree

  integer :: m, j, lv, ip
  ! Size of the local multipole expansion
  size_exp_octree = size(octree%leaves(1)%p%mp%b,2)

  
  !> Allocate multiple expasion arrays
  allocate(p_mp_b(3*size_exp_octree*n_prt)); p_mp_b = 0.0_wp
  allocate(p_mp_c(9*size_exp_octree*n_prt)); p_mp_c = 0.0_wp
  allocate(p_pexp_pwr(3*size_exp_octree)); p_pexp_pwr = 0.0_wp
  
  !> Unpack the multipole expansion arrays for all leaves TODO: move this to a subroutine
  do m = 1, size_exp_octree
    p_pexp_pwr((m - 1)*3 + 1) = real(octree%pexp%pwr(1,m), kind=4) !octree%pexp%pwr(1,m) 
    p_pexp_pwr((m - 1)*3 + 2) = real(octree%pexp%pwr(2,m), kind=4) !octree%pexp%pwr(2,m) 
    p_pexp_pwr((m - 1)*3 + 3) = real(octree%pexp%pwr(3,m), kind=4) !octree%pexp%pwr(3,m) 
  enddo

  j = 1
  do lv = 1, octree%nleaves
    do ip = 1, octree%leaves(lv)%p%npart
      do m = 1, size_exp_octree
        !> b 
        p_mp_b((j - 1)*3 + 1) = real(octree%leaves(lv)%p%mp%b(1,m), kind=4) !octree%leaves(lv)%p%mp%b(1,m) ! 
        p_mp_b((j - 1)*3 + 2) = real(octree%leaves(lv)%p%mp%b(2,m), kind=4) !octree%leaves(lv)%p%mp%b(2,m) ! 
        p_mp_b((j - 1)*3 + 3) = real(octree%leaves(lv)%p%mp%b(3,m), kind=4) !octree%leaves(lv)%p%mp%b(3,m) ! 
        !> c (if use stretch)
        if (sim_param%use_vs) then
          p_mp_c((j - 1)*9 + 1) = real(octree%leaves(lv)%p%mp%c(1,1,m), kind=4) !octree%leaves(lv)%p%mp%c(1,1,m)  ! 
          p_mp_c((j - 1)*9 + 2) = real(octree%leaves(lv)%p%mp%c(1,2,m), kind=4) !octree%leaves(lv)%p%mp%c(1,2,m)  ! 
          p_mp_c((j - 1)*9 + 3) = real(octree%leaves(lv)%p%mp%c(1,3,m), kind=4) !octree%leaves(lv)%p%mp%c(1,3,m)  ! 
          p_mp_c((j - 1)*9 + 4) = real(octree%leaves(lv)%p%mp%c(2,1,m), kind=4) !octree%leaves(lv)%p%mp%c(2,1,m)  ! 
          p_mp_c((j - 1)*9 + 5) = real(octree%leaves(lv)%p%mp%c(2,2,m), kind=4) !octree%leaves(lv)%p%mp%c(2,2,m)  ! 
          p_mp_c((j - 1)*9 + 6) = real(octree%leaves(lv)%p%mp%c(2,3,m), kind=4) !octree%leaves(lv)%p%mp%c(2,3,m)  ! 
          p_mp_c((j - 1)*9 + 7) = real(octree%leaves(lv)%p%mp%c(3,1,m), kind=4) !octree%leaves(lv)%p%mp%c(3,1,m)  ! 
          p_mp_c((j - 1)*9 + 8) = real(octree%leaves(lv)%p%mp%c(3,2,m), kind=4) !octree%leaves(lv)%p%mp%c(3,2,m)  ! 
          p_mp_c((j - 1)*9 + 9) = real(octree%leaves(lv)%p%mp%c(3,3,m), kind=4) !octree%leaves(lv)%p%mp%c(3,3,m)  !      
        endif 
        j = j + 1 
      enddo
    enddo 
  enddo

end subroutine unpack_multipole


subroutine apply_multipole_optimized_GPU(n_prt, max_prt, cen, dir, rVortex, mag, vol, octree, &
                                        result_vel, result_rotu, result_stretch, result_diff)
  interface
    subroutine apply_multipole_gpu(n_prt, max_prt, n_interaction, size_exp_octree, part_idx_unsorted, &
                                  part_idx_start, part_intlist_npart, part_intlist_idx,      &
                                  octree_leaf_cen,                                           &
                                  p_mp_b, p_mp_c, p_pexp_pwr,                                &
                                  cen, dir, rVortex, mag, vol,                               &
                                  use_vs, use_divfilt, use_vd, two_nu_inf,                   & 
                                  result_vel, result_rotu, result_stretch, result_diff)      & 
                                  bind(C, name = "apply_multipole_gpu")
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
    end subroutine apply_multipole_gpu
  end interface

  type(t_octree),                  intent(inout):: octree
  integer(c_int),                  intent(in)   :: n_prt, max_prt
  real(c_float),                   intent(in)   :: cen(:), dir(:)
  real(c_float),                   intent(in)   :: rVortex(:), mag(:), vol(:)
  real(c_float),                   intent(out)  :: result_vel(:)
  real(c_float),                   intent(out)  :: result_rotu(:)
  real(c_float),                   intent(out)  :: result_stretch(:)
  real(c_float),                   intent(out)  :: result_diff(:) 

  integer(c_int),   target,        allocatable :: part_idx_unsorted(:), part_idx_start(:)
  integer(c_int),   target,        allocatable :: part_intlist_npart(:), part_intlist_idx(:) 
  real(c_float),    target,        allocatable :: octree_leaf_cen(:) 
  real(c_float),    target,        allocatable :: p_mp_b(:), p_mp_c(:)
  integer(c_int),   target,        allocatable :: p_pexp_pwr(:) 
  integer(c_int),    target                    :: size_exp_octree, n_interaction
  !integer                :: idx_start, p_idx, p_idx_vec, q_idx, q_idx_vec 
  integer                :: ip, iq, n_prt_p, m
  !integer                :: mult_grad_idx, mult_vel_idx
  !real(wp)               :: cen_leaf(3), pos_p(3), pos_q(3), dir_p(3), dir_q(3)
  !real(wp)               :: alpha_p(3), alpha_q(3), dist(3)
  !real(wp)               :: rVortex_p, vol_p, rVortex_q, vol_q
  !real(wp)               :: pwr(3), prod_multipole, grad(9) 
  !real(wp)               :: b(3), c(9), v(3), str(3), ru(3), df(3)  
  real(t_realtime)       :: tsta , tend, t_unpack
  logical(c_bool)        :: use_vs, use_divfilt, use_vd
  real(c_float)          :: two_nu_inf 

  use_vs = sim_param%use_vs
  use_divfilt = sim_param%use_divfilt
  use_vd = sim_param%use_vd 
  two_nu_inf = 2.0_wp*sim_param%nu_inf
  !> profile 
  t_unpack = dust_time()
  call unpack_particles(octree, n_prt, n_interaction, octree_leaf_cen, part_idx_unsorted, &
                        part_idx_start, part_intlist_idx, part_intlist_npart) 
  t_unpack = dust_time() - t_unpack
  write(*,*) 'Unpacked particles in: ' , t_unpack,' s.'

  !> profile
  t_unpack = dust_time()
  call unpack_multipole(octree, n_prt, p_mp_b, p_mp_c, p_pexp_pwr, size_exp_octree) 
  t_unpack = dust_time() - t_unpack
  write(*,*) 'Unpacked multipole in: ' , t_unpack,' s.' 
  
  !> profile
  tsta = dust_time()
  ! write(*,*) 'cen_cpu', cen(1), cen(2), cen(3) 
  ! write(*,*) 'dir_cpu', dir(1), dir(2), dir(3)
  ! write(*,*) 'rVortex_cpu', rVortex(1)
  ! write(*,*) 'mag_cpu', mag(1)
  ! write(*,*) 'vol_cpu', vol(1)
  ! write(*,*) 'n_interaction', n_interaction 
  ! do ip = 1, n_interaction-1
  !   !write(*,*) 'part_idx_unsorted', part_idx_unsorted(ip)
  !   !write(*,*) 'part_idx_start', part_idx_start(ip)
  !   !write(*,*) 'part_intlist_npart', part_intlist_npart(ip)
  !   write(*,*) 'part_intlist_idx', part_intlist_idx(ip)
  ! enddo

  call apply_multipole_gpu(n_prt, max_prt, n_interaction-1, size_exp_octree, part_idx_unsorted, &
                          part_idx_start, part_intlist_npart, part_intlist_idx,      &
                          octree_leaf_cen,                                           &
                          p_mp_b, p_mp_c, p_pexp_pwr,                                &
                          cen, dir, rVortex, mag, vol,                               &
                          use_vs, use_divfilt, use_vd, two_nu_inf,                   & 
                          result_vel, result_rotu, result_stretch, result_diff)       
  tend = dust_time()
  write(*,*) 'Calculated P2P interactions in: ' , tend - tsta,' s.'  
  !> debug output
  !do ip = 1, n_prt 
  !  write(*,*) 'result_vel  ', result_vel(ip*3 - 2), result_vel(ip*3 - 1), result_vel(ip*3)
  !  !write(*,*) 'result_rotu ', result_rotu(ip*3 - 2), result_rotu(ip*3 - 1), result_rotu(ip*3)
  !  !write(*,*) 'result_stretch', result_stretch(ip*3 - 2), result_stretch(ip*3 - 1), result_stretch(ip*3)
  !  !write(*,*) 'result_diff', result_diff(ip*3 - 2), result_diff(ip*3 - 1), result_diff(ip*3)
  !enddo

  !do ip = 1, n_prt 
  !  !> can it stay in cpu? profile ..  
  !  cen_leaf(1) = octree_leaf_cen((ip - 1) * 3 + 1)
  !  cen_leaf(2) = octree_leaf_cen((ip - 1) * 3 + 2)
  !  cen_leaf(3) = octree_leaf_cen((ip - 1) * 3 + 3)
!
  !  p_idx  = part_idx_unsorted(ip)
  !  ! number of particles to interact with << n_prt 
  !  n_prt_p = part_intlist_npart(ip)  
  !  !> get index start 
  !  idx_start = part_idx_start(ip) 
  !  p_idx_vec = (p_idx - 1)*3  
  !  !> get the particle position
  !  pos_p(1) = cen(p_idx_vec + 1)  
  !  pos_p(2) = cen(p_idx_vec + 2)
  !  pos_p(3) = cen(p_idx_vec + 3) 
  !  !> get the particle direction
  !  dir_p(1) = dir(p_idx_vec + 1)
  !  dir_p(2) = dir(p_idx_vec + 2)
  !  dir_p(3) = dir(p_idx_vec + 3)
  !  !> get the particle intensity 
  !  alpha_p(1) = mag(p_idx) * dir_p(1)
  !  alpha_p(2) = mag(p_idx) * dir_p(2)
  !  alpha_p(3) = mag(p_idx) * dir_p(3)
  !  !  !    
  !  !> get the particle radius
  !  rVortex_p = rVortex(p_idx)
  !  !> get the particle volume
  !  vol_p = vol(p_idx)
  !  
  !  !> distance between the particle and the leaf center 
  !  dist(1) = pos_p(1) - cen_leaf(1)
  !  dist(2) = pos_p(2) - cen_leaf(2)
  !  dist(3) = pos_p(3) - cen_leaf(3)
!
  !  grad = 0.0_wp 
  !  !> multipole expansion 
  !  do m = 1, size_exp_octree
  !    !> velocity 
  !    ! In C++ this would be:
  !    ! multipole_idx = lv*3*size_exp_octree + m*3 
  !    mult_vel_idx = (ip - 1)*3*size_exp_octree + (m - 1)*3
  !    b(1) = p_mp_b(mult_vel_idx + 1)
  !    b(2) = p_mp_b(mult_vel_idx + 2)
  !    b(3) = p_mp_b(mult_vel_idx + 3)
!
  !    !> gradient 
  !    mult_grad_idx = (ip - 1)*9*size_exp_octree + (m - 1)*9
  !    c(1) = p_mp_c(mult_grad_idx + 1)
  !    c(2) = p_mp_c(mult_grad_idx + 2)
  !    c(3) = p_mp_c(mult_grad_idx + 3)
  !    c(4) = p_mp_c(mult_grad_idx + 4)
  !    c(5) = p_mp_c(mult_grad_idx + 5)
  !    c(6) = p_mp_c(mult_grad_idx + 6)
  !    c(7) = p_mp_c(mult_grad_idx + 7)
  !    c(8) = p_mp_c(mult_grad_idx + 8)
  !    c(9) = p_mp_c(mult_grad_idx + 9) 
  !    
  !    !> exponents 
  !    pwr(1) = p_pexp_pwr((m - 1)*3 + 1)
  !    pwr(2) = p_pexp_pwr((m - 1)*3 + 2)
  !    pwr(3) = p_pexp_pwr((m - 1)*3 + 3) 
!
  !    prod_multipole =  (dist(1)**real(pwr(1),wp)) * & 
  !                      (dist(2)**real(pwr(2),wp)) * & 
  !                      (dist(3)**real(pwr(3),wp))   
!
  !    !> velocity 
  !    result_vel(p_idx_vec + 1) = result_vel(p_idx_vec + 1) + b(1)*prod_multipole 
  !    result_vel(p_idx_vec + 2) = result_vel(p_idx_vec + 2) + b(2)*prod_multipole
  !    result_vel(p_idx_vec + 3) = result_vel(p_idx_vec + 3) + b(3)*prod_multipole 
  !    
  !    !> gradient 
  !    grad(1) = grad(1) + c(1)*prod_multipole 
  !    grad(2) = grad(2) + c(2)*prod_multipole
  !    grad(3) = grad(3) + c(3)*prod_multipole
  !    grad(4) = grad(4) + c(4)*prod_multipole
  !    grad(5) = grad(5) + c(5)*prod_multipole
  !    grad(6) = grad(6) + c(6)*prod_multipole
  !    grad(7) = grad(7) + c(7)*prod_multipole
  !    grad(8) = grad(8) + c(8)*prod_multipole
  !    grad(9) = grad(9) + c(9)*prod_multipole  
  !    
  !  enddo 
!
  !  !> stretch alpha*grad^T 
  !  result_stretch(p_idx_vec + 1) = result_stretch(p_idx_vec + 1) &
  !                                    + alpha_p(1)*grad(1) + alpha_p(2)*grad(2) + alpha_p(3)*grad(3)
  !  result_stretch(p_idx_vec + 2) = result_stretch(p_idx_vec + 2) &
  !                                    + alpha_p(1)*grad(4) + alpha_p(2)*grad(5) + alpha_p(3)*grad(6)
  !  result_stretch(p_idx_vec + 3) = result_stretch(p_idx_vec + 3) &
  !                                    + alpha_p(1)*grad(7) + alpha_p(2)*grad(8) + alpha_p(3)*grad(9) 
!
  !  !> gradcross 
  !  result_rotu(p_idx_vec + 1) = grad(6) - grad(8) ! grad(2,3) - grad(3,2) 
  !  result_rotu(p_idx_vec + 2) = grad(7) - grad(3) ! grad(3,1) - grad(1,3)
  !  result_rotu(p_idx_vec + 3) = grad(2) - grad(4) ! grad(1,2) - grad(2,1) 
!
  !  do iq = 1, n_prt_p 
  !    q_idx = part_intlist_idx(idx_start + iq - 1)
  !    q_idx_vec = (q_idx - 1)*3
  !    !> get the particle position
  !    pos_q(1) = cen(q_idx_vec + 1)  
  !    pos_q(2) = cen(q_idx_vec + 2)
  !    pos_q(3) = cen(q_idx_vec + 3) 
  !    !> get the particle direction
  !    dir_q(1) = dir(q_idx_vec + 1)
  !    dir_q(2) = dir(q_idx_vec + 2)
  !    dir_q(3) = dir(q_idx_vec + 3)
  !    !> get the particle intensity 
  !    alpha_q(1) = mag(q_idx) * dir_q(1)
  !    alpha_q(2) = mag(q_idx) * dir_q(2)
  !    alpha_q(3) = mag(q_idx) * dir_q(3)
  !    !> get the particle radius
  !    rVortex_q = rVortex(q_idx)
  !    !> get the particle volume
  !    vol_q = vol(q_idx)   
  !    !> apply the interaction 
  !    call compute_quantities_vortpart_test(pos_q, rVortex_q, &
  !                                          dir_q, mag(q_idx),     & 
  !                                          pos_p, alpha_p, rVortex_p,  &
  !                                          vol_p, vol_q, & 
  !                                          v, str, ru, df)
  !    !> store the results 
  !    result_vel(p_idx_vec + 1) = result_vel(p_idx_vec + 1) + v(1)*one_4pi
  !    result_vel(p_idx_vec + 2) = result_vel(p_idx_vec + 2) + v(2)*one_4pi
  !    result_vel(p_idx_vec + 3) = result_vel(p_idx_vec + 3) + v(3)*one_4pi
  !    result_rotu(p_idx_vec + 1) = result_rotu(p_idx_vec + 1) + ru(1)*one_4pi
  !    result_rotu(p_idx_vec + 2) = result_rotu(p_idx_vec + 2) + ru(2)*one_4pi
  !    result_rotu(p_idx_vec + 3) = result_rotu(p_idx_vec + 3) + ru(3)*one_4pi
  !    result_stretch(p_idx_vec + 1) = result_stretch(p_idx_vec + 1) + str(1)*one_4pi
  !    result_stretch(p_idx_vec + 2) = result_stretch(p_idx_vec + 2) + str(2)*one_4pi
  !    result_stretch(p_idx_vec + 3) = result_stretch(p_idx_vec + 3) + str(3)*one_4pi
  !    result_diff(p_idx_vec + 1) = result_diff(p_idx_vec + 1) + df(1)*2.0_wp*sim_param%nu_inf
  !    result_diff(p_idx_vec + 2) = result_diff(p_idx_vec + 2) + df(2)*2.0_wp*sim_param%nu_inf
  !    result_diff(p_idx_vec + 3) = result_diff(p_idx_vec + 3) + df(3)*2.0_wp*sim_param%nu_inf
  !  enddo 
  !enddo 

  deallocate(part_idx_unsorted, part_idx_start, part_intlist_npart, part_intlist_idx)
  deallocate(octree_leaf_cen, p_mp_b, p_mp_c, p_pexp_pwr) 


endsubroutine apply_multipole_optimized_GPU 






!subroutine apply_multipole_optimized_GPU(total_particles, cen, dir, rVortex, mag, vol, octree, &
!                                        result_vel, result_rotu, result_stretch, result_diff)
!  use iso_c_binding
!  interface
!    subroutine UpdateFMM(&
!        nleaves, &
!        p_octree_leaves, octree_leaves_row, octree_leaves_col, &
!        p_octree_leaf_cen, octree_leaf_cen_row, octree_leaf_cen_col, &
!        size_exp_octree, &
!        p_octree_neighbours, octree_neighbours_row, octree_neighbours_col, &
!        ncells_tot, &
!        octree_cell_start, &
!        octree_cell_npart, &
!        octree_cell_particles_id_size, & 
!        octree_cell_particles_id, &
!        p_octree_leaf_neigh, octree_leaf_neigh_row, octree_leaf_neigh_col, &
!        p_mp_b, &
!        p_mp_c, &
!        p_pexp_pwr, &
!        total_particles, &
!        cen,& 
!        dir,& 
!        rVortex,&
!        mag, & 
!        vol, &
!        result_vel, &
!        result_rotu,&
!        result_stretch, & 
!        result_diff, &
!        use_vs, &
!        use_divfilt, & 
!        use_vd, &
!        nu_inf) bind(C, name="UpdateFMM")
!      use iso_c_binding
!      ! integer and bool
!      integer(c_int), value, intent(in) :: nleaves, size_exp_octree, total_particles, ncells_tot, &
!                                           octree_cell_particles_id_size
!      logical(c_bool), value, intent(in) :: use_vs, use_divfilt, use_vd
!      real(c_float), value, intent(in) :: nu_inf
!      ! integer row and columns 
!      integer(c_int), value, intent(in) :: octree_leaves_row, octree_leaves_col
!      integer(c_int), value, intent(in) :: octree_leaf_cen_row, octree_leaf_cen_col
!      integer(c_int), value, intent(in) :: octree_neighbours_row, octree_neighbours_col
!      integer(c_int), value, intent(in) :: octree_leaf_neigh_row, octree_leaf_neigh_col
!      ! matrix 
!      type(c_ptr), intent(in), value :: p_octree_leaves
!      type(c_ptr), intent(in), value :: p_octree_leaf_cen
!      type(c_ptr), intent(in), value :: p_octree_neighbours
!      type(c_ptr), intent(in), value :: p_octree_leaf_neigh
!      ! array input
!      integer(c_int), dimension(*), intent(in) :: octree_cell_start, octree_cell_npart, &
!                                                  octree_cell_particles_id, p_pexp_pwr
!                                                  
!      real(c_float), dimension(*), intent(in) :: p_mp_b, p_mp_c, &
!                                                 cen,dir,rVortex,mag,vol
!      ! array output
!      real(c_float), dimension(*), intent(out) :: result_vel, result_rotu, result_stretch, result_diff
!    end subroutine UpdateFMM
!  end interface
!  real(wp),           intent(in)         :: cen(:), dir(:)
!  real(wp),           intent(in)         :: rVortex(:), mag(:), vol(:)
!  type(t_octree),     intent(inout)      :: octree
!  real(wp),           intent(out)        :: result_vel(:)
!  real(wp),           intent(out)        :: result_rotu(:)
!  real(wp),           intent(out)        :: result_stretch(:)
!  real(wp),           intent(out)        :: result_diff(:)
!
!  integer               :: i, j, k, s,x, lv, ip, ipp, m, ie, iln
!  real(wp)              :: grad(9), b(3), c(9), pwr(3), cen_leaf(3)
!  real(wp)              :: prod_multipole
!  real(t_realtime)      :: tsta , tend, t_unpack, t_gpu
!  real(wp)              :: rotu(3), ru(3), vel(3), v(3), stretch(3), str(3), diff(3), df(3)  
!  real(wp)              :: pos_p(3), pos_q(3), alpha_p(3), alpha_q(3) 
!  real(wp)              :: dir_p(3), dir_q(3), dist(3) 
!  real(wp)              :: vol_p, vol_q, rVortex_p, rVortex_q
!  integer               :: cen_idx, mult_vel_idx, mult_grad_idx
!
!  integer               :: ncells_tot, nleaves, size_exp_octree, idx, part_idx
!  integer, allocatable  :: particle_cell_id(:)
!  integer, allocatable  :: particle_id(:)  
!  real(wp), allocatable :: p_mp_b(:), p_mp_c(:), p_pexp_pwr(:)
!
!  integer,  allocatable, target :: octree_leaves(:,:)
!  real(wp), allocatable         :: octree_leaf_cen(:,:)
!  integer,  allocatable, target :: octree_neighbours(:,:) 
!  integer,  allocatable, target :: octree_leaf_neigh(:,:)
!  integer,  allocatable         :: octree_cell_npart(:), octree_cell_particles_id(:), octree_cell_start(:)  
!  integer                       :: part_q_idx, part_p_idx, n_of_particles, in, part_start_idx
!  integer                       :: neigh_idx, cell_idx, cell_n_particles, cell_neigh_idx
!  integer                       :: part_p_start_idx, part_q_start_idx
!  
!  real(c_float), allocatable, target :: p_octree_leaf_cen(:,:)
!  real(c_float), allocatable :: p_mp_b_t(:), p_mp_c_t(:)
!  integer(c_int), allocatable :: p_pexp_pwr_t(:)
!  real(c_float), allocatable :: cen_t(:),dir_t(:), rVortex_t(:)
!  real(c_float), allocatable :: mag_t(:),vol_t(:)
!  real(c_float), allocatable :: result_vel_t(:),result_rotu_t(:)
!  real(c_float), allocatable :: result_stretch_t(:),result_diff_t(:)
!  logical(c_bool) :: use_vs, use_divfilt, use_vd 
!  integer(c_int) :: total_particles
!  real(c_float) :: nu_inf
!
!  tsta = dust_time()
!  !for all the leaves apply the local expansion and then local interactions
!  t0 = dust_time()
!
!  !> profile 
!  t_unpack = dust_time()
!  call unpack_sorted_particles(octree, octree_leaves, &  
!                              octree_neighbours, octree_leaf_neigh, octree_leaf_cen, &
!                              octree_cell_particles_id, octree_cell_npart, octree_cell_start) 
!  t_unpack = dust_time() - t_unpack
!  write(*,*) 'Unpacked particles in: ' , t_unpack,' s.'
!  
!  !> profile
!  t_unpack = dust_time()
!  call unpack_multipole(octree, p_mp_b, p_mp_c, p_pexp_pwr, size_exp_octree, nleaves) 
!  t_unpack = dust_time() - t_unpack
!  write(*,*) 'Unpacked multipole in: ' , t_unpack,' s.'
!  
!  p_octree_leaf_cen = real(octree_leaf_cen, kind=4)
!  p_mp_b_t = real(p_mp_b, kind=4)
!  p_mp_c_t = real(p_mp_c, kind=4)
!  p_pexp_pwr_t = int(p_pexp_pwr)
!  cen_t = real(cen, kind=4)
!  dir_t = real(dir, kind=4)
!  rVortex_t = real(rVortex, kind=4)
!  mag_t = real(mag, kind=4)
!  vol_t = real(vol, kind=4)
!  result_vel_t = real(result_vel, kind=4)
!  result_rotu_t = real(result_rotu, kind=4)
!  result_stretch_t = real(result_stretch, kind=4)
!  result_diff_t = real(result_diff, kind=4)
!  use_vs = sim_param%use_vs
!  use_divfilt = sim_param%use_divfilt
!  use_vd  =sim_param%use_vd
!  nu_inf =sim_param%nu_inf
!
!  !t_gpu = dust_time()
!
!  call UpdateFMM(nleaves, c_loc(octree_leaves),  size(octree_leaves, 1), size(octree_leaves, 2), &
!    c_loc(p_octree_leaf_cen),  size(p_octree_leaf_cen,1),  size(p_octree_leaf_cen,2), &
!    size_exp_octree, &
!    c_loc(octree_neighbours), size(octree_neighbours,1), size(octree_neighbours,2), &
!    size(octree_cell_start), &
!    octree_cell_start, &
!    octree_cell_npart, &
!    size(octree_cell_particles_id), &
!    octree_cell_particles_id, &
!    c_loc(octree_leaf_neigh), size(octree_leaf_neigh,1),size( octree_leaf_neigh,2), &
!    p_mp_b_t, &
!    p_mp_c_t, &
!    p_pexp_pwr_t, &
!    total_particles, &
!    cen_t,& 
!    dir_t,& 
!    rVortex_t,&
!    mag_t, & 
!    vol_t, &
!    result_vel_t, &
!    result_rotu_t,&
!    result_stretch_t, & 
!    result_diff_t, &
!    use_vs, &
!    use_divfilt, & 
!    use_vd, &
!    nu_inf)
!  !t_gpu = dust_time() - t_gpu
!  !write(*,*) 'GPU calculation in: ' , t_gpu,' s.'
!
!
!  do i = 1,20
!    write(*,*) result_diff_t((i - 1)*3 + 1)
!  enddo
!  !> some boolean flags  (they can be always true)
!  !use_vs = sim_param%use_vs
!  !use_divfilt = sim_param%use_divfilt
!  !use_vd = sim_param%use_vd
!  !do lv = 1, nleaves
!  !  !I am on a leaf, cycle on all the particles inside the leaf
!  !  ! get corresponding cell 
!  !  cell_idx = octree_leaves(lv, 2) 
!  !  part_p_start_idx = octree_cell_start(cell_idx) !> get the index of the first particle in the neighbour cell 
!  !  cell_n_particles = octree_cell_npart(cell_idx) !> get the number of particles in the neighbour cell      
!  !  if (cell_n_particles .gt. 0) then  
!  !  do ip = 1, cell_n_particles !> number of particles in the leaf
!  !    !> get the index of the particle 
!  !    part_p_idx = octree_cell_particles_id(part_p_start_idx + ip - 1) 
!  !    !> reset variable to zero 
!  !    vel     = 0.0_wp
!  !    stretch = 0.0_wp
!  !    diff    = 0.0_wp
!  !    grad    = 0.0_wp ! 1*9 (vector form) 
!  !    rotu    = 0.0_wp
!  !    
!  !    !> get the particle position
!  !    pos_p(1) = cen((part_p_idx - 1)*3 + 1)  
!  !    pos_p(2) = cen((part_p_idx - 1)*3 + 2)
!  !    pos_p(3) = cen((part_p_idx - 1)*3 + 3) 
!  !    !> get the particle direction
!  !    dir_p(1) = dir((part_p_idx - 1)*3 + 1)
!  !    dir_p(2) = dir((part_p_idx - 1)*3 + 2)
!  !    dir_p(3) = dir((part_p_idx - 1)*3 + 3)
!  !    !> get the particle intensity 
!  !    alpha_p(1) = mag(part_p_idx) * dir_p(1)
!  !    alpha_p(2) = mag(part_p_idx) * dir_p(2)
!  !    alpha_p(3) = mag(part_p_idx) * dir_p(3)
!  !    
!  !    !> get the particle radius
!  !    rVortex_p = rVortex(part_p_idx)
!  !    !> get the particle volume
!  !    vol_p = vol(part_p_idx) 
!!
!  !    !> get center of leaf
!  !    cen_leaf(1) = octree_leaf_cen(lv, 1)  
!  !    cen_leaf(2) = octree_leaf_cen(lv, 2)
!  !    cen_leaf(3) = octree_leaf_cen(lv, 3)
!!
!  !    !> distance between particle and leaf cen 
!  !    dist(1) = pos_p(1) - cen_leaf(1)
!  !    dist(2) = pos_p(2) - cen_leaf(2)
!  !    dist(3) = pos_p(3) - cen_leaf(3)
!!
!  !    !> apply the local multipole expansion
!  !    do m = 1, size_exp_octree
!  !      !> velocity 
!  !      ! In C++ this would be:
!  !      ! multipole_idx = lv*3*size_exp_octree + m*3 
!  !      mult_vel_idx = (lv - 1)*3*size_exp_octree + (m - 1)*3
!  !      b(1) = p_mp_b(mult_vel_idx + 1)
!  !      b(2) = p_mp_b(mult_vel_idx + 2)
!  !      b(3) = p_mp_b(mult_vel_idx + 3)
!!
!  !      !> gradient 
!  !      mult_grad_idx = (lv - 1)*9*size_exp_octree + (m - 1)*9
!  !      c(1) = p_mp_c(mult_grad_idx + 1)
!  !      c(2) = p_mp_c(mult_grad_idx + 2)
!  !      c(3) = p_mp_c(mult_grad_idx + 3)
!  !      c(4) = p_mp_c(mult_grad_idx + 4)
!  !      c(5) = p_mp_c(mult_grad_idx + 5)
!  !      c(6) = p_mp_c(mult_grad_idx + 6)
!  !      c(7) = p_mp_c(mult_grad_idx + 7)
!  !      c(8) = p_mp_c(mult_grad_idx + 8)
!  !      c(9) = p_mp_c(mult_grad_idx + 9) 
!  !      
!  !      !> exponents 
!  !      pwr(1) = p_pexp_pwr((m - 1)*3 + 1)
!  !      pwr(2) = p_pexp_pwr((m - 1)*3 + 2)
!  !      pwr(3) = p_pexp_pwr((m - 1)*3 + 3) 
!!
!  !      prod_multipole = (dist(1)**pwr(1))*(dist(2)**pwr(2))*(dist(3)**pwr(3))  
!!
!  !      !> velocity 
!  !      vel(1) = vel(1) + b(1)*prod_multipole 
!  !      vel(2) = vel(2) + b(2)*prod_multipole
!  !      vel(3) = vel(3) + b(3)*prod_multipole 
!  !      
!  !      !> gradient 
!  !      grad(1) = grad(1) + c(1)*prod_multipole 
!  !      grad(2) = grad(2) + c(2)*prod_multipole
!  !      grad(3) = grad(3) + c(3)*prod_multipole
!  !      grad(4) = grad(4) + c(4)*prod_multipole
!  !      grad(5) = grad(5) + c(5)*prod_multipole
!  !      grad(6) = grad(6) + c(6)*prod_multipole
!  !      grad(7) = grad(7) + c(7)*prod_multipole
!  !      grad(8) = grad(8) + c(8)*prod_multipole
!  !      grad(9) = grad(9) + c(9)*prod_multipole  
!  !      
!  !    enddo 
!!
!  !    !> stretch alpha*grad^T 
!  !    stretch(1) = stretch(1) + alpha_p(1)*grad(1) + alpha_p(2)*grad(2) + alpha_p(3)*grad(3)
!  !    stretch(2) = stretch(2) + alpha_p(1)*grad(4) + alpha_p(2)*grad(5) + alpha_p(3)*grad(6)
!  !    stretch(3) = stretch(3) + alpha_p(1)*grad(7) + alpha_p(2)*grad(8) + alpha_p(3)*grad(9) 
!!
!  !    !> gradcross 
!  !    rotu(1) = grad(6) - grad(8) ! grad(2,3) - grad(3,2) 
!  !    rotu(2) = grad(7) - grad(3) ! grad(3,1) - grad(1,3)
!  !    rotu(3) = grad(2) - grad(4) ! grad(1,2) - grad(2,1) 
!!
!  !    !> interact with all the neighbouring cell particles 
!  !    do in = 1, size(octree_neighbours, 2)            ! maximum number of neigh cell 
!  !      neigh_idx = octree_neighbours(lv, in)          !> get the index of the neighbour cell
!  !      if (neigh_idx .ne. 0) then 
!  !        part_start_idx = octree_cell_start(neigh_idx) !> get the index of the first particle in the neighbour !cell 
!  !        n_of_particles = octree_cell_npart(neigh_idx) !> get the number of particles in the neighbour cell
!  !        do ipp = 1, n_of_particles
!  !          !> get particles idx 
!  !          part_q_idx = octree_cell_particles_id(part_start_idx + ipp - 1)   
!  !          !> get quantities of the particle 
!  !          pos_q(1) = cen((part_q_idx - 1)*3 + 1)
!  !          pos_q(2) = cen((part_q_idx - 1)*3 + 2)
!  !          pos_q(3) = cen((part_q_idx - 1)*3 + 3)
!  !          dir_q(1) = dir((part_q_idx - 1)*3 + 1)
!  !          dir_q(2) = dir((part_q_idx - 1)*3 + 2)
!  !          dir_q(3) = dir((part_q_idx - 1)*3 + 3)
!  !          alpha_q(1) = mag(part_q_idx)*dir_q(1)
!  !          alpha_q(2) = mag(part_q_idx)*dir_q(2)
!  !          alpha_q(3) = mag(part_q_idx)*dir_q(3) 
!  !          rVortex_q = rVortex(part_q_idx)
!  !          vol_q = vol(part_q_idx) 
!  !          call compute_quantities_vortpart_test(pos_q, rVortex_q, &
!  !                                      dir_q, mag(part_q_idx),     & 
!  !                                      pos_p, alpha_p, rVortex_p,  &
!  !                                      vol_p, vol_q, & 
!  !                                      v, str, ru, df)
!  !          !> update velocity 
!  !          vel(1) = vel(1) + v(1)*one_4pi
!  !          vel(2) = vel(2) + v(2)*one_4pi
!  !          vel(3) = vel(3) + v(3)*one_4pi
!  !          !> update stretch
!  !          stretch(1) = stretch(1) + str(1)*one_4pi
!  !          stretch(2) = stretch(2) + str(2)*one_4pi
!  !          stretch(3) = stretch(3) + str(3)*one_4pi
!  !          !> update rotu
!  !          rotu(1) = rotu(1) + ru(1)*one_4pi
!  !          rotu(2) = rotu(2) + ru(2)*one_4pi
!  !          rotu(3) = rotu(3) + ru(3)*one_4pi
!  !          !> update diffusion
!  !          diff(1) = diff(1) + df(1)*2.0_wp*sim_param%nu_inf 
!  !          diff(2) = diff(2) + df(2)*2.0_wp*sim_param%nu_inf
!  !          diff(3) = diff(3) + df(3)*2.0_wp*sim_param%nu_inf 
!  !        enddo ! ipp
!  !      endif 
!  !    enddo ! in
!!
!  !    !> interact with the leaf neighbours 
!  !    do iln = 1, size(octree_leaf_neigh, 2) !> number of col 
!  !      neigh_idx = octree_leaf_neigh(lv, iln)
!!
!  !      if (neigh_idx .ne. 0) then 
!  !        cell_neigh_idx = octree_leaves(neigh_idx, 2)
!  !        part_start_idx = octree_cell_start(cell_neigh_idx)     !> get the index of the first particle in the !neighbour cell 
!  !        n_of_particles = octree_cell_npart(cell_neigh_idx)     !> get the number of particles in the neighbour !cell
!  !        if (n_of_particles .gt. 0) then
!  !        do ipp = 1, n_of_particles
!  !          part_q_idx = octree_cell_particles_id(part_start_idx + ipp - 1)   
!  !          pos_q(1) = cen((part_q_idx - 1)*3 + 1)
!  !          pos_q(2) = cen((part_q_idx - 1)*3 + 2)
!  !          pos_q(3) = cen((part_q_idx - 1)*3 + 3)
!  !          dir_q(1) = dir((part_q_idx - 1)*3 + 1)
!  !          dir_q(2) = dir((part_q_idx - 1)*3 + 2)
!  !          dir_q(3) = dir((part_q_idx - 1)*3 + 3)
!  !          alpha_q(1) = mag(part_q_idx)*dir_q(1)
!  !          alpha_q(2) = mag(part_q_idx)*dir_q(2)
!  !          alpha_q(3) = mag(part_q_idx)*dir_q(3)
!  !          rVortex_q = rVortex(part_q_idx)
!  !          vol_q = vol(part_q_idx)
!  !          call compute_quantities_vortpart_test(pos_q, rVortex_q, &
!  !                                        dir_q, mag(part_q_idx),     & 
!  !                                        pos_p, alpha_p, rVortex_p,  &
!  !                                        vol_p, vol_q, & 
!  !                                        v, str, ru, df)
!  !          !> update velocity 
!  !          vel(1) = vel(1) + v(1)*one_4pi
!  !          vel(2) = vel(2) + v(2)*one_4pi
!  !          vel(3) = vel(3) + v(3)*one_4pi
!  !          !> update stretch
!  !          stretch(1) = stretch(1) + str(1)*one_4pi
!  !          stretch(2) = stretch(2) + str(2)*one_4pi
!  !          stretch(3) = stretch(3) + str(3)*one_4pi
!  !          !> update rotu
!  !          rotu(1) = rotu(1) + ru(1)*one_4pi
!  !          rotu(2) = rotu(2) + ru(2)*one_4pi
!  !          rotu(3) = rotu(3) + ru(3)*one_4pi
!  !          !> update diffusion
!  !          diff(1) = diff(1) + df(1)*2.0_wp*sim_param%nu_inf 
!  !          diff(2) = diff(2) + df(2)*2.0_wp*sim_param%nu_inf
!  !          diff(3) = diff(3) + df(3)*2.0_wp*sim_param%nu_inf  
!  !        enddo
!  !      endif 
!  !      endif 
!  !    enddo
!!
!  !    !> interact with the particles inside the cell      
!!
!  !    do ipp = 1, octree_leaves(lv, 3)
!  !      !> get the index of the particle_q 
!  !      part_q_idx = octree_cell_particles_id(part_p_start_idx + ipp - 1) 
!  !      if (part_q_idx .ne. part_p_idx) then
!  !        pos_q(1) = cen((part_q_idx - 1)*3 + 1)
!  !        pos_q(2) = cen((part_q_idx - 1)*3 + 2)
!  !        pos_q(3) = cen((part_q_idx - 1)*3 + 3)
!  !        dir_q(1) = dir((part_q_idx - 1)*3 + 1)
!  !        dir_q(2) = dir((part_q_idx - 1)*3 + 2)
!  !        dir_q(3) = dir((part_q_idx - 1)*3 + 3) 
!  !        alpha_q(1) = mag(part_q_idx)*dir_q(1)
!  !        alpha_q(2) = mag(part_q_idx)*dir_q(2)
!  !        alpha_q(3) = mag(part_q_idx)*dir_q(3)
!  !        rVortex_q = rVortex(part_q_idx)
!  !        vol_q = vol(part_q_idx)
!  !        call compute_quantities_vortpart_test(pos_q, rVortex_q, &
!  !                                        dir_q, mag(part_q_idx),     & 
!  !                                        pos_p, alpha_p, rVortex_p,  &
!  !                                        vol_p, vol_q, & 
!  !                                        v, str, ru, df)
!  !        !> update velocity 
!  !        vel(1) = vel(1) + v(1)*one_4pi
!  !        vel(2) = vel(2) + v(2)*one_4pi
!  !        vel(3) = vel(3) + v(3)*one_4pi
!  !        !> update stretch
!  !        stretch(1) = stretch(1) + str(1)*one_4pi
!  !        stretch(2) = stretch(2) + str(2)*one_4pi
!  !        stretch(3) = stretch(3) + str(3)*one_4pi
!  !        !> update rotu
!  !        rotu(1) = rotu(1) + ru(1)*one_4pi
!  !        rotu(2) = rotu(2) + ru(2)*one_4pi
!  !        rotu(3) = rotu(3) + ru(3)*one_4pi
!  !        !> update diffusion
!  !        diff(1) = diff(1) + df(1)*2.0_wp*sim_param%nu_inf 
!  !        diff(2) = diff(2) + df(2)*2.0_wp*sim_param%nu_inf
!  !        diff(3) = diff(3) + df(3)*2.0_wp*sim_param%nu_inf 
!  !      endif 
!  !    enddo  ! ipp
!!
!  !    ! update results (fill the result arrays) 
!  !    result_vel((part_p_idx - 1)*3 + 1) = vel(1) 
!  !    result_vel((part_p_idx - 1)*3 + 2) = vel(2)
!  !    result_vel((part_p_idx - 1)*3 + 3) = vel(3) 
!  !    result_stretch((part_p_idx - 1)*3 + 1) = stretch(1)
!  !    result_stretch((part_p_idx - 1)*3 + 2) = stretch(2)
!  !    result_stretch((part_p_idx - 1)*3 + 3) = stretch(3)      
!  !    result_rotu((part_p_idx - 1)*3 + 1) = rotu(1)
!  !    result_rotu((part_p_idx - 1)*3 + 2) = rotu(2)
!  !    result_rotu((part_p_idx - 1)*3 + 3) = rotu(3)
!  !    result_diff((part_p_idx - 1)*3 + 1) = diff(1)  
!  !    result_diff((part_p_idx - 1)*3 + 2) = diff(2)
!  !    result_diff((part_p_idx - 1)*3 + 3) = diff(3) 
!  !  enddo ! ip 
!  !endif 
!  !enddo ! lv
!!
!  !do i = 1,20
!  !  write(*,*) result_diff((i - 1)*3 + 1)
!  !enddo
!  !!> deallocate the arrays
!  deallocate(p_mp_b, p_mp_c, p_pexp_pwr)
!  deallocate(octree_leaves, octree_neighbours, octree_leaf_neigh, octree_leaf_cen, &
!            octree_cell_particles_id, octree_cell_npart, octree_cell_start) 
!
!  t1 = dust_time()
!  write(msg,'(A,F9.3,A)') 'Calculated leaves interactions in: ' , t1 - t0,' s.'
!  if(sim_param%debug_level.ge.5) call printout(msg) 
!!> option to add dynamic layers 
!!  tend = dust_time()
!!  octree%t_lv = tend-tsta
!!  if(sim_param%use_dyn_layers) then
!!    if(real(octree%t_lv/octree%t_mp, wp) .gt. sim_param%LeavesTimeRatio .and. &
!!        octree%nlevels .lt. sim_param%NMaxOctreeLevels) then
!!      !call add_layer(octree)
!!    endif
!!  endif
!!
!end subroutine apply_multipole_optimized_GPU
!----------------------------------------------------------------------

!> Set a cell leaf
!!
!! A cell is set as leaf, and if necessary the multipole data is
!! allocated. In all cases the multipole data is reset.
!! Note: leaves are not a dynamic vector, are allocated as a whole and
!! then only the first one are employed. This means that to set a leaf
!! in the correct position an increasing index is necessary, and must be
!! passed with intent(inout)
recursive subroutine set_leaf(cell, leaves, il, pexp)
  type(t_cell), intent(inout), target :: cell
  type(t_cell_p), intent(inout)       :: leaves(:)
  integer, intent(inout)              :: il ! index 
  type(t_polyexp), intent(in)         :: pexp

  ! It is a leaf
  cell%leaf = .true.

!$omp critical
  il = il+1
  leaves(il)%p => cell
  leaves(il)%p%idx_leaf = il
!$omp end critical

  if(.not. cell%active) then
    !If it was not active, set active and allocate data
    cell%active = .true.
    call cell%mp%init(pexp)
  else
    !If it was alerady active, just reset the data 
    call cell%mp%reset
  endif

end subroutine set_leaf

!----------------------------------------------------------------------

!> Set a cell and all the upward branch branch
!!
!! Recursively set all the upward branch as branch, allocating
!! the multipole data when necessary, resetting it to zero in any case
recursive subroutine set_branch(cell,pexp)
  type(t_cell), intent(inout) :: cell
  type(t_polyexp), intent(in) :: pexp

  cell%branch = .true.

  if(.not. cell%active) then
    !If it was not active, set active and allocate data
    cell%active = .true.
    call cell%mp%init(pexp)
  else
    !If it was alerady active, just reset the data
    call cell%mp%reset
  endif

!  if(associated(cell%parent%p)) call set_branch(cell%parent%p, pexp)

end subroutine set_branch

!----------------------------------------------------------------------

!> Set a cell inactive
!!
!! Everything is set to false and the multipole data are deallocated
recursive subroutine set_inactive(cell)
  type(t_cell), intent(inout) :: cell

  cell%branch = .false.
  cell%leaf = .false.

  if(cell%active) then
    cell%active = .false.
    call cell%mp%destroy
  endif

end subroutine set_inactive

!----------------------------------------------------------------------

!> Set a cell near wall
!!
!! The cell is set near wall and then all the children are set near wall
recursive subroutine set_near_wall(cell)
  type(t_cell), intent(inout) :: cell

  integer :: child

  cell%near_wall = .true.

  do child = 1,8
    if(associated(cell%children(child)%p)) &
      call set_near_wall(cell%children(child)%p)
  enddo

end subroutine set_near_wall

!----------------------------------------------------------------------

! DISCONTINUED
!> Add a certain number of particles upward in the tree
!!recursive subroutine add_part_upwards(cell, npart)
!! type(t_cell), intent(inout) :: cell
!! integer, intent(in) :: npart
!!
!!  cell%npart = cell%npart + npart
!!  if(associated(cell%parent%p)) then
!!    call add_part_upwards(cell%parent%p, npart)
!!  endif
!!
!!end subroutine add_part_upwards

!----------------------------------------------------------------------

!> Push another pointer to a list of element pointers
subroutine push_cell_ptr_scalar(pointers, element, il)
  type(t_cell_p), allocatable, target, intent(inout) :: pointers(:)
  type(t_cell),                target,    intent(in) :: element
  integer,                      optional, intent(in) :: il 

  type(t_cell_p) :: tmp_ptr(size(pointers)+1)
  integer :: i, l

  l = size(pointers)
  do i=1,l
    tmp_ptr(i)%p => pointers(i)%p
  enddo
  deallocate(pointers); allocate(pointers(l+1))
  do i=1,l
    pointers(i)%p => tmp_ptr(i)%p
  enddo
  pointers(l+1)%p => element
  !if (present(il)) then  
  !  write(*,*) 'pushed cell pointer ', l+1
  !  write(*,*) 'pointer ', il
  !  write(*,*) 'pointers(l+1)%p%id_leaf ', pointers(l+1)%p%idx_leaf
  !endif  
end subroutine push_cell_ptr_scalar

!----------------------------------------------------------------------

!> Push another pointer list to a list of element pointers
subroutine push_cell_ptr_vec(pointers, elements, il)
  type(t_cell_p), allocatable, target, intent(inout) :: pointers(:)
  type(t_cell_p),                 target, intent(in) :: elements(:)
  integer,                      optional, intent(in) :: il 

  type(t_cell_p) :: tmp_ptr(size(pointers)+1)
  integer :: i, l, m

  l = size(pointers)
  m = size(elements)
  do i=1,l
    tmp_ptr(i)%p => pointers(i)%p
  enddo
  deallocate(pointers); allocate(pointers(l+m))
  do i=1,l
    pointers(i)%p => tmp_ptr(i)%p
  enddo

  do i = 1,m
    pointers(l+i)%p => elements(i)%p
  enddo
  
  !if (present(il)) then  
  !  write(*,*) 'pushed cell pointer ', l+m
  !  write(*,*) 'nleaves ', il
  !  if (m .gt. 0) then 
  !    write(*,*) 'pointers(l+m)%p%id_leaf ', pointers(l+m)%p%idx_leaf
  !  endif 
  !endif


end subroutine push_cell_ptr_vec

!----------------------------------------------------------------------

!> Push another pointer to a list of particles pointers
subroutine push_part_ptr_scalar(pointers, particle, last_elem)
 type(t_vortpart_p), allocatable, target, intent(inout) :: pointers(:)
 type(t_vortpart), intent(in), target :: particle
 integer, optional :: last_elem

 type(t_vortpart_p) :: tmp_ptr(size(pointers)+1)
 integer :: i, l, ife

  l = size(pointers)
  !Get first empty element: receive from
  if(.not.present(last_elem)) then
    ife = 1
    do i=1,l
      if(.not.associated(pointers(i)%p)) exit
      ife = ife + 1
    enddo
  else
    ife = last_elem+1
  endif

  if (ife .gt. l .or. ife .le. 0) then !the array is full, allocate new block
    do i=1,l
      tmp_ptr(i)%p => pointers(i)%p
    enddo
    deallocate(pointers); allocate(pointers(l+allocation_block))
    do i=1,l
      pointers(i)%p => tmp_ptr(i)%p
    enddo
    pointers(l+1)%p => particle
    do i=l+2,size(pointers)
      nullify(pointers(i)%p)
    enddo

  else !insert the pointer in the first available empty space

    pointers(ife)%p => particle

  endif

end subroutine push_part_ptr_scalar

!----------------------------------------------------------------------

!> Push another pointer list to a list of particle pointers
subroutine push_part_ptr_vec(pointers, elements, last_elem)
 type(t_vortpart_p), allocatable, target, intent(inout) :: pointers(:)
 type(t_vortpart_p), target, intent(in) :: elements(:)
 integer, optional :: last_elem

 type(t_vortpart_p) :: tmp_ptr(size(pointers)+1)
 integer :: i, l, m, ife, nblck

  l = size(pointers)
  !Get first empty element: receive from
  if(.not.present(last_elem)) then
    ife = 1
    do i=1,l
      if(.not.associated(pointers(i)%p)) exit
      ife = ife + 1
    enddo
  else
    ife = last_elem+1
  endif

  m = size(elements)

  if (ife+m-1 .gt. l .or. ife .le. 0) then !the array is full, allocate new blocks
    do i=1,ife-1
      tmp_ptr(i)%p => pointers(i)%p
    enddo
    nblck = ceiling(real(m-(l-ife+1))/real(allocation_block))
    deallocate(pointers); allocate(pointers(l+nblck*allocation_block))
    if(ife .le. 0) ife = 1
    do i=1,(ife-1)
      pointers(i)%p => tmp_ptr(i)%p
    enddo
    do i = 1,m
      pointers(ife-1+i)%p => elements(i)%p
    enddo
    do i = ife+m,size(pointers)
      nullify(pointers(i)%p)
    enddo

  else !there is enough space just to fill the additional array

    do i = 1,m
      pointers(ife-1+i)%p => elements(i)%p
    enddo

  endif

end subroutine push_part_ptr_vec

!----------------------------------------------------------------------

subroutine pull_part_ptr_scalar(pointers, idx)
 type(t_vortpart_p), allocatable, target, intent(inout) :: pointers(:)
 integer, intent(in) :: idx

 integer :: i

 !simply shift all the arrray to remove the pointer in position idx
 !the number of elements should be decreased outside here

 !pointers(idx:size(pointers)-1) = pointers(idx+1:size(pointers))
 !nullify(pointers(size(pointers))%p)
  do i=idx,size(pointers)-1
    pointers(i)%p => pointers(i+1)%p
  enddo

end subroutine pull_part_ptr_scalar

!----------------------------------------------------------------------

!> Push another pointer to a list of panels pointers
subroutine push_pan_ptr_scalar(pointers, particle, last_elem)
 type(t_pot_elem_p), allocatable, target, intent(inout) :: pointers(:)
 class(c_pot_elem), intent(in), target :: particle
 integer, intent(in), optional :: last_elem

 type(t_pot_elem_p) :: tmp_ptr(size(pointers)+1)
 integer :: i, l, ife

  l = size(pointers)
  !Get first empty element: receive from
  if(.not.present(last_elem)) then
    ife = 1
    do i=1,l
      if(.not.associated(pointers(i)%p)) exit
      ife = ife + 1
    enddo
  else
    ife = last_elem+1
  endif

  if (ife .gt. l) then !the array is full, allocate new block
    do i=1,l
      tmp_ptr(i)%p => pointers(i)%p
    enddo
    deallocate(pointers); allocate(pointers(l+allocation_block))
    do i=1,l
      pointers(i)%p => tmp_ptr(i)%p
    enddo
    pointers(l+1)%p => particle
    do i=l+2,size(pointers)
      nullify(pointers(i)%p)
    enddo

  else !insert the pointer in the first available empty space

    pointers(ife)%p => particle

  endif

end subroutine push_pan_ptr_scalar

!----------------------------------------------------------------------

!> Push another pointer list to a list of panels pointers
subroutine push_pan_ptr_vec(pointers, elements, last_elem)
 type(t_pot_elem_p), allocatable, target, intent(inout) :: pointers(:)
 type(t_pot_elem_p), target, intent(in) :: elements(:)
 integer, optional :: last_elem

 type(t_pot_elem_p) :: tmp_ptr(size(pointers)+1)
 integer :: i, l, m, ife, nblck

  l = size(pointers)
  !Get first empty element: receive from
  if(.not.present(last_elem)) then
    ife = 1
    do i=1,l
      if(.not.associated(pointers(i)%p)) exit
      ife = ife + 1
    enddo
  else
    ife = last_elem+1
  endif

  m = size(elements)

  if (ife+m-1 .gt. l) then !the array is full, allocate new blocks
    do i=1,ife-1
      tmp_ptr(i)%p => pointers(i)%p
    enddo
    nblck = ceiling(real(m-(l-ife+1))/real(allocation_block))
    deallocate(pointers); allocate(pointers(l+nblck*allocation_block))
    do i=1,(ife-1)
      pointers(i)%p => tmp_ptr(i)%p
    enddo
    do i = 1,m
      pointers(ife-1+i)%p => elements(i)%p
    enddo
    do i = ife+m,size(pointers)
      nullify(pointers(i)%p)
    enddo

  else !there is enough space just to fill the additional array

    do i = 1,m
      pointers(ife-1+i)%p => elements(i)%p
    enddo

  endif

end subroutine push_pan_ptr_vec

!----------------------------------------------------------------------

!> Reset the particles stored inside the cell
!!
!! The number of particles, the particles pointers and the brach/leaves
!! flags are re-set. Activity flag is kept since it marks whether the
!! multipole data are allocated or not, will be set during sorting
subroutine reset_cell(cell)
 type(t_cell), intent(inout) :: cell
 integer :: i

  do concurrent (i=1:cell%npart)
    nullify(cell%cell_parts(i)%p)
  enddo
  cell%npart = 0

  do concurrent (i=1:cell%npan)
    nullify(cell%cell_pans(i)%p)
  enddo
  cell%npan = 0 
  cell%npart = 0 
  !cell%idx_cell = -1
  !cell%idx_leaf = -1 
  
  cell%branch = .false.
  cell%leaf = .false.
  cell%near_wall = .false.
  cell%ave_vortmag = 0.0_wp
  deallocate(cell%leaf_neigh)
  allocate(cell%leaf_neigh(0))

end subroutine reset_cell
!----------------------------------------------------------------------

end module mod_octree_test
