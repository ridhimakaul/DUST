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


!> Module to treat input-output for lifting line components
!!
module mod_ll_io

use mod_param, only: &
  wp, max_char_len, nl, pi

use mod_handling, only: &
  error, warning, info, printout, new_file_unit, check_file_exists

use mod_parse, only: &
  t_parse, getstr, getint, getreal, getrealarray, getlogical, countoption

!----------------------------------------------------------------------

implicit none

public :: read_mesh_ll, read_xac_offset , &
          define_section , define_division

private

character(len=max_char_len) :: msg
character(len=*), parameter :: this_mod_name = 'mod_ll_io'

!----------------------------------------------------------------------

contains

!----------------------------------------------------------------------

subroutine read_mesh_ll(mesh_file,ee,rr, &
                        airfoil_list_actual, nelem_span_list, &
                        i_airfoil_e , normalised_coord_e    , &
                        npoints_chord_tot , nelem_span_tot  , &
                                            chord_p,theta_p,theta_e)

  character(len=*),                           intent(in) :: mesh_file
  integer  ,                    allocatable, intent(out) :: ee(:,:)
  real(wp) ,                    allocatable, intent(out) :: rr(:,:)
  character(len=max_char_len), allocatable , intent(out) :: airfoil_list_actual(:)
  character(len=max_char_len), allocatable               :: airfoil_list(:)
  integer  ,                    allocatable, intent(out) :: nelem_span_list(:)
  integer  ,                    allocatable, intent(out) :: i_airfoil_e(:,:)
  real(wp) ,                    allocatable, intent(out) :: normalised_coord_e(:,:)
  integer  ,                                 intent(out) :: npoints_chord_tot, nelem_span_tot
  real(wp) ,                    allocatable, intent(out) :: chord_p(:),theta_p(:),theta_e(:)

  type(t_parse) :: pmesh_prs
  integer :: ee_size , rr_size

  logical :: twist_linear_interp
  integer :: nelem_chord, nelem_chord_tot ! , nelem_span_tot <--- moved as an output
  integer :: npoint_chord_tot, npoint_span_tot
  integer :: nRegions, nSections
  integer :: iRegion, iSection, iChord, iSpan, iElement, iPoint
  real(wp):: ref_chord_fraction
  real(wp), allocatable :: ref_point(:)

  integer :: nAirfoils, ispace, iAirfoil 

  ! data read from file
  ! sections ---
  real(wp)         , allocatable :: chord_list(:) , twist_list(:)
!character(len=max_str_len), allocatable , intent(out) :: airfoil_list(:)       !CHECK
! regions  ---
!integer , allocatable , intent(out) :: nelem_span_list(:)                      !CHECK
  real(wp), allocatable :: span_list(:) , sweep_list(:) , dihed_list(:)
  character(len=max_char_len), allocatable :: type_span_list(:)
  integer :: n_type_span
  character :: ElType

  logical :: symmetry, mesh_flat

!! Sections 1. 2.
!  real(wp), allocatable :: rrSection1(:,:) , rrSection2(:,:)
!!real(wp) :: th1 , th2 , ch1 , ch2
!  real(wp) :: dx_ref , dy_ref , dz_ref
!  integer :: ista , iend , ich
!
! ! Linear interpolation of the twist angle
! real(wp) :: w1, w2

! Sections 1. 2.
  real(wp), allocatable :: xySection1(:,:) , xySection2(:,:) , xyAirfoil2(:,:)
  real(wp), allocatable :: rrSection1(:,:) , rrSection2(:,:) , xyAirfoil1(:,:)
  real(wp) :: dx_ref , dy_ref , dz_ref
  integer :: ista , iend

! Linear interpolation of the twist angle
  real(wp), allocatable :: rr_tw(:,:) , rr_tw_1(:,:) , rr_tw_2(:,:)
  real(wp) :: dx_ref_1, dy_ref_1, dz_ref_1
  real(wp) :: interp_weight

  real(wp), allocatable :: chord_fraction(:), span_fraction(:)
  integer :: i1

  integer :: iSec
  real(wp) :: dy_actual_airfoils , dy_sections , csi , twist_rad

  integer :: i_aero1, i_aero2, i

  character(len=*), parameter :: this_sub_name = 'read_mesh_ll'


  !Prepare all the parameters to be read in the file
  ! Global parameters
  call pmesh_prs%CreateStringOption('ElType', &
                'element type (temporary) p panel v vortex ring')
  call pmesh_prs%CreateLogicalOption('mesh_symmetry', &
                'symmetry yes/no','F' )
  call pmesh_prs%CreateLogicalOption('mesh_flat', &
                'flat mesh yes/no','F' )

! !!! USELESS !!! for LIFTING LINE components !!!!!!!!!!!!
  call pmesh_prs%CreateRealArrayOption('starting_point',&
               'Starting point (inboard TE), (x, y, z)', &
               '(/0.0, 0.0, 0.0/)',&
               multiple=.false.);
  call pmesh_prs%CreateRealOption('reference_chord_fraction',&
               'Reference chord fraction', &
               '0.0',&
               multiple=.false.);
  call pmesh_prs%CreateLogicalOption('twist_linear_interpolation',&
               'Linear interpolation of the twist angle, for the whole component',&
               'F',&
               multiple=.false.);
  ! TODO: do we really need to allow the user to define the parameter above?
  ! the reference chord fraction is a number in the range [0,1] that defines
  ! - where the reference point is located in the root chord
  ! - the line related to the sweep angle
  ! - the point around which the sections are rotated to impose twist


  ! Section parameters
! already there (few lines above) as a characteristic of the whole component !!!
! call pmesh_prs%CreateRealOption('ref_point_chord', 'reference point of the section (as a fraction of the chord)',&
!               multiple=.true.);
  call pmesh_prs%CreateRealOption(     'chord', 'section chord', &
                multiple=.true.);
  call pmesh_prs%CreateRealOption(     'twist', 'section twist angle',&
                multiple=.true.);
  call pmesh_prs%CreateStringOption( 'airfoil_table', 'section airfoil',&
                multiple=.true.);

  ! Region parameters
  call pmesh_prs%CreateRealOption(    'span', 'region span',&
                multiple=.true.);
  call pmesh_prs%CreateRealOption(   'sweep', 'region sweep angle [degrees]',&
                multiple=.true.);
  call pmesh_prs%CreateRealOption(   'dihed', 'region dihedral angle [degrees]',&
                multiple=.true.);
  call pmesh_prs%CreateIntOption( 'nelem_span', 'number of span-wise elements in the region',&
                multiple=.true.);
                call pmesh_prs%CreateStringOption('type_span', 'type of span-wise division: &
                &uniform, cosine, cosineIB, cosineOB', multiple=.true.);


  !read the parameters
  call pmesh_prs%read_options(mesh_file,printout_val=.true.)

  nelem_chord     = 1          
  nelem_chord_tot = 1         
  ElType  = getstr(pmesh_prs,'ElType')
  symmetry= getlogical(pmesh_prs,'mesh_symmetry')
  mesh_flat= getlogical(pmesh_prs,'mesh_flat')

  if ( mesh_flat .and. trim(ElType) .ne. 'l' ) then
    call error(this_sub_name, this_mod_name, 'Inconsistent input: &
        &flat mesh option is available only for lifting line elements.')
  end if

  nSections = countoption(pmesh_prs,'chord')
  nRegions  = countoption(pmesh_prs,'span')

  write(msg,*) nl,'  Number of sections: ',nSections; call printout(msg)
  write(msg,*) ' Number of regions:  ',nRegions; call printout(msg)

  ! Check that nSections = nRegion + 1
  if ( nSections .ne. nRegions + 1 ) then
    call error(this_sub_name, this_mod_name, 'Inconsistent input: &
         &number of sections different from number of regions + 1.')
  end if

  ref_chord_fraction = getreal(pmesh_prs,'reference_chord_fraction')
  ref_point          = getrealarray(pmesh_prs,'starting_point',3)

  twist_linear_interp= getlogical(pmesh_prs,'twist_linear_interpolation')

  !Check the number of inputs
  if(countoption(pmesh_prs,'nelem_span') .ne. nRegions ) &
    call error(this_sub_name, this_mod_name, 'Inconsistent input: &
         &number of "nelem_span" different from number of regions.')
  if(countoption(pmesh_prs,'dihed') .ne. nRegions ) &
    call error(this_sub_name, this_mod_name, 'Inconsistent input: &
         &number of "dihed" different from number of regions.')
  if(countoption(pmesh_prs,'sweep') .ne. nRegions ) &
    call error(this_sub_name, this_mod_name, 'Inconsistent input: &
         &number of "sweep" different from number of regions.')
  if(countoption(pmesh_prs,'twist') .ne. nSections ) &
    call error(this_sub_name, this_mod_name, 'Inconsistent input: &
         &number of "twist" different from number of sections.')
  if(countoption(pmesh_prs,'airfoil_table') .ne. nSections ) &
    call error(this_sub_name, this_mod_name, 'Inconsistent input: &
         &number of "airfoil_table" different from number of sections.')

  ! Get total number of elements and initialize arrays
  allocate(nelem_span_list(nRegions));   nelem_span_list = 0
  allocate(      span_list(nRegions));         span_list = 0.0_wp
  allocate(     sweep_list(nRegions));        sweep_list = 0.0_wp
  allocate(     dihed_list(nRegions));        dihed_list = 0.0_wp

  nelem_span_tot = 0
  do iRegion = 1,nRegions
    nelem_span_list(iRegion) = getint(pmesh_prs,'nelem_span')
    span_list(iRegion)  = getreal(pmesh_prs,'span' )
    sweep_list(iRegion) = getreal(pmesh_prs,'sweep')
    dihed_list(iRegion) = getreal(pmesh_prs,'dihed')
    nelem_span_tot = nelem_span_tot + nelem_span_list(iRegion)
  enddo

  ! type_span
  allocate( type_span_list(nRegions));!   type_span_list = ''
  n_type_span = countoption(pmesh_prs,'type_span')
  if ( n_type_span .eq. 0 ) then ! default is 'uniform'
    do iRegion = 1 , nRegions
      type_span_list(iRegion) = 'uniform'
    end do
  else if ( n_type_span .eq. nRegions ) then
    do iRegion = 1 , nRegions
      type_span_list(iRegion) = getstr(pmesh_prs,'type_span')
    end do
  else
   write(*,*) ' mesh_file   : ' , trim(mesh_file)
   write(*,*) ' n_type_span : ' , n_type_span
   write(*,*) ' nRegions    : ' , nRegions
   call error(this_sub_name, this_mod_name, 'Inconsistent input: &
         &number of type_span different from number of regions.')
  end if

  allocate(chord_list  (nSections))  ; chord_list = 0.0_wp
  allocate(twist_list  (nSections))  ; twist_list = 0.0_wp
  allocate(airfoil_list(nSections))

  do iSection= 1,nSections
    chord_list(iSection)   = getreal(pmesh_prs,'chord')
    twist_list(iSection)   = getreal(pmesh_prs,'twist')
    airfoil_list(iSection) = getstr(pmesh_prs,'airfoil_table')
  enddo

  npoint_chord_tot = nelem_chord_tot + 1
  npoint_span_tot  = nelem_span_tot  + 1

  ee_size = nelem_chord_tot * nelem_span_tot
  rr_size = npoint_span_tot * npoint_chord_tot

  ! Directly build connectivity matrix
  allocate(ee(4,ee_size)) ; ee = 0
  do iChord = 1,nelem_chord_tot
    do iSpan = 1,nelem_span_tot
      iElement =  nelem_chord_tot*(iSpan-1) + iChord
      iPoint   = npoint_chord_tot*(iSpan-1) + iChord
      ee(1,iElement) = iPoint + npoint_chord_tot         ! iPoint
      ee(2,iElement) = iPoint                            ! iPoint + 1
      ee(3,iElement) = iPoint + 1                        ! iPoint + npoint_chord_tot + 1
      ee(4,iElement) = iPoint + npoint_chord_tot + 1     ! iPoint + npoint_chord_tot
    enddo
  enddo

  allocate(rr   (3,rr_size)) ; rr      = 0.0_wp

  ! get chordwise division
  allocate(chord_fraction(nelem_chord+1))
  call define_division(nelem_chord, chord_fraction)

  allocate(chord_p(npoint_span_tot))
  chord_p = 0.0_wp
  
  allocate(theta_p(npoint_span_tot))
  theta_p = 0.0_wp

  allocate(i_airfoil_e       (2,nelem_span_tot))
  i_airfoil_e        = 0
  
  allocate(normalised_coord_e(2,nelem_span_tot))
  normalised_coord_e = 0.0_wp
  
  allocate(theta_e           (  nelem_span_tot))
  theta_e            = 0.0_wp

! Initialize the span division to the maximum dimension
  allocate(span_fraction(maxval(nelem_span_list))) ; span_fraction = 0.0_wp
  allocate(rrSection1(3,npoint_chord_tot)) ; rrSection1 = 0.0_wp
  allocate(rrSection2(3,npoint_chord_tot)) ; rrSection2 = 0.0_wp

  ! Initialise dr_ref for the definition of the actual reference_point
  !  of each bay (by updating)
  dx_ref = ref_point(1)       ! 0.0_wp
  dy_ref = ref_point(2)       ! 0.0_wp
  dz_ref = ref_point(3)       ! 0.0_wp


  twist_list = twist_list * pi / 180
  ista       = 1
  iend       = npoint_chord_tot
  !ich        = 1

  ! Loop over regions
  do iRegion = 1, nRegions

    ! check ----
        write(*,*) ' Region ' , iRegion , ' / ' , nRegions
    ! check ----
    
        if ( iRegion .gt. 1 ) then  ! first section = last section of the previous region
          rrSection1 = rrSection2
        else                        ! build points
          write(*,*) ' nelem_chord_tot ' , nelem_chord_tot
    
          call define_section( chord_list(iRegion), &
                              twist_list(iRegion), ElType, nelem_chord,              &
                              chord_fraction, ref_chord_fraction,       &
                              ref_point, xySection1 )
  
          write(*,*) size(rrSection1,1) , size(rrSection1,2)
          write(*,*) size(xySection1,1) , size(xySection1,2)
          rrSection1(1,:) = xySection1(1,:) + ref_point(1)
          rrSection1(2,:) = 0.0_wp          + ref_point(2)     ! <--- read from region structure
          rrSection1(3,:) = xySection1(2,:) + ref_point(3)
    
          ! Update rr
          rr(:,ista:iend) = rrSection1
    
        end if
    
    
        ! === new-2019-02-06 ===
        ! now, it is possible to define the airfoils on some of the sections only.
        !  When the shape of the airfoil is not defined on a section, it is interpolated
        if ( trim(adjustl(airfoil_list(iRegion+1))) .ne. 'interp' ) then  ! read the field 'airfoil'
    
          call define_section( chord_list(iRegion+1), &
                              twist_list(iRegion+1), ElType, nelem_chord,                    &
                              chord_fraction, ref_chord_fraction,               &
                              ref_point, xySection2 )
    
        else ! interpolation
    
          do iSec = iRegion + 1 , nRegions + 1
            if ( airfoil_list(iSec) .ne. 'interp' ) then
              dy_actual_airfoils = sum( abs(span_list(iRegion:iSec-1)) )
            exit
            end if
          end do
          dy_sections = abs(span_list(iRegion))
          csi = dy_sections / dy_actual_airfoils ! adimensional "coord" for interpolation
    
          call define_section( 1.0_wp , &
                              0.0_wp , ElType, nelem_chord,               &
                              chord_fraction, 0.0_wp,        &
                              ref_point, xyAirfoil2 )
    
          ! Compute the coordinates xySection2(), after removing the offset
          if ( .not. allocated(xySection2) ) &
                      allocate(xySection2(size(xyAirfoil2,1),size(xyAirfoil2,2)))
    
    
          if ( allocated(xyAirfoil1) ) deallocate(xyAirfoil1)
          allocate(xyAirfoil1(size(xyAirfoil2,1),size(xyAirfoil2,2)))
    
          xyAirfoil1(1,:) = ( rrSection1(1,:) - dx_ref ) / chord_list(iRegion)
          xyAirfoil1(2,:) = ( rrSection1(3,:) - dz_ref ) / chord_list(iRegion)
    
          xyAirfoil1(1,:) =   rrSection1(1,:) + ref_chord_fraction
    
          twist_rad = twist_list(iRegion) * 4.0_wp * atan(1.0_wp) / 180.0_wp
          xyAirfoil1 = matmul( &
               reshape( (/ cos(twist_rad), sin(twist_rad) , &
                          -sin(twist_rad), cos(twist_rad) /) , (/2,2/) ) , &
                                                              xyAirfoil1 )
    
    !     xySection2(1,:) = ( (1-csi) * xyAirfoil1(1,:) + &
    !                            csi  * xyAirfoil2(1,:) ) * chord_list(iRegion+1)
    !     xySection2(2,:) = ( (1-csi) * xyAirfoil1(2,:) + &
    !                            csi  * xyAirfoil2(2,:) ) * chord_list(iRegion+1)
          xySection2 = ( (1-csi) * xyAirfoil1 + &
                            csi  * xyAirfoil2 ) * chord_list(iRegion+1)
          xySection2(1,:) = xySection2(1,:) - ref_chord_fraction
    
          twist_rad = twist_list(iRegion+1) * 4.0_wp * atan(1.0_wp) / 180.0_wp
          xySection2 = matmul( &
               reshape( (/ cos(twist_rad),-sin(twist_rad) , &
                           sin(twist_rad), cos(twist_rad) /) , (/2,2/) ) , &
                                                              xySection2 )
    
        end if
        ! === new-2019-02-06 ===
    
    
        if ( abs( sweep_list(iRegion) ) .gt. 60.0_wp ) then
          write(*,*) ' WARNING. abs( sweep_list(iRegion) ) .gt. 60.0_wp. '
        end if
        if ( abs( dihed_list(iRegion) ) .gt. 60.0_wp ) then
          write(*,*) ' WARNING. abs( sweep_list(iRegion) ) .gt. 60.0_wp. '
        end if
    
        !> save before update
        dx_ref_1 = dx_ref ;  dy_ref_1 = dy_ref ;  dz_ref_1 = dz_ref
    
        dx_ref = span_list(iRegion) * tan( sweep_list(iRegion)* pi / 180.0_wp ) + dx_ref
        dy_ref = span_list(iRegion)                                             + dy_ref
        dz_ref = span_list(iRegion) * tan( dihed_list(iRegion)* pi / 180.0_wp ) + dz_ref
    
        rrSection2(1,:) = xySection2(1,:) + dx_ref
        rrSection2(2,:) = 0.0_wp          + dy_ref  ! <--- read from region structure
        rrSection2(3,:) = xySection2(2,:) + dz_ref
    
        ! Interpolation of the nodes of the region i (between sections i and i+1)
        do i1 = 1 , nelem_span_list(iRegion)
    
          ista = iend + 1
          iend = iend + npoint_chord_tot
    
          if ( .not. twist_linear_interp ) then
    
            ! write(*,*) ; write(*,* )' *** twist_linear_interp = F *** ' ; write(*,*)
    
            if ( trim(type_span_list(iRegion)) .eq. 'uniform' ) then
              ! uniform spacing in span
              rr(:,ista:iend) = rrSection1 + real(i1,wp) / &
                                real(nelem_span_list(iRegion),wp) * &
                                ( rrSection2 - rrSection1 )
            else if ( trim(type_span_list(iRegion)) .eq. 'cosine' ) then
              ! cosine  spacing in span
              rr(:,ista:iend) = 0.5_wp * ( rrSection1 + rrSection2 ) - &
                                0.5_wp * ( rrSection2 - rrSection1 ) * &
                          cos( real(i1,wp)*pi/ real(nelem_span_list(iRegion),wp) )
            else if ( trim(type_span_list(iRegion)) .eq. 'cosineOB' ) then
              ! cosine  spacing in span: outboard refinement
              rr(:,ista:iend) = rrSection1 + &
                              ( rrSection2 - rrSection1 ) * &
                  sin( 0.5_wp*real(i1,wp)*pi/ real(nelem_span_list(iRegion),wp) )
            else if ( trim(type_span_list(iRegion)) .eq. 'cosineIB' ) then
              ! cosine  spacing in span: inboard refinement
              rr(:,ista:iend) = rrSection2 - &
                              ( rrSection2 - rrSection1 ) * &
                  cos( 0.5_wp*real(i1,wp)*pi/ real(nelem_span_list(iRegion),wp) )
            else
              write(*,*) ' mesh_file   : ' , trim(mesh_file)
              write(*,*) ' type_span_list(',iRegion,') : ' , trim(type_span_list(iRegion))
              call error(this_sub_name, this_mod_name, 'Unconsistent input: &
                    & type_span must be equal to uniform, cosine, cosineIB, cosineOB.')
            end if
    
          else !-> linear interpolation of the twist angle
    
            ! write(*,*) ; write(*,* )' *** twist_linear_interp = T *** ' ; write(*,*)
    
            allocate(rr_tw(  2,npoint_chord_tot))
            allocate(rr_tw_1(2,npoint_chord_tot))
            allocate(rr_tw_2(2,npoint_chord_tot))
    
            ! === Transform sections back to local reference frames ===
            ! Section 1
            !> remove offset in x,z
            rr_tw_1(1,:) = rrSection1(1,:) - dx_ref_1
            rr_tw_1(2,:) = rrSection1(3,:) - dz_ref_1
            !> rotate section back ( coord. in the local ref. frame )
            twist_rad = twist_list(iRegion) * pi/180.0_wp
            rr_tw_1 = matmul( &
                 reshape( (/ cos(twist_rad), sin(twist_rad) , &
                            -sin(twist_rad), cos(twist_rad) /) , (/2,2/) ) , &
                                                                   rr_tw_1 )
            ! Section 2
            !> remove offset in x,z
            rr_tw_2(1,:) = rrSection2(1,:) - dx_ref
            rr_tw_2(2,:) = rrSection2(3,:) - dz_ref
            !> rotate section back ( coord. in the local ref. frame )
            twist_rad = twist_list(iRegion+1) * pi/180.0_wp
            rr_tw_2 = matmul( &
                 reshape( (/ cos(twist_rad), sin(twist_rad) , &
                            -sin(twist_rad), cos(twist_rad) /) , (/2,2/) ) , &
                                                                   rr_tw_2 )
            ! === Interpolation weight ===
            if ( trim(type_span_list(iRegion)) .eq. 'uniform' ) then
              interp_weight = real(i1,wp) / real(nelem_span_list(iRegion),wp)
            else if ( trim(type_span_list(iRegion)) .eq. 'cosine' ) then
              interp_weight = 0.5_wp * ( &
                            1.0_wp - cos( real(i1,wp)*pi/ real(nelem_span_list(iRegion),wp) ) )
            else if ( trim(type_span_list(iRegion)) .eq. 'cosineOB' ) then
              interp_weight = sin( 0.5_wp*real(i1,wp)*pi/ real(nelem_span_list(iRegion),wp) )
            else if ( trim(type_span_list(iRegion)) .eq. 'cosineIB' ) then
              interp_weight = 1.0_wp - cos( 0.5_wp*real(i1,wp)*pi/ real(nelem_span_list(iRegion),wp) )
              ! interp_weight = cos( 0.5_wp*real(i1,wp)*pi/ real(nelem_span_list(iRegion),wp) )
            else
              write(*,*) ' mesh_file   : ' , trim(mesh_file)
              write(*,*) ' type_span_list(',iRegion,') : ' , trim(type_span_list(iRegion))
              call error(this_sub_name, this_mod_name, 'Unconsistent input: &
                    & type_span must be equal to uniform, cosine, cosineIB, cosineOB.')
            end if
    
            ! === x,z coordinates ===
            rr_tw = rr_tw_1 + ( rr_tw_2 - rr_tw_1 ) * interp_weight
            !> rotation ( linear interpolation of the twist angle )
            twist_rad = pi/180.0_wp * ( twist_list(iRegion) + &
                ( twist_list(iRegion+1)-twist_list(iRegion) ) * interp_weight )
            rr_tw = matmul( &
                 reshape( (/ cos(twist_rad),-sin(twist_rad) , &
                             sin(twist_rad), cos(twist_rad) /) , (/2,2/) ) , &
                                                                     rr_tw )
            rr(1,ista:iend) = rr_tw(1,:) + dx_ref_1 + &
                                ( dx_ref - dx_ref_1 ) * interp_weight
            rr(3,ista:iend) = rr_tw(2,:) + dz_ref_1 + &
                                ( dz_ref - dz_ref_1 ) * interp_weight
            ! === y coordinate ===
            rr(2,ista:iend) = rrSection1(2,:) + &
                            ( rrSection2(2,:) - rrSection1(2,:) ) * interp_weight
    
            deallocate(rr_tw, rr_tw_1, rr_tw_2)
    
    
          end if
    
        end do
    
    
      enddo
    
      ! lots of deallocation missing causing memory leakage =(
      if ( allocated(xySection1) ) deallocate(xySection1)
      if ( allocated(xySection2) ) deallocate(xySection2)
      ! ...

! === new-2019-02-06 ===
! Save the fields related to the definition of actual airfoils
! airfoil_list(i) may be equal to 'interp' --> no def. of airfoil on the i-th section
!                                              --> inteprolation
  ! Check airfoil_list()
  if ( trim(airfoil_list(1)) .eq. 'interp' ) then
    call error(this_sub_name, this_mod_name, 'The first "airfoil"&
          & cannot be set as "interp".')
  end if
  if ( trim(airfoil_list(nSections)) .eq. 'interp' ) then
    call error(this_sub_name, this_mod_name, 'The last "airfoil"&
          & cannot be set as "interp".')
  end if

  nAirfoils = 0
  do i = 1 , nSections
    if ( trim(airfoil_list(i)) .ne. 'interp' ) nAirfoils = nAirfoils + 1
  end do

  allocate(airfoil_list_actual(nAirfoils))
  iAirfoil = 0
  do i = 1 , nSections
    if ( trim(airfoil_list(i)) .ne. 'interp' ) then
      iAirfoil = iAirfoil + 1
      airfoil_list_actual(iAirfoil) = trim(airfoil_list(i))
      call check_file_exists(airfoil_list_actual(iAirfoil), this_sub_name, &
           this_mod_name)
    end if
  end do

  i_aero2 = 1 ; ista = 1 ; iAirfoil = 0
  do iAirfoil = 1 , nAirfoils - 1

    i_aero1 = i_aero2
    do i = i_aero1 + 1 , nSections
      if ( airfoil_list(i) .ne. 'interp' ) then
        i_aero2 = i
        exit
      end if
    end do

    iend = sum(nelem_span_list(1:i_aero2-1))

    do iSpan = ista , iend
      i_airfoil_e(1, iSpan) = iAirfoil
      i_airfoil_e(2, iSpan) = iAirfoil+1

      normalised_coord_e(2,iSpan) = ( rr(2,(iSpan+1)*2) - rr(2,ista*2) ) / &
                                    ( rr(2,iend *2+1) - rr(2,ista*2) )
      if ( iSpan .ne. ista ) then ! else = 0.0_wp
        normalised_coord_e(1,iSpan) = normalised_coord_e(2,iSpan-1)
      end if

    end do

    ista = iend + 1

  end do

! === new-2019-02-06 ===

! ! check ---
! write(*,*)
! write(*,*) ' airfoil_list_actual '
! do i = 1 , size(airfoil_list_actual)
!   write(*,*) trim( airfoil_list_actual(i) )
! end do
! write(*,*)
! write(*,*) ' i_airfoil_e      ,      normalised_coord_e '
! do i = 1 , size(normalised_coord_e,2)
!   write(*,*) i_airfoil_e(:,i) , '          ' , normalised_coord_e(:,i)
! end do
! write(*,*) ' shape(nelem_span_list) : ' , shape(nelem_span_list)
! do i = 1 , size(nelem_span_list)
!   write(*,*) nelem_span_list(i)
! end do
! ! check ---


  ! optional output ----
  npoints_chord_tot = npoint_chord_tot
  ! optional output ----


end subroutine read_mesh_ll

!----------------------------------------------------------------------

!> Function that computes the weights used to interpolate date between
!! two points.
!!
!! The interval defined by the extrema A and B, is discretized by N segments
!! and N+1 points such that
!!
!!    x_i = A + w_i*(B-A)     with i in (0,N)
!!
!! where `w_i` is the weight generated by this function for the i-th point.
!!
!! If a uniform spacing is used the distribution becomes
!!
!!    x_i = A + i/N*(B*A)
!!
!! such that x_0 = A and x_N = B
!!
!! Four options are currently available
!!
!!   ISPACE = 0    Uniform spacing
!!   ISPACE = 1    cosine spacing
!!   ISPACE = 2    left cosine spacing
!!   ISPACE = 3    right cosine spacing

function spacing_weights ( itype, i, n ) result(w)

 integer,      intent(in)  :: itype, i, n
 real(wp)                  :: w


  select case (itype)

  case(1)
    w = 0.5_wp - 0.5_wp * cos( real(i,wp)*pi/ real(n,wp) )

  case(2)
    w = sin( 0.5_wp*real(i,wp)*pi/ real(n,wp) )

  case(3)
    w = 1.0_wp - cos( 0.5_wp*real(i,wp)*pi/ real(n,wp) )

  case default
    w = real(i,wp) / real(n,wp)

  end select

end function spacing_weights

!----------------------------------------------------------------------
!> Set offset between xac and the structural coupling node
subroutine read_xac_offset( filen, rr, xac )
  character(len=*)     , intent(in)  :: filen
  real(wp)             , intent(in)  :: rr(:,:)
  real(wp), allocatable, intent(out) :: xac(:)

  real(wp), allocatable :: y_coord(:), yin(:), xacin(:)

  integer :: nel, np, i, io, ny, j
  integer :: fid = 21

  !> Set y_coord array
  np = size(rr,2) / 2
  allocate(y_coord(np))
  do i = 1, np
    y_coord(i) = rr(2,2*i-1)
  end do
  !> Non-dimensionalization of y_coord
  y_coord = ( y_coord - y_coord(1) ) / ( y_coord(np) - y_coord(1) )

  !> Read offset_xac_file
  open(unit=fid, file=trim(filen))
  ny = 0
  do
    read(fid,*,iostat=io)
    if ( io .lt. 0 ) then; exit
    else                 ; ny = ny + 1
    end if
  end do
  close(fid)

  allocate(yin(ny), xacin(ny))
  open(unit=fid, file=trim(filen))
  do i = 1, ny
    read(fid,*) yin(i), xacin(i)
  end do
  close(fid)

  !> Non-dimensionalization of yin array
  yin = ( yin - yin(1) ) / ( yin(ny) - yin(1) )

  !> Interpolation of xacin in xac
  allocate(xac(np))
  xac(1)  = xacin(1)
  xac(np) = xacin(ny)
  do i = 2, np-1
    do j = 1, ny-1
      if ( ( y_coord(i)-yin(j)   .gt. 0.0_wp ) .and. &
           ( y_coord(i)-yin(j+1) .le. 0.0_wp ) ) then
        xac(i) = ( xacin(j+1) - xacin(j) ) / &
                 (   yin(j+1) -   yin(j) ) * &
                 ( y_coord(i) -   yin(j) ) + xacin(j)
      end if
    end do
  end do


end subroutine read_xac_offset

!-------------------------------------------------------------------------------

subroutine define_section(chord, twist, ElType, nelem_chord, &
  chord_fraction, reference_chord_fraction,&
  reference_point, point_list)

real(wp), allocatable,   intent(out) :: point_list(:,:)
real(wp),                 intent(in) :: reference_point(:), chord_fraction(:)
real(wp),                 intent(in) :: reference_chord_fraction, twist, chord
integer,                  intent(in) :: nelem_chord
character,                intent(in) :: ElType
real(wp), allocatable                :: points_mean_line(:,:)


character(len=*), parameter :: this_sub_name='define_section'

!  character(len=4) :: char_ini4 , char_fin4

integer :: i1

! write(*,*) ' airfoil input ' , airfoil

allocate(point_list(2,2))
! Airfoil geometry +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

point_list(1,:) = (/0.0 , 1.0/)
point_list(2,:) = (/0.0 , 0.0/) 


! Geometric transformation +++++++++++++++++++++++++++++++++++++++++++++++++++
! 1. translation : reference_chord_fraction (defined for a unit-chord airfoil)
point_list(1,:) = point_list(1,:) - reference_chord_fraction
! 2. scaling     : chord
point_list = point_list * chord
! 3. rotation    : twist
point_list = matmul( reshape( (/ cos(twist), -sin(twist) , &
                                sin(twist), cos(twist) /) , (/2,2/) ) , &
                                point_list )


end subroutine define_section

!-------------------------------------------------------------------------------
subroutine define_division(nelem, division)

  real(wp), intent(out) :: division(:)
  integer, intent(in) :: nelem

  real(wp) :: step
  integer :: iPoint

  division = 0.0_wp
  step = 1.0_wp/real(nelem,wp)

  do iPoint = 1,nelem+1
    division(iPoint) = (real(iPoint-1,wp))*step
  enddo

end subroutine define_division

!-------------------------------------------------------------------------------


end module mod_ll_io
