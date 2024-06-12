module mod_new_post_aa

    use mod_param, only: &
      wp, nl, max_char_len, extended_char_len , pi, ascii_real, prev_tri, next_tri, prev_qua, next_qua
    
    use mod_handling, only: &
      error, warning, info, printout, dust_time, t_realtime, new_file_unit, check_file_exists
    
    use mod_parse, only: &
      t_parse, &
      getstr, getlogical, &
      countoption, getint, getreal, getrealarray, getsuboption, finalizeparameters, t_link, check_opt_consistency
    
    use mod_hdf5_io, only: &
      h5loc, &
      open_hdf5_file, &
      close_hdf5_file, &
      open_hdf5_group, &
      close_hdf5_group, &
      read_hdf5, &
      read_hdf5_attr, &
      new_hdf5_file, &
      new_hdf5_group, &
      write_hdf5, &
      read_hdf5_al, &
      check_dset_hdf5
    
    use mod_stringtools, only: &
      LowCase, isInList, isempty
    
    use mod_post_load, only: &
      load_refs, load_res, load_wake_viz , check_if_components_exist
    
    use mod_dat_out, only: &
      dat_out_aa_header, dat_out_aa
    
    use mod_surfpan, only: &
      t_surfpan

    use mod_build_geo, only: &
      build_geometry, build_component_aa 

    use mod_geometry, only: &
     t_geo, t_geo_component, destroy_elements, calc_geo_vel
    
    use mod_basic_io, only: &
      read_real_array_from_file, read_mesh_basic, write_basic
    
    use mod_cgns_io, only: &
      read_mesh_cgns
    
    use mod_parametric_io, only: &
      read_mesh_parametric, read_actuatordisk_parametric
    
    use mod_pointwise_io, only: &
      read_mesh_pointwise , read_mesh_pointwise_ll
    
    use mod_ll_io, only: &
      read_mesh_ll, read_xac_offset
    
    use mod_hinges, only: &
      t_hinge, t_hinge_input, build_hinges, hinge_input_parser
    
    use mod_math, only: &
      cross, vec2mat, dot
    use mod_geo_postpro, only: &
      load_components_postpro, update_points_postpro, prepare_geometry_postpro, &
      expand_actdisk_postpro, calc_geo_data_postpro, move_points

    use mod_sim_param, only: &
      create_param_pre 

    implicit none
    
    public :: new_post_aeroacoustics
    
    private
    
    character(len=max_char_len), parameter :: this_mod_name='mod_new_post_aa'
    character(len=max_char_len) :: msg
    
contains

! --------------------------------------------------------------------------------------------

subroutine new_post_aeroacoustics( sbprms, basename, data_basename, an_name, ia, &
      out_frmt, components_names, all_comp, an_start, an_end, &
      an_step, average )
  type(t_parse), pointer                                   :: sbprms
  character(len=max_char_len) , intent(in)                 :: basename
  character(len=max_char_len) , intent(in)                 :: data_basename
  character(len=max_char_len) , intent(in)                 :: an_name
  integer          , intent(in)                            :: ia
  character(len=max_char_len) , intent(in)                 :: out_frmt
  character(len=max_char_len), allocatable , intent(inout) :: components_names(:)
  logical , intent(in)                                     :: all_comp
  integer , intent(in)                                     :: an_start , an_end , an_step
  logical, intent(in)                                      :: average

  type(t_geo_component), allocatable  :: comps(:)
  character(len=max_char_len)         :: filename
  integer(h5loc)                      :: floc , ploc
  real(wp), allocatable               :: points(:,:)
  integer                             :: nelem, n_time
  real(wp)                            :: time
  real(wp)                            :: p_inf, a_inf, rho_inf, mu_inf 
  real(wp)                            :: u_inf(3)
  integer                             :: fid_out, fid_time
  integer                             :: i_comp, ie, ierr, ies, pc_ind
  real(wp), allocatable               :: refs_R(:,:,:), refs_off(:,:)
  real(wp), allocatable               :: refs_G(:,:,:), refs_f(:,:)
  real(wp), allocatable               :: vort(:), press(:), surfvel(:,:)
  integer                             :: it, ires, imult, num_el
  real(wp)                            :: t
  logical                             :: mult, isopen
  character(len=max_char_len)         :: comp_root, last_mult, compname
  character(len=max_char_len), parameter  :: this_sub_name='new_post_aeroacoustics'

  !   -----------

  type(t_geo_component), allocatable  :: p_comps(:)
  real(wp), allocatable               :: p_points(:,:)
  integer, allocatable                :: vl_ind(:)
  real(wp), allocatable               :: ar_up(:,:), ar_l(:,:) 
  real(wp), allocatable               :: pnor_up(:,:,:), pnor_l(:,:,:) ! decomposition of normals
  real(wp), allocatable               :: pcen_up(:,:,:), pcen_l(:,:,:) ! decomposition of delta centers
  character(len=max_char_len), allocatable :: req_comps(:)

  !   -----------

  write(msg,'(A,I0,A)') nl//'++++++++++ Analysis: ',ia,' aeroacoustics'//nl
  call printout(trim(msg)) 

  ! Load the components (just once)
  call open_hdf5_file(trim(data_basename)//'_geo.h5', floc)

  req_comps = components_names
  call load_components_postpro(comps, points, nelem, floc, &
                components_names, all_comp)

  call close_hdf5_file(floc)

  !building the p_components for profile pannelization of vl commponents
  ! vl = vortex lattice element type
  call call_for_build_component(p_points, p_comps, comps, vl_ind, pc_ind, req_comps)

  if( average ) call error(this_sub_name, this_mod_name, &
    'Cannot output an averaged aeroacoustics analysis')
  if(trim(out_frmt) .ne. 'dat') call error(this_sub_name, this_mod_name, &
    'aeroacoustics analysis available only in dat ascii file format')

  ! Prepare_geometry_postpro
  call prepare_geometry_postpro(comps)

  ! Output time filename
  write(filename,'(A)') trim(basename)//'_'//trim(an_name)//'_time.dat'
  call new_file_unit(fid_time, ierr)
  open(unit=fid_time,file=trim(filename))

  ! Updating geometry on first time step
  ! Open the file
  write(filename,'(A,I4.4,A)') trim(data_basename)//'_res_',an_start,'.h5'
  call open_hdf5_file(trim(filename),floc)
  ! Load the references
  call load_refs(floc, refs_R, refs_off, refs_G, refs_f)
  ! Move component points
  call update_points_postpro(comps, points, refs_R, refs_off, refs_G, refs_f, &
  filen = trim(filename) )
  ! Update points of p_components elements to first time step
  call update_post_aa_geo(comps, p_points, refs_R, refs_off, refs_G, refs_f, p_comps, vl_ind)
  ! Compute the deltas for vl elements
  call compute_deltas(p_comps, comps, vl_ind, pnor_up, pcen_up, pnor_l, pcen_l, ar_up, ar_l)
  call close_hdf5_file(floc)

  ! Time loop
  ires = 0
  n_time = (an_end-an_start)/an_step + 1 ! int general eger division 
  do it = an_start, an_end, an_step
    ires = ires+1

    ! Open the file
    write(filename,'(A,I4.4,A)') trim(data_basename)//'_res_',it,'.h5'
    call open_hdf5_file(trim(filename),floc)

    ! Load free-stream parameters
    call open_hdf5_group(floc,'Parameters',ploc)
    call read_hdf5(time,'time',floc)
    call read_hdf5(rho_inf, 'rho_inf', ploc)
    call read_hdf5(mu_inf, 'mu_inf', ploc)
    call read_hdf5(u_inf, 'u_inf', ploc)
    call read_hdf5(a_inf, 'a_inf', ploc)
    call read_hdf5(p_inf, 'P_inf', ploc)  

    call close_hdf5_group(ploc)

    write(fid_time, '('//ascii_real//')') time

    ! Load the references
    call load_refs(floc, refs_R, refs_off, refs_G, refs_f)

    ! Move the points
    call update_points_postpro(comps, points, refs_R, refs_off, refs_G, refs_f, &
                                filen = trim(filename) )

    !Load the results
    call load_res(floc, comps, vort, press, t, surfvel)
    ! num_el is the total number of elements (lines of the dat file, useful for parsing)
    num_el = 0
    do i_comp = 1,size(comps)   
      num_el = num_el + size(comps(i_comp)%el)
    enddo 

    !cycle on components
    do i_comp = 1,size(comps)
      associate(comp => comps(i_comp))
       
        ! check if the file unit is still open from a previous file
        last_mult = trim(compname)

        !open the file
        if (i_comp .eq. 1) then
          ! Output filename
          write(filename,'(A,I0,A)') trim(basename)//'_'//trim(an_name)//&
          '-',it,'.dat'
          call new_file_unit(fid_out, ierr)
          open(unit=fid_out,file=trim(filename))
          ! write the header here
          if (pc_ind .eq. 0) then ! No vl element present in the simulation
            call dat_out_aa_header( fid_out, num_el, time, p_inf, rho_inf, a_inf, mu_inf, u_inf)
          else ! At least one vl element present in the simulation
            call long_dat_out_aa_header( fid_out, num_el, time, p_inf, rho_inf, a_inf, mu_inf, u_inf)
          end if

        endif

        if (pc_ind .eq. 0) then ! No vl element
          ! writing data output
          do ie = 1,size(comp%el)
            call dat_out_aa( fid_out, comp%el(ie)%cen, comp%el(ie)%nor, &
                    comp%el(ie)%ub, comp%el(ie)%area, comp%el(ie)%pres, rho_inf)
          enddo

        else ! At least one vl element present
          ! writing data output
          call write_long_aa_output (fid_out, comp, vl_ind, rho_inf, i_comp, &
                        & pnor_up, pcen_up, pnor_l, pcen_l, ar_up, ar_l)
        endif
      end associate
    enddo

    if (.not. mult .or. i_comp .eq. size(comps)) then
      !close the file
      close(fid_out)
    endif

    deallocate(refs_R, refs_off, refs_G, refs_f)

    if (allocated(vort ) ) deallocate(vort )
    if (allocated(press) ) deallocate(press)
    if (allocated(press) ) deallocate(surfvel)

      call close_hdf5_file(floc)

  end do ! Time loop

  close(fid_time)

  deallocate(points)
  call destroy_elements(comps)
  deallocate(comps)

  write(msg,'(A,I0,A)') nl//'++++++++++ Aeroacoustics done'//nl
  call printout(trim(msg))


end subroutine new_post_aeroacoustics

! --------------------------------------------------------------------------------------------

subroutine call_for_build_component(p_points, p_comps, comps, vl_ind, pc_ind, req_comps)
  ! Subroutine that sets up the computation of the pannel component for each
  ! vortex lattice component

  character(len=*), parameter               :: input_file_name_def = 'dust_pre.in'
  character(len=max_char_len)               :: input_file_name
  type(t_parse)                             :: prms
  real(wp)                                  :: tol_sew
  real(wp)                                  :: inner_prod_thr
  integer                                   :: n_geo, n_tag, n_name, i, i_geo
  character(len=max_char_len), allocatable  :: comp_names(:)
  character(len=max_char_len), intent(in)   :: req_comps(:)
  character(len=max_char_len), allocatable  :: geo_files(:)
  character(len=max_char_len), allocatable  :: ref_tags(:)
  type(t_link), pointer                     :: lnk
  type(t_geo_component), allocatable, intent(out)    :: p_comps(:)
  real(wp), allocatable , intent(inout)              :: p_points(:,:)
  type(t_geo_component), intent(in)                  :: comps(:)
  integer, intent(inout)                             :: pc_ind
  integer, intent(out), allocatable                  :: vl_ind(:)
  integer, allocatable                               :: ind_req(:) ! Filtering vector for required components vs all components

  input_file_name = input_file_name_def
  call create_param_pre(prms)

  call prms%read_options(input_file_name, printout_val=.false.)

  n_name          = countoption(prms, 'comp_name')
  n_geo           = countoption(prms, 'geo_file')
  n_tag           = countoption(prms, 'ref_tag')
  tol_sew         = getreal(prms, 'tol_se_wing')
  inner_prod_thr  = getreal(prms, 'inner_product_te')

  allocate(comp_names(n_geo), geo_files(n_geo), ref_tags(n_geo))
  do i=1,n_geo
    comp_names(i) = getstr(prms, 'comp_name')
    geo_files(i)  = getstr(prms, 'geo_file', olink=lnk)
    call check_opt_consistency(lnk, prev=.true., prev_opt='comp_name')
    call check_opt_consistency(lnk, next=.true., next_opt='ref_tag')
    ref_tags(i)   = getstr(prms, 'ref_tag')
  enddo

  ! ----------- NEW PART for FILTERING----------------------
  ! Filtering the components: Selecting (and ordering) only the components we are interested in from dust_post
  allocate(ind_req(size(req_comps)))
  do i = 1, n_geo
    do i_geo = 1, size(req_comps)
      if (comp_names(i) .eq. req_comps(i_geo)) then
        ind_req(i_geo) = i ! Filtering vector
      end if
    enddo
  enddo
  n_geo = size(req_comps) ! From now on n_geo is no more the number of all components but only those we are interested in from dust_post

  ! ----------- END NEW PART for FILTERING----------------------

! --------------- ORIGINAL CODE --------------------------------
  ! Allocating p_components for each vl component
  pc_ind = 0
  do i_geo = 1, n_geo
    if (comps(i_geo)%comp_el_type .eq. 'v') then
      pc_ind = pc_ind + 1
    endif
  enddo
  allocate(p_comps(pc_ind))
  allocate(vl_ind(pc_ind)) ! vl_ind = index that links one vl component to its p_component couterpart

  ! Building a p_component for each vl component and its link
  pc_ind = 0
  do i_geo = 1,n_geo
    if (comps(i_geo)%comp_el_type .eq. 'v') then

      pc_ind = pc_ind + 1
      vl_ind(pc_ind) = i_geo
      p_comps(pc_ind)%comp_name = comp_names(ind_req(i_geo))
      p_comps(pc_ind)%ref_tag = ref_tags(ind_req(i_geo))

      ! New calling (FILTERED)
      call build_component_aa(trim(geo_files(ind_req(i_geo))), &
                          trim(ref_tags(ind_req(i_geo))), trim(comp_names(ind_req(i_geo))), pc_ind , &
                          tol_sew , inner_prod_thr, p_comps, p_points, i_geo)

      ! Old calling (NOT FILTERED)
      !call build_component_aa(trim(geo_files(i_geo)), &
      !                    trim(ref_tags(i_geo)), trim(comp_names(i_geo)), pc_ind , &
      !                    tol_sew , inner_prod_thr, p_comps, p_points, i_geo)

    endif
  enddo

! --------------- END ORIGINAL CODE --------------------------------

  !! ---------------- NEW VERSION ------------------------
!
  !! Allocating all possible p_components required
  !allocate(p_comps(size(comps)))
  !! Building all possible p_components required
  !do i_geo = 1,n_geo
!
  !  p_comps(i_geo)%comp_name = comp_names(ind_req(i_geo))
  !  p_comps(i_geo)%ref_tag = ref_tags(ind_req(i_geo))
  !  ! New calling (FILTERED)
  !  call build_component_aa(trim(geo_files(ind_req(i_geo))), &
  !                      trim(ref_tags(ind_req(i_geo))), trim(comp_names(ind_req(i_geo))), i_geo , &
  !                      tol_sew , inner_prod_thr, p_comps, p_points, i_geo)
!
  !  print *, "Element size of p_", trim(comp_names(ind_req(i_geo))), " is ", size(p_comps(i_geo)%el)
  !  ! Old calling (NOT FILTERED)
  !  !call build_component_aa(trim(geo_files(i_geo)), &
  !  !                    trim(ref_tags(i_geo)), trim(comp_names(i_geo)), pc_ind , &
  !  !                    tol_sew , inner_prod_thr, p_comps, p_points, i_geo)
!
  !enddo
!
  !! Selecting ONLY p_components for vl components
  !n_geo = size(comps)
  !!print *, "Size of comp = ", size(comps)
  !!print *, "Size of p_comp = ", size(p_comps)
  !allocate(vl_ind(n_geo))
  !!pc_ind = 0
  !do i_geo = 1,n_geo
  !  print *, "Element size of ", comps(i_geo)%comp_name, " is ", size(comps(i_geo)%el)
  !!  print *, "i_geo = ", i_geo
  !!  if (comps(i_geo)%comp_el_type .eq. 'v') then
  !!    pc_ind = pc_ind + 1
  !!    vl_ind(pc_ind) = i_geo
  !  vl_ind(i_geo) = i_geo
  !  !print *, "p_comp name = ", p_comps(i_geo)%comp_name
  !!  endif
  !enddo
  !!
  !!  p_comps = p_comps(vl_ind)
!
  !! ---------------- ! NEW VERSION ------------------------

  ! Prepare_geometry_postpro for p_components
  call prepare_geometry_postpro(p_comps)

end subroutine call_for_build_component

! --------------------------------------------------------------------------------------------

subroutine update_post_aa_geo(comps, p_points, refs_R, refs_off, refs_G, refs_f, p_comps, vl_ind)
  ! Subroutine that updates the p_component geometry for the actual time step by
  ! updating the positions of the points

  type(t_geo_component), allocatable, intent(inout)    :: p_comps(:)
  real(wp), allocatable , intent(inout)                :: p_points(:,:)
  type(t_geo_component), intent(in)                    :: comps(:)
  real(wp), allocatable, intent(in)                    :: refs_R(:,:,:), refs_off(:,:)
  real(wp), allocatable, intent(in), optional          :: refs_G(:,:,:), refs_f(:,:)
  integer                                              :: ie, i_geo, n_geo, i2
  real(wp), allocatable                                :: rr_hinge_contig(:,:)
  real(wp)                                             :: time_todo = 0.0_wp
  integer, intent(in), allocatable                     :: vl_ind(:)

  ! Cycle on components
  n_geo = size(p_comps)
  do i_geo = 1,n_geo

    ! Move points
    p_points(:,p_comps(i_geo)%i_points) = move_points(p_comps(i_geo)%loc_points, &
                                                      refs_R(:,:,comps(vl_ind(i_geo))%ref_id), &
                                                      refs_off(:,comps(vl_ind(i_geo))%ref_id))

    ! Update hinges                                                
    do i2 = 1, p_comps(i_geo)%n_hinges

      !> Allocating contiguous array
      allocate(rr_hinge_contig(3,size(p_comps(i_geo)%i_points)))
      rr_hinge_contig = p_points(:, p_comps(i_geo)%i_points)
      call p_comps(i_geo)%hinge(i2)%hinge_deflection( p_comps(i_geo)%i_points, &
      rr_hinge_contig, time_todo, postpro=.true. )
      p_points(:, p_comps(i_geo)%i_points) = rr_hinge_contig
      deallocate(rr_hinge_contig)
    enddo

    ! Updating all points and velocities
    associate(p_comp => p_comps(i_geo))
      do ie = 1,size(p_comp%el)
        !> Calculate the centers of the pannels
        call calc_geo_data_postpro(p_comp%el(ie),p_points(:,p_comp%el(ie)%i_ver))

        if ( present(refs_G) .and. present(refs_f) ) then
          !> Calculate the velocity of the centers to impose the boundary condition
          call calc_geo_vel(p_comp%el(ie), refs_G(:,:,comps(vl_ind(i_geo))%ref_id) , &
                                           refs_f(:,comps(vl_ind(i_geo))%ref_id) )
        
        end if
      enddo
    end associate

  enddo

end subroutine update_post_aa_geo

! --------------------------------------------------------------------------------------------

!subroutine compute_deltas(p_comps, comps, vl_ind, dscen_up, dacen_up, dscen_l, dacen_l, dan_up, &
!                        & dan_l, ar_up, ar_l)
subroutine compute_deltas(p_comps, comps, vl_ind, pnor_up, pcen_up, pnor_l, pcen_l, ar_up, ar_l)
  ! Subroutine that compute the deltas necessary for the reconstruction on the profile

  type(t_geo_component), allocatable, intent(in)               :: comps(:)
  type(t_geo_component), allocatable, intent(in)               :: p_comps(:)
  integer, intent(in), allocatable                             :: vl_ind(:)
  integer                                                      :: ie, i_geo, n_geo, ies
  integer                                                      :: nc, ns, i_v, i_up, i_l
  real(wp)                                                     :: cen_up(3), cen_l(3)
  real(wp), allocatable, intent(inout)                         :: ar_up(:,:), ar_l(:,:) ! area ratio
  real(wp), allocatable, intent(inout)                         :: pnor_up(:,:,:), pnor_l(:,:,:) ! decomposition of normals
  real(wp), allocatable, intent(inout)                         :: pcen_up(:,:,:), pcen_l(:,:,:) ! decomposition of delta centers
  real(wp)                                                     :: e1(3), e2(3), e3(3), an(3)

  !allocating deltas:
  n_geo = 0
  do i_geo = 1, size(p_comps)
    n_geo = max(n_geo, size(comps(vl_ind(i_geo))%el))
  enddo
  allocate(ar_up(size(p_comps),n_geo))
  allocate(ar_l(size(p_comps),n_geo))
  allocate(pnor_up(size(p_comps),n_geo,3))
  allocate(pcen_up(size(p_comps),n_geo,3))
  allocate(pnor_l(size(p_comps),n_geo,3))
  allocate(pcen_l(size(p_comps),n_geo,3))

  do i_geo = 1, size(p_comps)
    associate(p_comp => p_comps(i_geo), comp => comps(vl_ind(i_geo)))
      print *, " ------ Doing pan component ", p_comp%comp_name
      print *, " Combined with component ", comp%comp_name

      ns = comp%parametric_nelems_span
      nc = comp%parametric_nelems_chor

      do ies = 1, ns ! cycle on the span
        do ie = 1, nc ! cycle on the chord
          i_v = nc*(ies - 1) + ie ! vl element index
          i_up = nc*(2*ies - 1) + ie ! index for pannel element up
          i_l = nc*(2*ies - 1) - ie +1 ! index for pannel element low

          e1 = comp%el(i_v)%tang(:,2)
          e2 = comp%el(i_v)%nor
          e3 = comp%el(i_v)%tang(:,1)

          ! delta normals
          an = decompose(p_comp%el(i_up)%nor, e1, e2, e3)
          pnor_up(i_geo, i_v, :) = an
          an = decompose(p_comp%el(i_l)%nor, e1, e2, e3)
          pnor_l(i_geo, i_v, :) = an

          ! Centers
          ! module and angle wrt the normal
          cen_up = p_comp%el(i_up)%cen - comp%el(i_v)%cen
          cen_l = p_comp%el(i_l)%cen - comp%el(i_v)%cen
          an = decompose(cen_up, e1, e2, e3)
          pcen_up(i_geo, i_v, :) = an
          an = decompose(cen_l, e1, e2, e3)
          pcen_l(i_geo, i_v, :) = an

          ! Area Ratio
          ar_up(i_geo, i_v) = p_comp%el(i_up)%area / comp%el(i_v)%area
          ar_l(i_geo, i_v) = p_comp%el(i_l)%area / comp%el(i_v)%area

        enddo
      enddo
    end associate
  enddo

end subroutine compute_deltas

! --------------------------------------------------------------------------------------------

subroutine write_long_aa_output (fid_out, comp, vl_ind, rho_inf,i_comp, &
                                & pnor_up, pcen_up, pnor_l, pcen_l, ar_up, ar_l)
  ! Subroutine that sets up the writing of the aa output file for each component by
  ! applying the deltas when necessary

  type(t_geo_component), intent(in)                 :: comp
  integer                                           :: nc, ns, i_v, i_om, pc_ind
  integer, allocatable, intent(in)                  :: vl_ind(:)
  real(wp), intent(in)                              :: rho_inf
  integer                                           :: ie, ies
  integer, intent(in)                               :: fid_out, i_comp
  real(wp), allocatable, intent(in)                 :: ar_up(:,:), ar_l(:,:) 
  real(wp)                                          :: rot_vec(3) ! Rotation vector (normal of section plane)
  real(wp)                                          :: R(3,3) ! Rotation matrix
  real(wp)                                          :: cen_up(3), n_up(3), ub_up(3), area_up
  real(wp)                                          :: cen_l(3), n_l(3), ub_l(3), area_l
  real(wp)                                          :: phi, k(3), omega(3) ! support angle
  real(wp), allocatable, intent(in)                 :: pnor_up(:,:,:), pnor_l(:,:,:) ! decomposition of normals
  real(wp), allocatable, intent(in)                 :: pcen_up(:,:,:), pcen_l(:,:,:) ! decomposition of delta centers
  real(wp)                                          :: e1(3), e2(3), e3(3)

  !print *, " ------ Doing component ", comp%comp_name

  ! Link the vl component to its p_component counterpart
  if (comp%comp_el_type .eq. 'v') then
    do ie = 1,size(pcen_up,1)
      if (vl_ind(ie) .eq. i_comp) then
        pc_ind = ie
      endif
    enddo
  endif

  ns = comp%parametric_nelems_span
  nc = comp%parametric_nelems_chor

  ! cycle on elements
  do ies = 1, ns ! cycle on the span
    ! for each section:
    i_om = (ies - 1) * nc
    !print *, "v2 - v1 = ", comp%el(i_om + 2)%ub - comp%el(i_om + 1)%ub
    !print *, "p2 - p1 = ", comp%el(i_om + 2)%cen - comp%el(i_om + 1)%cen
    omega  = comp_omega(comp%el(i_om + 1)%ub, comp%el(i_om + 1)%cen, comp%el(i_om + nc)%ub, comp%el(i_om + nc)%cen)
    !print *, "omega = ", omega, ' '
    do ie = 1, nc ! cycle on the chord

      i_v = nc*(ies - 1) + ie ! vl element index

      if (comp%comp_el_type .eq. 'v') then
        e1 = comp%el(i_v)%tang(:,2)
        e2 = comp%el(i_v)%nor
        e3 = comp%el(i_v)%tang(:,1)

        ! Upper elements: center
        !print *, " Element coords = ", comp%el(i_v)%cen
        cen_up = apply_comp(pcen_up(pc_ind, i_v, :), e1, e2, e3)
        ub_up = rigid_vel2(comp%el(i_v)%ub, cen_up, omega)
        cen_up = comp%el(i_v)%cen + cen_up
        ! Normals
        n_up = apply_comp(pnor_up(pc_ind, i_v, :), e1, e2, e3)
        ! Areas
        area_up = ar_up(pc_ind, i_v) * comp%el(i_v)%area
        ! Velocity
        !ub_up = rigid_vel(comp%el(i_om +1)%ub, comp%el(i_om +1)%cen, cen_up, omega)
        
        ! Lower elements: center
        cen_l = apply_comp(pcen_l(pc_ind, i_v, :), e1, e2, e3)
        ub_l = rigid_vel2(comp%el(i_v)%ub, cen_l, omega)
        cen_l = comp%el(i_v)%cen + cen_l
        ! Normals
        n_l = apply_comp(pnor_l(pc_ind, i_v, :), e1, e2, e3)
        ! Areas
        area_l = ar_l(pc_ind, i_v) * comp%el(i_v)%area
        ! Velocity
        !ub_l = rigid_vel(comp%el(i_om + 1)%ub, comp%el(i_om +1)%cen, cen_l, omega)

      else
        ! for non vl element assign zeros
        cen_up = (/0._wp, 0._wp, 0._wp/)
        n_up = (/0._wp, 0._wp, 0._wp/)
        ub_up = (/0._wp, 0._wp, 0._wp/)
        area_up = 0._wp
        cen_l = (/0._wp, 0._wp, 0._wp/)
        n_l = (/0._wp, 0._wp, 0._wp/)
        ub_l = (/0._wp, 0._wp, 0._wp/)
        area_l = 0._wp

      end if
      ! effective output file writing
      call long_dat_out_aa ( fid_out, comp%el(i_v)%cen, comp%el(i_v)%nor, comp%el(i_v)%ub, comp%el(i_v)%area, &
                            & comp%el(i_v)%pres, rho_inf, cen_up, n_up, ub_up, &
                            & area_up, cen_l, n_l, ub_l, area_l)
    enddo
  enddo
end subroutine write_long_aa_output

! --------------------------------------------------------------------------------------------

pure function comp_omega(v1, p1, v2, p2)
  ! compute angular velocity of a component section (HP: rigid section)
  real(wp), dimension(3)                :: comp_omega
  real(wp), dimension(3), intent(in)    :: v1, p1, v2, p2
  real(wp)                              :: D
  real(wp), dimension(3)                :: nor

  if (dot(p2 - p1, v2 - v1) .eq. 0) then ! B, C are perpendicular to each other
    comp_omega = inv_cross(p2 - p1, v2 - v1)
  else
    comp_omega = (/0._wp, 0._wp, 0._wp/)
  endif

end function comp_omega

! --------------------------------------------------------------------------------------------

pure function inv_cross(B, C)
  ! Given vector product C = A x B = cross(A, B)
  ! inv_cross compute A from known C e B
  ! C and B must be perpendicular to each other
  real(wp), dimension(3)                :: inv_cross
  real(wp), dimension(3), intent(in)    :: B, C
  real(wp)                              :: D

  inv_cross = cross(B, C)
  if (norm2(cross(inv_cross, B)) .le. 1e-10_wp) then
    D = 0
  else
    D = norm2(C) / norm2(cross(inv_cross, B))
  endif
  inv_cross = D * inv_cross

end function inv_cross

! --------------------------------------------------------------------------------------------

pure function rigid_vel(v1, p1, pp, omega)
  ! Atto di moto rigido: vp = v0 + omega x(p - p0)
  ! Velocità del dei pannelli sul profilo
  real(wp), dimension(3)                :: rigid_vel
  real(wp), dimension(3), intent(in)    :: v1, p1, pp, omega

    rigid_vel = v1 + cross(omega, pp - p1)

end function rigid_vel

! --------------------------------------------------------------------------------------------

pure function rigid_vel2(v1, ds, omega)
  ! Atto di moto rigido: vp = v0 + omega x(p - p0)
  ! Velocità del dei pannelli sul profilo
  real(wp), dimension(3)                :: rigid_vel2
  real(wp), dimension(3), intent(in)    :: v1, ds, omega

    rigid_vel2 = v1 + cross(omega, ds)

end function rigid_vel2

! --------------------------------------------------------------------------------------------

pure function decompose(v, e1, e2, e3)
  ! v = v1 * e1 + v2 * e2 + v3 * e3
  ! Decompose a vector v along the directions e1, e2, e3
  real(wp), dimension(3)                :: decompose ! decompose = (v1, v2, v3)
  real(wp), dimension(3), intent(in)    :: v, e1, e2, e3

  decompose(1) = dot(v, e1) / norm2(e1)**2
  decompose(2) = dot(v, e2) / norm2(e2)**2
  decompose(3) = dot(v, e3) / norm2(e3)**2

end function decompose

! --------------------------------------------------------------------------------------------

pure function apply_comp(v, e1, e2, e3)
  ! v = (v1, v2, v3)
  ! Aplly the decomposition of the vector v along the directions e1, e2, e3
  real(wp), dimension(3)                :: apply_comp ! apply_comp = v1 * e1 + v2 * e2 + v3 * e3
  real(wp), dimension(3), intent(in)    :: v, e1, e2, e3

 apply_comp = v(1) * e1 + v(2) * e2 + v(3) * e3

end function apply_comp

! --------------------------------------------------------------------------------------------

subroutine long_dat_out_aa ( fid , cen, n, vel, area, pres, rho_inf, cen_up, n_up, vel_up, area_up, &
                            cen_low, n_low, vel_low, area_low)
  !> Writing the output file for the acoustic analysis

  integer , intent(in)        :: fid
  real(wp), intent(in)        :: cen(3), n(3), vel(3), area, pres, rho_inf
  real(wp), intent(in)        :: cen_up(3), n_up(3), vel_up(3), area_up
  real(wp), intent(in)        :: cen_low(3), n_low(3), vel_low(3), area_low

  write(fid,'(35'//ascii_real//')') cen, n, area, rho_inf, pres, vel*rho_inf, vel, &
                                    cen_up, cen_low, n_up, n_low, area_up, area_low, vel_up, vel_low

end subroutine long_dat_out_aa

! ---------------------------------------------------------------------------------------------

subroutine long_dat_out_aa_header ( fid , num_el, t, p_inf, rho_inf, a_inf, mu_inf, u_inf)
  !> Writing the header for the output file for the acoustic analysis

  integer , intent(in)        :: fid
  real(wp), intent(in)        :: t
  real(wp), intent(in)        :: p_inf, rho_inf, a_inf, mu_inf
  real(wp), intent(in)        :: u_inf(3)
  integer,  intent(in)        :: num_el

  write(fid,'(A)') '# Aeroacoustic Data'

  write(fid,'(A)') '# Element, Time, Pressure, Density, Sound speed, Dynamic viscosity, Flow velocity'
  write(fid,'(I0,8'//ascii_real//')') num_el, t, p_inf, rho_inf, a_inf, mu_inf, u_inf

  write(fid,'(A)') '# cx, cy, cz, nx, ny, nz, area, rho, pressure, rhoux, rhouy, rhouz, svx, svy, svz,&
                    & cx_u, cy_u, cz_u, cx_l, cy_l, cz_l, nx_u, ny_u, nz_u, nx_l, ny_l, nz_l, area_u,&
                    & area_l, svx_u, svy_u, svz_u, svx_l, svy_l, svz_l '
  
end subroutine long_dat_out_aa_header

! ---------------------------------------------------------------------------------------------

end module mod_new_post_aa