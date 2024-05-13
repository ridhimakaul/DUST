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
      cross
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

!type :: P_profile
!
!  real(wp) :: cen_up(3)
!  real(wp) :: n_up(3)
!  real(wp) :: vel_up(3)
!  real(wp) :: area_up
!  real(wp) :: cen_l(3)
!  real(wp) :: n_l(3)
!  real(wp) :: vel_l(3)
!  real(wp) :: area_l
!
!end type p_profile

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
  integer                             :: i_comp, ie, ierr, ies
  real(wp), allocatable               :: refs_R(:,:,:), refs_off(:,:)
  real(wp), allocatable               :: refs_G(:,:,:), refs_f(:,:)
  real(wp), allocatable               :: vort(:), press(:), surfvel(:,:)
  integer                             :: it, ires, imult, num_el
  real(wp)                            :: t
  logical                             :: mult, isopen
  character(len=max_char_len)         :: comp_root, last_mult, compname
  character(len=max_char_len), parameter  :: this_sub_name='new_post_aeroacoustics'

  !   -----------
  !character(len=*), parameter               :: input_file_name_def = 'dust_pre.in'
  !character(len=max_char_len)               :: input_file_name
  !type(t_parse)                             :: prms
  !real(wp)                                  :: tol_sew
  !real(wp)                                  :: inner_prod_thr
  !integer                                   :: n_geo, n_tag, n_name, i, i_geo
  !character(len=max_char_len), allocatable  :: comp_names(:)
  !character(len=max_char_len), allocatable  :: geo_files(:)
  !character(len=max_char_len), allocatable  :: ref_tags(:)
  !type(t_link), pointer                     :: lnk
  !real(wp),intent(in)          :: global_tol_sew , global_inner_prod_te
  type(t_geo_component), allocatable  :: p_comps(:)
  real(wp), allocatable               :: p_points(:,:)
  real(wp) :: cen_up(3), n_up(3), ub_up(3), area_up
  real(wp) :: cen_l(3), n_l(3), ub_l(3), area_l
  integer :: nc, ns, i_v, i_up, i_l
  !   -----------

  write(msg,'(A,I0,A)') nl//'++++++++++ Analysis: ',ia,' aeroacoustics'//nl
  call printout(trim(msg)) 

  ! Standard post_aeroacoustic ----------------------------------------
  ! Load the components (just once)
  call open_hdf5_file(trim(data_basename)//'_geo.h5', floc)

  call load_components_postpro(comps, points, nelem, floc, &
                components_names, all_comp)

  call close_hdf5_file(floc)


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

    !building the p_components for profile pannelization 

    call call_for_build_component(comps, p_points, refs_R, refs_off, refs_G, refs_f, p_comps)

    !> Applying the references to p_comps and BC velocity
    !if (it .eq. an_start) then ! only in the first time step
      !do i_geo = 1,n_geo
      !  associate(p_comp => p_comps(i_geo))
      !    do ie = 1,size(p_comp%el)
      !      p_points(:,p_comp%i_points) = move_points(p_comp%loc_points, &
      !                                    refs_R(:,:,comps(i_geo)%ref_id), &
      !                                    refs_off(:,comps(i_geo)%ref_id))
      !      call calc_geo_data_postpro(p_comp%el(ie),p_points(:,p_comp%el(ie)%i_ver))
      !      !if ( present(refs_G) .and. present(refs_f) ) then
      !      !  !> Calculate the velocity of the centers to impose the boundary condition
      !      !  call calc_geo_vel(p_comp%el(ie), refs_G(:,:,comps(i_geo)%ref_id) , &
      !      !                                  refs_f(:,comps(i_geo)%ref_id) )
      !      !end if
      !    enddo
      !  end associate
      !enddo
    !end if



    !cycle on components
    do i_comp = 1,size(comps)
      associate(comp => comps(i_comp), p_comp => p_comps(i_comp))
       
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
          call new_dat_out_aa_header( fid_out, num_el, time, p_inf, rho_inf, a_inf, mu_inf, u_inf)

        endif

        ns = comp%parametric_nelems_span
        nc = comp%parametric_nelems_chor
        !cycle on elements
        do ies = 1, ns
          do ie = 1, nc
            i_v = nc*(ies - 1) + ie
            i_up = nc*(2*ies - 1) + ie
            i_l = nc*(2*ies - 1) - ie +1

            cen_up = p_comp%el(i_up)%cen
            n_up = p_comp%el(i_up)%nor
            ub_up = p_comp%el(i_up)%ub
            area_up = p_comp%el(i_up)%area
            cen_l = p_comp%el(i_l)%cen
            n_l = p_comp%el(i_l)%nor
            ub_l = p_comp%el(i_l)%ub
            area_l = p_comp%el(i_l)%area

            !call dat_out_aa( fid_out, comp%el(ie)%cen, comp%el(ie)%nor, &
            !      comp%el(ie)%ub, comp%el(ie)%area, comp%el(ie)%pres, rho_inf)
            call new_dat_out_aa ( fid_out, comp%el(i_v)%cen, comp%el(i_v)%nor, comp%el(i_v)%ub, comp%el(i_v)%area, &
                                  comp%el(i_v)%pres, rho_inf, cen_up, n_up, ub_up, &
                                  area_up, cen_l, n_l, ub_l, area_l)
          enddo
        enddo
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

! build_component_aa

! --------------------------------------------------------------------------------------------

subroutine compute_variations()

end subroutine compute_variations
! --------------------------------------------------------------------------------------------
subroutine call_for_build_component(comps, p_points, refs_R, refs_off, refs_G, refs_f, p_comps)

  character(len=*), parameter               :: input_file_name_def = 'dust_pre.in'
  character(len=max_char_len)               :: input_file_name
  type(t_parse)                             :: prms
  real(wp)                                  :: tol_sew
  real(wp)                                  :: inner_prod_thr
  integer                                   :: n_geo, n_tag, n_name, i, i_geo
  character(len=max_char_len), allocatable  :: comp_names(:)
  character(len=max_char_len), allocatable  :: geo_files(:)
  character(len=max_char_len), allocatable  :: ref_tags(:)
  type(t_link), pointer                     :: lnk
  !real(wp),intent(in)          :: global_tol_sew , global_inner_prod_te
  type(t_geo_component), allocatable, intent(out)  :: p_comps(:)
  real(wp), allocatable , intent(inout)              :: p_points(:,:)
  type(t_geo_component), intent(in)                  :: comps(:)
  real(wp), allocatable, intent(in)                  :: refs_R(:,:,:), refs_off(:,:)
  real(wp), allocatable, intent(in), optional        :: refs_G(:,:,:), refs_f(:,:)
  integer                                            :: ie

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
    comp_names(i) ='p_'// getstr(prms, 'comp_name')
    geo_files(i)  = getstr(prms, 'geo_file', olink=lnk)
    call check_opt_consistency(lnk, prev=.true., prev_opt='comp_name')
    call check_opt_consistency(lnk, next=.true., next_opt='ref_tag')
    ref_tags(i)   = getstr(prms, 'ref_tag')
  enddo

  allocate(p_comps(n_geo))
  do i_geo = 1,n_geo
    associate(p_comp => p_comps(i_geo))

      p_comp%comp_name = comp_names(i_geo)
      p_comp%ref_tag = ref_tags(i_geo)

      call build_component_aa(trim(geo_files(i_geo)), &
                          trim(ref_tags(i_geo)), trim(comp_names(i_geo)), i_geo , &
                          tol_sew , inner_prod_thr, p_comps, p_points, comps, refs_R, refs_off, &
                          refs_G, refs_f)

      call prepare_geometry_postpro(p_comps)

      do ie = 1,size(p_comp%el)
        !> Calculate the centers of the pannels
        call calc_geo_data_postpro(p_comp%el(ie),p_points(:,p_comp%el(ie)%i_ver))
        print *, 'p-centers: ', p_comp%el(ie)%cen
        if ( present(refs_G) .and. present(refs_f) ) then
          !> Calculate the velocity of the centers to impose the boundary condition
          call calc_geo_vel(p_comp%el(ie), refs_G(:,:,comps(i_geo)%ref_id) , &
                                          refs_f(:,comps(i_geo)%ref_id) )
        end if
      enddo
    end associate
  enddo


end subroutine call_for_build_component
! --------------------------------------------------------------------------------------------

subroutine new_dat_out_aa ( fid , cen, n, vel, area, pres, rho_inf, cen_up, n_up, vel_up, area_up, &
                            cen_low, n_low, vel_low, area_low)
  integer , intent(in) :: fid
  real(wp), intent(in) :: cen(3), n(3), vel(3), area, pres, rho_inf
  real(wp), intent(in) :: cen_up(3), n_up(3), vel_up(3), area_up
  real(wp), intent(in) :: cen_low(3), n_low(3), vel_low(3), area_low

  write(fid,'(35'//ascii_real//')') cen, n, area, rho_inf, pres, vel*rho_inf, vel, &
                                    cen_up, cen_low, n_up, n_low, area_up, area_low, vel_up, vel_low

end subroutine new_dat_out_aa

! ---------------------------------------------------------------------------------------------

subroutine new_dat_out_aa_header ( fid , num_el, t, p_inf, rho_inf, a_inf, mu_inf, u_inf)
  integer , intent(in) :: fid
  real(wp), intent(in) :: t
  real(wp), intent(in) :: p_inf, rho_inf, a_inf, mu_inf
  real(wp), intent(in) :: u_inf(3)
  integer,  intent(in) :: num_el

  write(fid,'(A)') '# Aeroacoustic Data'

  write(fid,'(A)') '# Element, Time, Pressure, Density, Sound speed, Dynamic viscosity, Flow velocity'
  write(fid,'(I0,8'//ascii_real//')') num_el, t, p_inf, rho_inf, a_inf, mu_inf, u_inf

  write(fid,'(A)') '# cx, cy, cz, nx, ny, nz, area, rho, pressure, rhoux, rhouy, rhouz, svx, svy, svz,&
                    & cx_u, cy_u, cz_u, cx_l, cy_l, cz_l, nx_u, ny_u, nz_u, nx_l, ny_l, nz_l, area_u,&
                    & area_l, svx_u, svy_u, svz_u, svx_l, svy_l, svz_l '
  
end subroutine new_dat_out_aa_header

! ---------------------------------------------------------------------------------------------

end module mod_new_post_aa