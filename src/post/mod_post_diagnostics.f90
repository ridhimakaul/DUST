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
!!          Alessandro Cocco 
!!=========================================================================

!> Module containing diagnostics tools 
module mod_post_diagnostics

use mod_param, only: &
  wp, nl, max_char_len, pi, ascii_real

use mod_handling, only: &
  error, warning, info, printout, dust_time, t_realtime, check_basename, &
  check_file_exists, new_file_unit

use mod_parse, only: &
  t_parse, &
  getstr, getlogical, getintarray, getrealarray, &
  countoption

use mod_stringtools, only: &
  LowCase, isInList

use mod_wake_test, only: &
  t_wake 

use mod_aeroel, only: &
  c_elem, c_vort_elem,  &
  t_elem_p, t_vort_elem_p 

use mod_hdf5_io, only: &
  h5loc, &
  open_hdf5_file, &
  close_hdf5_file, &
  open_hdf5_group, &
  close_hdf5_group, &
  read_hdf5

use mod_vtk_out_test, only: &
  vtk_out_viz

use mod_vtk_utils, only: &
  t_output_var, add_output_var, copy_output_vars, clear_output_vars

use mod_dat_out, only: &
  dat_out_diagnostic_header

use mod_post_load_test, only: &
  load_wake_post

use iso_c_binding, only: &
  c_intptr_t, c_float, c_int, c_ptr, c_sizeof, c_loc

#if defined(USE_CUDA)
use mod_cudainterface, only:  &
  cuda_stream_create, cuda_stream_synchronize, cuda_stream_destroy, &
  async_memcpy, alloc_dev_ptr, cuda_free, cuda_calculate_diagnostics  
#endif 

implicit none

public :: post_diagnostics

private 

character(len=*), parameter :: this_mod_name = 'mod_post_diagnostics' 
character(len=max_char_len) :: msg  

contains 

subroutine post_diagnostics(sbprms, basename, data_basename, an_name, ia, &
                            out_frmt, an_start, an_end, an_step, average)
  type(t_parse), pointer       :: sbprms
  character(len=*), intent(in) :: basename
  character(len=*), intent(in) :: data_basename
  character(len=*), intent(in) :: an_name
  integer, intent(in)          :: ia
  character(len=*), intent(in) :: out_frmt
  integer, intent(in)          :: an_start, an_end, an_step
  logical, intent(in)          :: average 

  integer(h5loc)                           :: floc , ploc 
  type(t_wake)                             :: wake
  type(t_elem_p), allocatable              :: wake_elems(:)
  type(t_output_var), allocatable          :: out_vars_diagnostic(:) 
  real(wp)                                 :: t, t0, t1
  logical                                  :: use_gpu 
  logical                                  :: out_impulse, out_energy, out_enstropy 
  integer                                  :: n_var, n_print, i_var, it, itave 
  real(wp), allocatable                    :: vars(:,:), total_vars(:, :), part_pos(:,:)
  real(wp), allocatable                    :: time(:)   
  integer                                  :: num_steps, fid_out, ierr 
  character(len=max_char_len), allocatable :: var_names(:) 
  character(len=max_char_len)              :: str_a, var_name, message 
  character(len=max_char_len)              :: filename
  character(len=*), parameter              :: this_sub_name = 'post_flowfield'


  !Check variables to print  
  out_impulse = .false.
  out_energy = .false.
  out_enstropy = .false. 

  n_var = countoption(sbprms, 'variable') 

  allocate(var_names(n_var)) 
  do i_var = 1, n_var 
    var_names(i_var) = getstr(sbprms, 'variable'); call LowCase(var_names(i_var))
  enddo 

  out_impulse = isInList('impulse', var_names) 
  out_energy = isInList('energy', var_names) 
  out_enstropy = isInList('enstropy', var_names) 

  n_print = 0
  if (out_impulse) n_print = n_print + 1
  if (out_energy) n_print = n_print + 1
  if (out_enstropy) n_print = n_print + 1 

  allocate(out_vars_diagnostic(n_print))

  num_steps = (an_end - an_start) / an_step + 1
  allocate(total_vars(5, num_steps)); total_vars = 0.0_wp  
  allocate(time(num_steps)); time = 0.0_wp 

  !> select if to use the gpu
  use_gpu = getlogical(sbprms, 'gpu')

  write(msg,'(A,I0,A)') nl//'++++++++++ Analysis: ',ia,' diagnostics'//nl 
  call printout(trim(msg)) 

  write(*,'(A,I0,A,I0,A,I0)') nl//' it_start, it_end, an_step : ' , &
    an_start , ' , ' , an_end , ' , ' , an_step 
  itave = 0 
  do it = an_start, an_end, an_step ! Time history
    itave = itave + 1

    ! show timing 
    write(*,'(A,I0,A,I0)') ' it : ' , itave , ' / ' , &
      ( an_end - an_start + 1 ) / an_step
    
    ! Open the result file ----------------------
    write(filename,'(A,I4.4,A)') trim(data_basename)//'_res_',it,'.h5'
    call open_hdf5_file(trim(filename),floc) 
    ! Load particle wake 
    call load_wake_post(floc, wake) 
    call read_hdf5(t, 'time', floc)
    call close_hdf5_file(floc)  
    time(itave) = t   
    !> Compute diagnostics 
    t0 = dust_time()

# if defined(USE_CUDA)
    if (use_gpu) then 
      call calculate_diagnostics_gpu(wake, vars, total_vars(:, it))

    else
      call calculate_diagnostics_cpu(wake, vars, total_vars(:, it))
    endif 
# else 
    call calculate_diagnostics_cpu(wake, vars, total_vars(:, it))
#endif
    write(*,*) 'total_vars', total_vars(:, it) 
    t1 = dust_time()
    write(*,'(A,F6.2,A)') ' Time for diagnostics : ', t1 - t0, ' s'

    allocate(part_pos(3, size(wake%wake_parts))); part_pos = vars(1:3, :)  
    !> output diagnostics 
    i_var = 1 
    if(out_impulse) then 
      call add_output_var(out_vars_diagnostic(i_var), vars(4:6, :), &
                          'Impulse', .false.) 
      i_var = i_var + 1 
    endif
    if(out_energy) then 
      call add_output_var(out_vars_diagnostic(i_var), vars(7, :), &
                          'Energy', .false.) 
      i_var = i_var + 1
    endif
    if(out_enstropy) then
      call add_output_var(out_vars_diagnostic(i_var), vars(8, :), &
                          'Enstropy', .false.)
      i_var = i_var + 1
    endif 

    select case (trim(out_frmt)) 
    case('vtk') 
      write(filename,'(A,I4.4,A)') trim(basename)//'_'//&
                                    trim(an_name)//'_diagnostics_',it,'.vtu'
      call vtk_out_viz(filename,      &  
                    vp_rr=part_pos, vp_vars=out_vars_diagnostic) 
    case default
      call error('dust_post','','Unknown format '//trim(out_frmt)//&
                    ' for diagnostic output') 
    end select

    call clear_output_vars(out_vars_diagnostic)
    deallocate(vars, part_pos) 
    
  
  enddo

  !> write dat file for total vars 
  !> Open output .dat file
  call new_file_unit(fid_out, ierr) 
  write(filename,'(A)') trim(basename)//'_'//trim(an_name)//'_diagnostic.dat' 
  open(unit=fid_out, file=trim(filename)) 
  call dat_out_diagnostic_header(fid_out) 
  do it = 1, num_steps 
    write(fid_out, '('//ascii_real//')',  advance='no') time(it)                    ! time 
    write(fid_out, '(3'//ascii_real//')', advance='no') total_vars(1:3, it)         ! impulse
    write(fid_out, '('//ascii_real//')',  advance='no') norm2(total_vars(1:3, it))  ! impulse norm
    write(fid_out, '('//ascii_real//')',  advance='no') total_vars(4, it)           ! energy
    write(fid_out, '('//ascii_real//')',  advance='no') total_vars(5, it)           ! enstropy 
    write(fid_out, '(A)', advance='no') nl
  enddo 
  close(fid_out)

  !> Deallocate
  deallocate(var_names, out_vars_diagnostic, total_vars, time) 
  write(msg,'(A,I0,A)') nl//'++++++++++ Diagnostics done'//nl
  call printout(trim(msg))

end subroutine post_diagnostics

subroutine calculate_diagnostics_cpu(wake, vars, total_vars) 
  type(t_wake), intent(in)               :: wake
  real(wp),     allocatable, intent(out) :: vars(:,:)   
  real(wp),                  intent(out) :: total_vars(5) 
  
  integer :: ip, iq 
  real(wp) :: pos(3), mag_p, dir_p(3) 
  real(wp) :: imp(3), ener, enstr 
  real(wp) :: impulse(3), energy, enstropy 

  allocate(vars(8, size(wake%wake_parts))); vars = 0.0_wp ! pos, impulse(x,y,z), energy, enstropy

!$omp parallel do private(ip, iq, pos, mag_p, dir_p, imp, ener, enstr, impulse, energy, enstropy) 
  do ip = 1, size(wake%wake_parts)
    impulse = 0.0_wp
    energy = 0.0_wp
    enstropy = 0.0_wp
    pos = wake%wake_parts(ip)%cen 
    mag_p = wake%wake_parts(ip)%mag
    dir_p = wake%wake_parts(ip)%dir  
    call wake%wake_parts(ip)%compute_impulse(imp)
    do iq = 1, size(wake%wake_parts)
      
      if (ip .ne. iq) then
        call wake%wake_parts(iq)%compute_energy(pos, mag_p, dir_p, ener)
        energy = energy + ener
      endif
      
      call wake%wake_parts(iq)%compute_enstropy(pos, mag_p, dir_p, enstr)
      enstropy = enstropy + enstr 
    end do
    !> add self energy 
    call wake%wake_parts(ip)%compute_energy_self(ener) 
    energy = energy + ener 
    impulse(1:3) = imp 
    !              1:3   4:6     7       8
    vars(:,ip) = (/pos, impulse, energy, enstropy/)  
  end do
!$omp end parallel do 
  
  !> calculate total vars as sum along the particles  
  total_vars = 0.0_wp
  write(*,*) 'cen', vars(1:3,1), vars(4:6,1), vars(7,1), vars(8,1) 
!!$omp parallel do private(ip) 
  do ip = 1, size(wake%wake_parts)
    total_vars(1) = total_vars(1) + vars(4,ip)
    total_vars(2) = total_vars(2) + vars(5,ip)
    total_vars(3) = total_vars(3) + vars(6,ip)
    total_vars(4) = total_vars(4) + vars(7,ip)
    total_vars(5) = total_vars(5) + vars(8,ip)
  end do 
!!$omp end parallel do 

end subroutine calculate_diagnostics_cpu  

subroutine calculate_diagnostics_gpu(wake, vars, total_vars)
  type(t_wake), intent(in)               :: wake
  real(wp),     allocatable, intent(out) :: vars(:,:)   
  real(wp),                  intent(out) :: total_vars(5) 
  
  integer                             :: ip, n_prt 
  !> host array  
  integer(c_int), allocatable, target :: id_part(:)
  real(c_float),  allocatable, target :: cen(:), dir(:), mag(:), rVortex(:)
  real(c_float),  allocatable, target :: impulse(:), energy(:), enstropy(:) 
  !> host pointers
  type(c_ptr)                         :: h_id_part_prt
  type(c_ptr)                         :: h_cen_prt, h_dir_prt, h_mag_prt, h_rVortex_prt
  type(c_ptr)                         :: h_impulse_prt, h_energy_prt, h_enstropy_prt
  !> device pointers 
  type(c_ptr)                         :: d_id_part
  type(c_ptr)                         :: d_cen, d_dir, d_mag, d_rVortex
  type(c_ptr)                         :: d_impulse, d_energy, d_enstropy

  !> cuda stream
  integer(c_intptr_t)  :: stream 
  integer(c_int)  :: ierr 

  character(len=*), parameter :: this_sub_name = 'calculate_diagnostics_gpu'

  n_prt = size(wake%wake_parts) 
  allocate(vars(8, n_prt));        vars = 0.0_wp 
  ! Allocate the arrays 
  allocate(id_part(n_prt));    id_part  = 0
  allocate(cen(3*n_prt));      cen      = 0.0_wp
  allocate(dir(3*n_prt));      dir      = 0.0_wp
  allocate(mag(n_prt));        mag      = 0.0_wp
  allocate(rVortex(n_prt));    rVortex  = 0.0_wp 
  allocate(impulse(3*n_prt));  impulse  = 0.0_wp 
  allocate(energy(n_prt));     energy   = 0.0_wp
  allocate(enstropy(n_prt));   enstropy = 0.0_wp 
  
  !> Fill the arrays 
  do ip = 1, n_prt
    id_part(ip) = ip
    cen(3*(ip-1)+1:3*ip) = wake%wake_parts(ip)%cen
    dir(3*(ip-1)+1:3*ip) = wake%wake_parts(ip)%dir
    rVortex(ip) = wake%wake_parts(ip)%r_Vortex
    mag(ip) = wake%wake_parts(ip)%mag
  end do

#if defined(USE_CUDA) 
  !> Allocate the arrays on the device
  call alloc_dev_ptr(d_id_part,  int(n_prt,    c_intptr_t), c_sizeof(int(c_int)),    ierr) 
  call alloc_dev_ptr(d_cen,      int(3*n_prt,  c_intptr_t), c_sizeof(real(c_float)), ierr)
  call alloc_dev_ptr(d_dir,      int(3*n_prt,  c_intptr_t), c_sizeof(real(c_float)), ierr)
  call alloc_dev_ptr(d_mag,      int(n_prt,    c_intptr_t), c_sizeof(real(c_float)), ierr)
  call alloc_dev_ptr(d_rVortex,  int(n_prt,    c_intptr_t), c_sizeof(real(c_float)), ierr) 
  call alloc_dev_ptr(d_impulse,  int(3*n_prt,  c_intptr_t), c_sizeof(real(c_float)), ierr) 
  call alloc_dev_ptr(d_energy,   int(n_prt,    c_intptr_t), c_sizeof(real(c_float)), ierr)
  call alloc_dev_ptr(d_enstropy, int(n_prt,    c_intptr_t), c_sizeof(real(c_float)), ierr)
  if (ierr .ne. 0) then 
    call error(this_sub_name, 'Error allocating device memory')
  endif

  !> Obtain the host pointers
  h_id_part_prt = c_loc(id_part)
  h_cen_prt = c_loc(cen)
  h_dir_prt = c_loc(dir)
  h_mag_prt = c_loc(mag)
  h_rVortex_prt = c_loc(rVortex)
  h_impulse_prt = c_loc(impulse)
  h_energy_prt = c_loc(energy)
  h_enstropy_prt = c_loc(enstropy) 

  !> Cuda stream 
  ierr = cuda_stream_create(stream) 
  if (ierr .ne. 0) then 
    call error(this_sub_name, 'Error creating cuda stream')
  endif

  !> Copy the arrays to the device
  call async_memcpy(d_id_part, h_id_part_prt, int(n_prt, c_intptr_t),   c_sizeof(int(c_int)),    1, stream, ierr) 
  call async_memcpy(d_cen,     h_cen_prt,     int(3*n_prt, c_intptr_t), c_sizeof(real(c_float)), 1, stream, ierr) 
  call async_memcpy(d_dir,     h_dir_prt,     int(3*n_prt, c_intptr_t), c_sizeof(real(c_float)), 1, stream, ierr) 
  call async_memcpy(d_mag,     h_mag_prt,     int(n_prt, c_intptr_t),   c_sizeof(real(c_float)), 1, stream, ierr)
  call async_memcpy(d_rVortex, h_rVortex_prt, int(n_prt, c_intptr_t),   c_sizeof(real(c_float)), 1, stream, ierr)  

  if (ierr .ne. 0) then 
    call error(this_sub_name, 'Error copying arrays to device')
  endif

  !> Call the cuda kernel
  call cuda_calculate_diagnostics(n_prt, d_id_part, d_cen, d_dir, d_mag, d_rVortex, &
                                  d_impulse, d_energy, d_enstropy, stream)  
  
  ierr = cuda_stream_synchronize(stream)
  if (ierr .ne. 0) then 
    call error(this_sub_name, 'Error synchronizing cuda stream')
  endif

  !> Copy the arrays back to the host
  call async_memcpy(h_impulse_prt, d_impulse, int(3*n_prt, c_intptr_t), c_sizeof(real(c_float)), 2, stream, ierr)
  call async_memcpy(h_energy_prt,  d_energy,  int(n_prt, c_intptr_t),   c_sizeof(real(c_float)), 2, stream, ierr)
  call async_memcpy(h_enstropy_prt, d_enstropy, int(n_prt, c_intptr_t), c_sizeof(real(c_float)), 2, stream, ierr)

  if (ierr .ne. 0) then 
    call error(this_sub_name, 'Error copying arrays back to host')
  endif

  !> Free the device memory
  ierr = cuda_free(d_id_part)
  ierr = cuda_free(d_cen)
  ierr = cuda_free(d_dir)
  ierr = cuda_free(d_mag)
  ierr = cuda_free(d_rVortex)
  ierr = cuda_free(d_impulse)
  ierr = cuda_free(d_energy)
  ierr = cuda_free(d_enstropy)

  if (ierr .ne. 0) then 
    call error(this_sub_name, 'Error freeing device memory')
  endif

  !> Free the cuda stream
  ierr = cuda_stream_destroy(stream)
  if (ierr .ne. 0) then 
    call error(this_sub_name, 'Error destroying cuda stream')
  endif

#endif 

  !> write vars 
  total_vars = 0.0_wp
!!$omp parallel do private(ip)
  do ip = 1, n_prt
    vars(:,ip) = (/cen(3*(ip-1)+1:3*ip),    &
                  impulse(3*(ip-1)+1:3*ip), &
                  energy(ip), enstropy(ip)/) 
    total_vars(1) = total_vars(1) + impulse(3*(ip-1)+1)
    total_vars(2) = total_vars(2) + impulse(3*(ip-1)+2)
    total_vars(3) = total_vars(3) + impulse(3*(ip-1)+3)
    total_vars(4) = total_vars(4) + energy(ip)
    total_vars(5) = total_vars(5) + enstropy(ip)
  end do 
!!$omp end parallel do
  write(*,*) 'cen', vars(1:3,1), vars(4:6,1), vars(7,1), vars(8,1) 
  !> Free the arrays 
  deallocate(id_part, cen, dir, mag, rVortex, impulse, energy, enstropy) 

end subroutine calculate_diagnostics_gpu

end module mod_post_diagnostics 
