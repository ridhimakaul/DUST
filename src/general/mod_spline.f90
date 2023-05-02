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
!! Copyright (C) 2018-2023 Politecnico di Milano,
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
!!          Davide Montagnani
!!=========================================================================

module mod_spline

use mod_param, only: &
  wp, max_char_len, pi
use mod_math, only: & 
  trisol
use mod_handling, only: &
  error, warning, info, printout, new_file_unit, check_file_exists
  
implicit none

public :: t_spline, hermite_spline, deallocate_spline, curv, seval, deval

private

character(len=*), parameter :: this_mod_name = 'mod_spline' 
! ----------------------------------------------------------------------
!> spline type
type :: t_spline
  real(wp) , allocatable  :: rr(:,:)  ! points to be interpolate ( n_d , n_points)
  real(wp) , allocatable  :: dp(:,:)  ! derivative at int. points( n_d , n_points)
  real(wp) , allocatable  :: t(:)     ! array of the param describing the spline
  real(wp) , allocatable  :: dt(:)    ! dt between two points of the spline
  character(max_char_len) :: e_bc(2)  ! bc: 'der', 'free'
  real(wp) , allocatable  :: d0(:)    ! derivative at the first point
  real(wp) , allocatable  :: d1(:)    ! derivative at the end point
end type t_spline

! ----------------------------------------------------------------------
contains
! ----------------------------------------------------------------------
!> build hermite_spline
subroutine hermite_spline ( mesh_file, spl, nelems , par_tension , par_bias      , &
                            type_span, rr_spl , nn_spl , &
                            ip_spl, ss_spl , &
                            spl_spl, &
                            leng, s_in , nor_in )
  type(t_spline)               , intent(inout) :: spl
  integer                      , intent(in)    :: nelems
  real(wp)                     , intent(in)    :: par_tension
  real(wp)                     , intent(in)    :: par_bias
  character(len=*)             , intent(in)    :: type_span
  character(len=*)             , intent(in)    :: mesh_file
  real(wp)                     , intent(out)   :: rr_spl(:,:)
  real(wp)                     , intent(out)   :: nn_spl(:,:)
  integer                      , intent(out)   :: ip_spl(:,:)
  real(wp)                     , intent(out)   :: ss_spl(:)
  real(wp)                     , intent(out)   :: spl_spl(:)
  real(wp)                     , intent(out)   :: leng
  real(wp)                     , intent(out)   ::   s_in(:)
  real(wp)                     , intent(out)   :: nor_in(:,:)
  character(len=*), parameter                  :: this_sub_name = 'hermite_spline'
  integer :: n_d , n_points , n_splines
  real(wp) , allocatable :: ll(:)  ! useless with this def of %t

  real(wp) , allocatable :: spl_s(:)

  ! spline reconstruction
  integer , parameter :: n_points1 = 100  ! now hardcoded (pass as a default input)
  real(wp) , allocatable :: tv1(:) , s(:) , s_spl(:)
  real(wp) , allocatable :: rr(:,:)

  integer :: i_r , i , j

  !> scale derivatives
  spl%d0 = spl%d0
  spl%d1 = spl%d1


  !> check input consistency
  if ( nelems .ne. size(rr_spl,1)-1 ) then
    write(*,*) ' error in hermite_spline : '
    write(*,*) '  nelems .ne. size(rr_spl,1)-1 . stop ' ; stop
  end if
  if ( nelems .ne. size(nn_spl,1)-1 ) then
    write(*,*) ' error in hermite_spline : '
    write(*,*) '  nelems .ne. size(nn_spl,1)-1 . stop ' ; stop
  end if

  !> ...
  if ( allocated(spl% t) ) deallocate(spl% t)
  if ( allocated(spl%dt) ) deallocate(spl%dt)
  if ( allocated(spl%dp) ) deallocate(spl%dp)


  !> dimensions
  n_d      = size(spl%rr,2)
  n_points = size(spl%rr,1) ; n_splines = n_points - 1

  ! === parameter vectors %t, %dt ===
  ! todo: check the sensitivity of the spline w.r.t. the param array t
  allocate( spl%t ( n_points  ) ) ; spl%t  = 0.0_wp
  allocate( spl%dt( n_splines ) ) ; spl%dt = 0.0_wp
  allocate( ll    ( n_splines ) ) ; ll     = 0.0_wp
  spl%t( 1) = 0.0_wp
  ll(    1) = norm2( spl%rr(2,:) - spl%rr(1,:) )
  spl%t( 2) = ll(1)
  spl%dt(1) = spl%t(2) - spl%t(1)
  do i = 2 , n_splines
    ll(    i  ) = norm2( spl%rr(i+1,:) - spl%rr(i,:) ) + ll(i-1)
    spl%t( i+1) = ll(i)
    spl%dt(i  ) = spl%t(i+1) - spl%t(i)
  end do
  deallocate(ll)

  allocate(spl%dp(n_points,n_d)) ; spl%dp = 0.0_wp

  !> following Paul Bourke description of splines
  !> http://paulbourke.net/miscellaneous/interpolation/

  !> === inner points ===
  do i = 2 , n_points - 1

    spl%dp(i,:) = 0.5_wp * ( 1.0_wp - par_tension ) * &
               ( ( spl%rr(i  ,:) -spl%rr(i-1,:) ) * ( 1.0_wp + par_bias ) + &
                 ( spl%rr(i+1,:) -spl%rr(i  ,:) ) * ( 1.0_wp - par_bias ) )

  end do

  !> === end points ===
  !-> first point
  if (     trim( spl%e_bc(1) ) .eq. 'derivative' ) then

    spl%dp(1,:) = spl%d0 / norm2(spl%d0) * norm2( spl%dp(2,:) )

  elseif ( trim( spl%e_bc(1) ) .eq. 'free'       ) then
    spl%dp(1,:) = 0.5_wp * ( - spl%dp(2,:) + 3.0_wp / spl%dt(1) * &
                            ( spl%rr(2,:) - spl%rr(1,:) ) ) ;
  else
    write(*,*) ' hermite_spline. Wrong b.c. '
    write(*,*) ' Only "derivative" implemented so far. Stop.' ; stop
  end if

  !-> last point
  if (     trim( spl%e_bc(2) ) .eq. 'derivative' ) then
    spl%dp(n_points,:) = spl%d1 / norm2(spl%d1) * norm2(spl%dp(n_points-1,:))
  elseif ( trim( spl%e_bc(2) ) .eq. 'free'       ) then
    spl%dp(n_points,:) = 0.5_wp * ( - spl%dp(n_points-1,:) + 3.0_wp / spl%dt(n_splines) * &
                                    ( spl%rr(n_points  ,:) - spl%rr(n_points-1,:) ) )
  else
    write(*,*) ' hermite_spline. Wrong b.c. '
    write(*,*) ' Only "derivative" implemented so far. Stop.' ; stop
  end if


  ! === tangent vector to the reference line ===
  nor_in = 0.0_wp
  do i = 1 , n_points
    nor_in(i,:) = spl%dp(i,:)
    nor_in(i,:) = nor_in(i,:) / norm2(nor_in(i,:))
  end do


  ! === spline (non-uniform param) ===
  allocate(rr( n_points1*n_splines + 1,n_d))
  allocate(tv1(n_points1))
  allocate( s( n_points1*n_splines + 1 ) )   ! overall curvilinear coord.
  allocate(spl_s(n_points)) ; spl_s = 0.0_wp ! overall curv. coord of the input points
  i_r = 0
  do i = 1 , n_splines

    if ( i .ne. n_splines ) then
      tv1 = (/ ( real(j,wp) , j = 0,n_points1-1 ) /) / real(n_points1,wp)
    else
      if ( allocated(tv1) ) deallocate(tv1)
      allocate(tv1(n_points1+1))
      tv1 = (/ ( real(j,wp) , j = 0,n_points1   ) /) / real(n_points1,wp)
    end if

    do j = 1 , size(tv1)
      i_r = i_r + 1  ! update index
      !> point coords
      rr(i_r,:) = hermite_p1(tv1(j)) * spl%rr(i  ,:) + &
                  hermite_p2(tv1(j)) * spl%rr(i+1,:) + &
                  hermite_d1(tv1(j)) * spl%dp(i  ,:) + &
                  hermite_d2(tv1(j)) * spl%dp(i+1,:)
      !> curvilinear coord.
      if ( i_r .ne. 1 ) then
        s(i_r) = s(i_r-1) + norm2(rr(i_r,:) - rr(i_r-1,:) )
      else
        s(i_r) = 0.0_wp  ! first point: s = 0
      end if
    end do

    spl_s(i+1) = s(i_r)

  end do

  !> s \in [ 0 , 1 ]
  leng = s(size(s))
  s     = s / s(size(s))

  s_in = spl_s           ! curvilinear coord of the input points
  spl_s = spl_s / spl_s(size(spl_s)) ! and its non-dimensionalisation


  deallocate(tv1)

  ! === spline ===
  !  allocate(rr_spl(nelems+1,3)) <- passed as an input
  allocate(s_spl(nelems+1)) ! curvilinear coord of the output points
  if ( trim(type_span) .eq. 'uniform' ) then
    s_spl = (/ ( real(j,wp) , j = 0, nelems ) /) / real(nelems,wp)
  elseif ( trim(type_span) .eq. 'cosine' ) then
    s_spl = 0.5_wp * ( 1.0_wp - cos( (/ (real(j,wp) , j = 0, nelems) /)*pi/ real(nelems,wp) ) )
  elseif ( trim(type_span) .eq. 'cosineOB' ) then
    s_spl = sin( 0.5_wp*(/(real(j,wp) , j = 0, nelems)/)*pi/ real(nelems,wp) )
  elseif ( trim(type_span) .eq. 'cosineIB' ) then
    s_spl = 1.0_wp - cos(0.5_wp*(/(real(j,wp) , j = 0, nelems)/)*pi/ real(nelems,wp) )
  elseif ( trim(type_span) .eq. 'equalarea' ) then
    s_spl = sqrt((/(real(j,wp) , j = 0, nelems)/)/real(nelems,wp)) 
  else 
    write(*,*) ' Mesh file   : ' , trim(mesh_file)
    write(*,*) ' type_span   : ' , trim(type_span)
    call error(this_sub_name, this_mod_name, 'Incorrect input: &
          & type_span must be equal to uniform, cosine, cosineIB, cosineOB.')
  end if

  !> first and last points
  rr_spl(       1,:) = spl%rr(       1,:)
  rr_spl(nelems+1,:) = spl%rr(n_points,:)

  nn_spl(       1,:) = rr(2,:) - rr(1,:)
  nn_spl(       1,:) = nn_spl(1,:) / norm2(nn_spl(1,:))
  nn_spl(nelems+1,:) = rr(size(rr,1),:) - rr(size(rr,1)-1,:)
  nn_spl(nelems+1,:) = nn_spl(nelems+1,:) / norm2(nn_spl(nelems+1,:))

  ip_spl(       1,:) = (/ 1 , 2 /)
  ip_spl(nelems+1,:) = (/ n_points-1, n_points /)
  ss_spl(       1)   = 0.0_wp
  ss_spl(nelems+1)   = 1.0_wp

  do i = 2 , nelems

    ! interp from the finest discretisation
    do j = 1 , size(s)
      if ( s(j) .gt. s_spl(i)  ) then

        if ( j .eq. 1 ) then
          write(*,*) ' error in hermite_spline, during the definition &
                      &of the points on the spline. Stop ' ; stop
        end if

        rr_spl(i,:) = ( s(j) - s_spl(i)   )/( s(j)-s(j-1) ) * rr(j-1,:) + &
                      ( s_spl(i) - s(j-1) )/( s(j)-s(j-1) ) * rr(j  ,:)

        nn_spl(i,:) = rr(j,:) - rr(j-1,:)
        nn_spl(i,:) = nn_spl(i,:) / norm2(nn_spl(i,:))

        exit

      end if
    end do

    ! find neighbouring input points (for input interpolation)
    do j = 1 , n_points
      if ( spl_s(j) .gt. s_spl(i) ) then

        ip_spl(i,:) = (/ j-1 , j /)
        ss_spl(i)   = ( s_spl(i) - spl_s(j-1) )/( spl_s(j)-spl_s(j-1) )

        exit

      end if
    end do

    ! spl_spl
    spl_spl(i) = ( s_spl(i) - spl_s(1) ) / ( spl_s(size(spl_s)) - spl_s(1) )

  end do


end subroutine hermite_spline

! ----------------------------------------------------------------------
!> hermite functions
!> h1: h1(0)=1 , h1(1)=0 , h1'(0)=0 , h1'(1)=0
function hermite_p1(t) result(h)
  real(wp) , intent(in)  :: t
  real(wp) :: h

  h =   2.0_wp * t**3.0_wp - 3.0_wp * t**2.0_wp + 1.0_wp

end function hermite_p1

!> h2: h2(0)=0 , h2(1)=1 , h2'(0)=0 , h2'(1)=0
function hermite_p2(t) result(h)
  real(wp) , intent(in)  :: t
  real(wp) :: h

  h = - 2.0_wp * t**3.0_wp + 3.0_wp * t**2.0_wp

end function hermite_p2

!> h3: h3(0)=0 , h3(1)=0 , h3'(0)=1 , h3'(1)=0
function hermite_d1(t) result(h)
  real(wp) , intent(in)  :: t
  real(wp) :: h

  h = t**3.0_wp - 2.0_wp * t**2.0_wp + t

end function hermite_d1

!> h4: h4(0)=0 , h4(1)=0 , h4'(0)=0 , h4'(1)=1
function hermite_d2(t) result(h)
  real(wp) , intent(in)  :: t
  real(wp) :: h

  h = t**3.0_wp - t**2.0_wp

end function hermite_d2

! ----------------------------------------------------------------------


! ----------------------------------------------------------------------
!===================================================================70
!
!     calculates the arc length array s  |
!     for a 2-d array of points (x,y).   |
!
!===================================================================70
subroutine scalc(x, y, s, n)
  integer,  intent(in)  :: n
  real(wp), intent(in)  :: x(n), y(n)
  real(wp), intent(out) :: s(n)
  integer :: i

  s(1) = 0.0_wp
  do i = 2, n
    s(i) = s(i-1) + hypot(x(i)-x(i-1), y(i)-y(i-1))
  end do
end subroutine


!===================================================================70
!
!     calculates spline coefficients for x(s).          |
!     specified 1st derivative and/or usual zero 2nd    |
!     derivative end conditions are used.               |
!     to evaluate the spline at some value of s,        |
!     use seval and/or deval.                           |
!                                                       |
!     s        independent variable array (input)       |
!     x        dependent variable array   (input)       |
!     xs       dx/ds array                (calculated)  |
!     n        number of points           (input)       |
!     xs1,xs2  endpoint derivatives       (input)       |
!              if = 999.0, then usual zero second       |
!              derivative end condition(s) are used     |
!              if = -999.0, then zero third             |
!              derivative end condition(s) are used     |
!                                                       |
!
!===================================================================70

subroutine splind(x, xs, s, n, xs1, xs2)
  integer,  intent(in)               :: n
  real(wp), intent(in)               :: x(n), s(n)
  real(wp), intent(out)              :: xs(n)
  real(wp), optional, intent(in)     :: xs1, xs2

  integer :: i
  real(wp), allocatable :: h(:), l(:), u(:), z(:)
  real(wp) :: alpha, beta

  allocate(h(n-1), l(n-1), u(n-1), z(n))

  ! Compute h
  do i = 1, n-1
    h(i) = s(i+1) - s(i)
    if (h(i) .le. 0.0_wp) stop "s values must be strictly increasing."
  end do

  ! Compute l, u, and z coefficients
  l(1) = 1.0_wp
  u(1) = 0.0_wp
  z(1) = 0.0_wp
  do i = 2, n-1
    alpha = h(i-1) / (h(i-1) + h(i))
    beta = 1.0_wp - alpha
    l(i) = alpha
    u(i) = beta
    z(i) = 6.0_wp * ((x(i+1)-x(i)) / h(i) - (x(i)-x(i-1)) / h(i-1)) / (h(i-1) + h(i))
  end do
  l(n-1) = 0.0_wp
  u(n-1) = 1.0_wp
  z(n) = 0.0_wp

  ! Apply boundary conditions
  if (present(xs1)) then
    xs(1) = xs1
    l(1) = 0.0_wp
    u(1) = 1.0_wp
    z(1) = xs1
  end if
  if (present(xs2)) then
    xs(n) = xs2
    l(n-1) = 1.0_wp
    u(n-1) = 0.0_wp
    z(n) = xs2
  end if

  ! Solve for the second derivatives
  !call trisol(l, u, h, z, xs, n)

  deallocate(h, l, u, z)

end subroutine


!===================================================================70
!
!     splines x(s) array just like spline,      |
!     but allows derivative discontinuities     |
!     at segment joints.  segment joints are    |
!     defined by identical successive s values. |
!
!===================================================================70
subroutine segspl(x, xs, s, n)
  integer, intent(in)   :: n
  real(wp), intent(in)  :: x(n), s(n)
  real(wp), intent(out) :: xs(n)
  

  integer               :: iseg0, iseg, nseg
  real(wp), parameter    :: undefined = -999.0_wp

  ! Check for duplicated input points
  if (any(s(1:n-1) .eq. s(2:n))) then
    error stop 'segspl: input points must be unique'
  endif

  iseg0 = 1
  do iseg = 2, n
    ! Check for a segment break
    if (iseg == n .or. s(iseg) /= s(iseg+1)) then
      nseg = iseg - iseg0 + 1
      ! Call spline interpolation subroutine for current segment
      call splind(x(iseg0:iseg), xs(iseg0:iseg), s(iseg0:iseg), nseg, undefined, undefined)
      iseg0 = iseg + 1
    endif
  enddo

end subroutine

function seval(ss, x, xs, s, n) 
  integer, intent(in) :: n
  real(wp), intent(in) :: ss, x(n), xs(n), s(n)
  
  real(wp) :: ds, t, cx1, cx2, seval
  integer :: ilow, i, imid

  ilow = 1
  i = n

  do while (i - ilow > 1)
    imid = (i + ilow) / 2
    if (ss < s(imid)) then
      i = imid
    else
      ilow = imid
    endif
  end do

  ds = s(i) - s(i-1)
  t = (ss - s(i-1)) / ds
  cx1 = ds * xs(i-1) - x(i) + x(i-1)
  cx2 = ds * xs(i) - x(i) + x(i-1)
  seval = t * x(i) + (1.0_wp - t) * x(i-1) + (t - t**2) * ((1.0_wp - t) * cx1 - t * cx2)
end function

function d2val(ss, x, xs, s, n)
  integer, intent(in)   :: n
  real(wp), intent(in)  :: ss, x(n), xs(n), s(n)
  
  real(wp)  :: d2val
  integer   :: ilow, i, imid
  real(wp)  :: ds, t, cx1, cx2
  
  ilow = 1
  i = n
  
  do while (i - ilow > 1)
    imid = (i + ilow) / 2
    
    if (ss < s(imid)) then
      i = imid
    else
      ilow = imid
    endif
  end do
  
  ds = s(i) - s(i-1)
  t = (ss - s(i-1)) / ds
  cx1 = ds * xs(i-1) - x(i) + x(i-1)
  cx2 = ds * xs(i) - x(i) + x(i-1)
  d2val = (6.0_wp * t - 4.0_wp) * cx1 + (6.0_wp * t - 2.0_wp) * cx2
  d2val = d2val / ds**2
  
end function


!===================================================================70
!
!     Calculates dX/dS(SS)                         |
!     XS array must have been calculated by SPLINE |
!
!===================================================================70
function deval(ss, x, xs, s, n)
  integer, intent(in) :: n
  real(wp), intent(in) :: ss, x(n), xs(n), s(n)
  
  integer :: ilow, i, imid
  real(wp) :: ds, t, cx1, cx2, deval
  
  ilow = 1
  i = n
  
  do while (i - ilow > 1)
    imid = (i + ilow) / 2
    
    if (ss < s(imid)) then
      i = imid
    else
      ilow = imid
    endif
  end do
  
  ds = s(i) - s(i-1)
  t = (ss - s(i-1)) / ds
  cx1 = ds * xs(i-1) - x(i) + x(i-1)
  cx2 = ds * xs(i) - x(i) + x(i-1)
  deval = x(i) - x(i-1) + (1.0_wp - 4.0_wp*t + 3.0_wp*t**2.0_wp) * cx1 + t * (3.0_wp*t - 2.0_wp) * cx2
  deval = deval / ds
  
end function


!===================================================================70
!
!     locates leading edge spline-parameter value sle
!
!     the defining condition is
!         
!      (x-xte,y-yte) . (x',y') = 0     at  s = sle
!
!     i.e. the surface tangent is normal to the chord
!     line connecting x(sle),y(sle) and the te point.
!
!===================================================================70
subroutine lefind(x, xp, y, yp, s, n, sle, silent_mode)
  real(wp), intent(in)          :: x(:), xp(:), y(:), yp(:), s(:)
  integer, intent(in)           :: n
  real(wp), intent(out)         :: sle 
  logical, intent(in), optional :: silent_mode  
  real(wp)  :: dseps, xte, yte, dotp, xchord, ychord, res, ress
  real(wp)  :: xle, yle, dxds, dyds, dxdd, dydd, dsle
  integer   :: i, iter
  logical   :: silent
  
  if (present(silent_mode)) then
    silent = silent_mode
  else
    silent = .false.
  endif
  
  dseps = (s(n) - s(1)) * 1.0e-5_wp
  xte = 0.5_wp * (x(1) + x(n))
  yte = 0.5_wp * (y(1) + y(n))
  
  do i = 3, n-2
    dotp = (x(i) - xte)*(x(i+1) - x(i)) + (y(i) - yte)*(y(i+1) - y(i))
    if (dotp < 0.0_wp) exit
  end do
  
  sle = s(i)
  
  do iter = 1, 50
    xle = seval(sle, x, xp, s, n)
    yle = seval(sle, y, yp, s, n)
    dxds = deval(sle, x, xp, s, n)
    dyds = deval(sle, y, yp, s, n)
    dxdd = d2val(sle, x, xp, s, n)
    dydd = d2val(sle, y, yp, s, n)
    xchord = xle - xte
    ychord = yle - yte
    res = xchord * dxds + ychord * dyds
    ress = dxds**2 + dyds**2 + xchord * dxdd + ychord * dydd
    dsle = -res / ress
    dsle = sign(min(abs(dsle), 0.02_wp * abs(xchord + ychord)), dsle)
    sle = sle + dsle
    if (abs(dsle) < dseps) exit
  end do

  if (.not.silent) then
    write(*,*) "LE search converged after ", iter, " iterations."
  endif

end subroutine lefind




!===================================================================70
!
!     calculates curvature of splined 2-d curve |
!     at s = ss                                 |
!                                               |
!     s        arc length array of curve        |
!     x, y     coordinate arrays of curve       |
!     xs,ys    derivative arrays                |
!              (calculated earlier by spline)   |
!
!===================================================================70
function curv(ss, x, xs, y, ys, s, n) 
  real(wp), intent(in) :: ss, x(:), xs(:), y(:), ys(:), s(:)
  integer,  intent(in)  :: n
  real(wp)             :: curv

  real(wp) :: ds, t, cx1, cx2, xd, xdd
  real(wp) :: cy1, cy2, yd, ydd, sd
  integer  :: i, ilow, imid 

  ilow = 1
  i = n
  do while (i-ilow .gt. 1)
    imid = (i+ilow)/2
    if (ss < s(imid)) then
      i = imid
    else
      ilow = imid
    endif
  end do

  ds = s(i) - s(i-1)
  t = (ss - s(i-1)) / ds

  cx1 = ds*xs(i-1) - x(i) + x(i-1)
  cx2 = ds*xs(i)   - x(i) + x(i-1)
  xd = x(i) - x(i-1) + (1.0_wp-4.0_wp*t+3.0_wp*t*t)*cx1 + t*(3.0_wp*t-2.0_wp)*cx2
  xdd = (6.0_wp*t-4.0_wp)*cx1 + (6.0_wp*t-2.0_wp)*cx2

  cy1 = ds*ys(i-1) - y(i) + y(i-1)
  cy2 = ds*ys(i)   - y(i) + y(i-1)
  yd = y(i) - y(i-1) + (1.0_wp-4.0_wp*t+3.0_wp*t*t)*cy1 + t*(3.0_wp*t-2.0_wp)*cy2
  ydd = (6.0_wp*t-4.0_wp)*cy1 + (6.0_wp*t-2.0_wp)*cy2

  sd = sqrt(xd*xd + yd*yd)
  sd = max(sd,0.001_wp*ds)

  curv = (xd*ydd - yd*xdd) / sd**3

end function


!===================================================================70
!
!     calculates total and projected te gap 
!     areas and te panel strengths.
!
!===================================================================70
subroutine tecalc(x, y, xp, yp, gam, gam_a, chord, sigte, gamte, sigte_a, gamte_a)
  
  real(wp), intent(in) :: x(:), y(:), xp(:), yp(:), gam(:), gam_a(:), chord
  real(wp), intent(out) :: sigte, gamte, sigte_a, gamte_a
  
  real(wp) :: dxte, dyte, dxs, dys, ante, aste, dste, scs, sds
  logical :: sharp
  
  dxte = x(1) - x(size(x))
  dyte = y(1) - y(size(y))
  dxs = 0.5_wp*(-xp(1) + xp(size(xp)))
  dys = 0.5_wp*(-yp(1) + yp(size(yp)))

  ante = dxs*dyte - dys*dxte
  aste = dxs*dxte + dys*dyte
  
  dste = sqrt(dxte**2 + dyte**2)

  sharp = dste < 0.0001_wp*chord

  if(sharp) then
    scs = 1.0_wp
    sds = 0.0_wp
  else
    scs = ante/dste
    sds = aste/dste
  endif

  sigte = 0.5_wp*(gam(1) - gam(size(gam)))*scs
  gamte = -0.5_wp*(gam(1) - gam(size(gam)))*sds

  sigte_a = 0.5_wp*(gam_a(1) - gam_a(size(gam_a)))*scs
  gamte_a = -0.5_wp*(gam_a(1) - gam_a(size(gam_a)))*sds

end subroutine tecalc


subroutine ncalc(x,y,s,n,xn,yn)
  real(wp), intent(in) :: x(:), y(:), s(:)
  real(wp), intent(out) :: xn(:), yn(:)
  integer, intent(in) :: n

  real(wp) :: sx, sy, smod
  integer :: i

  if(n.le.1) return

  call segspl(x,xn,s,n)
  call segspl(y,yn,s,n)
  do i=1, n
    sx =  yn(i)
    sy = -xn(i)
    smod = sqrt(sx*sx + sy*sy)
    xn(i) = sx/smod
    yn(i) = sy/smod
  end do

!---- average normal vectors at corner points
  do i=1, n-1
    if(s(i) .eq. s(i+1)) then
      sx = 0.5_wp*(xn(i) + xn(i+1))
      sy = 0.5_wp*(yn(i) + yn(i+1))
      smod = sqrt(sx*sx + sy*sy)
      xn(i)   = sx/smod
      yn(i)   = sy/smod
      xn(i+1) = sx/smod
      yn(i+1) = sy/smod
    endif
  end do

end subroutine ncalc

!-------------------------------------------------------------------
subroutine apcalc(x, y, nx, ny, n, sharp, apanel)
  logical,    intent(in) :: sharp
  integer,    intent(in) :: n
  real(wp),   intent(in) :: x(:), y(:), nx(:), ny(:)
  real(wp),  intent(out) :: apanel(n)
  integer             :: i, ip
  real(wp)            :: sx, sy

  do i = 1, n-1
    sx = x(i+1) - x(i)
    sy = y(i+1) - y(i)
    if (sx .eq. 0.0_wp .and. sy .eq. 0.0_wp) then
      apanel(i) = atan2(-ny(i), -nx(i))
    else
      apanel(i) = atan2(-sy, sx)
    endif
  end do

  i = n
  ip = 1
  if (sharp) then
    apanel(i) = pi
  else
    sx = x(ip) - x(i)
    sy = y(ip) - y(i)
    apanel(i) = atan2(-sx, sy) + pi
  endif

end subroutine apcalc


!> deallocate t_spline structure
subroutine deallocate_spline( spl )
  type(t_spline) , intent(inout) :: spl

  if ( allocated(spl%rr  ) ) deallocate(spl%rr  )
  if ( allocated(spl%dp  ) ) deallocate(spl%dp  )
  if ( allocated(spl%t   ) ) deallocate(spl%t   )
  if ( allocated(spl%dt  ) ) deallocate(spl%dt  )
  if ( allocated(spl%d0  ) ) deallocate(spl%d0  )
  if ( allocated(spl%d1  ) ) deallocate(spl%d1  )

end subroutine deallocate_spline

end module mod_spline



! !> build hermite_spline
! subroutine hermite_spline ( spl , nelems , der_factor , &
!                                            type_span , rr_spl , nn_spl , &
!                                                        ip_spl , ss_spl , &
!                                                        spl_spl  , &
!                                                        leng , s_in , nor_in )
!   type(t_spline)               , intent(inout) :: spl
!   integer                      , intent(in)    :: nelems
!   real(wp)                     , intent(in)    :: der_factor
!   character(max_char_len)      , intent(in)    :: type_span
!   real(wp)                     , intent(out)   :: rr_spl(:,:)
!   real(wp)                     , intent(out)   :: nn_spl(:,:)
!   integer                      , intent(out)   :: ip_spl(:,:)
!   real(wp)                     , intent(out)   :: ss_spl(:)
!   real(wp)                     , intent(out)   :: spl_spl(:)
!   real(wp)                     , intent(out)   :: leng
!   real(wp)                     , intent(out)   ::   s_in(:)
!   real(wp)                     , intent(out)   :: nor_in(:,:)
!
!   integer :: n_d , n_points , n_splines
!   real(wp) , allocatable :: ll(:)  ! useless with this def of %t
!   real(wp) , allocatable :: A(:,:) , b(:)
!
!   real(wp) , allocatable :: spl_s(:)
!
!   ! lapack
!   integer , allocatable :: ipiv(:)
!   integer :: info
!
!   ! spline reconstruction
!   integer , parameter :: n_points1 = 100  ! now hardcoded (pass as a default input)
!   real(wp) , allocatable :: tv1(:) , s(:) , s_spl(:)
!   real(wp) , allocatable :: rr(:,:)
!
!   integer :: i_r , i , j , n
!
!   !> scale derivatives
!   spl%d0 = spl%d0
!   spl%d1 = spl%d1
!
!
!   !> check input consistency
!   if ( nelems .ne. size(rr_spl,1)-1 ) then
!     write(*,*) ' error in hermite_spline : '
!     write(*,*) '  nelems .ne. size(rr_spl,1)-1 . stop ' ; stop
!   end if
!   if ( nelems .ne. size(nn_spl,1)-1 ) then
!     write(*,*) ' error in hermite_spline : '
!     write(*,*) '  nelems .ne. size(nn_spl,1)-1 . stop ' ; stop
!   end if
!
!   !> ...
!   if ( allocated(spl% t) ) deallocate(spl% t)
!   if ( allocated(spl%dt) ) deallocate(spl%dt)
!   if ( allocated(spl%dp) ) deallocate(spl%dp)
!
!
!   !> dimensions
!   n_d      = size(spl%rr,2)
!   n_points = size(spl%rr,1) ; n_splines = n_points - 1
!
!   ! === parameter vectors %t, %dt ===
!   ! todo: check the sensitivity of the spline w.r.t. the param array t
!   allocate( spl%t ( n_points  ) ) ; spl%t  = 0.0_wp
!   allocate( spl%dt( n_splines ) ) ; spl%dt = 0.0_wp
!   allocate( ll    ( n_splines ) ) ; ll     = 0.0_wp
!   spl%t( 1) = 0.0_wp
!   ll(    1) = norm2( spl%rr(2,:) - spl%rr(1,:) )
!   spl%t( 2) = ll(1)
!   spl%dt(1) = spl%t(2) - spl%t(1)
!   do i = 2 , n_splines
!     ll(    i  ) = norm2( spl%rr(i+1,:) - spl%rr(i,:) ) + ll(i-1)
!     spl%t( i+1) = ll(i)
!     spl%dt(i  ) = spl%t(i+1) - spl%t(i)
!   end do
!   deallocate(ll)
!
!
!   ! === Linear system to solve for the derivatives of the spline ===
!   !> one linear system per coorindate since the systems are not coupled
!   allocate(spl%dp(n_points,n_d)) ; spl%dp = 0.0_wp
!   allocate(A(n_points,n_points)) ; A = 0.0_wp
!   allocate(b(n_points))          ; b = 0.0_wp
!
!   do n = 1 , n_d
!
!     !> Initialise (reset) A,b
!     A = 0.0_wp ; b = 0.0_wp
!
!     !> inner points
!     do i = 2 , n_points - 1
!
!       A(i,i-1:i+1) = (/ spl%dt(i) ,  &
!                 2.0_wp*(spl%dt(i-1)+spl%dt(i)) , &
!                         spl%dt(i-1) /)
!       b(i) = 3.0_wp * spl%dt(i-1)/spl%dt(i  ) * &
!                     ( spl%rr(i+1,n) - spl%rr(i  ,n) ) + &
!              3.0_wp * spl%dt(i  )/spl%dt(i-1) * &
!                     ( spl%rr(i  ,n) - spl%rr(i-1,n) )
!
!     end do
!
!     !> end points: boundary conditions
!     if ( trim( spl%e_bc(1) ) .eq. 'derivative' ) then
!       A(1,1) = 1.0_wp
!       b(1  ) = spl%d0(n)
!     else
!       write(*,*) ' hermite_spline. Wrong b.c. '
!       write(*,*) ' Only "derivative" implemented so far. Stop.' ; stop
!     end if
!     if ( trim( spl%e_bc(2) ) .eq. 'derivative' ) then
!       A(n_points,n_points) = 1.0_wp
!       b(n_points         ) = spl%d1(n)
!     else
!       write(*,*) ' hermite_spline. Wrong b.c. '
!       write(*,*) ' Only "derivative" implemented so far. Stop.' ; stop
!     end if
!
!     ! ! check ---
!     ! do i = 1 , size(A,1)
!     !   write(*,*) A(i,:) , '           ' , b(i)
!     ! end do
!     ! write(*,*)
!
!     !> add a multiplication factor
!     A = A * der_factor
!
!     !> solve the linear system ( call to lapack dgesv )
!     spl%dp(:,n) = b   ! intent(inout) in dgesv
!     allocate(ipiv(n_points))
!     call dgesv( n_points, 1 , A , n_points , &
!              ipiv , spl%dp(:,n) , n_points , info )
!     deallocate(ipiv)
!
!   end do
!
!   ! === tangent vector to the reference line ===
!   nor_in = 0.0_wp
!   do i = 1 , n_points
!     nor_in(i,:) = spl%dp(i,:)
!     nor_in(i,:) = nor_in(i,:) / norm2(nor_in(i,:))
!   end do
!
!   ! === spline (non-uniform param) ===
!   allocate(rr( n_points1*n_splines + 1,n_d))
!   allocate(tv1(n_points1))
!   allocate( s( n_points1*n_splines + 1 ) )   ! overall curvilinear coord.
!   allocate(spl_s(n_points)) ; spl_s = 0.0_wp ! overall curv. coord of the input points
!   i_r = 0
!   do i = 1 , n_splines
!
!     if ( i .ne. n_splines ) then
!       tv1 = (/ ( dble(j) , j = 0,n_points1-1 ) /) / dble(n_points1)
!     else
!       if ( allocated(tv1) ) deallocate(tv1)
!       allocate(tv1(n_points1+1))
!       tv1 = (/ ( dble(j) , j = 0,n_points1   ) /) / dble(n_points1)
!     end if
!
!     do j = 1 , size(tv1)
!       i_r = i_r + 1  ! update index
!       !> point coords
!       rr(i_r,:) = hermite_p1(tv1(j)) * spl%rr(i  ,:) + &
!                   hermite_p2(tv1(j)) * spl%rr(i+1,:) + &
!                   hermite_d1(tv1(j)) * spl%dp(i  ,:) + &
!                   hermite_d2(tv1(j)) * spl%dp(i+1,:)
!       !> curvilinear coord.
!       if ( i_r .ne. 1 ) then
!         s(i_r) = s(i_r-1) + norm2(rr(i_r,:) - rr(i_r-1,:) )
!       else
!         s(i_r) = 0.0_wp  ! first point: s = 0
!       end if
!     end do
!
!     spl_s(i+1) = s(i_r)
!
!   end do
!
!   !> s \in [ 0 , 1 ]
!   leng = s(size(s))
!   s     = s / s(size(s))
!
!   s_in = spl_s           ! curvilinear coord of the input points
!   spl_s = spl_s / spl_s(size(spl_s)) ! and its non-dimensionalisation
!
! ! ! check ---
! ! do i = 1 , size(spl_s)
! !   write(*,*) spl_s(i)
! ! end do
! !
! ! ! check ---
! ! do i = 1 , size(rr,1)
! !   write(*,*) ' rr,  s : ' , rr(i,:) , '   ' , s(i)
! ! end do
!
!   deallocate(tv1)
!
!   ! === spline ===
!   !  allocate(rr_spl(nelems+1,3)) <- passed as an input
!   allocate(s_spl(nelems+1)) ! curvilinear coord of the output points
!   if ( trim(type_span) .eq. 'uniform' ) then
!     s_spl = (/ ( dble(j) , j = 0,nelems ) /) / dble(nelems)
!   else
!     write(*,*) ' error in hermite_spline. Only type_span = uniform '
!     write(*,*) ' implemented so far. Stop. ' ; stop
!   end if
!
!   !> first and last points
!   rr_spl(       1,:) = spl%rr(       1,:)
!   rr_spl(nelems+1,:) = spl%rr(n_points,:)
!
!   nn_spl(       1,:) = rr(2,:) - rr(1,:)
!   nn_spl(       1,:) = nn_spl(1,:) / norm2(nn_spl(1,:))
!   nn_spl(nelems+1,:) = rr(size(rr,1),:) - rr(size(rr,1)-1,:)
!   nn_spl(nelems+1,:) = nn_spl(nelems+1,:) / norm2(nn_spl(nelems+1,:))
!
!   ip_spl(       1,:) = (/ 1 , 2 /)
!   ip_spl(nelems+1,:) = (/ n_points-1, n_points /)
!   ss_spl(       1)   = 0.0_wp
!   ss_spl(nelems+1)   = 1.0_wp
!
!   do i = 2 , nelems
!
!     ! interp from the finest discretisation
!     do j = 1 , size(s)
!       if ( s(j) .gt. s_spl(i)  ) then
!
!         if ( j .eq. 1 ) then
!           write(*,*) ' error in hermite_spline, during the definition &
!                       &of the points on the spline. Stop ' ; stop
!         end if
!
!         rr_spl(i,:) = ( s(j) - s_spl(i)   )/( s(j)-s(j-1) ) * rr(j-1,:) + &
!                       ( s_spl(i) - s(j-1) )/( s(j)-s(j-1) ) * rr(j  ,:)
!
!         nn_spl(i,:) = rr(j,:) - rr(j-1,:)
!         nn_spl(i,:) = nn_spl(i,:) / norm2(nn_spl(i,:))
!
!         exit
!
!       end if
!     end do
!
!     ! find neighbouring input points (for input interpolation)
!     do j = 1 , n_points
!       if ( spl_s(j) .gt. s_spl(i) ) then
!
!         ip_spl(i,:) = (/ j-1 , j /)
!         ss_spl(i)   = ( s_spl(i) - spl_s(j-1) )/( spl_s(j)-spl_s(j-1) )
!
!         exit
!
!       end if
!     end do
!
!     ! spl_spl
!     spl_spl(i) = ( s_spl(i) - spl_s(1) ) / ( spl_s(size(spl_s)) - spl_s(1) )
!
!   end do
!
! ! ! check
! ! write(*,*) ' in hermite_spline : ip , ss '
! ! do i = 1 , size(ss_spl)
! !   write(*,*) ip_spl(i,:) , '     ' , ss_spl(i)
! ! end do
!
! end subroutine hermite_spline
