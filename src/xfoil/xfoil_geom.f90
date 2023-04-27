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
!! copyright (c) 2018-2023 politecnico di milano,
!!                           with support from a^3 from airbus
!!                    and  Davide   Montagnani,
!!                         Matteo   Tugnoli,
!!                         Federico Fonte
!!
!! This file is part of dust, an aerodynamic solver for complex
!! configurations.
!!
!! Permission is hereby granted, free of charge, to any person
!! obtaining a copy of this software and associated documentation
!! files (the "software"), to deal in the software without
!! restriction, including without limitation the rights to use,
!! copy, modify, merge, publish, distribute, sublicense, and/or sell
!! copies of the software, and to permit persons to whom the
!! software is furnished to do so, subject to the following
!! conditions:
!!
!! The above copyright notice and this permission notice shall be
!! included in all copies or substantial portions of the software.
!!
!! The software is provided "as is", without warranty of any kind,
!! express or implied, including but not limited to the warranties
!! of merchantability, fitness for a particular purpose and
!! noninfringement. In no event shall the authors or copyright
!! holders be liable for any claim, damages or other liability,
!! whether in an action of contract, tort or otherwise, arising
!! from, out of or in connection with the software or the use or
!! other dealings in the software.
!!
!! author: Alessandro Cocco
!!          
!!=========================================================================



module xfoil_panel

use mod_param, only: &
  wp, max_char_len, nl, pi

use mod_spline, only: & 
  scalc, segspl, abcopy

use mod_math, only: &
  trisol

type t_xfoil_geom_options   
  logical   :: repanel                    ! do re-paneling (pangen) before xfoil aero calcs 
  integer   :: npan                       ! number of panels 
  real(wp)  :: cvpar
  real(wp)  :: cterat
  real(wp)  :: ctrrat 
  real(wp)  :: xsref1
  real(wp)  :: xsref2 
  real(wp)  :: xpref1 
  real(wp)  :: xpref2
end type t_xfoil_geom_options

contains

subroutine xfoil_set_airfoil(foil)

  use xfoil_inc, only : xb, yb, nb, sb, xbp, ybp 
  use vardef,    only : airfoil_type
  type(airfoil_type), intent(in) :: foil

! set foil into xfoil buffer foil
  
  nb = foil%npoint
  xb(1:nb) = foil%x
  yb(1:nb) = foil%z

  !> calculates the arc length array s for a 2-d array of points (x,y). 
  call scalc(xb,yb,sb,nb)
  !> splines x(s) array just like spline, but allows derivative discontinuities 
  !> at segment joints
  call segspl(xb,xbp,sb,nb)
  call segspl(yb,ybp,sb,nb)

! also copy buffer airfoil to xfoil current foil. this is also made in pangen -
!        ... but pangen shouldn't always be called before xfoil calculations
  call abcopy (.true.)

end subroutine xfoil_set_airfoil

subroutine xfoil_set_paneling(geom_options)

  use xfoil_inc, only : npan, cvpar, cterat, ctrrat, xsref1, xsref2, xpref1,   &
                        xpref2

  type(t_xfoil_geom_options), intent(in) :: geom_options
  !> number of panels default 200
  npan = geom_options%npan
  !> panel bunching parameter defalut 1.0
  cvpar = geom_options%cvpar
  !> ratio of trailing-edge to leading edge panel density default xfoil 0.15, better 0.0
  cterat = geom_options%cterat
  !> ratio of regular panel density to refined area panel density  default 0.2
  ctrrat = geom_options%ctrrat
  xsref1 = geom_options%xsref1
  xsref2 = geom_options%xsref2
  xpref1 = geom_options%xpref1
  xpref2 = geom_options%xpref2

end subroutine xfoil_set_paneling

!=============================================================================80
!
! subroutine to smooth an airfoil using xfoil's pangen subroutine
!
!=============================================================================80
subroutine smooth_paneling(foilin, npoint, foilout, opt_geom_options)

  use xfoil_inc
  use vardef, only : airfoil_type

  type(airfoil_type), intent(in) :: foilin
  integer, intent(in) :: npoint
  type(airfoil_type), intent(out) :: foilout
  type(t_xfoil_geom_options), intent(in), optional :: opt_geom_options

  type(t_xfoil_geom_options) :: geom_options
  integer :: i
  logical :: needs_cleanup

! some things that need to be allocated for xfoil pangen

  needs_cleanup = .false.
  if (.not. allocated(w1)) then
    allocate(w1(6*iqx))
    allocate(w2(6*iqx))
    allocate(w3(6*iqx))
    allocate(w4(6*iqx))
    allocate(w5(6*iqx))
    allocate(w6(6*iqx))
    needs_cleanup = .true.
  end if

! set some things that xfoil may need to do paneling

  pi = 4.d0*atan(1.d0)
  hopi = 0.5d0/pi
  qopi = 0.25d0/pi
  sig(:) = 0.d0
  nw = 0
  awake = 0.d0
  lwdij = .false.
  lipan = .false.
  lblini = .false.
  waklen = 1.d0
  gam(:) = 0.d0
  sigte = 0.d0
  gamte = 0.d0
  sigte_a = 0.d0
  gamte_a = 0.d0
  silent_mode = .true.

  ! set geometry options for output airfoil

  if (.not. present (opt_geom_options)) then 
    ! set xoptfoil standard values 
    geom_options%npan = npoint
    geom_options%cvpar = 1.d0
    ! if set to normal value 0.15d0, the curvature calc at te panel
    !   tends to flip away and have tripple value (bug in xfoil) 
    geom_options%cterat = 0.0d0     
    geom_options%ctrrat = 0.2d0
    geom_options%xsref1 = 1.d0
    geom_options%xsref2 = 1.d0
    geom_options%xpref1 = 1.d0
    geom_options%xpref2 = 1.d0
  else 
    geom_options = opt_geom_options
    ! npoint overwrites if set 
    if (npoint > 0) geom_options%npan = npoint
  end if 

! set xfoil airfoil and paneling options

  call xfoil_set_airfoil(foilin)
  call xfoil_set_paneling(geom_options)

! smooth paneling with pangen

  call pangen(.not. silent_mode)

! put smoothed airfoil coordinates into derived type

  foilout%npoint = geom_options%npan
  allocate(foilout%x(foilout%npoint))
  allocate(foilout%z(foilout%npoint))
  do i = 1, foilout%npoint
    foilout%x(i) = x(i)
    foilout%z(i) = y(i)
  end do

! deallocate memory that is not needed anymore

  if (needs_cleanup) then
    deallocate(w1)
    deallocate(w2)
    deallocate(w3)
    deallocate(w4)
    deallocate(w5)
    deallocate(w6)
  end if


end subroutine smooth_paneling

!===================================================================70
!
!     set paneling distribution from buffer airfoil
!     geometry, thus creating current airfoil.
! 
!     if refine=true, bunch points at x=xsref on
!     top side and at x=xpref on bottom side
!     by setting a fictitious local curvature of
!     ctrrat*(le curvature) there.
!
!===================================================================70
subroutine pangen(shopar)

  use xfoil_inc

  logical shopar

!     dp mod: added silent_mode option
      if(nb.lt.2) then
        if (.not. silent_mode)
          &   write(*,*) 'pangen: buffer airfoil not available.'
        n = 0
        return
      endif

!---- number of temporary nodes for panel distribution calculation
!       exceeds the specified panel number by factor of ipfac.
      ipfac = 3
      ipfac = 5
!
!---- number of airfoil panel points
      n = npan

!---- set arc length spline parameter
      call scalc(xb,yb,sb,nb)
!
!---- spline raw airfoil coordinates
      call segspl(xb,xbp,sb,nb)
      call segspl(yb,ybp,sb,nb)
!
!---- normalizing length (~ chord)
      sbref = 0.5*(sb(nb)-sb(1))
!
!---- set up curvature array
      do i = 1, nb
        w5(i) = abs( curv(sb(i),xb,xbp,yb,ybp,sb,nb) ) * sbref
      enddo
!
!---- locate le point arc length value and the normalized curvature there
      call lefind(sble,xb,xbp,yb,ybp,sb,nb,silent_mode)
      cvle = abs( curv(sble,xb,xbp,yb,ybp,sb,nb) ) * sbref
!
!---- check for doubled point (sharp corner) at le
      ible = 0
      do i = 1, nb-1
        if(sble.eq.sb(i) .and. sble.eq.sb(i+1)) then
          ible = i
!         dp mod: added silent_mode option
          if (.not. silent_mode) then
            write(*,*)
            write(*,*) 'sharp leading edge'
          endif
          go to 21
        endif
      enddo
 21   continue

!---- set le, te points
      xble = seval(sble,xb,xbp,sb,nb)
      yble = seval(sble,yb,ybp,sb,nb)
      xbte = 0.5*(xb(1)+xb(nb))
      ybte = 0.5*(yb(1)+yb(nb))
      chbsq = (xbte-xble)**2 + (ybte-yble)**2

!---- set average curvature over 2*nk+1 points within rcurv of le point
      nk = 3
      cvsum = 0.
      do k = -nk, nk
        frac = float(k)/float(nk)
        sbk = sble + frac*sbref/max(cvle,20.0)
        cvk = abs( curv(sbk,xb,xbp,yb,ybp,sb,nb) ) * sbref
        cvsum = cvsum + cvk
      enddo
      cvavg = cvsum/float(2*nk+1)

!---- dummy curvature for sharp le
      if(ible.ne.0) cvavg = 10.0

!---- set curvature attraction coefficient actually used
      cc = 6.0 * cvpar

!---- set artificial curvature at te to bunch panels there
      cvte = cvavg * cterat
      w5(1)  = cvte
      w5(nb) = cvte


!**** smooth curvature array for smoother panel size distribution  ****
!
!       call askr('enter curvature smoothing length/c^',smool)
      smool = 0.010
!
!---- set smoothing length = 1 / averaged le curvature, but 
!-    no more than 5% of chord and no less than 1/4 average panel spacing
!      smool = max( 1.0/max(cvavg,20.0) , 0.25 /float(npan/2) )
!
      smoosq = (smool*sbref) ** 2
!
!---- set up tri-diagonal system for smoothed curvatures
      w2(1) = 1.0
      w3(1) = 0.0
      do i=2, nb-1
        dsm = sb(i) - sb(i-1)
        dsp = sb(i+1) - sb(i)
        dso = 0.5*(sb(i+1) - sb(i-1))

        if(dsm.eq.0.0 .or. dsp.eq.0.0) then
!------- leave curvature at corner point unchanged
          w1(i) = 0.0
          w2(i) = 1.0
          w3(i) = 0.0
        else
         w1(i) =  smoosq * (         - 1.0/dsm) / dso
         w2(i) =  smoosq * ( 1.0/dsp + 1.0/dsm) / dso  +  1.0
         w3(i) =  smoosq * (-1.0/dsp          ) / dso
        endif
      enddo

      w1(nb) = 0.0
      w2(nb) = 1.0

!---- fix curvature at le point by modifying equations adjacent to le
      do i=2, nb-1
        if(sb(i).eq.sble .or. i.eq.ible .or. i.eq.ible+1) then
!------- if node falls right on le point, fix curvature there
          w1(i) = 0.
          w2(i) = 1.0
          w3(i) = 0.
          w5(i) = cvle
        else if(sb(i-1).lt.sble .and. sb(i).gt.sble) then
!------- modify equation at node just before le point
          dsm = sb(i-1) - sb(i-2)
          dsp = sble    - sb(i-1)
          dso = 0.5*(sble - sb(i-2))
!
          w1(i-1) =  smoosq * (         - 1.0/dsm) / dso
          w2(i-1) =  smoosq * ( 1.0/dsp + 1.0/dsm) / dso  +  1.0
          w3(i-1) =  0.
          w5(i-1) = w5(i-1) + smoosq*cvle/(dsp*dso)

!------- modify equation at node just after le point
          dsm = sb(i) - sble
          dsp = sb(i+1) - sb(i)
          dso = 0.5*(sb(i+1) - sble)
          w1(i) =  0.
          w2(i) =  smoosq * ( 1.0/dsp + 1.0/dsm) / dso  +  1.0
          w3(i) =  smoosq * (-1.0/dsp          ) / dso
          w5(i) = w5(i) + smoosq*cvle/(dsm*dso)

          go to 51
        endif
      enddo
  51 continue

!---- set artificial curvature at bunching points and fix it there
      do i=2, nb-1
!------ chord-based x/c coordinate
        xoc = (  (xb(i)-xble)*(xbte-xble)
              &+ (yb(i)-yble)*(ybte-yble) ) / chbsq

        if(sb(i).lt.sble) then
!------- check if top side point is in refinement area
          if(xoc.gt.xsref1 .and. xoc.lt.xsref2) then
            w1(i) = 0.
            w2(i) = 1.0
            w3(i) = 0.
            w5(i) = cvle*ctrrat
          endif
        else
!------- check if bottom side point is in refinement area
          if(xoc.gt.xpref1 .and. xoc.lt.xpref2) then
            w1(i) = 0.
            w2(i) = 1.0
            w3(i) = 0.
            w5(i) = cvle*ctrrat
          endif
        endif
      enddo

!---- solve for smoothed curvature array w5
      if(ible.eq.0) then
        call trisol(w2,w1,w3,w5,nb)
      else
        i = 1
        call trisol(w2(i),w1(i),w3(i),w5(i),ible)
        i = ible+1
        call trisol(w2(i),w1(i),w3(i),w5(i),nb-ible)
      endif

!---- find max curvature
      cvmax = 0.
      do i=1, nb
        cvmax = max( cvmax , abs(w5(i)) )
      enddo

!---- normalize curvature array
      do i=1, nb
        w5(i) = w5(i) / cvmax
      enddo

!---- spline curvature array
      call segspl(w5,w6,sb,nb)

!---- set initial guess for node positions uniform in s.
!     more nodes than specified (by factor of ipfac) are 
!     temporarily used  for more reliable convergence.
      nn = ipfac*(n-1)+1

!---- ratio of lengths of panel at te to one away from the te
      rdste = 0.667
      rtf = (rdste-1.0)*2.0 + 1.0

      if(ible.eq.0) then

        dsavg = (sb(nb)-sb(1))/(float(nn-3) + 2.0*rtf)
        snew(1) = sb(1)
        do i=2, nn-1
          snew(i) = sb(1) + dsavg * (float(i-2) + rtf)
        enddo
        snew(nn) = sb(nb)

      else

        nfrac1 = (n * ible) / nb

        nn1 = ipfac*(nfrac1-1)+1
        dsavg1 = (sble-sb(1))/(float(nn1-2) + rtf)
        snew(1) = sb(1)
        do i=2, nn1
          snew(i) = sb(1) + dsavg1 * (float(i-2) + rtf)
        enddo

        nn2 = nn - nn1 + 1
        dsavg2 = (sb(nb)-sble)/(float(nn2-2) + rtf)
        do i=2, nn2-1
          snew(i-1+nn1) = sble + dsavg2 * (float(i-2) + rtf)
        enddo
        snew(nn) = sb(nb)

      endif

!---- newton iteration loop for new node positions
      do 10 iter=1, 20

!------ set up tri-diagonal system for node position deltas
        cv1  = seval(snew(1),w5,w6,sb,nb)
        cv2  = seval(snew(2),w5,w6,sb,nb)
        cvs1 = deval(snew(1),w5,w6,sb,nb)
        cvs2 = deval(snew(2),w5,w6,sb,nb)
!
        cavm = sqrt(cv1**2 + cv2**2)
        if(cavm .eq. 0.0) then
          cavm_s1 = 0.
          cavm_s2 = 0.
        else
          cavm_s1 = cvs1 * cv1/cavm
          cavm_s2 = cvs2 * cv2/cavm
        endif

        do i=2, nn-1
          dsm = snew(i) - snew(i-1)
          dsp = snew(i) - snew(i+1)
          cv3  = seval(snew(i+1),w5,w6,sb,nb)
          cvs3 = deval(snew(i+1),w5,w6,sb,nb)

          cavp = sqrt(cv3**2 + cv2**2)
          if(cavp .eq. 0.0) then
            cavp_s2 = 0.
            cavp_s3 = 0.
          else
            cavp_s2 = cvs2 * cv2/cavp
            cavp_s3 = cvs3 * cv3/cavp
          endif

          fm = cc*cavm + 1.0
          fp = cc*cavp + 1.0

          rez = dsp*fp + dsm*fm

!-------- lower, main, and upper diagonals
          w1(i) =      -fm  +  cc*               dsm*cavm_s1
          w2(i) =  fp + fm  +  cc*(dsp*cavp_s2 + dsm*cavm_s2)
          w3(i) = -fp       +  cc* dsp*cavp_s3

!-------- residual, requiring that
!         (1 + c*curv)*deltas is equal on both sides of node i
          w4(i) = -rez
          cv1 = cv2
          cv2 = cv3
          cvs1 = cvs2
          cvs2 = cvs3
          cavm = cavp
          cavm_s1 = cavp_s2
          cavm_s2 = cavp_s3
        enddo 
!
!------ fix endpoints (at te)
        w2(1) = 1.0
        w3(1) = 0.0
        w4(1) = 0.0
        w1(nn) = 0.0
        w2(nn) = 1.0
        w4(nn) = 0.0

        if(rtf .ne. 1.0) then
!------- fudge equations adjacent to te to get te panel length ratio rtf

          i = 2
          w4(i) = -((snew(i) - snew(i-1)) + rtf*(snew(i) - snew(i+1)))
          w1(i) = -1.0
          w2(i) =  1.0 + rtf
          w3(i) =      - rtf
          i = nn-1
          w4(i) = -((snew(i) - snew(i+1)) + rtf*(snew(i) - snew(i-1)))
          w3(i) = -1.0
          w2(i) =  1.0 + rtf
          w1(i) =      - rtf
        endif


!------ fix sharp le point
        if(ible.ne.0) then
          i = nn1
          w1(i) = 0.0
          w2(i) = 1.0
          w3(i) = 0.0
          w4(i) = sble - snew(i)
        endif

!------ solve for changes w4 in node position arc length values
        call trisol(w2,w1,w3,w4,nn)

!------ find under-relaxation factor to keep nodes from changing order
        rlx = 1.0_wp
        dmax = 0.0_wp
        do i= 1, nn-1
          ds  = snew(i+1) - snew(i)
          dds = w4(i+1) - w4(i)
          dsrat = 1.0_wp + rlx*dds/ds
          if(dsrat .gt. 4.0_wp) rlx = (4.0-1.0)*ds/dds
          if(dsrat .lt. 0.2_wp) rlx = (0.2-1.0)*ds/dds
          dmax = max(abs(w4(i)),dmax)
        enddo

!------ update node position
        do i=2, nn-1
          snew(i) = snew(i) + rlx*w4(i)
        enddo
c
        if(abs(dmax).lt.1.e-3) go to 11
      enddo
!    dp mod: added silent_mode option
      if (.not. silent_mode) 
      &  write(*,*) 'paneling convergence failed.  continuing anyway...'

    11 continue

!---- set new panel node coordinates
      do i=1, n
        ind = ipfac*(i-1) + 1
        s(i) = snew(ind)
        x(i) = seval(snew(ind),xb,xbp,sb,nb)
        y(i) = seval(snew(ind),yb,ybp,sb,nb)
      enddo


!---- go over buffer airfoil again, checking for corners (double points)
      ncorn = 0
      do 25 ib=1, nb-1
        if(sb(ib) .eq. sb(ib+1)) then
!------- found one !
!
          ncorn = ncorn+1
          xbcorn = xb(ib)
          ybcorn = yb(ib)
          sbcorn = sb(ib)

!------- find current-airfoil panel which contains corner
          do 252 i=1, n

!--------- keep stepping until first node past corner
            if(s(i) .le. sbcorn) go to 252
!
!---------- move remainder of panel nodes to make room for additional node
            do 2522 j=n, i, -1
              x(j+1) = x(j)
              y(j+1) = y(j)
              s(j+1) = s(j)
2522       continue
            n = n+1
!
            if(n .gt. iqx-1)
      &       stop 'panel: too many panels. increase iqx in xfoil_inc'
!
            x(i) = xbcorn
            y(i) = ybcorn
            s(i) = sbcorn
!
!---------- shift nodes adjacent to corner to keep panel sizes comparable
            if(i-2 .ge. 1) then
              s(i-1) = 0.5*(s(i) + s(i-2))
              x(i-1) = seval(s(i-1),xb,xbp,sb,nb)
              y(i-1) = seval(s(i-1),yb,ybp,sb,nb)
            endif
!
            if(i+2 .le. n) then
              s(i+1) = 0.5*(s(i) + s(i+2))
              x(i+1) = seval(s(i+1),xb,xbp,sb,nb)
              y(i+1) = seval(s(i+1),yb,ybp,sb,nb)
            endif
c
!---------- go on to next input geometry point to check for corner
            go to 25

  252    continue
        endif
    25 continue

      call scalc(x,y,s,n)
      call segspl(x,xp,s,n)
      call segspl(y,yp,s,n)
      call lefind(sle,x,xp,y,yp,s,n,silent_mode)

      xle = seval(sle,x,xp,s,n)
      yle = seval(sle,y,yp,s,n)
      xte = 0.5*(x(1)+x(n))
      yte = 0.5*(y(1)+y(n))
      chord  = sqrt( (xte-xle)**2 + (yte-yle)**2 )

!---- calculate panel size ratios (user info)
      dsmin =  1000.0_wp
      dsmax = -1000.0_wp
      do 40 i=1, n-1
        ds = s(i+1)-s(i)
        if(ds .eq. 0.0_wp) go to 40
          dsmin = min(dsmin,ds)
          dsmax = max(dsmax,ds)
      40 continue
!
      dsmin = dsmin*float(n-1)/s(n)
      dsmax = dsmax*float(n-1)/s(n)
!      write(*,*) 'dsmin/dsavg = ',dsmin,'     dsmax/dsavg = ',dsmax

!---- set various flags for new airfoil
      lgamu = .false.
      lwake = .false.
      lqaij = .false.
      ladij = .false.
      lwdij = .false.
      lipan = .false.
      lblini = .false.
      lvconv = .false.

!     dp note: commented these lines (not using flap)
!      if(lbflap) then
!       xof = xbf
!       yof = ybf
!       lflap = .true.
!      endif
!
!---- determine if te is blunt or sharp, calculate te geometry parameters
!      call tecalc
!
!---- calculate normal vectors
!      call ncalc(x,y,s,n,nx,ny)
!
!---- calculate panel angles for panel routines
!     call apcalc
!
!     dp mod: added silent_mode option
!      if(sharp) then
!        if (.not. silent_mode) write(*,1090) 'sharp trailing edge'
!      else
!        gap = sqrt((x(1)-x(n))**2 + (y(1)-y(n))**2)
!        if (.not. silent_mode) 
!      &   write(*,1090) 'blunt trailing edge.  gap =', gap
!      endif
!  1090 format(/1x,a,f9.5/)
!
!     dp mod: added silent_mode option
!      if(shopar .and. .not. silent_mode) 
!     &           write(*,1100) npan, cvpar, cterat, ctrrat,
!     &                         xsref1, xsref2, xpref1, xpref2
! 1100 format(/' paneling parameters used...'
!     &       '   number of panel nodes      ' , i4
!     &       '   panel bunching parameter   ' , f6.3
!     &       '   te/le panel density ratio  ' , f6.3
!     &       '   refined-area/le panel density ratio   ' , f6.3
!     &       '   top    side refined area x/c limits ' , 2f6.3
!     &       '   bottom side refined area x/c limits ' , 2f6.3/)

!     dp mod: added thickness and camber calculations here
!      call tccalc(x,xp,y,yp,s,n,silent_mode, &
!                  thickb,xthickb,thickm,xthickm,cambr,xcambr)
!
!!     dp mod: added panel corner angle calculations here
!      call cang(x,y,n,0,imax,amax)

end subroutine! pangen


end module
