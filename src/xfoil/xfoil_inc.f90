!  this file is part of xoptfoil.

!  xoptfoil is free software: you can redistribute it and/or modify
!  it under the terms of the gnu general public license as published by
!  the free software foundation, either version 3 of the license, or
!  (at your option) any later version.

!  xoptfoil is distributed in the hope that it will be useful,
!  but without any warranty; without even the implied warranty of
!  merchantability or fitness for a particular purpose.  see the
!  gnu general public license for more details.

!  you should have received a copy of the gnu general public license
!  along with xoptfoil.  if not, see <http://www.gnu.org/licenses/>.

!  copyright (c) 2017-2019 daniel prosser

module xfoil_inc


! global include file for xfoil

!------ primary dimensioning limit parameters
! iqx   number of surface panel nodes + 6
! iwx   number of wake panel nodes
! ipx   number of qspec(s) distributions
! isx   number of airfoil sidesp
!
!------ derived dimensioning limit parameters
! ibx   number of buffer airfoil nodes
! imx   number of complex mapping coefficients  cn
! izx   number of panel nodes (airfoil + wake)
! ivx   number of nodes along bl on one side of airfoil and wake
! nax   number of points in stored polar
! npx   number of polars and reference polars
! nfx   number of points in one reference polar
! ntx   number of points in thickness/camber arrays

! all non-constant variables are declared as threadprivate for openmp

  integer, parameter :: iqx = 360
  integer, parameter :: isx = 2
  integer, parameter :: ibx = 4*iqx
  integer, parameter :: iwx = iqx/8+2
  integer, parameter :: izx = iqx+iwx
  integer, parameter :: ivx = iqx/2 + iwx + 50
  logical :: silent_mode
  real(wp) :: pi, hopi, qopi, dtor
  real(wp) :: gam(iqx), gamu(iqx,2), qinvu(izx,2), gam_a(iqx)
  !$omp threadprivate(gam, gamu, qinvu, gam_a)
  real(wp) :: qinv(izx), qinv_a(izx)
  !$omp threadprivate(qinv, qinv_a)
  logical :: lgamu, lqaij, sharp, lvisc, lwake, lvconv, lwdij, lipan, lblini
  !$omp threadprivate(lgamu, lqaij, sharp, lvisc, lwake, lvconv, lwdij, lipan)
  logical :: ladij, lalfa
  !$omp threadprivate(lblini, ladij, lalfa)
  integer :: retyp, matyp, itmax
  !$omp threadprivate(retyp, matyp, itmax)
  real(wp), dimension(:,:), allocatable :: aij, bij, dij, cij
  !$omp threadprivate(aij, bij, dij, cij)
  real(wp) :: dzdg(iqx), dzdn(iqx), dqdg(iqx), dzdm(izx), dqdm(izx)
  !$omp threadprivate(dzdg, dzdn, dqdg, dzdm, dqdm)
  real(wp) :: x(izx), y(izx), nx(izx), ny(izx), s(izx), apanel(izx), sig(izx)
  !$omp threadprivate(x, y, nx, ny, s, apanel, sig)
  real(wp) :: xp(izx), yp(izx)
  !$omp threadprivate(xp, yp)
  integer :: n, nb, npan, nw, ist, nsys
  !$omp threadprivate(n, nb, npan, nw, ist, nsys)
  real(wp) :: psio, qinf, alfa, z_qinf, z_alfa, z_qdof0, z_qdof1, z_qdof2, z_qdof3
  !$omp threadprivate(psio, qinf, alfa, z_qinf, z_alfa, z_qdof0, z_qdof1)
  !$omp threadprivate(z_qdof2, z_qdof3)
  real(wp) :: ante, aste, dste, adeg, amax
  !$omp threadprivate(ante, aste, dste, adeg, amax)
  real(wp) :: qf0(iqx), qf1(iqx), qf2(iqx), qf3(iqx)
  !$omp threadprivate(qf0, qf1, qf2, qf3)
  integer :: aijpiv(iqx), iblte(isx), nbl(isx)
  !$omp threadprivate(aijpiv, iblte, nbl)
  integer, dimension(:,:), allocatable :: ipan, isys
  !$omp threadprivate(ipan, isys)
  real(wp) :: sigte, gamte, sigte_a, gamte_a, minf, minf1, reinf, reinf1
  !$omp threadprivate(sigte, gamte, sigte_a, gamte_a, minf, minf1)
  !$omp threadprivate(reinf, reinf1)
  real(wp) :: tklam, tkl_msq, cpstar, qstar, gamma, gamm1
  !$omp threadprivate(tklam, tkl_msq, cpstar, qstar, gamma, gamm1)
  real(wp) :: xcmref, ycmref, cl, cm, cd, cdp, cdf, cl_alf, cl_msq, sble
  !$omp threadprivate(xcmref, ycmref, cl, cm, cd, cdp, cdf)
  !$omp threadprivate(cl_alf, cl_msq, sble)
  real(wp) :: xb(ibx), yb(ibx), sb(ibx), xbp(ibx), ybp(ibx), snew(5*ibx)
  !$omp threadprivate(xb, yb, sb, xbp, ybp, snew)

  !jx-mod additional for geo operations
  real(wp) :: xcm(2*ibx), ycm(2*ibx), scm(2*ibx),xcmp(2*ibx),ycmp(2*ibx)
  real(wp) :: xtk(2*ibx), ytk(2*ibx), stk(2*ibx),xtkp(2*ibx),ytkp(2*ibx)
  !$omp threadprivate(xcm, ycm, scm, xcmp, ycmp)
  !$omp threadprivate(xtk, ytk, stk, xtkp, ytkp)
  integer :: ncm,ntk
  !$omp threadprivate(ncm, ntk)

  real(wp), dimension(:), allocatable :: w1, w2, w3, w4, w5, w6
  !$omp threadprivate(w1, w2, w3, w4, w5, w6)
  real(wp) :: xle, yle, xte, yte, chord, sle
  !$omp threadprivate(xle, yle, xte, yte, chord, sle)
  real(wp) :: cvpar, cterat, ctrrat, xsref1, xsref2, xpref1, xpref2
  !$omp threadprivate(cvpar, cterat, ctrrat, xsref1, xsref2, xpref1, xpref2)
  real(wp) :: minf_cl, cosa, sina, acrit, rlx, vaccel
  !$omp threadprivate(minf_cl, cosa, sina, acrit, rlx, vaccel)
  real(wp) :: cpi(izx), cpv(izx), qvis(izx)
  !$omp threadprivate(cpi, cpv, qvis)
  real(wp), dimension(:,:), allocatable :: vti, xssi
  !$omp threadprivate(vti, xssi)
  real(wp) :: awake, avisc, mvisc, clspec, qtan1, qtan2, sst, sst_go, sst_gp
  !$omp threadprivate(awake, avisc, mvisc, clspec, qtan1, qtan2)
  !$omp threadprivate(sst, sst_go, sst_gp)
  real(wp) :: wgap(iwx), xstrip(isx), xssitr(isx) 
  !$omp threadprivate(wgap, xstrip, xssitr)
  real(wp), dimension(:,:), allocatable :: uinv, uinv_a, uedg
  !$omp threadprivate(uinv, uinv_a, uedg)
  real(wp), dimension(:,:), allocatable :: thet, dstr, ctau
  !$omp threadprivate(thet, dstr, ctau)
  real(wp), dimension(:,:), allocatable :: mass, tau, dis, ctq
  !$omp threadprivate(mass, tau, dis, ctq)
  real(wp), dimension(:,:), allocatable :: delt, tstr, uslp
  !$omp threadprivate(delt, tstr, uslp)
  integer :: idamp
  !$omp threadprivate(idamp)
  integer :: itran(isx), imxbl, ismxbl
  !$omp threadprivate(itran, imxbl, ismxbl)
  logical :: tforce(isx)
  !$omp threadprivate(tforce)
  real(wp), dimension(:,:,:), allocatable :: vm, va, vb, vdel
  !$omp threadprivate(vm, va, vb, vdel)
  real(wp) :: vz(3,2), xoctr(isx), yoctr(isx)
  !$omp threadprivate(vz, xoctr, yoctr)
  real(wp) :: rmsbl, rmxbl, waklen
  !$omp threadprivate(rmsbl, rmxbl, waklen)
  real(wp) :: unew(ivx,2), u_ac(ivx,2)
  !$omp threadprivate(unew, u_ac)
  real(wp) :: qnew(iqx), q_ac(iqx)
  !$omp threadprivate(qnew, q_ac)
  character(1) :: vmxbl
  !$omp threadprivate(vmxbl)
! jx-mod additional le radius (radble)
  real(wp) :: thickb, xthickb, thickm, xthickm, cambr, xcambr, radble
  !$omp threadprivate(thickb, xthickb, thickm, xthickm, cambr, xcambr, radble) 
  logical :: xfoil_fail
  !$omp threadprivate(xfoil_fail)

end module xfoil_inc
