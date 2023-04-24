c  this file is part of xoptfoil
c       note: not needed, because bij is not used again after this

c  xoptfoil is free software: you can redistribute it and/or modify
c  it under the terms of the gnu general public license as published by
c  the free software foundation, either version 3 of the license, or
c  (at your option) any later version.

c  xoptfoil is distributed in the hope that it will be useful,
c  but without any warranty; without even the implied warranty of
c  merchantability or fitness for a particular purpose.  see the
c  gnu general public license for more details.

c  you should have received a copy of the gnu general public license
c  along with xoptfoil.  if not, see <http://www.gnu.org/licenses/>.

c  copyright (c) 2017-2019 daniel prosser (this modified version of 
c  xfoil code)
c  original copyright (c) 2000 mark drela (original xfoil code)

c===================================================================70
c
c     calculates total and projected te gap 
c     areas and te panel strengths.
c
c===================================================================70
      subroutine tecalc

      use xfoil_inc
c
c---- set te base vector and te bisector components
      dxte = x(1) - x(n)
      dyte = y(1) - y(n)
      dxs = 0.5*(-xp(1) + xp(n))
      dys = 0.5*(-yp(1) + yp(n))
c
c---- normal and streamwise projected te gap areas
      ante = dxs*dyte - dys*dxte
      aste = dxs*dxte + dys*dyte
c
c---- total te gap area
      dste = sqrt(dxte**2 + dyte**2)
c
      sharp = dste .lt. 0.0001*chord
c
      if(sharp) then
       scs = 1.0
       sds = 0.0
      else
       scs = ante/dste
       sds = aste/dste
      endif
c
c---- te panel source and vorticity strengths
      sigte = 0.5*(gam(1) - gam(n))*scs
      gamte = -.5*(gam(1) - gam(n))*sds
c
      sigte_a = 0.5*(gam_a(1) - gam_a(n))*scs
      gamte_a = -.5*(gam_a(1) - gam_a(n))*sds
c
      return
      end ! tecalc

c===================================================================70
c
c     calculates the arc length array s  |
c     for a 2-d array of points (x,y).   |
c
c===================================================================70
      subroutine scalc(x,y,s,n)
      dimension x(n), y(n), s(n)
c
      s(1) = 0.
      do 10 i=2, n
        s(i) = s(i-1) + sqrt((x(i)-x(i-1))**2 + (y(i)-y(i-1))**2)
   10 continue
c
      return
      end ! scalc

c===================================================================70
c
c     calculates spline coefficients for x(s).          |
c     specified 1st derivative and/or usual zero 2nd    |
c     derivative end conditions are used.               |
c     to evaluate the spline at some value of s,        |
c     use seval and/or deval.                           |
c                                                       |
c     s        independent variable array (input)       |
c     x        dependent variable array   (input)       |
c     xs       dx/ds array                (calculated)  |
c     n        number of points           (input)       |
c     xs1,xs2  endpoint derivatives       (input)       |
c              if = 999.0, then usual zero second       |
c              derivative end condition(s) are used     |
c              if = -999.0, then zero third             |
c              derivative end condition(s) are used     |
c                                                       |
c
c===================================================================70
      subroutine splind(x,xs,s,n,xs1,xs2)
      dimension x(n),xs(n),s(n)
      parameter (nmax=1000)
      dimension  a(nmax),b(nmax),c(nmax)
      if(n.gt.nmax) stop 'splind: array overflow, increase nmax'
c     
      do 1 i=2, n-1
            dsm = s(i) - s(i-1)
            dsp = s(i+1) - s(i)
            b(i) = dsp
            a(i) = 2.0*(dsm+dsp)
            c(i) = dsm
            xs(i) = 3.0*((x(i+1)-x(i))*dsm/dsp + (x(i)-x(i-1))*dsp/dsm)
    1 continue
c
      if(xs1.eq.999.0) then
c----- set zero second derivative end condition
       a(1) = 2.0
       c(1) = 1.0
       xs(1) = 3.0*(x(2)-x(1)) / (s(2)-s(1))
      else if(xs1.eq.-999.0) then
c----- set zero third derivative end condition
       a(1) = 1.0
       c(1) = 1.0
       xs(1) = 2.0*(x(2)-x(1)) / (s(2)-s(1))
      else
c----- set specified first derivative end condition
       a(1) = 1.0
       c(1) = 0.
       xs(1) = xs1
      endif
c
      if(xs2.eq.999.0) then
       b(n) = 1.0
       a(n) = 2.0
       xs(n) = 3.0*(x(n)-x(n-1)) / (s(n)-s(n-1))
      else if(xs2.eq.-999.0) then
       b(n) = 1.0
       a(n) = 1.0
       xs(n) = 2.0*(x(n)-x(n-1)) / (s(n)-s(n-1))
      else
            a(n) = 1.0
            b(n) = 0.
            xs(n) = xs2
      endif
c
      if(n.eq.2 .and. xs1.eq.-999.0 .and. xs2.eq.-999.0) then
            b(n) = 1.0
            a(n) = 2.0
            xs(n) = 3.0*(x(n)-x(n-1)) / (s(n)-s(n-1))
      endif
c
c---- solve for derivative array xs
      call trisol(a,b,c,xs,n)
c
      return
      end ! splind

c===================================================================70
c
c     splines x(s) array just like spline,      |
c     but allows derivative discontinuities     |
c     at segment joints.  segment joints are    |
c     defined by identical successive s values. |
c
c===================================================================70
      subroutine segspl(x,xs,s,n)
      dimension x(n), xs(n), s(n)
c
      if(s(1).eq.s(2)  ) stop 'segspl:  first input point duplicated'
      if(s(n).eq.s(n-1)) stop 'segspl:  last  input point duplicated'
c
      iseg0 = 1
      do 10 iseg=2, n-2
        if(s(iseg).eq.s(iseg+1)) then
         nseg = iseg - iseg0 + 1
         call splind(x(iseg0),xs(iseg0),s(iseg0),nseg,-999.0,-999.0)
         iseg0 = iseg+1
        endif
   10 continue
c
      nseg = n - iseg0 + 1
      call splind(x(iseg0),xs(iseg0),s(iseg0),nseg,-999.0,-999.0)
c
      return
      end ! segspl

c===================================================================70
c
c     calculates dx/ds(ss)                         |
c     xs array must have been calculated by spline |
c
c===================================================================70
      function deval(ss,x,xs,s,n)
      dimension x(n), xs(n), s(n)
      ilow = 1
      i = n
c
   10 if(i-ilow .le. 1) go to 11
c
      imid = (i+ilow)/2
      if(ss .lt. s(imid)) then
       i = imid
      else
       ilow = imid
      endif
      go to 10
c
   11 ds = s(i) - s(i-1)
      t = (ss - s(i-1)) / ds
      cx1 = ds*xs(i-1) - x(i) + x(i-1)
      cx2 = ds*xs(i)   - x(i) + x(i-1)
      deval = x(i) - x(i-1) + (1.-4.0*t+3.0*t*t)*cx1 + t*(3.0*t-2.)*cx2
      deval = deval/ds
      return
      end ! deval

c===================================================================70
c
c     calculates d2x/ds2(ss)                       |
c     xs array must have been calculated by spline |
c
c===================================================================70
      function d2val(ss,x,xs,s,n)
      dimension x(n), xs(n), s(n)

      ilow = 1
      i = n
c
   10 if(i-ilow .le. 1) go to 11
c
      imid = (i+ilow)/2
      if(ss .lt. s(imid)) then
       i = imid
      else
       ilow = imid
      endif
      go to 10
c
   11 ds = s(i) - s(i-1)
      t = (ss - s(i-1)) / ds
      cx1 = ds*xs(i-1) - x(i) + x(i-1)
      cx2 = ds*xs(i)   - x(i) + x(i-1)
      d2val = (6.*t-4.)*cx1 + (6.*t-2.0)*cx2
      d2val = d2val/ds**2
      return
      end ! d2val

c===================================================================70
c
c     locates leading edge spline-parameter value sle
c
c     the defining condition is
c         
c      (x-xte,y-yte) . (x',y') = 0     at  s = sle
c
c     i.e. the surface tangent is normal to the chord
c     line connecting x(sle),y(sle) and the te point.
c
c===================================================================70
      subroutine lefind(sle,x,xp,y,yp,s,n,silent_mode)
      dimension x(*),xp(*),y(*),yp(*),s(*)
      logical silent_mode
c
c---- convergence tolerance
      dseps = (s(n)-s(1)) * 1.0e-5
c
c---- set trailing edge point coordinates
      xte = 0.5*(x(1) + x(n))
      yte = 0.5*(y(1) + y(n))
c
c---- get first guess for sle
      do 10 i=3, n-2
        dxte = x(i) - xte
        dyte = y(i) - yte
        dx = x(i+1) - x(i)
        dy = y(i+1) - y(i)
        dotp = dxte*dx + dyte*dy
        if(dotp .lt. 0.0) go to 11
   10 continue
c
   11 sle = s(i)
c
c---- check for sharp le case
      if(s(i) .eq. s(i-1)) then
ccc        write(*,*) 'sharp le found at ',i,sle
        return
      endif
c
c---- newton iteration to get exact sle value
      do 20 iter=1, 50
        xle  = seval(sle,x,xp,s,n)
        yle  = seval(sle,y,yp,s,n)
        dxds = deval(sle,x,xp,s,n)
        dyds = deval(sle,y,yp,s,n)
        dxdd = d2val(sle,x,xp,s,n)
        dydd = d2val(sle,y,yp,s,n)
c
        xchord = xle - xte
        ychord = yle - yte
c
c------ drive dot product between chord line and le tangent to zero
        res  = xchord*dxds + ychord*dyds
        ress = dxds  *dxds + dyds  *dyds
     &       + xchord*dxdd + ychord*dydd
c
c------ newton delta for sle 
        dsle = -res/ress
c
        dsle = max( dsle , -0.02*abs(xchord+ychord) )
        dsle = min( dsle ,  0.02*abs(xchord+ychord) )
        sle = sle + dsle
        if(abs(dsle) .lt. dseps) return
   20 continue
c     dp mod: added silent_mode option
      if (.not. silent_mode)
     &  write(*,*) 'lefind:  le point not found.  continuing...'
      sle = s(i)
      return
      end

c===================================================================70
c
c     calculates curvature of splined 2-d curve |
c     at s = ss                                 |
c                                               |
c     s        arc length array of curve        |
c     x, y     coordinate arrays of curve       |
c     xs,ys    derivative arrays                |
c              (calculated earlier by spline)   |
c
c===================================================================70
      function curv(ss,x,xs,y,ys,s,n)
      dimension x(n), xs(n), y(n), ys(n), s(n)
c     
      ilow = 1
      i = n
c
   10 if(i-ilow .le. 1) go to 11
c
      imid = (i+ilow)/2
      if(ss .lt. s(imid)) then
       i = imid
      else
       ilow = imid
      endif
      go to 10
c
   11 ds = s(i) - s(i-1)
      t = (ss - s(i-1)) / ds
c
      cx1 = ds*xs(i-1) - x(i) + x(i-1)
      cx2 = ds*xs(i)   - x(i) + x(i-1)
      xd = x(i) - x(i-1) + (1.0-4.0*t+3.0*t*t)*cx1 + t*(3.0*t-2.0)*cx2
      xdd = (6.0*t-4.0)*cx1 + (6.0*t-2.0)*cx2
c
      cy1 = ds*ys(i-1) - y(i) + y(i-1)
      cy2 = ds*ys(i)   - y(i) + y(i-1)
      yd = y(i) - y(i-1) + (1.0-4.0*t+3.0*t*t)*cy1 + t*(3.0*t-2.0)*cy2
      ydd = (6.0*t-4.0)*cy1 + (6.0*t-2.0)*cy2
c 
      sd = sqrt(xd*xd + yd*yd)
      sd = max(sd,0.001*ds)
c
      curv = (xd*ydd - yd*xdd) / sd**3
c
      return
      end ! curv

c===================================================================70
c
c     calculates x(ss)                             |
c     xs array must have been calculated by spline |
c
c===================================================================70
      function seval(ss,x,xs,s,n)
      dimension x(n), xs(n), s(n)
      ilow = 1
      i = n
c
   10 if(i-ilow .le. 1) go to 11
c
      imid = (i+ilow)/2
      if(ss .lt. s(imid)) then
       i = imid
      else
       ilow = imid
      endif
      go to 10
c
   11 ds = s(i) - s(i-1)
      t = (ss - s(i-1)) / ds
      cx1 = ds*xs(i-1) - x(i) + x(i-1)
      cx2 = ds*xs(i)   - x(i) + x(i-1)
      seval = t*x(i) + (1.0-t)*x(i-1) + (t-t*t)*((1.0-t)*cx1 - t*cx2)
      return
      end ! seval

c===================================================================70
c
c     calculates normal unit vector
c     components at airfoil panel nodes
c
c===================================================================70
      subroutine ncalc(x,y,s,n,xn,yn)
      dimension x(n), y(n), s(n), xn(n), yn(n)
c
      if(n.le.1) return
c
      call segspl(x,xn,s,n)
      call segspl(y,yn,s,n)
      do 10 i=1, n
        sx =  yn(i)
        sy = -xn(i)
        smod = sqrt(sx*sx + sy*sy)
        xn(i) = sx/smod
        yn(i) = sy/smod
   10 continue
c
c---- average normal vectors at corner points
      do 20 i=1, n-1
        if(s(i) .eq. s(i+1)) then
          sx = 0.5*(xn(i) + xn(i+1))
          sy = 0.5*(yn(i) + yn(i+1))
          smod = sqrt(sx*sx + sy*sy)
          xn(i)   = sx/smod
          yn(i)   = sy/smod
          xn(i+1) = sx/smod
          yn(i+1) = sy/smod
        endif
 20   continue
c
      return
      end

c===================================================================70
c
c     set angles of airfoil panels
c
c===================================================================70
      subroutine apcalc

      use xfoil_inc
c
      do 10 i=1, n-1
        sx = x(i+1) - x(i)
        sy = y(i+1) - y(i)
        if(sx.eq.0.0 .and. sy.eq.0.0) then
          apanel(i) = atan2( -ny(i) , -nx(i) )
        else
          apanel(i) = atan2( sx , -sy )
        endif
   10 continue
c
c---- te panel
      i = n
      ip = 1
      if(sharp) then
       apanel(i) = pi
      else
       sx = x(ip) - x(i)
       sy = y(ip) - y(i)
       apanel(i) = atan2( -sx , sy ) + pi
      endif
c
      return
      end

c===================================================================70
c
c     calculates arc length sopp of point 
c     which is opposite of point si, on the 
c     other side of the airfoil baseline
c
c===================================================================70
      subroutine sopps(sopp, si, x,xp,y,yp,s,n, sle, silent_mode)

      dimension x(*),xp(*),y(*),yp(*),s(*)
      logical :: silent_mode
c
c---- reference length for testing convergence
      slen = s(n) - s(1)
c
c---- set chordline vector
      xle = seval(sle,x,xp,s,n)
      yle = seval(sle,y,yp,s,n)
      xte = 0.5*(x(1)+x(n))
      yte = 0.5*(y(1)+y(n))
      chord = sqrt((xte-xle)**2 + (yte-yle)**2)
      dxc = (xte-xle) / chord
      dyc = (yte-yle) / chord
c
      if(si.lt.sle) then
       in = 1
       inopp = n
      else
       in = n
       inopp = 1
      endif
      sfrac = (si-sle)/(s(in)-sle)
      sopp = sle + sfrac*(s(inopp)-sle)
c     
      if(abs(sfrac) .le. 1.0e-5) then
       sopp = sle
       return
      endif
c
c---- xbar = x coordinate in chord-line axes
      xi  = seval(si , x,xp,s,n)
      yi  = seval(si , y,yp,s,n)
      xle = seval(sle, x,xp,s,n)
      yle = seval(sle, y,yp,s,n)
      xbar = (xi-xle)*dxc + (yi-yle)*dyc
c
c---- converge on exact opposite point with same xbar value
      do 300 iter=1, 12
        xopp  = seval(sopp,x,xp,s,n)
        yopp  = seval(sopp,y,yp,s,n)
        xoppd = deval(sopp,x,xp,s,n)
        yoppd = deval(sopp,y,yp,s,n)
c
        res  = (xopp -xle)*dxc + (yopp -yle)*dyc - xbar
        resd =  xoppd     *dxc +  yoppd     *dyc
c
        if(abs(res)/slen .lt. 1.0e-5) go to 305
        if(resd .eq. 0.0) go to 303
c
        dsopp = -res/resd
        sopp = sopp + dsopp
c
        if(abs(dsopp)/slen .lt. 1.0e-5) go to 305
 300  continue
c     dp mod: added silent_mode option
 303  if (.not. silent_mode) write(*,*)
     &      'sopps: opposite-point location failed. continuing...'
      sopp = sle + sfrac*(s(inopp)-sle)
c
 305  continue
      return
      end ! sopps

c===================================================================70
c
c     calculates max thickness and camber at airfoil points
c     dp mod: calculates min thickness aft of x = 0.5
c
c     note: this routine does not find the maximum camber or 
c           thickness exactly as it only looks at discrete points
c
c     input:
c       n      number of points
c       x(.)   shape coordinate point arrays
c       y(.)
c
c     output:
c       thick  max thickness
c       cambr  max camber
c       thickm min thickness aft of x = 0.5
c
c===================================================================70
      subroutine tccalc(x,xp,y,yp,s,n,silent_mode,
     &                  thick,xthick,thickm,xthickm,cambr,xcambr)

      dimension x(*),xp(*),y(*),yp(*),s(*)
      logical :: silent_mode
      call lefind(sle,x,xp,y,yp,s,n,silent_mode)
      xle = seval(sle,x,xp,s,n)
      yle = seval(sle,y,yp,s,n)
      xte = 0.5*(x(1)+x(n))
      yte = 0.5*(y(1)+y(n))
      chord = sqrt((xte-xle)**2 + (yte-yle)**2)
c
c---- set unit chord-line vector
      dxc = (xte-xle) / chord
      dyc = (yte-yle) / chord
c
      thick = 0.
      xthick = 0.
      thickm = 1000.
      xthickm = 0.
      cambr = 0.
      xcambr = 0.
c
c---- go over each point, finding the y-thickness and camber
      do 30 i=1, n
        xbar = (x(i)-xle)*dxc + (y(i)-yle)*dyc
        ybar = (y(i)-yle)*dxc - (x(i)-xle)*dyc
c
c------ set point on the opposite side with the same chord x value
        call sopps(sopp, s(i), x,xp,y,yp,s,n, sle, silent_mode)
        xopp = seval(sopp,x,xp,s,n)
        yopp = seval(sopp,y,yp,s,n)
c
        ybarop = (yopp-yle)*dxc - (xopp-xle)*dyc
c
        yc = 0.5*(ybar+ybarop)
        yt =  abs(ybar-ybarop)
c
        if(abs(yc) .gt. abs(cambr)) then
         cambr = yc
         xcambr = xopp
        endif
        if(abs(yt) .gt. abs(thick)) then
         thick = yt
         xthick = xopp
        endif
c       dp mod: calculates min thickness aft of x = 0.5
        if((abs(yt) .lt. abs(thickm)) .and. (xopp > 0.5)) then
          thickm = yt
          xthickm = xopp
        endif
   30 continue
c
      return
      end ! tccalc

c===================================================================70
c
c     iprint=2:   displays all panel node corner angles
c     iprint=1:   displays max panel node corner angle
c     iprint=0:   no display... just returns values
c
c===================================================================70
      subroutine cang(x,y,n,iprint, imax,amax)
      dimension x(*), y(*)
c
      amax = 0.0
      imax = 1
c
c---- go over each point, calculating corner angle
      if(iprint.eq.2) write(*,1050)
      do 30 i=2, n-1
        dx1 = x(i) - x(i-1)
        dy1 = y(i) - y(i-1)
        dx2 = x(i) - x(i+1)
        dy2 = y(i) - y(i+1)
c
c------ allow for doubled points
        if(dx1.eq.0.0 .and. dy1.eq.0.0) then
         dx1 = x(i) - x(i-2)
         dy1 = y(i) - y(i-2)
        endif
        if(dx2.eq.0.0 .and. dy2.eq.0.0) then
         dx2 = x(i) - x(i+2)
         dy2 = y(i) - y(i+2)
        endif
c
        crossp = (dx2*dy1 - dy2*dx1)
     &         / sqrt((dx1**2 + dy1**2) * (dx2**2 + dy2**2))
        angl = asin(crossp)*(180.0/3.1415926)
        if(iprint.eq.2) write(*,1100) i, x(i), y(i), angl
        if(abs(angl) .gt. abs(amax)) then
         amax = angl
         imax = i
        endif
   30 continue
c
      if(iprint.ge.1) write(*,1200) amax, imax, x(imax), y(imax)
c
      return
c
 1050 format(/'  i       x        y      angle')
ccc             120   0.2134  -0.0234   25.322
 1100 format(1x,i3, 2f9.4, f9.3)
 1200 format(/' maximum panel corner angle =', f7.3,
     &        '   at  i,x,y  = ', i3, 2f9.4 )
      end ! cang

c===================================================================70
c
c     set paneling distribution from buffer airfoil
c     geometry, thus creating current airfoil.
c 
c     if refine=true, bunch points at x=xsref on
c     top side and at x=xpref on bottom side
c     by setting a fictitious local curvature of
c     ctrrat*(le curvature) there.
c
c===================================================================70
      subroutine pangen(shopar)

      use xfoil_inc

      logical shopar
c
c     dp mod: added silent_mode option
      if(nb.lt.2) then
       if (.not. silent_mode)
     &   write(*,*) 'pangen: buffer airfoil not available.'
       n = 0
       return
      endif
c
c---- number of temporary nodes for panel distribution calculation
c       exceeds the specified panel number by factor of ipfac.
      ipfac = 3
      ipfac = 5
c
c---- number of airfoil panel points
      n = npan
c
cc---- number of wake points
c      nw = npan/8 + 2
c      if(nw.gt.iwx) then
c       write(*,*)
c     &  'array size (iwx) too small.  last wake point index reduced.'
c       nw = iwx
c      endif
c
c---- set arc length spline parameter
      call scalc(xb,yb,sb,nb)
c
c---- spline raw airfoil coordinates
      call segspl(xb,xbp,sb,nb)
      call segspl(yb,ybp,sb,nb)
c
c---- normalizing length (~ chord)
      sbref = 0.5*(sb(nb)-sb(1))
c
c---- set up curvature array
      do i = 1, nb
        w5(i) = abs( curv(sb(i),xb,xbp,yb,ybp,sb,nb) ) * sbref
      enddo
c
c---- locate le point arc length value and the normalized curvature there
      call lefind(sble,xb,xbp,yb,ybp,sb,nb,silent_mode)
      cvle = abs( curv(sble,xb,xbp,yb,ybp,sb,nb) ) * sbref
c
c---- check for doubled point (sharp corner) at le
      ible = 0
      do i = 1, nb-1
        if(sble.eq.sb(i) .and. sble.eq.sb(i+1)) then
         ible = i
c        dp mod: added silent_mode option
         if (.not. silent_mode) then
           write(*,*)
           write(*,*) 'sharp leading edge'
         endif
         go to 21
        endif
      enddo
 21   continue
c
c---- set le, te points
      xble = seval(sble,xb,xbp,sb,nb)
      yble = seval(sble,yb,ybp,sb,nb)
      xbte = 0.5*(xb(1)+xb(nb))
      ybte = 0.5*(yb(1)+yb(nb))
      chbsq = (xbte-xble)**2 + (ybte-yble)**2
c
c---- set average curvature over 2*nk+1 points within rcurv of le point
      nk = 3
      cvsum = 0.
      do k = -nk, nk
        frac = float(k)/float(nk)
        sbk = sble + frac*sbref/max(cvle,20.0)
        cvk = abs( curv(sbk,xb,xbp,yb,ybp,sb,nb) ) * sbref
        cvsum = cvsum + cvk
      enddo
      cvavg = cvsum/float(2*nk+1)
c
c---- dummy curvature for sharp le
      if(ible.ne.0) cvavg = 10.0
c
c---- set curvature attraction coefficient actually used
      cc = 6.0 * cvpar
c
c---- set artificial curvature at te to bunch panels there
      cvte = cvavg * cterat
      w5(1)  = cvte
      w5(nb) = cvte
c
c
c**** smooth curvature array for smoother panel size distribution  ****
c
ccc      call askr('enter curvature smoothing length/c^',smool)
ccc      smool = 0.010
c
c---- set smoothing length = 1 / averaged le curvature, but 
c-    no more than 5% of chord and no less than 1/4 average panel spacing
      smool = max( 1.0/max(cvavg,20.0) , 0.25 /float(npan/2) )
c
      smoosq = (smool*sbref) ** 2
c
c---- set up tri-diagonal system for smoothed curvatures
      w2(1) = 1.0
      w3(1) = 0.0
      do i=2, nb-1
        dsm = sb(i) - sb(i-1)
        dsp = sb(i+1) - sb(i)
        dso = 0.5*(sb(i+1) - sb(i-1))
c
        if(dsm.eq.0.0 .or. dsp.eq.0.0) then
c------- leave curvature at corner point unchanged
         w1(i) = 0.0
         w2(i) = 1.0
         w3(i) = 0.0
        else
         w1(i) =  smoosq * (         - 1.0/dsm) / dso
         w2(i) =  smoosq * ( 1.0/dsp + 1.0/dsm) / dso  +  1.0
         w3(i) =  smoosq * (-1.0/dsp          ) / dso
        endif
      enddo
c
      w1(nb) = 0.0
      w2(nb) = 1.0
c
c---- fix curvature at le point by modifying equations adjacent to le
      do i=2, nb-1
        if(sb(i).eq.sble .or. i.eq.ible .or. i.eq.ible+1) then
c------- if node falls right on le point, fix curvature there
         w1(i) = 0.
         w2(i) = 1.0
         w3(i) = 0.
         w5(i) = cvle
        else if(sb(i-1).lt.sble .and. sb(i).gt.sble) then
c------- modify equation at node just before le point
         dsm = sb(i-1) - sb(i-2)
         dsp = sble    - sb(i-1)
         dso = 0.5*(sble - sb(i-2))
c
         w1(i-1) =  smoosq * (         - 1.0/dsm) / dso
         w2(i-1) =  smoosq * ( 1.0/dsp + 1.0/dsm) / dso  +  1.0
         w3(i-1) =  0.
         w5(i-1) = w5(i-1) + smoosq*cvle/(dsp*dso)
c
c------- modify equation at node just after le point
         dsm = sb(i) - sble
         dsp = sb(i+1) - sb(i)
         dso = 0.5*(sb(i+1) - sble)
         w1(i) =  0.
         w2(i) =  smoosq * ( 1.0/dsp + 1.0/dsm) / dso  +  1.0
         w3(i) =  smoosq * (-1.0/dsp          ) / dso
         w5(i) = w5(i) + smoosq*cvle/(dsm*dso)
c
         go to 51
        endif
      enddo
   51 continue
c
c---- set artificial curvature at bunching points and fix it there
      do i=2, nb-1
c------ chord-based x/c coordinate
        xoc = (  (xb(i)-xble)*(xbte-xble)
     &         + (yb(i)-yble)*(ybte-yble) ) / chbsq
c
        if(sb(i).lt.sble) then
c------- check if top side point is in refinement area
         if(xoc.gt.xsref1 .and. xoc.lt.xsref2) then
          w1(i) = 0.
          w2(i) = 1.0
          w3(i) = 0.
          w5(i) = cvle*ctrrat
         endif
        else
c------- check if bottom side point is in refinement area
         if(xoc.gt.xpref1 .and. xoc.lt.xpref2) then
          w1(i) = 0.
          w2(i) = 1.0
          w3(i) = 0.
          w5(i) = cvle*ctrrat
         endif
        endif
      enddo
c
c---- solve for smoothed curvature array w5
      if(ible.eq.0) then
       call trisol(w2,w1,w3,w5,nb)
      else
       i = 1
       call trisol(w2(i),w1(i),w3(i),w5(i),ible)
       i = ible+1
       call trisol(w2(i),w1(i),w3(i),w5(i),nb-ible)
      endif
c
c---- find max curvature
      cvmax = 0.
      do i=1, nb
        cvmax = max( cvmax , abs(w5(i)) )
      enddo
c
c---- normalize curvature array
      do i=1, nb
        w5(i) = w5(i) / cvmax
      enddo

c---- spline curvature array
      call segspl(w5,w6,sb,nb)
c
c---- set initial guess for node positions uniform in s.
c     more nodes than specified (by factor of ipfac) are 
c     temporarily used  for more reliable convergence.
      nn = ipfac*(n-1)+1
c
c---- ratio of lengths of panel at te to one away from the te
      rdste = 0.667
      rtf = (rdste-1.0)*2.0 + 1.0
c
      if(ible.eq.0) then
c
       dsavg = (sb(nb)-sb(1))/(float(nn-3) + 2.0*rtf)
       snew(1) = sb(1)
       do i=2, nn-1
         snew(i) = sb(1) + dsavg * (float(i-2) + rtf)
       enddo
       snew(nn) = sb(nb)
c
      else
c
       nfrac1 = (n * ible) / nb
c
       nn1 = ipfac*(nfrac1-1)+1
       dsavg1 = (sble-sb(1))/(float(nn1-2) + rtf)
       snew(1) = sb(1)
       do i=2, nn1
         snew(i) = sb(1) + dsavg1 * (float(i-2) + rtf)
       enddo
c
       nn2 = nn - nn1 + 1
       dsavg2 = (sb(nb)-sble)/(float(nn2-2) + rtf)
       do i=2, nn2-1
         snew(i-1+nn1) = sble + dsavg2 * (float(i-2) + rtf)
       enddo
       snew(nn) = sb(nb)
c
      endif
c
c---- newton iteration loop for new node positions
      do 10 iter=1, 20
c
c------ set up tri-diagonal system for node position deltas
        cv1  = seval(snew(1),w5,w6,sb,nb)
        cv2  = seval(snew(2),w5,w6,sb,nb)
        cvs1 = deval(snew(1),w5,w6,sb,nb)
        cvs2 = deval(snew(2),w5,w6,sb,nb)
c
        cavm = sqrt(cv1**2 + cv2**2)
        if(cavm .eq. 0.0) then
          cavm_s1 = 0.
          cavm_s2 = 0.
        else
          cavm_s1 = cvs1 * cv1/cavm
          cavm_s2 = cvs2 * cv2/cavm
        endif
c
        do 110 i=2, nn-1
          dsm = snew(i) - snew(i-1)
          dsp = snew(i) - snew(i+1)
          cv3  = seval(snew(i+1),w5,w6,sb,nb)
          cvs3 = deval(snew(i+1),w5,w6,sb,nb)
c
          cavp = sqrt(cv3**2 + cv2**2)
          if(cavp .eq. 0.0) then
            cavp_s2 = 0.
            cavp_s3 = 0.
          else
            cavp_s2 = cvs2 * cv2/cavp
            cavp_s3 = cvs3 * cv3/cavp
          endif
c
          fm = cc*cavm + 1.0
          fp = cc*cavp + 1.0
c
          rez = dsp*fp + dsm*fm
c
c-------- lower, main, and upper diagonals
          w1(i) =      -fm  +  cc*               dsm*cavm_s1
          w2(i) =  fp + fm  +  cc*(dsp*cavp_s2 + dsm*cavm_s2)
          w3(i) = -fp       +  cc* dsp*cavp_s3
c
c-------- residual, requiring that
c         (1 + c*curv)*deltas is equal on both sides of node i
          w4(i) = -rez
c
          cv1 = cv2
          cv2 = cv3
          cvs1 = cvs2
          cvs2 = cvs3
          cavm    = cavp
          cavm_s1 = cavp_s2
          cavm_s2 = cavp_s3
  110   continue
c
c------ fix endpoints (at te)
        w2(1) = 1.0
        w3(1) = 0.0
        w4(1) = 0.0
        w1(nn) = 0.0
        w2(nn) = 1.0
        w4(nn) = 0.0
c
        if(rtf .ne. 1.0) then
c------- fudge equations adjacent to te to get te panel length ratio rtf
c
         i = 2
         w4(i) = -((snew(i) - snew(i-1)) + rtf*(snew(i) - snew(i+1)))
         w1(i) = -1.0
         w2(i) =  1.0 + rtf
         w3(i) =      - rtf
c
         i = nn-1
         w4(i) = -((snew(i) - snew(i+1)) + rtf*(snew(i) - snew(i-1)))
         w3(i) = -1.0
         w2(i) =  1.0 + rtf
         w1(i) =      - rtf
        endif
c
c
c------ fix sharp le point
        if(ible.ne.0) then
         i = nn1
         w1(i) = 0.0
         w2(i) = 1.0
         w3(i) = 0.0
         w4(i) = sble - snew(i)
        endif
c
c------ solve for changes w4 in node position arc length values
        call trisol(w2,w1,w3,w4,nn)
c
c------ find under-relaxation factor to keep nodes from changing order
        rlx = 1.0
        dmax = 0.0
        do i=1, nn-1
          ds  = snew(i+1) - snew(i)
          dds = w4(i+1) - w4(i)
          dsrat = 1.0 + rlx*dds/ds
          if(dsrat.gt.4.0) rlx = (4.0-1.0)*ds/dds
          if(dsrat.lt.0.2) rlx = (0.2-1.0)*ds/dds
          dmax = max(abs(w4(i)),dmax)
        enddo
c
c------ update node position
        do i=2, nn-1
          snew(i) = snew(i) + rlx*w4(i)
        enddo
c
ccc        if(rlx.eq.1.0) write(*,*) dmax
ccc        if(rlx.ne.1.0) write(*,*) dmax,'    rlx =',rlx
        if(abs(dmax).lt.1.e-3) go to 11
   10 continue
c     dp mod: added silent_mode option
      if (.not. silent_mode) 
     &  write(*,*) 'paneling convergence failed.  continuing anyway...'
c
   11 continue
c
c---- set new panel node coordinates
      do i=1, n
        ind = ipfac*(i-1) + 1
        s(i) = snew(ind)
        x(i) = seval(snew(ind),xb,xbp,sb,nb)
        y(i) = seval(snew(ind),yb,ybp,sb,nb)
      enddo
c
c
c---- go over buffer airfoil again, checking for corners (double points)
      ncorn = 0
      do 25 ib=1, nb-1
        if(sb(ib) .eq. sb(ib+1)) then
c------- found one !
c
         ncorn = ncorn+1
         xbcorn = xb(ib)
         ybcorn = yb(ib)
         sbcorn = sb(ib)
c
c------- find current-airfoil panel which contains corner
         do 252 i=1, n
c
c--------- keep stepping until first node past corner
           if(s(i) .le. sbcorn) go to 252
c
c---------- move remainder of panel nodes to make room for additional node
            do 2522 j=n, i, -1
              x(j+1) = x(j)
              y(j+1) = y(j)
              s(j+1) = s(j)
 2522       continue
            n = n+1
c
            if(n .gt. iqx-1)
     &       stop 'panel: too many panels. increase iqx in xfoil_inc'
c
            x(i) = xbcorn
            y(i) = ybcorn
            s(i) = sbcorn
c
c---------- shift nodes adjacent to corner to keep panel sizes comparable
            if(i-2 .ge. 1) then
             s(i-1) = 0.5*(s(i) + s(i-2))
             x(i-1) = seval(s(i-1),xb,xbp,sb,nb)
             y(i-1) = seval(s(i-1),yb,ybp,sb,nb)
            endif
c
            if(i+2 .le. n) then
             s(i+1) = 0.5*(s(i) + s(i+2))
             x(i+1) = seval(s(i+1),xb,xbp,sb,nb)
             y(i+1) = seval(s(i+1),yb,ybp,sb,nb)
            endif
c
c---------- go on to next input geometry point to check for corner
            go to 25
c
  252    continue
        endif
   25 continue
c
      call scalc(x,y,s,n)
      call segspl(x,xp,s,n)
      call segspl(y,yp,s,n)
      call lefind(sle,x,xp,y,yp,s,n,silent_mode)
c
      xle = seval(sle,x,xp,s,n)
      yle = seval(sle,y,yp,s,n)
      xte = 0.5*(x(1)+x(n))
      yte = 0.5*(y(1)+y(n))
      chord  = sqrt( (xte-xle)**2 + (yte-yle)**2 )
c
c---- calculate panel size ratios (user info)
      dsmin =  1000.0
      dsmax = -1000.0
      do 40 i=1, n-1
        ds = s(i+1)-s(i)
        if(ds .eq. 0.0) go to 40
          dsmin = min(dsmin,ds)
          dsmax = max(dsmax,ds)
   40 continue
c
      dsmin = dsmin*float(n-1)/s(n)
      dsmax = dsmax*float(n-1)/s(n)
ccc      write(*,*) 'dsmin/dsavg = ',dsmin,'     dsmax/dsavg = ',dsmax
c
c---- set various flags for new airfoil
      lgamu = .false.
      lwake = .false.
      lqaij = .false.
      ladij = .false.
      lwdij = .false.
      lipan = .false.
      lblini = .false.
      lvconv = .false.
c
c     dp note: commented these lines (not using flap)
c      if(lbflap) then
c       xof = xbf
c       yof = ybf
c       lflap = .true.
c      endif
c
c---- determine if te is blunt or sharp, calculate te geometry parameters
      call tecalc
c
c---- calculate normal vectors
      call ncalc(x,y,s,n,nx,ny)
c
c---- calculate panel angles for panel routines
      call apcalc
c
c     dp mod: added silent_mode option
      if(sharp) then
       if (.not. silent_mode) write(*,1090) 'sharp trailing edge'
      else
       gap = sqrt((x(1)-x(n))**2 + (y(1)-y(n))**2)
       if (.not. silent_mode) 
     &   write(*,1090) 'blunt trailing edge.  gap =', gap
      endif
 1090 format(/1x,a,f9.5)
c
c     dp mod: added silent_mode option
      if(shopar .and. .not. silent_mode) 
     &           write(*,1100) npan, cvpar, cterat, ctrrat,
     &                         xsref1, xsref2, xpref1, xpref2
 1100 format(/' paneling parameters used...'
     &       /'   number of panel nodes      ' , i4
     &       /'   panel bunching parameter   ' , f6.3
     &       /'   te/le panel density ratio  ' , f6.3
     &       /'   refined-area/le panel density ratio   ' , f6.3
     &       /'   top    side refined area x/c limits ' , 2f6.3
     &       /'   bottom side refined area x/c limits ' , 2f6.3)

c     dp mod: added thickness and camber calculations here
      call tccalc(x,xp,y,yp,s,n,silent_mode,
     &            thickb,xthickb,thickm,xthickm,cambr,xcambr)
c
c     dp mod: added panel corner angle calculations here
      call cang(x,y,n,0,imax,amax)
c
      return
      end ! pangen

c===================================================================70
c
c     sets geometrically stretched array s:
c
c       s(i+1) - s(i)  =  r * [s(i) - s(i-1)]
c
c       s     (output)  array to be set  
c       ds1   (input)   first s increment:  s(2) - s(1)
c       smax  (input)   final s value:      s(nn)
c       nn    (input)   number of points
c
c===================================================================70
      subroutine setexp(s,ds1,smax,nn,silent_mode)

      real*8 s(nn)
      logical silent_mode
c
      sigma = smax/ds1
      nex = nn-1
      rnex = float(nex)
      rni = 1.0/rnex
c
c---- solve quadratic for initial geometric ratio guess
      aaa = rnex*(rnex-1.0)*(rnex-2.0) / 6.0
      bbb = rnex*(rnex-1.0) / 2.0
      ccc = rnex - sigma
c
      disc = bbb**2 - 4.0*aaa*ccc
      disc = max( 0.0 , disc )
c
      if(nex.le.1) then
       stop 'setexp: cannot fill array.  n too small.'
      else if(nex.eq.2) then
       ratio = -ccc/bbb  +  1.0
      else
       ratio = (-bbb + sqrt(disc))/(2.0*aaa)  +  1.0
      endif
c
      if(ratio.eq.1.0) go to 11
c
c---- newton iteration for actual geometric ratio
      do 1 iter=1, 100
        sigman = (ratio**nex - 1.0) / (ratio - 1.0)
        res = sigman**rni - sigma**rni
        dresdr = rni*sigman**rni
     &         * (rnex*ratio**(nex-1) - sigman) / (ratio**nex - 1.0)
c
        dratio = -res/dresdr
        ratio = ratio + dratio
c
        if(abs(dratio) .lt. 1.0e-5) go to 11
c
    1 continue
c     dp mod: added silent_mode option
      if (.not. silent_mode)
     &  write(*,*) 'setexp: convergence failed.  continuing anyway ...'
c
c---- set up stretched array using converged geometric ratio
   11 s(1) = 0.0
      ds = ds1
      do 2 n=2, nn
        s(n) = s(n-1) + ds
        ds = ds*ratio
    2 continue
c
      return
      end

c===================================================================70
c
c     sets wake coordinate array for current surface 
c     vorticity and/or mass source distributions.
c
c===================================================================70
      subroutine xywake

      use xfoil_inc
c
c     dp mod: added silent_mode option
      if (.not. silent_mode)
     &  write(*,*) 'calculating wake trajectory ...'
c
c---- number of wake points
c     dp mod: change to be the same as in xfoil_6.99
c      nw = n/8 + 2
      nw = n/12 + 10*int(waklen)
      if(nw.gt.iwx) then
c      dp mod: added silent_mode option
       if (.not. silent_mode) write(*,*)
     &  'array size (iwx) too small.  last wake point index reduced.'
       nw = iwx
      endif
c
      ds1 = 0.5*(s(2) - s(1) + s(n) - s(n-1))
      call setexp(snew(n+1),ds1,waklen*chord,nw,silent_mode)
c
      xte = 0.5*(x(1)+x(n))
      yte = 0.5*(y(1)+y(n))
c
c---- set first wake point a tiny distance behind te
      i = n+1
      sx = 0.5*(yp(n) - yp(1))
      sy = 0.5*(xp(1) - xp(n))
      smod = sqrt(sx**2 + sy**2)
      nx(i) = sx / smod
      ny(i) = sy / smod
      x(i) = xte - 0.0001*ny(i)
      y(i) = yte + 0.0001*nx(i)
      s(i) = s(n)
c
c---- calculate streamfunction gradient components at first point
      call psilin(i,x(i),y(i),1.0,0.0,psi,psi_x,.false.,.false.)
      call psilin(i,x(i),y(i),0.0,1.0,psi,psi_y,.false.,.false.)
c
c---- set unit vector normal to wake at first point
      nx(i+1) = -psi_x / sqrt(psi_x**2 + psi_y**2)
      ny(i+1) = -psi_y / sqrt(psi_x**2 + psi_y**2)
c
c---- set angle of wake panel normal
      apanel(i) = atan2( psi_y , psi_x )
c
c---- set rest of wake points
      do 10 i=n+2, n+nw
        ds = snew(i) - snew(i-1)
c
c------ set new point ds downstream of last point
        x(i) = x(i-1) - ds*ny(i)
        y(i) = y(i-1) + ds*nx(i)
        s(i) = s(i-1) + ds
c
        if(i.eq.n+nw) go to 10
c
c------- calculate normal vector for next point
         call psilin(i,x(i),y(i),1.0,0.0,psi,psi_x,.false.,.false.)
         call psilin(i,x(i),y(i),0.0,1.0,psi,psi_y,.false.,.false.)
c
         nx(i+1) = -psi_x / sqrt(psi_x**2 + psi_y**2)
         ny(i+1) = -psi_y / sqrt(psi_x**2 + psi_y**2)
c
c------- set angle of wake panel normal
         apanel(i) = atan2( psi_y , psi_x )
c
   10 continue
c
c---- set wake presence flag and corresponding alpha
      lwake = .true.
      awake =  alfa
c
c---- old source influence matrix is invalid for the new wake geometry
      lwdij = .false.
c
      return
      end

c===================================================================70
c
c     calculates current streamfunction psi and tangential velocity
c     qtan at panel node or wake node i due to freestream and wake
c     sources sig.  also calculates sensitivity vectors dpsi/dsig
c     (dzdm) and dqtan/dsig (dqdm).
c
c          airfoil:  1   < i < n
c          wake:     n+1 < i < n+nw
c
c===================================================================70
      subroutine pswlin(i,xi,yi,nxi,nyi,psi,psi_ni)

      use xfoil_inc

      real*8 :: nxi, nyi
c
      io = i
c
      cosa = cos(alfa)
      sina = sin(alfa)
c
      do 4 jo=n+1, n+nw
        dzdm(jo) = 0.0
        dqdm(jo) = 0.0
    4 continue
c
      psi    = 0.
      psi_ni = 0.
c
      do 20 jo=n+1, n+nw-1
c
        jp = jo+1
c
        jm = jo-1
        jq = jp+1
        if(jo.eq.n+1) then
         jm = jo
        else if(jo.eq.n+nw-1) then
         jq = jp
        endif
c
        dso = sqrt((x(jo)-x(jp))**2 + (y(jo)-y(jp))**2)
        dsio = 1.0 / dso
c
        apan = apanel(jo)
c
        rx1 = xi - x(jo)
        ry1 = yi - y(jo)
        rx2 = xi - x(jp)
        ry2 = yi - y(jp)
c
        sx = (x(jp) - x(jo)) * dsio
        sy = (y(jp) - y(jo)) * dsio
c
        x1 = sx*rx1 + sy*ry1
        x2 = sx*rx2 + sy*ry2
        yy = sx*ry1 - sy*rx1
c
        rs1 = rx1*rx1 + ry1*ry1
        rs2 = rx2*rx2 + ry2*ry2
c
        if(io.ge.n+1 .and. io.le.n+nw) then
         sgn = 1.0
        else
         sgn = sign(1.0,yy)
        endif
c
        if(io.ne.jo .and. rs1.gt.0.0) then
         g1 = log(rs1)
         t1 = atan2(sgn*x1,sgn*yy) - (0.5 - 0.5*sgn)*pi
        else
         g1 = 0.0
         t1 = 0.0
        endif
c
        if(io.ne.jp .and. rs2.gt.0.0) then
         g2 = log(rs2)
         t2 = atan2(sgn*x2,sgn*yy) - (0.5 - 0.5*sgn)*pi
        else
         g2 = 0.0
         t2 = 0.0
        endif
c
        x1i = sx*nxi + sy*nyi
        x2i = sx*nxi + sy*nyi
        yyi = sx*nyi - sy*nxi
c
c------- set up midpoint quantities
         x0 = 0.5*(x1+x2)
         rs0 = x0*x0 + yy*yy
         g0 = log(rs0)
         t0 = atan2(sgn*x0,sgn*yy) - (0.5 - 0.5*sgn)*pi
c
c------- calculate source contribution to psi  for  1-0  half-panel
         dxinv = 1.0/(x1-x0)
         psum = x0*(t0-apan) - x1*(t1-apan) + 0.5*yy*(g1-g0)
         pdif = ((x1+x0)*psum + rs1*(t1-apan) - rs0*(t0-apan)
     &        + (x0-x1)*yy) * dxinv
c
         psx1 =  -(t1-apan)
         psx0 =    t0-apan
         psyy =  0.5*(g1-g0)
c
         pdx1 = ((x1+x0)*psx1 + psum + 2.0*x1*(t1-apan) - pdif) * dxinv
         pdx0 = ((x1+x0)*psx0 + psum - 2.0*x0*(t0-apan) + pdif) * dxinv
         pdyy = ((x1+x0)*psyy + 2.0*(x0-x1 + yy*(t1-t0))      ) * dxinv
c
         dsm = sqrt((x(jp)-x(jm))**2 + (y(jp)-y(jm))**2)
         dsim = 1.0/dsm
c
ccc         sig0 = (sig(jp) - sig(jo))*dsio
ccc         sig1 = (sig(jp) - sig(jm))*dsim
ccc         ssum = sig0 + sig1
ccc         sdif = sig0 - sig1
c
         ssum = (sig(jp) - sig(jo))*dsio + (sig(jp) - sig(jm))*dsim
         sdif = (sig(jp) - sig(jo))*dsio - (sig(jp) - sig(jm))*dsim
c
         psi = psi + qopi*(psum*ssum + pdif*sdif)
c
c------- dpsi/dm
         dzdm(jm) = dzdm(jm) + qopi*(-psum*dsim + pdif*dsim)
         dzdm(jo) = dzdm(jo) + qopi*(-psum*dsio - pdif*dsio)
         dzdm(jp) = dzdm(jp) + qopi*( psum*(dsio+dsim)
     &                                          + pdif*(dsio-dsim))
c
c------- dpsi/dni
         psni = psx1*x1i + psx0*(x1i+x2i)*0.5 + psyy*yyi
         pdni = pdx1*x1i + pdx0*(x1i+x2i)*0.5 + pdyy*yyi
         psi_ni = psi_ni + qopi*(psni*ssum + pdni*sdif)
c
         dqdm(jm) = dqdm(jm) + qopi*(-psni*dsim + pdni*dsim)
         dqdm(jo) = dqdm(jo) + qopi*(-psni*dsio - pdni*dsio)
         dqdm(jp) = dqdm(jp) + qopi*( psni*(dsio+dsim)
     &                                          + pdni*(dsio-dsim))
c
c
c------- calculate source contribution to psi  for  0-2  half-panel
         dxinv = 1.0/(x0-x2)
         psum = x2*(t2-apan) - x0*(t0-apan) + 0.5*yy*(g0-g2)
         pdif = ((x0+x2)*psum + rs0*(t0-apan) - rs2*(t2-apan)
     &        + (x2-x0)*yy) * dxinv
c
         psx0 =  -(t0-apan)
         psx2 =    t2-apan
         psyy =  0.5*(g0-g2)
c
         pdx0 = ((x0+x2)*psx0 + psum + 2.0*x0*(t0-apan) - pdif) * dxinv
         pdx2 = ((x0+x2)*psx2 + psum - 2.0*x2*(t2-apan) + pdif) * dxinv
         pdyy = ((x0+x2)*psyy + 2.0*(x2-x0 + yy*(t0-t2))      ) * dxinv
c
         dsp = sqrt((x(jq)-x(jo))**2 + (y(jq)-y(jo))**2)
         dsip = 1.0/dsp
c
ccc         sig2 = (sig(jq) - sig(jo))*dsip
ccc         sig0 = (sig(jp) - sig(jo))*dsio
ccc         ssum = sig2 + sig0
ccc         sdif = sig2 - sig0
c
         ssum = (sig(jq) - sig(jo))*dsip + (sig(jp) - sig(jo))*dsio
         sdif = (sig(jq) - sig(jo))*dsip - (sig(jp) - sig(jo))*dsio
c
         psi = psi + qopi*(psum*ssum + pdif*sdif)
c
c------- dpsi/dm
         dzdm(jo) = dzdm(jo) + qopi*(-psum*(dsip+dsio)
     &                                          - pdif*(dsip-dsio))
         dzdm(jp) = dzdm(jp) + qopi*( psum*dsio - pdif*dsio)
         dzdm(jq) = dzdm(jq) + qopi*( psum*dsip + pdif*dsip)
c
c------- dpsi/dni
         psni = psx0*(x1i+x2i)*0.5 + psx2*x2i + psyy*yyi
         pdni = pdx0*(x1i+x2i)*0.5 + pdx2*x2i + pdyy*yyi
         psi_ni = psi_ni + qopi*(psni*ssum + pdni*sdif)
c
         dqdm(jo) = dqdm(jo) + qopi*(-psni*(dsip+dsio)
     &                                          - pdni*(dsip-dsio))
         dqdm(jp) = dqdm(jp) + qopi*( psni*dsio - pdni*dsio)
         dqdm(jq) = dqdm(jq) + qopi*( psni*dsip + pdni*dsip)
c
   20 continue
c
      return
      end

c===================================================================70
c
c     calculates source panel influence coefficient
c     matrix for current airfoil and wake geometry.
c
c===================================================================70
      subroutine qdcalc

      use my_equivalence, only : my_equiv_3_2
      use xfoil_inc
c
c     dp mod: added silent_mode option
      if (.not. silent_mode)
     &  write(*,*) 'calculating source influence matrix ...'
c
      if(.not.ladij) then
c
c----- calculate source influence matrix for airfoil surface if it doesn't exist
       do 10 j=1, n
c
c------- multiply each dpsi/sig vector by inverse of factored dpsi/dgam matrix
         call baksub(iqx,n+1,aij,aijpiv,bij(1,j))

c        dp mod: copy to vm; used to replace equivalence statement
         call my_equiv_3_2(vm, bij, (/ 1, 1, 1 /), (/ 1, 1 /),
     ?                    (/ 1, j /), 1)

c
c------- store resulting dgam/dsig = dqtan/dsig vector
         do 105 i=1, n
           dij(i,j) = bij(i,j)
  105    continue
c
   10  continue
       ladij = .true.
c
      endif
c
c---- set up coefficient matrix of dpsi/dm on airfoil surface
      do 20 i=1, n
        call pswlin(i,x(i),y(i),nx(i),ny(i),psi,psi_n)
        do 202 j=n+1, n+nw
          bij(i,j) = -dzdm(j)

c         dp mod: copy to vm; used to replace equivalence statement
          call my_equiv_3_2(vm, bij, (/ 1, 1, 1 /), (/ 1, 1 /),
     ?                     (/ i, j /), 1)

  202   continue
   20 continue
c
c---- set up kutta condition (no direct source influence)
      do 32 j=n+1, n+nw
        bij(n+1,j) = 0.

c       dp mod: copy to vm; used to replace equivalence statement
        call my_equiv_3_2(vm, bij, (/ 1, 1, 1 /), (/ 1, 1 /),
     ?                   (/ n+1, j /), 1)

   32 continue
c
c---- sharp te gamma extrapolation also has no source influence
      if(sharp) then
       do 34 j=n+1, n+nw
         bij(n,j) = 0.

c        dp mod: copy to vm; used to replace equivalence statement
         call my_equiv_3_2(vm, bij, (/ 1, 1, 1 /), (/ 1, 1 /),
     ?                    (/ n, j /), 1)

   34  continue
      endif
c
c---- multiply by inverse of factored dpsi/dgam matrix
      do 40 j=n+1, n+nw
        call baksub(iqx,n+1,aij,aijpiv,bij(1,j))

c       dp mod: copy to vm; used to replace equivalence statement
        call my_equiv_3_2(vm, bij, (/ 1, 1, 1 /), (/ 1, 1 /),
     ?                   (/ 1, j /), 1)

   40 continue
c
c---- set the source influence matrix for the wake sources
      do 50 i=1, n
        do 510 j=n+1, n+nw
          dij(i,j) = bij(i,j)
  510   continue
   50 continue
c
c**** now we need to calculate the influence of sources on the wake velocities
c
c---- calculcate dqtan/dgam and dqtan/dsig at the wake points
      do 70 i=n+1, n+nw
c
        iw = i-n
c
c------ airfoil contribution at wake panel node
        call psilin(i,x(i),y(i),nx(i),ny(i),psi,psi_n,.false.,.true.)
c
        do 710 j=1, n
          cij(iw,j) = dqdg(j)
c
c         dp mod: copy to vm; used to replace equivalence statement
          call my_equiv_3_2(vm, cij, (/ 1, 1, izx/2 /), (/ 1, 1 /),
     ?                     (/ iw, j /), 1)
c
  710   continue
c  
        do 720 j=1, n
          dij(i,j) = dqdm(j)
  720   continue
c
c------ wake contribution
        call pswlin(i,x(i),y(i),nx(i),ny(i),psi,psi_n)
c
        do 730 j=n+1, n+nw
          dij(i,j) = dqdm(j)
  730   continue
c
   70 continue
c
c---- add on effect of all sources on airfoil vorticity which effects wake qtan
      do 80 i=n+1, n+nw
        iw = i-n
c
c------ airfoil surface source contribution first
        do 810 j=1, n
          sum = 0.
          do 8100 k=1, n
            sum = sum + cij(iw,k)*dij(k,j)
 8100     continue
          dij(i,j) = dij(i,j) + sum
  810   continue
c
c------ wake source contribution next
        do 820 j=n+1, n+nw
          sum = 0.
          do 8200 k=1, n
            sum = sum + cij(iw,k)*bij(k,j)
 8200     continue
          dij(i,j) = dij(i,j) + sum
  820   continue
c
   80 continue
c
c---- make sure first wake point has same velocity as trailing edge
      do 90 j=1, n+nw
        dij(n+1,j) = dij(n,j)
   90 continue
c
      lwdij = .true.
c
      return
      end

c===================================================================70
c
c     calculates the "inverse" spline function s(x).    |
c     since s(x) can be multi-valued or not defined,    |
c     this is not a "black-box" routine.  the calling   |
c     program must pass via si a sufficiently good      |
c     initial guess for s(xi).                          |
c                                                       |
c     xi      specified x value       (input)           |
c     si      calculated s(xi) value  (input,output)    |
c     x,xs,s  usual spline arrays     (input)           |
c                                                       |
c
c===================================================================70
      subroutine sinvrt(si,xi,x,xs,s,n,silent_mode)

      dimension x(n), xs(n), s(n)
      logical silent_mode
c
      sisav = si
c
      do 10 iter=1, 10
        res  = seval(si,x,xs,s,n) - xi
        resp = deval(si,x,xs,s,n)
        ds = -res/resp
        si = si + ds
        if(abs(ds/(s(n)-s(1))) .lt. 1.0e-5) return
   10 continue
c     dp mod: added silent_mode option
      if (.not. silent_mode) then
        write(*,*)
     &    'sinvrt: spline inversion failed. input value returned.'
      endif
      si = sisav
c
      return
      end ! sinvrt

c===================================================================70
c
c computes top and bottom hinge locations for flap
c
c===================================================================70
      subroutine getxyf(x,xp,y,yp,s,n, tops,bots,xf,yf,silent_mode,
     &                  y_flap_spec)
      dimension x(n),xp(n),y(n),yp(n),s(n)
      
      logical silent_mode
      integer y_flap_spec
c
c      dp mod: xf is specified
c      if(xf .eq. -999.0)
c     &  call askr('enter flap hinge x location^',xf)
c
c---- find top and bottom y at hinge x location
      tops = s(1) + (x(1) - xf)
      bots = s(n) - (x(n) - xf)
c     dp mod: added silent_mode option
      call sinvrt(tops,xf,x,xp,s,n,silent_mode)      
      call sinvrt(bots,xf,x,xp,s,n,silent_mode)      
      topy = seval(tops,y,yp,s,n)
      boty = seval(bots,y,yp,s,n)
c
c     dp mod: added silent_mode option
      if (.not. silent_mode) then
        write(*,1000) topy, boty
      endif
 1000 format(/'  top    surface:  y =', f8.4,'     y/t = 1.0'
     &       /'  bottom surface:  y =', f8.4,'     y/t = 0.0')
c
c     dp mod: yf is specified; convert to y/t if requested
      if (y_flap_spec .eq. 1) yf = topy*yf + boty*(1.0-yf)
c      if(yf .eq. -999.0)
c     & call askr(
c     &  'enter flap hinge y location (or 999 to specify y/t)^',yf)
cc
c      if(yf .eq. 999.0) then
c        call askr('enter flap hinge relative y/t location^',yrel)
c        yf = topy*yrel + boty*(1.0-yrel)
c      endif
c
      return
      end ! getxyf

c===================================================================70
c
c     returns .true. if point xf,yf 
c     is inside contour x(i),y(i).
c
c===================================================================70
      logical function inside(x,y,n, xf,yf)
      dimension x(n),y(n)
c
c---- integrate subtended angle around airfoil perimeter
      angle = 0.0
      do 10 i=1, n
        ip = i+1
        if(i.eq.n) ip = 1
        xb1 = x(i)  - xf
        yb1 = y(i)  - yf
        xb2 = x(ip) - xf
        yb2 = y(ip) - yf
        angle = angle + (xb1*yb2 - yb1*xb2)
     &                   / sqrt((xb1**2 + yb1**2)*(xb2**2 + yb2**2))
 10   continue
c
c---- angle = 0 if xf,yf is outside, angle = +/- 2 pi  if xf,yf is inside
      inside = abs(angle) .gt. 1.0
c
      return
      end ! inside

c===================================================================70
c
c     returns arc length points s1,s2 at flap surface break
c     locations.  s1 is on fixed airfoil part, s2 is on flap.
c     the points are defined according to two cases:
c
c
c     if del > 0:  surface will be eliminated in s1 < s < s2
c
c     returns the arc length values s1,s2 of the endpoints
c     of the airfoil surface segment which "disappears" as a
c     result of the flap deflection.  the line segments between
c     these enpoints and the flap hinge point (xbf,ybf) have
c     an included angle of del.  del is therefore the flap
c     deflection which will join up the points at s1,s2.
c     ss is an approximate arc length value near s1 and s2.
c     it is used as an initial guess for the newton loop 
c     for s1 and s2.
c
c
c     if del = 0:  surface will be created at s = s1 = s2
c
c     if del=0, then s1,s2 will cooincide, and will be located
c     on the airfoil surface where the segment joining the
c     point at s1,s2 and the hinge point is perpendicular to
c     the airfoil surface.  this will be the point where the
c     airfoil surface must be broken to permit a gap to open
c     as a result of the flap deflection.
c
c===================================================================70
      subroutine sss(ss,s1,s2,del,xbf,ybf,x,xp,y,yp,s,n,iside,
     &               silent_mode)
      dimension x(*),xp(*),y(*),yp(*),s(*)

      logical silent_mode
c
c---- convergence epsilon
      data eps / 1.0e-5 /
c
      stot = abs( s(n) - s(1) )
c
      sind = sin(0.5*abs(del))
c
      ssgn = 1.0
      if(iside.eq.1) ssgn = -1.0
c
c---- initial guesses for s1, s2
      rsq = (seval(ss,x,xp,s,n)-xbf)**2 + (seval(ss,y,yp,s,n)-ybf)**2
      s1 = ss - (sind*sqrt(rsq) + eps*stot)*ssgn
      s2 = ss + (sind*sqrt(rsq) + eps*stot)*ssgn
c
c---- newton iteration loop
      do 10 iter=1, 10
        x1  = seval(s1,x,xp,s,n)
        x1p = deval(s1,x,xp,s,n)
        y1  = seval(s1,y,yp,s,n)
        y1p = deval(s1,y,yp,s,n)
c
        x2  = seval(s2,x,xp,s,n)
        x2p = deval(s2,x,xp,s,n)
        y2  = seval(s2,y,yp,s,n)
        y2p = deval(s2,y,yp,s,n)
c
        r1sq = (x1-xbf)**2 + (y1-ybf)**2
        r2sq = (x2-xbf)**2 + (y2-ybf)**2
        r1 = sqrt(r1sq)
        r2 = sqrt(r2sq)
c
        rrsq = (x1-x2)**2 + (y1-y2)**2
        rr = sqrt(rrsq)
c
        if(r1.le.eps*stot .or. r2.le.eps*stot) then
         s1 = ss
         s2 = ss
         return
        endif
c
        r1_s1 = (x1p*(x1-xbf) + y1p*(y1-ybf))/r1
        r2_s2 = (x2p*(x2-xbf) + y2p*(y2-ybf))/r2
c
        if(sind.gt.0.01) then
c
         if(rr.eq.0.0) return
c
         rr_s1 =  (x1p*(x1-x2) + y1p*(y1-y2))/rr
         rr_s2 = -(x2p*(x1-x2) + y2p*(y1-y2))/rr
c
c------- residual 1: set included angle via dot product
         rs1 = ((xbf-x1)*(x2-x1) + (ybf-y1)*(y2-y1))/rr - sind*r1
         a11 = ((xbf-x1)*( -x1p) + (ybf-y1)*( -y1p))/rr
     &       + ((  -x1p)*(x2-x1) + (  -y1p)*(y2-y1))/rr
     &       - ((xbf-x1)*(x2-x1) + (ybf-y1)*(y2-y1))*rr_s1/rrsq
     &       - sind*r1_s1
         a12 = ((xbf-x1)*(x2p  ) + (ybf-y1)*(y2p  ))/rr
     &       - ((xbf-x1)*(x2-x1) + (ybf-y1)*(y2-y1))*rr_s2/rrsq
c
c------- residual 2: set equal length segments
         rs2 = r1 - r2
         a21 = r1_s1
         a22 =    - r2_s2
c
        else
c
c------- residual 1: set included angle via small angle approximation
         rs1 = (r1+r2)*sind + (s1 - s2)*ssgn
         a11 =  r1_s1 *sind + ssgn
         a12 =  r2_s2 *sind - ssgn
c
c------- residual 2: set vector sum of line segments beteen the 
c-       endpoints and flap hinge to be perpendicular to airfoil surface.
         x1pp = d2val(s1,x,xp,s,n)
         y1pp = d2val(s1,y,yp,s,n)
         x2pp = d2val(s2,x,xp,s,n)
         y2pp = d2val(s2,y,yp,s,n)
c
         xtot = x1+x2 - 2.0*xbf
         ytot = y1+y2 - 2.0*ybf
c
         rs2 = xtot*(x1p+x2p) + ytot*(y1p+y2p)
         a21 =  x1p*(x1p+x2p) +  y1p*(y1p+y2p) + xtot*x1pp + ytot*y1pp
         a22 =  x2p*(x1p+x2p) +  y2p*(y1p+y2p) + xtot*x2pp + ytot*y2pp
c
        endif
c
        det =   a11*a22 - a12*a21
        ds1 = -(rs1*a22 - a12*rs2) / det
        ds2 = -(a11*rs2 - rs1*a21) / det
c
        ds1 = min( ds1 , 0.01*stot )
        ds1 = max( ds1 , -.01*stot )
        ds2 = min( ds2 , 0.01*stot )
        ds2 = max( ds2 , -.01*stot )
c
        s1 = s1 + ds1
        s2 = s2 + ds2
        if(abs(ds1)+abs(ds2) .lt. eps*stot ) go to 11
   10 continue
c     dp mod: added option for silent_mode
      if (.not. silent_mode) then
        write(*,*) 'sss: failed to converge subtending angle points'
      endif
      s1 = ss
      s2 = ss
c
   11 continue
c
c---- make sure points are identical if included angle is zero.
      if(del.eq.0.0) then
       s1 = 0.5*(s1+s2)
       s2 = s1
      endif
c
      return
      end

c===================================================================70
c
c     removes points from an x,y spline contour wherever 
c     the size of a segment between nodes falls below a 
c     a specified threshold of the adjacent segments.  
c     the two node points defining the short segment are
c     replaced with a single node at their midpoint.
c     note that the number of nodes may be altered by 
c     this routine.
c
c     intended for eliminating odd "micro" panels 
c     that occur when blending a flap to a foil.
c     if lchange is set on return the airfoil definition 
c     has been changed and resplining should be done.
c
c     the recommended value for stol is 0.05 (meaning 
c     segments less than 5% of the length of either adjoining 
c     segment are removed).  4/24/01 hhy
c
c===================================================================70
      subroutine scheck(x,y,n,stol,lchange,silent_mode)
      real*8 x(*), y(*)
      logical lchange
      logical silent_mode
c
      lchange = .false.
c--- check stol for sanity
      if(stol.gt.0.3) then
c      dp mod: added silent_mode option
       if (.not. silent_mode) then
         write(*,*) 'scheck:  bad value for small panels (stol > 0.3)'
       endif
       return
      endif
c
 10   do 20 i = 2, n-2
        im1 = i-1
        ip1 = i+1
        ip2 = i+2
c
        dxm1 = x(i) - x(i-1)
        dym1 = y(i) - y(i-1)
        dsm1 = sqrt(dxm1*dxm1 + dym1*dym1)
c
        dxp1 = x(i+1) - x(i)
        dyp1 = y(i+1) - y(i)
        dsp1 = sqrt(dxp1*dxp1 + dyp1*dyp1)
c
        dxp2 = x(i+2) - x(i+1)
        dyp2 = y(i+2) - y(i+1)
        dsp2 = sqrt(dxp2*dxp2 + dyp2*dyp2)
c
c------- don't mess with doubled points (slope breaks)
        if(dsp1.eq.0.0) go to 20
c
        if(dsp1.lt.stol*dsm1 .or. dsp1.lt.stol*dsp2) then
c------- replace node i with average of i and i+1
         x(i) = 0.5*(x(i)+x(i+1))
         y(i) = 0.5*(y(i)+y(i+1))
c------- remove node i+1
         do l = i+1, n
           x(l) = x(l+1)
           y(l) = y(l+1)
         end do         
         n = n - 1
         lchange = .true.
c        dp mod: added silent_mode option
         if (.not. silent_mode) then
           write(*,*) 'scheck segment removed at ',i
         endif
         go to 10
        endif
c
 20   continue
c
      return
      end ! scheck

c===================================================================70
c
c copies buffer airfoil to current airfoil
c
c===================================================================70
      subroutine abcopy(lconf)

      use xfoil_inc

      logical lconf
c
c     dp mod: only error for too many points
c      if(nb.le.1) then
c       write(*,*) 'abcopy: buffer airfoil not available.'
c       return
c      elseif(nb.gt.iqx-5) then
      if(nb.gt.iqx-5) then
       write(*,*) 'maximum number of panel nodes  : ',iqx-5
       write(*,*) 'number of buffer airfoil points: ',nb
       write(*,*) 'current airfoil cannot be set.'
c       write(*,*) 'try executing pane at top level instead.'
       write(*,*) 'please increase iqx in xfoil_inc.f90 and '//
     &            ' recompile or decrease npan in your input file.'
c       return
       stop
      endif
      if(n.ne.nb) lblini = .false.
c
      n = nb
      do 101 i=1, n
        x(i) = xb(i)
        y(i) = yb(i)
  101 continue
c      dp mod: not needed
c      lgsame = .true.
c
c      dp mod: flap hinge moment not computed
c      if(lbflap) then
c       xof = xbf
c       yof = ybf
c       lflap = .true.
c      endif
c
c---- strip out doubled points
      i = 1
 102  continue
      i = i+1
      if(x(i-1).eq.x(i) .and. y(i-1).eq.y(i)) then
        do 104 j=i, n-1
          x(j) = x(j+1)
          y(j) = y(j+1)
 104    continue
        n = n-1
      endif
      if(i.lt.n) go to 102
c
      call scalc(x,y,s,n)
      call segspl(x,xp,s,n)
      call segspl(y,yp,s,n)

      call ncalc(x,y,s,n,nx,ny)

      call lefind(sle,x,xp,y,yp,s,n,silent_mode)
      xle = seval(sle,x,xp,s,n)
      yle = seval(sle,y,yp,s,n)
      xte = 0.5*(x(1)+x(n))
      yte = 0.5*(y(1)+y(n))
      chord  = sqrt( (xte-xle)**2 + (yte-yle)**2 )

      call tecalc
      call apcalc
c
c     dp mod: comment out unused flags
      lgamu = .false.
c      lqinu = .false.
      lwake = .false.
      lqaij = .false.
      ladij = .false.
      lwdij = .false.
      lipan = .false.
      lvconv = .false.
c      lscini = .false.
ccc      lblini = .false.
c
c     dp mod: added silent_mode option
      if(lconf .and. (.not. silent_mode)) write(*,1200) n
 1200 format(/' current airfoil nodes set from buffer airfoil nodes (',
     &        i4,' )')
c

c     jx mod: added thickness and camber calculations here
c             to be able to retrieve geo data when current is set 
      call tccalc(x,xp,y,yp,s,n,silent_mode,
     &            thickb,xthickb,thickm,xthickm,cambr,xcambr)
c
c     jx mod: added panel corner angle calculations here
      call cang(x,y,n,0,imax,amax)

      return
      end ! abcopy

c===================================================================70
c
c  copies current airfoil to buffer airfoil
c
c===================================================================70
      subroutine gset

      use xfoil_inc

      nb = n
      do i=1, nb
        xb(i) = x(i)
        yb(i) = y(i)
      enddo

      call scalc(xb,yb,sb,nb)
      call segspl(xb,xbp,sb,nb)
      call segspl(yb,ybp,sb,nb)

      return
      end ! gset

c===================================================================70
c
c     modifies buffer airfoil for a deflected flap.
c     points may be added/subtracted in the flap
c     break vicinity to clean things up.
c
c===================================================================70
      subroutine flap(xbf,ybf,y_flap_spec,ddef)

      use xfoil_inc

      logical lchange
      real*8 :: xbf, ybf, ddef
      integer y_flap_spec
c
      logical insid
      logical inside
      logical lt1new,lt2new,lb1new,lb2new
c
c      dp mod: below is used for plotting
c      sht = ch * max(xsf,ysf)
c
c      dp mod: xbf and ybf changed to separate inputs
c      if(ninput.ge.2) then
c       xbf = rinput(1)
c       ybf = rinput(2)
c      else
c       xbf = -999.0
c       ybf = -999.0
c      endif
c
c     dp mod: set current airfoil to buffer airfoil if available
      if (n /= 0) then
        call gset
      endif
 
c     dp mod: added silent_mode option
      call getxyf(xb,xbp,yb,ybp,sb,nb, tops,bots,xbf,ybf,silent_mode,
     &            y_flap_spec)
      insid = inside(xb,yb,nb,xbf,ybf)
c
c     dp mod: added silent_mode option
      if (.not. silent_mode) then
        write(*,1050) xbf, ybf
      endif
 1050 format(/' flap hinge: x,y =', 2f9.5 )
c
c     dp mod: ddef is specified
c      if(ninput.ge.3) then
c       ddef = rinput(3)
c      else
c       ddef = 0.0
c       call askr('enter flap deflection in degrees (+ down)^',ddef)
c      endif
      rdef = ddef*pi/180.0
      if(rdef .eq. 0.0) return
c
c
      if(insid) then
        atop = max( 0.0 , -rdef )
        abot = max( 0.0 ,  rdef )
      else
        chx = deval(bots,xb,xbp,sb,nb) - deval(tops,xb,xbp,sb,nb)
        chy = deval(bots,yb,ybp,sb,nb) - deval(tops,yb,ybp,sb,nb)
        fvx = seval(bots,xb,xbp,sb,nb) + seval(tops,xb,xbp,sb,nb)
        fvy = seval(bots,yb,ybp,sb,nb) + seval(tops,yb,ybp,sb,nb)
        crsp = chx*(ybf-0.5*fvy) - chy*(xbf-0.5*fvx)
        if(crsp .gt. 0.0) then
c-------- flap hinge is above airfoil
          atop = max( 0.0 ,  rdef )
          abot = max( 0.0 ,  rdef )
        else
c-------- flap hinge is below airfoil
          atop = max( 0.0 , -rdef )
          abot = max( 0.0 , -rdef )
        endif
      endif
c
c---- find upper and lower surface break arc length values...
c     dp mod: added option for silent_mode
      call sss(tops,st1,st2,atop,xbf,ybf,xb,xbp,yb,ybp,sb,nb,1,
     &         silent_mode)
      call sss(bots,sb1,sb2,abot,xbf,ybf,xb,xbp,yb,ybp,sb,nb,2,
     &         silent_mode)
c
c---- ... and x,y coordinates
      xt1 = seval(st1,xb,xbp,sb,nb)
      yt1 = seval(st1,yb,ybp,sb,nb)
      xt2 = seval(st2,xb,xbp,sb,nb)
      yt2 = seval(st2,yb,ybp,sb,nb)
      xb1 = seval(sb1,xb,xbp,sb,nb)
      yb1 = seval(sb1,yb,ybp,sb,nb)
      xb2 = seval(sb2,xb,xbp,sb,nb)
      yb2 = seval(sb2,yb,ybp,sb,nb)
c
c
c     dp mod: added option for silent_mode
      if (.not. silent_mode) then
        write(*,1100) xt1, yt1, xt2, yt2,
     &                xb1, yb1, xb2, yb2
      endif
 1100 format(/' top breaks: x,y =  ', 2f9.5, 4x, 2f9.5
     &       /' bot breaks: x,y =  ', 2f9.5, 4x, 2f9.5)
c
c---- find points adjacent to breaks
      do 5 i=1, nb-1
        if(sb(i).le.st1 .and. sb(i+1).gt.st1) it1 = i+1
        if(sb(i).lt.st2 .and. sb(i+1).ge.st2) it2 = i
        if(sb(i).le.sb1 .and. sb(i+1).gt.sb1) ib1 = i
        if(sb(i).lt.sb2 .and. sb(i+1).ge.sb2) ib2 = i+1
    5 continue
c
      dsavg = (sb(nb)-sb(1))/float(nb-1)
c
c---- smallest fraction of s increments i+1 and i+2 away from break point
      sfrac = 0.33333
c
      if(atop .ne. 0.0) then
        st1p = st1 + sfrac*(sb(it1  )-st1)
        st1q = st1 + sfrac*(sb(it1+1)-st1)
        if(sb(it1) .lt. st1q) then
c-------- simply move adjacent point to ideal sfrac location
          xt1new = seval(st1q,xb,xbp,sb,nb)
          yt1new = seval(st1q,yb,ybp,sb,nb)
          lt1new = .false.
        else
c-------- make new point at sfrac location
          xt1new = seval(st1p,xb,xbp,sb,nb)
          yt1new = seval(st1p,yb,ybp,sb,nb)
          lt1new = .true.
        endif
c
        st2p = st2 + sfrac*(sb(it2 )-st2)
        it2q = max(it2-1,1)
        st2q = st2 + sfrac*(sb(it2q)-st2)
        if(sb(it2) .gt. st2q) then
c-------- simply move adjacent point
          xt2new = seval(st2q,xb,xbp,sb,nb)
          yt2new = seval(st2q,yb,ybp,sb,nb)
          lt2new = .false.
        else
c-------- make new point
          xt2new = seval(st2p,xb,xbp,sb,nb)
          yt2new = seval(st2p,yb,ybp,sb,nb)
          lt2new = .true.
        endif
      endif
c
      if(abot .ne. 0.0) then
        sb1p = sb1 + sfrac*(sb(ib1  )-sb1)
        sb1q = sb1 + sfrac*(sb(ib1-1)-sb1)
        if(sb(ib1) .gt. sb1q) then
c-------- simply move adjacent point
          xb1new = seval(sb1q,xb,xbp,sb,nb)
          yb1new = seval(sb1q,yb,ybp,sb,nb)
          lb1new = .false.
        else
c-------- make new point
          xb1new = seval(sb1p,xb,xbp,sb,nb)
          yb1new = seval(sb1p,yb,ybp,sb,nb)
          lb1new = .true.
        endif
c
        sb2p = sb2 + sfrac*(sb(ib2 )-sb2)
        ib2q = min(ib2+1,nb)
        sb2q = sb2 + sfrac*(sb(ib2q)-sb2)
        if(sb(ib2) .lt. sb2q) then
c-------- simply move adjacent point
          xb2new = seval(sb2q,xb,xbp,sb,nb)
          yb2new = seval(sb2q,yb,ybp,sb,nb)
          lb2new = .false.
        else
c-------- make new point
          xb2new = seval(sb2p,xb,xbp,sb,nb)
          yb2new = seval(sb2p,yb,ybp,sb,nb)
          lb2new = .true.
        endif
      endif
c
cc      dstop = abs(sb(it2)-sb(it1))
cc      dsbot = abs(sb(ib2)-sb(ib1))
c
      sind = sin(rdef)
      cosd = cos(rdef)
c
c---- rotate flap points about the hinge point (xbf,ybf)
      do 10 i=1, nb
        if(i.ge.it1 .and. i.le.ib1) go to 10
c
        xbar = xb(i) - xbf
        ybar = yb(i) - ybf
c
        xb(i) = xbf  +  xbar*cosd  +  ybar*sind
        yb(i) = ybf  -  xbar*sind  +  ybar*cosd
   10 continue
c
      idif = it1-it2-1
      if(idif.gt.0) then
c----- delete points on upper airfoil surface which "disappeared".
       nb  = nb -idif
       it1 = it1-idif
       ib1 = ib1-idif
       ib2 = ib2-idif
       do 21 i=it2+1, nb
         sb(i) = sb(i+idif)
         xb(i) = xb(i+idif)
         yb(i) = yb(i+idif)
   21  continue
      endif
c
      idif = ib2-ib1-1
      if(idif.gt.0) then
c----- delete points on lower airfoil surface which "disappeared".
       nb  = nb -idif
       ib2 = ib2-idif
       do 22 i=ib1+1, nb
         sb(i) = sb(i+idif)
         xb(i) = xb(i+idif)
         yb(i) = yb(i+idif)
   22  continue
      endif
c
c
      if(atop .eq. 0.0) then
c
c------ arc length of newly created surface on top of airfoil
        dsnew = abs(rdef)*sqrt((xt1-xbf)**2 + (yt1-ybf)**2)
c
c------ number of points to be added to define newly created surface
        npadd = int(1.5*dsnew/dsavg + 1.0)
ccc     npadd = int(1.5*dsnew/dstop + 1.0)
c
c------ skip everything if no points are to be added
        if(npadd.eq.0) go to 35
c
c------ increase coordinate array length to make room for the new point(s)
        nb  = nb +npadd
        it1 = it1+npadd
        ib1 = ib1+npadd
        ib2 = ib2+npadd
        do 30 i=nb, it1, -1
          xb(i) = xb(i-npadd)
          yb(i) = yb(i-npadd)
   30   continue
c
c------ add new points along the new surface circular arc segment
        dang = rdef / float(npadd)
        xbar = xt1 - xbf
        ybar = yt1 - ybf
        do 31 ip=1, npadd
          ang = dang*(float(ip) - 0.5)
          ca = cos(ang)
          sa = sin(ang)
c
          xb(it1-ip) = xbf  +  xbar*ca + ybar*sa
          yb(it1-ip) = ybf  -  xbar*sa + ybar*ca
   31   continue
c
      else
c
c------ set point in the corner and possibly two adjacent points
        npadd = 1
        if(lt2new) npadd = npadd+1
        if(lt1new) npadd = npadd+1
c
        nb  = nb +npadd
        it1 = it1+npadd
        ib1 = ib1+npadd
        ib2 = ib2+npadd
        do 33 i=nb, it1, -1
          xb(i) = xb(i-npadd)
          yb(i) = yb(i-npadd)
   33   continue
c
        if(lt1new) then
         xb(it1-1) = xt1new
         yb(it1-1) = yt1new
         xb(it1-2) = xt1
         yb(it1-2) = yt1
        else
         xb(it1  ) = xt1new
         yb(it1  ) = yt1new
         xb(it1-1) = xt1
         yb(it1-1) = yt1
        endif
c
        xbar = xt2new - xbf
        ybar = yt2new - ybf
        if(lt2new) then
          xb(it2+1) = xbf  +  xbar*cosd + ybar*sind
          yb(it2+1) = ybf  -  xbar*sind + ybar*cosd
        else
          xb(it2  ) = xbf  +  xbar*cosd + ybar*sind
          yb(it2  ) = ybf  -  xbar*sind + ybar*cosd
        endif
c
      endif
   35 continue
c
c
      if(abot .eq. 0.0) then
c
c------ arc length of newly created surface on top of airfoil
        dsnew = abs(rdef)*sqrt((xb1-xbf)**2 + (yb1-ybf)**2)
c
c------ number of points to be added to define newly created surface
        npadd = int(1.5*dsnew/dsavg + 1.0)
ccc     npadd = int(1.5*dsnew/dsbot + 1.0)
c
c------ skip everything if no points are to be added
        if(npadd.eq.0) go to 45
c
c------ increase coordinate array length to make room for the new point(s)
        nb  = nb +npadd
        ib2 = ib2+npadd
        do 40 i=nb, ib2, -1
          xb(i) = xb(i-npadd)
          yb(i) = yb(i-npadd)
   40   continue
c
c------ add new points along the new surface circular arc segment
        dang = rdef / float(npadd)
        xbar = xb1 - xbf
        ybar = yb1 - ybf
        do 41 ip=1, npadd
          ang = dang*(float(ip) - 0.5)
          ca = cos(ang)
          sa = sin(ang)
c
          xb(ib1+ip) = xbf  +  xbar*ca + ybar*sa
          yb(ib1+ip) = ybf  -  xbar*sa + ybar*ca
   41   continue
c
      else

c------ set point in the corner and possibly two adjacent points
        npadd = 1
        if(lb2new) npadd = npadd+1
        if(lb1new) npadd = npadd+1
c
        nb  = nb +npadd
        ib2 = ib2+npadd
        do 43 i=nb, ib2, -1
          xb(i) = xb(i-npadd)
          yb(i) = yb(i-npadd)
   43   continue
c
        if(lb1new) then
         xb(ib1+1) = xb1new
         yb(ib1+1) = yb1new
         xb(ib1+2) = xb1
         yb(ib1+2) = yb1
        else
         xb(ib1  ) = xb1new
         yb(ib1  ) = yb1new
         xb(ib1+1) = xb1
         yb(ib1+1) = yb1
        endif
c
        xbar = xb2new - xbf
        ybar = yb2new - ybf
        if(lb2new) then
          xb(ib2-1) = xbf  +  xbar*cosd + ybar*sind
          yb(ib2-1) = ybf  -  xbar*sind + ybar*cosd
        else
          xb(ib2  ) = xbf  +  xbar*cosd + ybar*sind
          yb(ib2  ) = ybf  -  xbar*sind + ybar*cosd
        endif
c
      endif
   45 continue
c
c      dp mod: not needed
c      lgsame = .false.
c
c
c---- check new geometry for splinter segments 
      stol = 0.2
c     dp mod: added silent_mode option
      call scheck(xb,yb,nb,stol,lchange,silent_mode)
c
c---- spline new geometry
      call scalc(xb,yb,sb,nb)
      call segspl(xb,xbp,sb,nb)
      call segspl(yb,ybp,sb,nb)

c     dp mod: call abcopy here to set buffer -> current airfoil
      call abcopy(.true.)
c
c      dp mod: skip all the stuff below (not needed)
c      call geopar(xb,xbp,yb,ybp,sb,nb,w1,
c     &            sble,chordb,areab,radble,angbte,
c     &            ei11ba,ei22ba,apx1ba,apx2ba,
c     &            ei11bt,ei22bt,apx1bt,apx2bt,
c     &            thickb,cambrb )
cc
c      lbflap = .true.
cc
c      if(lgsym) then
c       write(*,*)
c       write(*,*) 'disabling symmetry enforcement'
c       lgsym = .false.
c      endif
cc
cc
c      if(.not.lplot) then
c       call pltini
c      endif
cc
cc---- save current color and set new color
c      call getcolor(icol0)
cc
c      call newcolorname('green')
c      call plot((xbf-xoff)*xsf,(ybf-yoff)*ysf,3)
c      call plot((xt1-xoff)*xsf,(yt1-yoff)*ysf,2)
c      call plot((xbf-xoff)*xsf,(ybf-yoff)*ysf,3)
c      call plot((xb1-xoff)*xsf,(yb1-yoff)*ysf,2)
cc
c      if(atop .eq. 0.0) then
c        xbar = xt1 - xbf
c        ybar = yt1 - ybf
c        xt1c = xbf  +  xbar*cosd + ybar*sind
c        yt1c = ybf  -  xbar*sind + ybar*cosd
c        call plot((xbf -xoff)*xsf,(ybf -yoff)*ysf,3)
c        call plot((xt1c-xoff)*xsf,(yt1c-yoff)*ysf,2)
c      endif
cc
c      if(abot .eq. 0.0) then
c        xbar = xb1 - xbf
c        ybar = yb1 - ybf
c        xb1c = xbf  +  xbar*cosd + ybar*sind
c        yb1c = ybf  -  xbar*sind + ybar*cosd
c        call plot((xbf -xoff)*xsf,(ybf -yoff)*ysf,3)
c        call plot((xb1c-xoff)*xsf,(yb1c-yoff)*ysf,2)
c      endif
cc
c      call newcolorname('red')
c      call plsymb((xbf-xoff)*xsf,(ybf-yoff)*ysf,0.5*sht,1,0.0,0)
cc
c      call pltair(xb,xbp,yb,ybp,sb,nb, xoff,xsf,yoff,ysf,'magenta')
c      call plnewp('magenta')
cc
c      lgeopl = .false.
cc
c      call newcolor(icol0)
      return
      end ! flap


!------------------------------------------------------------------------------
!
! jx-mod xfoil additional functions which were not implemented up to now
!              in xoptfoil
!
!------------------------------------------------------------------------------

c===================================================
c     changes buffer airfoil thickness and camber
c===================================================
      subroutine thkcam(tfac,cfac)

      use xfoil_inc
c      include 'xfoil.inc'
c
      integer    :: ile

      call lefind(sble,xb,xbp,yb,ybp,sb,nb, silent_mode)
c
c---this fails miserably with sharp le foils, tsk,tsk,tsk hhy 4/24/01
c---- set baseline vector normal to surface at le point
c      dxc = -deval(sble,yb,ybp,sb,nb)
c      dyc =  deval(sble,xb,xbp,sb,nb)
c      dsc = sqrt(dxc**2 + dyc**2)
c      dxc = dxc/dsc
c      dyc = dyc/dsc
c
c---rational alternative 4/24/01 hhy

c---- jx-mod 
c     ensure, when le is at 0,0 (default xoptfoil-jx), it will be there.
c     (thkcam tries to find a "better" one)  
      ile = 0
      do i=2, (nb-1)
        if (xb(i) == 0.0 .and. yb(i) .eq. 0.0) then 
          ile = i
          exit 
        end if 
      enddo

      if (ile == 0) then
        xle = seval(sble,xb,xbp,sb,nb)
        yle = seval(sble,yb,ybp,sb,nb)
      else
        xle = 0.0
        yle = 0.0
      endif
c      original 
c      xle = seval(sble,xb,xbp,sb,nb)
c      yle = seval(sble,yb,ybp,sb,nb)
c-- end jx-mod

      xte = 0.5*(xb(1)+xb(nb))
      yte = 0.5*(yb(1)+yb(nb))
      chord = sqrt((xte-xle)**2 + (yte-yle)**2)
c---- set unit chord-line vector
      dxc = (xte-xle) / chord
      dyc = (yte-yle) / chord
c
c---- go over each point, changing the y-thickness appropriately
      do i=1, nb
c------ coordinates of point on the opposite side with the same x value
c--- jx-mod do not change le (0,0)  coordinates 
        if (i /= ile) then
          call sopps(sbopp, sb(i),xb,xbp,yb,ybp,sb,nb,sble, silent_mode)
          xbopp = seval(sbopp,xb,xbp,sb,nb)
          ybopp = seval(sbopp,yb,ybp,sb,nb)
        else
          xbopp = 0.0
          ybopp = 0.0
        end if
c  
c------ set new y coordinate by changing camber & thickness appropriately
        xcavg =        ( 0.5*(xb(i)+xbopp)*dxc + 0.5*(yb(i)+ybopp)*dyc )
        ycavg = cfac * ( 0.5*(yb(i)+ybopp)*dxc - 0.5*(xb(i)+xbopp)*dyc )

        xcdel =        ( 0.5*(xb(i)-xbopp)*dxc + 0.5*(yb(i)-ybopp)*dyc )
        ycdel = tfac * ( 0.5*(yb(i)-ybopp)*dxc - 0.5*(xb(i)-xbopp)*dyc )
c
        w1(i) = (xcavg+xcdel)*dxc - (ycavg+ycdel)*dyc
        w2(i) = (ycavg+ycdel)*dxc + (xcavg+xcdel)*dyc
      enddo
c
c--- jx-mod do not change le (0,0) and te coordinates 
      do i=1, nb
        if (i /= ile) then
          xb(i) = w1(i)
          yb(i) = w2(i)
        end if 
      enddo
c---  final check ...
      if ((ile > 0) .and. yb(ile) /= 0.0) then
        write (*,*) "error: thkcam changed le from 0,0"
      end if

c--- jx-mod not needed
c      lgsame = .false.
c
      call scalc(xb,yb,sb,nb)
      call segspl(xb,xbp,sb,nb)
      call segspl(yb,ybp,sb,nb)
c
c      call geopar(xb,xbp,yb,ybp,sb,nb,w1,
c     &            sble,chordb,areab,radble,angbte,
c     &            ei11ba,ei22ba,apx1ba,apx2ba,
c     &            ei11bt,ei22bt,apx1bt,apx2bt,
c     &            thickb,cambrb )
c
      return
      end ! thkcam


c======================================================
c     changes buffer airfoil 
c     thickness and/or camber highpoint
c======================================================

c     subroutine hipnt(rinput,ninput)
      subroutine hipnt(chpnt, thpnt)

      use xfoil_inc
c      include 'xfoil.inc'

c     dimension rinput(*)

      real*8 xfn(5), yfn(5), yfnp(5), sfn(5)

c---  jx-mod debug
      real*8 ybsave(nb)
      integer  :: ile
      ybsave  = yb (1:nb)
c
c---  jx-mod init global 
      pi = 4.0*atan(1.0)
      hopi = 0.50/pi
      qopi = 0.25/pi
      dtor = pi/180.0
c
c--- check chordline direction (should be unrotated for camber routines)
c    to function correctly

c---- jx-mod 
c     ensure, when le is at 0,0 (default xoptfoil-jx), fix it there.
c     (hipnt tries to find a "better" one and rotates airfoil again)  
      ile = 0
      do i=2, (nb-1)
        if (xb(i) == 0.0 .and. yb(i) .eq. 0.0) then 
          ile = i
          exit              
        end if 
      enddo

c jx-mod le must be calculated for the rotation test
      call lefind(sble,xb,xbp,yb,ybp,sb,nb, silent_mode)

      xle = seval(sble,xb,xbp,sb,nb)
      yle = seval(sble,yb,ybp,sb,nb)
      xte = 0.5*(xb(1)+xb(nb))
      yte = 0.5*(yb(1)+yb(nb))
      arot = atan2(yle-yte,xte-xle) / dtor
      if(abs(arot).gt.1.0) then
        write(*,*) ' '
        write(*,*) 'warning: high does not work well on rotated foils'
        write(*,*) 'current chordline angle: ',arot
        write(*,*) 'proceeding anyway...'
      endif
c
c
c---- find leftmost point location 

c---- jx-mod 
c     ensure, when le is at 0,0 (default xoptfoil-jx), fix it there
c          hipnt would try to find a better le and rotate the airfoil
      call xlfind(sbl,xb,xbp,yb,ybp,sb,nb)
      if (ile == 0) then 
        xbl = seval(sbl,xb,xbp,sb,nb)
        ybl = seval(sbl,yb,ybp,sb,nb)
      else
        xbl = 0.0
        ybl = 0.0
      end if 
c
 10   continue
c
c---- find the current buffer airfoil camber and thickness
      call getcam(xcm,ycm,ncm,xtk,ytk,ntk,
     &            xb,xbp,yb,ybp,sb,nb )
c
c---- find the max thickness and camber
      call getmax(xcm,ycm,ycmp,ncm,cxmax,cymax)
      call getmax(xtk,ytk,ytkp,ntk,txmax,tymax)
c
c
c---- make a picture and get some input specs for mods
cc      iplt = 0
cc      call plotc
c      write(*,1010) 2.0*tymax,txmax, cymax,cxmax
c 1010 format(/' max thickness = ',f8.4,'  at x = ',f7.3,
c     &       /' max camber    = ',f8.4,'  at x = ',f7.3/)
c
c      if    (ninput .ge. 2) then
c        thpnt = rinput(1)
c        chpnt = rinput(2)
c      elseif(ninput .ge. 1) then
c        thpnt = rinput(1)
c        if(lgsym) then
c         write(*,*) 'symmetry enforced:  maintaining zero camber.'
c        else
c         chpnt = 0.0
c         call askr('enter new camber    highpoint x: ^',chpnt)
c        endif
c      else
c        thpnt = 0.0
c        call askr('enter new thickness highpoint x: ^',thpnt)
c        if(lgsym) then
c         write(*,*) 'symmetry enforced:  maintaining zero camber.'
c        else
c         chpnt = 0.0
c         call askr('enter new camber    highpoint x: ^',chpnt)
c        endif
c      endif
c
c      if (thpnt.le.0.0) thpnt = txmax
c      if (chpnt.le.0.0) chpnt = cxmax
c
c--- a simple cubic mapping function is used to map x/c to move highpoints
c
c    the assumption is that a smooth function (cubic, given by the old and 
c    new highpoint locations) maps the range 0-1 for x/c
c    into the range 0-1 for altered x/c distribution for the same y/c
c    thickness or camber (ie. slide the points smoothly along the x axis)
c
c--- shift thickness highpoint
      if (thpnt .gt. 0.0) then
       xfn(1) = xtk(1)
       xfn(2) = txmax
       xfn(3) = xtk(ntk)
       yfn(1) = xtk(1)
       yfn(2) = thpnt
       yfn(3) = xtk(ntk)
       call splina(yfn,yfnp,xfn,3)
       do i = 1, ntk
         xtk(i) = seval(xtk(i),yfn,yfnp,xfn,3)
       enddo
      endif
c
c--- shift camber highpoint
      if (chpnt .gt. 0.0) then
       xfn(1) = xcm(1)
       xfn(2) = cxmax
       xfn(3) = xcm(ncm)
       yfn(1) = xcm(1)
       yfn(2) = chpnt
       yfn(3) = xcm(ncm)
       call splina(yfn,yfnp,xfn,3)
       do i = 1, ncm
         xcm(i) = seval(xcm(i),yfn,yfnp,xfn,3)
       enddo
      endif
c
cc      iplt = 1
cc      call plotc
c
c      call askl('is this acceptable? ^',ok)
c      if(.not.ok) go to 10
c
c---- make new airfoil from thickness and camber
c     new airfoil points are spaced to match the original
c--- hhy 4/24/01 got rid of splining vs x,y vs s (buggy), now spline y(x)
      call segspl(ytk,ytkp,xtk,ntk)
      call segspl(ycm,ycmp,xcm,ncm)
c
c
c---- for each orig. airfoil point setup new yb from camber and thickness

      do 40 i=1, nb
        if (i /= ile) then

c
c------ spline camber and thickness at original xb points
          ycc = seval(xb(i),ycm,ycmp,xcm,ncm)
          ytt = seval(xb(i),ytk,ytkp,xtk,ntk)
c
c------ set new y coordinate from new camber & thickness
          if (sb(i) .le. sbl) then
            yb(i) = ycc + ytt
           else
            yb(i) = ycc - ytt
          endif
c---- add y-offset for original leftmost (le) point to camber
          yb(i) = yb(i) + ybl
      end if
   40 continue

c---  jx-mod double check  
      if ((ile > 0) .and. yb(ile) /= 0.0) then
        write (*,*) "error: hipnt changed le from 0,0"
      end if
c      
c     jx mod: not needed
c     lgsame = .false.
c
      call scalc(xb,yb,sb,nb)
      call segspl(xb,xbp,sb,nb)
      call segspl(yb,ybp,sb,nb)
c
c      call geopar(xb,xbp,yb,ybp,sb,nb,w1,
c     &            sble,chordb,areab,radble,angbte,
c     &            ei11ba,ei22ba,apx1ba,apx2ba,
c     &            ei11bt,ei22bt,apx1bt,apx2bt,
c     &            thickb,cambrb )
c
      return
      end ! hipnt




c======================================================
c     finds camber and thickness 
c     distribution for input airfoil 
c======================================================
      subroutine getcam (xcm,ycm,ncm,xtk,ytk,ntk,
     &                   x,xp,y,yp,s,n )

      real*8 xcm(*), ycm(*)
      real*8 xtk(*), ytk(*)
      real*8 x(*),xp(*),y(*),yp(*),s(*)
c
      call xlfind(sl,x,xp,y,yp,s,n)
      xl = seval(sl,x,xp,s,n)
      yl = seval(sl,y,yp,s,n)
c
c---- go over each point, finding opposite points, getting camber and thickness
      do 10 i=1, n
c------ coordinates of point on the opposite side with the same x value
        call sopps(sopp, s(i), x,xp,y,yp,s,n,sl, .true.)
        xopp = seval(sopp,x,xp,s,n)
        yopp = seval(sopp,y,yp,s,n)
c
c------ get camber and thickness
        xcm(i) = 0.5*(x(i)+xopp)
        ycm(i) = 0.5*(y(i)+yopp)
        xtk(i) = 0.5*(x(i)+xopp)
        ytk(i) = 0.5*(y(i)-yopp)
        ytk(i) = abs(ytk(i))
c        if (xopp.gt.0.9) then
c         write(*,*) 'cm i,x,y ',i,xcm(i),ycm(i)
c         write(*,*) 'tk i,x,y ',i,xtk(i),ytk(i)
c        endif
   10 continue
c
c---- tolerance for nominally identical points
      tol = 1.0e-5 * (s(n)-s(1))
ccc      tol = 1.0e-3 * (s(n)-s(1))    ! bad bug -- was losing x=1.0 point
c
c---- sort the camber points
      ncm = n+1
      xcm(n+1) = xl
      ycm(n+1) = yl
      call sortol(tol,ncm,xcm,ycm)
c
c--- reorigin camber from le so camberlines start at y=0  4/24/01 hhy 
c    policy now to generate camber independent of y-offsets 
      yof = ycm(1)
      do i = 1, ncm
        ycm(i) = ycm(i) - yof
      end do
c
c---- sort the thickness points
      ntk = n+1
      xtk(n+1) = xl
      ytk(n+1) = 0.0
      call sortol(tol,ntk,xtk,ytk)
c
      return
      end ! getcam



c======================================================
c jx-mod - copied from xfoil sources 
c
c     set buffer airfoil trailing edge gap 
c     in: 
c           gapnew - new te gap            (in y-units) 
c           doc  - blending distance/c from le  (0...1)
c
c======================================================
c      subroutine tgap(rinput,ninput)
      subroutine tgap(gapnew,doc)

      use xfoil_inc

c      dimension rinput(*)
      logical lgsame

c
      call lefind(sble,xb,xbp,yb,ybp,sb,nb, silent_mode)
      xble = seval(sble,xb,xbp,sb,nb)
      yble = seval(sble,yb,ybp,sb,nb)
      xbte = 0.5*(xb(1)+xb(nb))
      ybte = 0.5*(yb(1)+yb(nb))
      chbsq = (xbte-xble)**2 + (ybte-yble)**2
c
      dxn = xb(1) - xb(nb)
      dyn = yb(1) - yb(nb)
      gap = sqrt(dxn**2 + dyn**2)
c
c---- components of unit vector parallel to te gap
      if(gap.gt.0.0) then
       dxu = dxn / gap
       dyu = dyn / gap
      else
       dxu = -.5*(ybp(nb) - ybp(1))
       dyu = 0.5*(xbp(nb) - xbp(1))
      endif
c
c      if    (ninput .ge. 2) then
c       gapnew = rinput(1)
c       doc    = rinput(2)
c      elseif(ninput .ge. 1) then
c       gapnew = rinput(1)
c       doc = 1.0
c       call askr('enter blending distance/c (0..1)^',doc)
c      else
c       write(*,1000) gap
c 1000  format(/' current gap =',f9.5)
c       gapnew = 0.0
c       call askr('enter new gap^',gapnew)
c       doc = 1.0
c       call askr('enter blending distance/c (0..1)^',doc)
c      endif
c
      doc = min( max( doc , 0.0 ) , 1.0 )
c
      dgap = gapnew - gap
c
c---- go over each point, changing the y-thickness appropriately
      do 30 i=1, nb
c
c------ chord-based x/c
        xoc = (  (xb(i)-xble)*(xbte-xble)
     &         + (yb(i)-yble)*(ybte-yble) ) / chbsq
c
c------ thickness factor tails off exponentially away from trailing edge
        if(doc .eq. 0.0) then
          tfac = 0.0
          if(i.eq.1 .or. i.eq.nb) tfac = 1.0
        else
          arg = min( (1.0-xoc)*(1.0/doc-1.0) , 15.0 )
          tfac = exp(-arg)
        endif
c
        if(sb(i).le.sble) then
c jx-mod - do not change x
c        xb(i) = xb(i) + 0.5*dgap*xoc*tfac*dxu
         yb(i) = yb(i) + 0.5*dgap*xoc*tfac*dyu
        else
c jx-mod - do not change 
c        xb(i) = xb(i) - 0.5*dgap*xoc*tfac*dxu
         yb(i) = yb(i) - 0.5*dgap*xoc*tfac*dyu
        endif
   30 continue
      lgsame = .false.
c
      call scalc(xb,yb,sb,nb)
      call segspl(xb,xbp,sb,nb)
      call segspl(yb,ybp,sb,nb)
c
c      call geopar(xb,xbp,yb,ybp,sb,nb,w1,
c     &            sble,chordb,areab,radble,angbte,
c     &            ei11ba,ei22ba,apx1ba,apx2ba,
c     &            ei11bt,ei22bt,apx1bt,apx2bt,
c     &            thickb,cambrb )
c
c      call pltair(xb,xbp,yb,ybp,sb,nb, xoff,xsf,yoff,ysf,'magenta')
c      call plnewp('magenta')
c
c      lgeopl = .false.
c
      return
      end ! tgap


c======================================================
c     changes buffer airfoil 
c     leading edge radius.
c     in: 
c           rfac - le scaling factor
c           doc  - blending distance/c from le
c     out: 
c           radius - new le radius 
c
c======================================================
c     subroutine lerad(rinput,ninput)
      subroutine lerad(rfac,doc, radius)

      use xfoil_inc
      real*8 radius
      logical lgsame

c      include 'xfoil.inc'
c      dimension rinput(*)
c
c      if    (ninput .ge. 2) then
c       rfac = rinput(1)
c       doc  = rinput(2)
c      elseif(ninput .ge. 1) then
c       rfac = rinput(1)
c       doc = 1.0
c       call askr('enter blending distance/c from le^',doc)
c      else
c       rfac = 1.0
c       call askr('enter approx. new/old le radius scaling ratio^',rfac)
c       doc = 1.0
c       call askr('enter blending distance/c from le^',doc)
c      endif
c
      doc = max( doc , 0.001 )
c
      call lerscl(xb,xbp,yb,ybp,sb,nb, doc,rfac, w1,w2)
c
      do 40 i=1, nb
c---- jx-mod do not change x-value at te 
        if (i > 1 .and. i < nb) then 
          xb(i) = w1(i)
        end if 
        yb(i) = w2(i)
   40 continue
      lgsame = .false.
c
c---- spline new coordinates
      call scalc(xb,yb,sb,nb)
      call segspl(xb,xbp,sb,nb)
      call segspl(yb,ybp,sb,nb)
c
c     call geopar(xb,xbp,yb,ybp,sb,nb,w1,
c     &            sble,chordb,areab,radble,angbte,
c     &            ei11ba,ei22ba,apx1ba,apx2ba,
c     &            ei11bt,ei22bt,apx1bt,apx2bt,
c     &            thickb,cambrb )
c
c---- find max curvature
      cvmax = 0.
      do 6 i=nb/4, (3*nb)/4
        cv = curv(sb(i),xb,xbp,yb,ybp,sb,nb)
        cvmax = max( abs(cv) , cvmax )
    6 continue
c
      radius = 1.0/cvmax
c
c     write(*,1000) radius
c 1000 format(/' new le radius = ',f7.5)
c
c      call pltair(xb,xbp,yb,ybp,sb,nb, xoff,xsf,yoff,ysf,'magenta')
c      call plnewp('magenta')
c
c      lgeopl = .false.
c
      return
      end ! lerad



c ------ low level ---------------------------------------------------------

      subroutine xlfind(sle,x,xp,y,yp,s,n)
      dimension x(*),xp(*),y(*),yp(*),s(*)
c------------------------------------------------------
c     locates leftmost (minimum x) point location sle
c
c     the defining condition is
c         
c      x' = 0     at  s = sle
c
c     i.e. the surface tangent is vertical
c------------------------------------------------------
c
      dslen = s(n) - s(1)
c
c---- convergence tolerance
      dseps = (s(n)-s(1)) * 1.0e-5
c
c---- get first guess for sle
      do 10 i=3, n-2
        dx = x(i+1) - x(i)
        if(dx .gt. 0.0) go to 11
   10 continue
c
   11 sle = s(i)
c
c---- check for sharp le case
      if(s(i) .eq. s(i-1)) then
ccc        write(*,*) 'sharp le found at ',i,sle
        return
      endif
c
c---- newton iteration to get exact sle value
      do 20 iter=1, 50
        dxds = deval(sle,x,xp,s,n)
        dxdd = d2val(sle,x,xp,s,n)
c
c------ drive dxds to zero
        res  = dxds
        ress = dxdd
c
c------ newton delta for sle 
        dsle = -res/ress
c
        dsle = max( dsle , -0.01*abs(dslen) )
        dsle = min( dsle ,  0.01*abs(dslen) )
        sle = sle + dsle
        if(abs(dsle) .lt. dseps) return
   20 continue
c jx-mod suppress warning - bad shaped foils can happen during optimization
c     write(*,*) 'xlfind:  left point not found.  continuing...'
      sle = s(i)
      return
      end ! xlfind


      subroutine sortol(tol,kk,s,w)
      dimension s(kk), w(kk)
      logical done
c
c---- sort arrays
      do ipass=1, 1234
        done = .true.
        do n=1, kk-1
          np = n+1
          if(s(np).lt.s(n)) then
           temp = s(np)
           s(np) = s(n)
           s(n) = temp
           temp = w(np)
           w(np) = w(n)
           w(n) = temp
           done = .false.
          endif
        end do
        if(done) go to 10
      end do
      write(*,*) 'sort failed'
c
c---- search for near-duplicate pairs and eliminate extra points
c---- modified 4/24/01 hhy to check list until all duplicates removed
c     this cures a bug for sharp le foils where there were 3 le points in
c     camber, thickness lists from getcam.
c
 10   kks = kk
      done = .true.
      do 20 k=1, kks
        if(k.ge.kk) go to 20
        dsq = (s(k)-s(k+1))**2 + (w(k)-w(k+1))**2
        if(dsq.ge.tol*tol) go to 20
c------- eliminate extra point pairs
ccc         write(*,*) 'extra on point ',k,kks
         kk = kk-1
         do kt=k+1, kk
           s(kt) = s(kt+1)
           w(kt) = w(kt+1)
         end do
         done = .false.
   20 continue
      if(.not.done) go to 10
c
      return
      end


c------------------------------------------------
c     calculates camber or thickness highpoint 
c     and x position
c------------------------------------------------
      subroutine getmax(x,y,yp,n,xmax,ymax)

      real*8 x(*), y(*), yp(*)
c
      xlen = x(n) - x(1)
      xtol = xlen * 1.0e-5
c
      call segspl(y,yp,x,n)
c
c---- get approx max point and rough interval size
      ymax0 = y(1)
      xmax0 = x(1)
      do 5 i = 2, n
        if (abs(y(i)).gt.abs(ymax0)) then
          ymax0 = y(i)
          xmax0 = 0.5*(x(i-1) + x(i))
          ddx = 0.5*abs(x(i+1) - x(i-1))
        endif
 5    continue
      xmax = xmax0
c
c---- do a newton loop to refine estimate
      do 10 iter=1, 10
        ymax  = seval(xmax,y,yp,x,n)
        res   = deval(xmax,y,yp,x,n)
        resp  = d2val(xmax,y,yp,x,n)
        if (abs(xlen*resp) .lt. 1.0e-6) go to 20
          dx = -res/resp
          dx = sign( min(0.5*ddx,abs(dx)) , dx)
          xmax = xmax + dx
          if(abs(dx) .lt. xtol) go to 20
   10 continue

c     jx-mod suppress error message in case of invalid geometry
c      write(*,*)
c     &  'getmax: newton iteration for max camber/thickness failed.'
c      ymax = ymax0
c      xmax = xmax0
c     jx-mod
      ymax = 0.0e0
      xmax = xlen / 2
c     write (*,'(a,f7.4,a,f7.4)') 'ymax= ',ymax, 'xmax= ',xmax
c
 20   return 
      end ! getmax


      subroutine splina(x,xs,s,n)
      implicit real (a-h,o-z)
      dimension x(n),xs(n),s(n)
      logical lend
c-------------------------------------------------------
c     calculates spline coefficients for x(s).          |
c     a simple averaging of adjacent segment slopes     |
c     is used to achieve non-oscillatory curve          |
c     end conditions are set by end segment slope       |
c     to evaluate the spline at some value of s,        |
c     use seval and/or deval.                           |
c                                                       |
c     s        independent variable array (input)       |
c     x        dependent variable array   (input)       |
c     xs       dx/ds array                (calculated)  |
c     n        number of points           (input)       |
c                                                       |
c-------------------------------------------------------
c     
      lend = .true.
      do 1 i=1, n-1
        ds = s(i+1)-s(i)
        if (ds.eq.0.) then
          xs(i) = xs1
          lend = .true.
         else
          dx = x(i+1)-x(i)
          xs2 = dx / ds
          if (lend) then
            xs(i) = xs2
            lend = .false.
           else
            xs(i) = 0.5*(xs1 + xs2)
          endif
        endif
        xs1 = xs2
    1 continue
      xs(n) = xs1
c
      return
      end ! splina



      subroutine lerscl(x,xp,y,yp,s,n, doc,rfac, xnew,ynew)
c---------------------------------------------------------
c     adjusts airfoil to scale le radius by factor rfac.
c     blending of new shape is done with decay length doc.
c---------------------------------------------------------
      dimension x(*),xp(*),y(*),yp(*),s(*)
      dimension xnew(*), ynew(*)
      logical :: silent_mode
      integer :: ile

c---- jx-mod 
c     ensure, when le is at 0,0 (default xoptfoil-jx), it will be there.
c     (thkcam tries to find a "better" one)  
      ile = 0
      do i=2, (n-1)
        if (x(i) == 0.0 .and. y(i) .eq. 0.0) then 
          ile = i
          exit 
        end if 
      enddo

      call lefind(sle,x,xp,y,yp,s,n, silent_mode)

      if (ile == 0) then
        xle = seval(sble,x,xp,s,n)
        yle = seval(sble,y,yp,s,n)
      else
        xle = 0.0
        yle = 0.0
      endif
      xte = 0.5*(x(1)+x(n))
      yte = 0.5*(y(1)+y(n))
      chord = sqrt((xte-xle)**2 + (yte-yle)**2)
c
c---- set unit chord-line vector
      dxc = (xte-xle) / chord
      dyc = (yte-yle) / chord
c
      srfac = sqrt(abs(rfac))
c
c---- go over each point, changing the y-thickness appropriately
      do 30 i=1, n
        xbar = (x(i)-xle)*dxc + (y(i)-yle)*dyc
        ybar = (y(i)-yle)*dxc - (x(i)-xle)*dyc
c
c------ set point on the opposite side with the same chord x value
        call sopps(sopp, s(i), x,xp,y,yp,s,n, sle, silent_mode)
        xopp = seval(sopp,x,xp,s,n)
        yopp = seval(sopp,y,yp,s,n)
c
        ybarop = (yopp-yle)*dxc - (xopp-xle)*dyc
c
c------ thickness factor tails off exponentially towards trailing edge
        xoc = xbar/chord
        arg = min( xoc/doc , 15.0 )
        tfac = 1.0 - (1.0-srfac)*exp(-arg)
c
c------ set new chord x,y coordinates by changing thickness locally
        ybarct = 0.5*(ybar+ybarop) + tfac*0.5*(ybar-ybarop)
c
c--- jx-mod do not change le (0,0) and te coordinates 
        if (i /= ile) then  
          xnew(i) = xle + xbar  *dxc - ybarct*dyc
          ynew(i) = yle + ybarct*dxc + xbar  *dyc
        else
          xnew(i) = 0.0
          ynew(i) = 0.0
        end if 
   30 continue
c
c---  final check ...
      if ((ile > 0) .and. ynew(ile) /= 0.0) then
        write (*,*) "error: lerscl changed le from 0,0"
      end if

      return
      end
