c  this file is part of xoptfoil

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
c---------------------------------------------------------------
c     atan2 function with branch cut checking.
c
c     increments position angle of point x,y from some previous
c     value thold due to a change in position, ensuring that the
c     position change does not cross the atan2 branch cut
c     (which is in the -x direction).  for example:
c
c       atanc( -1.0 , -1.0 , 0.75*pi )  returns  1.25*pi , whereas
c       atan2( -1.0 , -1.0 )            returns  -.75*pi .
c
c     typically, atanc is used to fill an array of angles:
c
c        theta(1) = atan2( y(1) , x(1) )
c        do i=2, n
c          theta(i) = atanc( y(i) , x(i) , theta(i-1) )
c        end do
c
c     this will prevent the angle array theta(i) from jumping by 
c     +/- 2 pi when the path x(i),y(i) crosses the negative x axis.
c
c     input:
c       x,y     point position coordinates
c       thold   position angle of nearby point
c
c     output:
c       atanc   position angle of x,y
c---------------------------------------------------------------
c===================================================================70
      function atanc(y,x,thold)
      implicit real (a-h,m,o-z)
      data  pi /3.1415926535897932384/
      data tpi /6.2831853071795864769/
c
c---- set new position angle, ignoring branch cut in atan2 function for now
      thnew = atan2( y , x )
      dthet = thnew - thold
c
c---- angle change cannot exceed +/- pi, so get rid of any multiples of 2 pi 
      dtcorr = dthet - tpi*int( (dthet + sign(pi,dthet))/tpi )
c
c---- set correct new angle
      atanc = thold + dtcorr
c
      return
      end ! atanc

c===================================================================70
c     *******************************************************
c     *                                                     *
c     *   solves general nxn system in nn unknowns          *
c     *    with arbitrary number (nrhs) of righthand sides. *
c     *   assumes system is invertible...                   *
c     *    ...if it isn't, a divide by zero will result.    *
c     *                                                     *
c     *   z is the coefficient matrix...                    *
c     *     ...destroyed during solution process.           *
c     *   r is the righthand side(s)...                     *
c     *     ...replaced by the solution vector(s).          *
c     *                                                     *
c     *                              mark drela  1984       *
c     *******************************************************
c===================================================================70
      subroutine gauss(nsiz,nn,z,r,nrhs)
c
      dimension z(nsiz,nsiz), r(nsiz,nrhs)
c
      do 1 np=1, nn-1
        np1 = np+1
c
c------ find max pivot index nx
        nx = np
        do 11 n=np1, nn
          if(abs(z(n,np))-abs(z(nx,np))) 11,11,111
  111      nx = n
   11   continue
c
        pivot = 1.0/z(nx,np)
c
c------ switch pivots
        z(nx,np) = z(np,np)
c
c------ switch rows & normalize pivot row
        do 12 l=np1, nn
          temp = z(nx,l)*pivot
          z(nx,l) = z(np,l)
          z(np,l) = temp
   12   continue
c
        do 13 l=1, nrhs
          temp = r(nx,l)*pivot
          r(nx,l) = r(np,l)
          r(np,l) = temp
   13   continue
c
c------ forward eliminate everything
        do 15 k=np1, nn
          ztmp = z(k,np)
c
c          if(ztmp.eq.0.0) go to 15
c
          do 151 l=np1, nn
            z(k,l) = z(k,l) - ztmp*z(np,l)
  151     continue
          do 152 l=1, nrhs
            r(k,l) = r(k,l) - ztmp*r(np,l)
  152     continue
   15   continue
c
    1 continue
c
c---- solve for last row
      do 2 l=1, nrhs
        r(nn,l) = r(nn,l)/z(nn,nn)
    2 continue
c
c---- back substitute everything
      do 3 np=nn-1, 1, -1
        np1 = np+1
        do 31 l=1, nrhs
          do 310 k=np1, nn
            r(np,l) = r(np,l) - z(np,k)*r(k,l)
  310     continue
   31   continue
    3 continue
c
      return
      end ! gauss
