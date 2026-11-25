c     ==================================================================
      subroutine rpt3_navsto(ixyz,icoor,maxm,meqn,mwaves,mbc,mx,
     &                  ql,qr,aux1,aux2,aux3,maux,imp,asdq,
     &                  bmasdq,bpasdq)
c     ==================================================================
c
c      Riemann solver in the transverse direction.
c      This is a dummy routine that returns zeros and is only intended
c      to illustrate the format of this routine.  See various example
c      directories for better examples.
c

      implicit double precision (a-h,o-z)
      dimension     ql(1-mbc:maxm+mbc, meqn)
      dimension     qr(1-mbc:maxm+mbc, meqn)
      dimension   asdq(1-mbc:maxm+mbc, meqn)
      dimension bmasdq(1-mbc:maxm+mbc, meqn)
      dimension bpasdq(1-mbc:maxm+mbc, meqn)
      dimension   aux1(1-mbc:maxm+mbc, maux, 3)
      dimension   aux2(1-mbc:maxm+mbc, maux, 3)
      dimension   aux3(1-mbc:maxm+mbc, maux, 3)


      do i = 1-mbc, mx+mbc
         do m = 1, meqn
            bmasdq(i,m) = 0.d0
            bpasdq(i,m) = 0.d0
         enddo
      enddo


c     Determine the two transverse directions according to clawuser
      y_like = mod(ixyz,3) + 1
      z_like = mod(ixyz+1,3) + 1
      
c     Select the transverse direction
      if (icoor .eq. 2) then
         iuvw = y_like
      else
         iuvw = z_like
      endif
      
c     Compute negative and positive transverse fluctuations.
      do i = 2-mbc, mx+mbc
        i1 = i-2+imp 
        do m = 1, meqn
           if (icoor .eq. 2) then
              bmasdq(i,m) = dmin1(aux2(i1, iuvw, 2),0.d0) * asdq(i,m)
              bpasdq(i,m) = dmax1(aux3(i1, iuvw, 2),0.d0) * asdq(i,m)
           else
              bmasdq(i,m) = dmin1(aux2(i1, iuvw, 2),0.d0) * asdq(i,m)
              bpasdq(i,m) = dmax1(aux2(i1, iuvw, 3),0.d0) * asdq(i,m)
           endif
        enddo
      enddo


      return
      end
