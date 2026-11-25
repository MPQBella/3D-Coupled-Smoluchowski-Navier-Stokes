c     ==================================================================
      subroutine rpn3_navsto(ixyz,maxm,meqn,mwaves,mbc,mx,ql,qr,
     &			auxl,auxr,maux,wave,s,amdq,apdq)
c     ==================================================================

c     Normal Riemann solver for the 3D fluid advection equations

      implicit double precision (a-h,o-z)
      dimension wave(1-mbc:maxm+mbc, meqn, mwaves)
      dimension    s(1-mbc:maxm+mbc, mwaves)
      dimension   ql(1-mbc:maxm+mbc, meqn)
      dimension   qr(1-mbc:maxm+mbc, meqn)
      dimension amdq(1-mbc:maxm+mbc, meqn)
      dimension apdq(1-mbc:maxm+mbc, meqn)
      dimension auxl(1-mbc:maxm+mbc, maux)
      dimension auxr(1-mbc:maxm+mbc, maux)

      amdq = 0d0 ; apdq = 0d0 ; s = 0d0

c     Compute the jump and split it into left- and right-going
      do i = 2-mbc, mx+mbc
         s(i,1) = auxl(i,ixyz)
         do m = 1, meqn
            wave(i,m,1) = (ql(i,m) - qr(i-1,m))
            amdq(i,m) = amdq(i,m) + dmin1(auxl(i,ixyz),0.d0)
     &                  *wave(i,m,1)
            apdq(i,m) = apdq(i,m) + dmax1(auxl(i,ixyz),0.d0) 
     &                  * wave(i,m,1)
         enddo
      enddo


      return
      end
