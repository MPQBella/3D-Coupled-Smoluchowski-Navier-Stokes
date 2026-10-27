! ======================================================
      subroutine copy3(maxmx,maxmy,maxmz,meqn,mbc,q1,q2)
! ======================================================

      implicit double precision (a-h,o-z)
      
      dimension q1(1-mbc:maxmx+mbc, 1-mbc:maxmy+mbc, 1-mbc:maxmz+mbc, meqn)
      dimension q2(1-mbc:maxmx+mbc, 1-mbc:maxmy+mbc, 1-mbc:maxmz+mbc, meqn)

      q2 = q1
   
      return
      end
