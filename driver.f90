      program driver

      implicit double precision (a-h,o-z)

!     # set parameters for maximum array sizes used in declarations
!     # these must be increased for larger problems.

      integer, parameter :: maxmx = 256
      integer, parameter :: maxmy = 256
      integer, parameter :: maxmz = 256
      
      integer :: mwork
                         
      integer, parameter :: mbc  = 2
      integer, parameter :: meqn = 6
      integer, parameter :: mvel = 3
      integer, parameter :: mwaves1 = 6
      integer, parameter :: mwaves2 = 1
      integer, parameter :: maux = 3

      double precision   q(1-mbc:maxmx+mbc, 1-mbc:maxmy+mbc, 1-mbc:maxmz+mbc, meqn)
      double precision uvw(1-mbc:maxmx+mbc, 1-mbc:maxmy+mbc, 1-mbc:maxmz+mbc, mvel)
      
      double precision aux(1-mbc:maxmx+mbc, 1-mbc:maxmy+mbc, 1-mbc:maxmz+mbc, maux)
      double precision phi(1-mbc:maxmx+mbc, 1-mbc:maxmy+mbc, 1-mbc:maxmz+mbc)

      integer mthlim1(mwaves1), mthlim2(mwaves2)
      double precision, allocatable :: work(:)
      
      integer maxdim, maxmxyz
      
      maxdim = max(mvel,meqn)
      maxmxyz = max(maxmx,maxmy,maxmz)
      
      mwork = (maxmxyz + 2*mbc)*(46*maxdim + mwaves1 + maxdim*mwaves1 + 9*maux + 3) &
        + 2 * (maxmx + 2*mbc) * (maxmy + 2*mbc)* (maxmz + 2*mbc) * maxdim

      allocate(work(mwork))
      
      call claw3ez(maxmx,maxmy,maxmz,meqn,mvel,mwaves1,mwaves2,mbc,maux,mwork,mthlim1,mthlim2,q,uvw,work,aux,phi)

      deallocate(work)

      stop 
      end
