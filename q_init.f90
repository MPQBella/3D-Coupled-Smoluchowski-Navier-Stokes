!     ================================================================================================
       subroutine q_init(maxmx,maxmy,maxmz,meqn,mbc,mx,my,mz,xlower,ylower,zlower,dx,dy,dz,q,maux,aux)
!     ================================================================================================

!     # Set initial conditions for q.

       integer,          intent(in) :: maxmx, maxmy, maxmz, meqn, mbc, mx, my, mz, maux
       double precision, intent(in) :: xlower, ylower, zlower, dx, dy, dz
       double precision, intent(in) :: aux(1-mbc:maxmx+mbc, 1-mbc:maxmy+mbc,1-mbc:maxmz+mbc, maux)
       
       double precision, intent(out) :: q(1-mbc:maxmx+mbc, 1-mbc:maxmy+mbc, 1-mbc:maxmz+mbc, meqn)
        
       integer i, j, k
       double precision xi, yj, zk
       double precision xc, yc, zc, fac
              
       double precision pi2
       common /compro/  pi2
       
       fac = 8d0
       xc = 0d0 ; yc = xc ; zc = 4d0
       		
       do i = 1-mbc, mx+mbc
       
         xi = xlower + (i-0.5d0)*dx

         do j = 1-mbc, my+mbc
	 
	   yj = ylower + (j-0.5d0)*dy
	   
	   do k = 1-mbc, mz+mbc
	 
	     zk = zlower + (k-0.5d0)*dz
             
             q(i,j,k,1) = dexp(-fac*( (xi-xc)**2 + (yj-yc)**2 + (zk-zc)**2) )
             q(i,j,k,2:6) = 0d0
             
           enddo
         enddo
       enddo   		      

       return
       end
