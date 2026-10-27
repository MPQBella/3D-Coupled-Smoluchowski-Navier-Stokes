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

       double precision pi2, pi
       common /compro/  pi2
       
          
       		
       do i = 1-mbc, mx+mbc
       
         xi = xlower + (i-0.5d0)*dx

         do j = 1-mbc, my+mbc
	 
	        yj = ylower + (j-0.5d0)*dy
	   
	      do k = 1-mbc, mz+mbc
	 
	        zk = zlower + (k-0.5d0)*dz

 
             r1 = (xi-50.d0)**2+(yj-50.d0)**2 +(zk-25.d0)**2
             q(i,j,k,1) = 1.d0*dexp(-0.01d0*r1)


             q(i,j,k,2:meqn) = 0d0
             
           enddo
         enddo
       enddo   		      

       return
       end
