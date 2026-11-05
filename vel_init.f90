!     ====================================================================================================
       subroutine vel_init(maxmx,maxmy,maxmz,mvel,mbc,mx,my,mz,xlower,ylower,zlower,dx,dy,dz,uvw,maux,aux)
!     ====================================================================================================

!      Set initial conditions for velocities

       integer,          intent(in) :: maxmx, maxmy, maxmz, mvel, mbc, mx, my, mz, maux
       double precision, intent(in) :: xlower, ylower, zlower, dx, dy, dz
       double precision, intent(in) :: aux(1-mbc:maxmx+mbc, 1-mbc:maxmy+mbc,1-mbc:maxmz+mbc, maux)
       
       double precision, intent(out) :: uvw(1-mbc:maxmx+mbc, 1-mbc:maxmy+mbc, 1-mbc:maxmz+mbc, mvel)
       
       integer i, j, k
       double precision xi, yj, zk
              
       double precision pi2
       common /compro/  pi2
		
       do i = 1 - mbc, mx + mbc
       
         xi = xlower + (i-0.5d0)*dx
          
         do j = 1 - mbc, my + mbc
         
	   yj = ylower + (j-0.5d0)*dy
	       
	   do k = 1 - mbc, mz + mbc
	     
	     zk = zlower + (k-0.5d0)*dz
             
             uvw(i,j,k,1) = 0d0
             uvw(i,j,k,2) = 0d0
             uvw(i,j,k,3) = 0d0

           enddo
         enddo
       enddo   		      

       return
       end
