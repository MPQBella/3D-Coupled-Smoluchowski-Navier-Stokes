!      ==================================================================================
       subroutine src3_navsto(maxmx,maxmy,maxmz,mvel,mbc,mx,my,mz,dx,dy,dz,dt,mom1st,uvw)
!      ==================================================================================


!      Source term solver for the 3D Navier-Stokes equations
!
!      uvw: Fluid velocity components (u, v, w).
!      mom1st: Zeroth moment of the particle distribution.
!      eta: Parameter in the diffusion equation.
!      delta: Buoyancy parameter.
!      dU: Complex array used for the FFT.

      integer, intent(in) :: maxmx, maxmy, maxmz, mvel, mbc
      integer, intent(in) :: mx, my, mz
      
      double precision, intent(in) :: dx, dy, dz, dt   
      double precision, intent(in) :: mom1st(1-mbc:maxmx+mbc, 1-mbc:maxmy+mbc, 1-mbc:maxmz+mbc)
      
      double precision, intent(inout) :: uvw(1-mbc:maxmx+mbc, 1-mbc:maxmy+mbc, 1-mbc:maxmz+mbc, mvel)
                  
      double precision dU(1:2*mx*my*mz)
      
      double precision div
      integer dm(3)
      
      integer L, i, j, k, fn

      double precision eta                       
      common /comsrc/  eta
      
      double precision pi2
      common /compro/  pi2
      
      double precision, parameter :: delta = 1d0

      dm(1) = mx ; dm(2) = my ; dm(3) = mz
      
      ! First half timestep explicit Euler for additional source term 

      do k = 0, mz + 1
        do j = 0, my + 1
          do i = 0, mx + 1

            uvw(i,j,k,3) = uvw(i,j,k,3) - dt*sqrt(pi2/2) * delta * mom1st(i,j,k)

          enddo
        enddo
      enddo

      ! Solve the diffusion equation using Crank-Nicolson and FFT

      do L = 1, mvel

      	do k = 1, mz
      	  do j = 1, my
            do i = 1, mx

              fn = 2*( (k-1)*mx*my + (j-1)*mx + i ) - 1

!             trapezoidal 
              
              dU(fn  ) = -2/(eta*dt) * uvw(i,j,k,L)                                           &
                         - ( uvw(i+1,j  ,k  ,L) - 2*uvw(i,j,k,L) + uvw(i-1,j  ,k  ,L) )/dx**2 &
                         - ( uvw(i  ,j+1,k  ,L) - 2*uvw(i,j,k,L) + uvw(i  ,j-1,k  ,L) )/dy**2 &
                         - ( uvw(i  ,j  ,k+1,L) - 2*uvw(i,j,k,L) + uvw(i  ,j  ,k-1,L) )/dz**2 
     
              dU(fn+1) = 0d0
               
            enddo   
          enddo
        enddo

        call fourn(dU,dm,3,1) ! Forward FFT

        do k = 1, mz  
          do j = 1, my
            do i = 1, mx
            
              fn = 2*( (k-1)*mx*my + (j-1)*mx + i ) - 1

              div = -2/(eta*dt)                            &
                    +2/dx**2 * ( Dcos(pi2*(i-1)/mx) - 1 )  &
                    +2/dy**2 * ( Dcos(pi2*(j-1)/my) - 1 )  &
                    +2/dz**2 * ( Dcos(pi2*(k-1)/mz) - 1 )  

              if ( dabs(div) .le. 1d-15 ) then
               
                dU(fn  ) = 0d0
                dU(fn+1) = 0d0
                  
              else
               
                dU(fn  ) = dU(fn  ) / div
                dU(fn+1) = dU(fn+1) / div
                  
              endif
               
            enddo   
          enddo
        enddo

        call fourn(dU,dm,3,-1) ! Inverse FFT

        do k = 1, mz  
          do j = 1, my
            do i = 1, mx
            
              fn = 2*( (k-1)*mx*my + (j-1)*mx + i ) - 1
               
              uvw(i,j,k,L) = dU(fn) / (mx*my*mz)
               
            enddo   
          enddo
        enddo
        
      enddo
      
      ! Second half timestep explicit Euler for additional source term 

      do k = 1 - mbc, mz + mbc
        do j = 1 - mbc, my + mbc
          do i = 1 - mbc, mx + mbc
            
            uvw(i,j,k,3) = uvw(i,j,k,3) - dt*sqrt(pi2/2) * delta * mom1st(i,j,k)
            
          enddo
        enddo
      enddo

      return
      end
