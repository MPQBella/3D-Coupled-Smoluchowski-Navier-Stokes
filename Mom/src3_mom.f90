!      ========================================================================================
       subroutine src3_mom(maxmx,maxmy,maxmz,meqn,mvel,mbc,mx,my,mz,dx,dy,dz,q,uvw,maux,aux,dt)
!      ========================================================================================

!      Solves the drift-diffusion subproblem of the moment system
!      using the implicit trapezoidal rule.

      implicit none
      include 'moments.i'
      
      integer,          intent(in) :: maxmx, maxmy, maxmz, meqn, mvel, mbc, mx, my, mz, maux
      double precision, intent(in) :: dx, dy, dz, dt
      double precision, intent(in) :: uvw(1-mbc:maxmx+mbc, 1-mbc:maxmy+mbc, 1-mbc:maxmz+mbc, mvel) ! Velocities
      
      double precision, intent(inout) :: q(1-mbc:maxmx+mbc, 1-mbc:maxmy+mbc,1-mbc:maxmz+mbc, meqn) ! Moments
      double precision, intent(out) :: aux(1-mbc:maxmx+mbc, 1-mbc:maxmy+mbc,1-mbc:maxmz+mbc, maux) ! Interface velocities
      
      double precision A(meqn,meqn), Av(meqn), v(meqn)
      double precision Y(meqn,meqn), rhs(meqn,1)
	  
      double precision eta, Dr, delta
      common /comsrc/ eta, Dr, delta
      
      double precision ux, uy, uz
      double precision vx, vy, vz
      double precision wx, wy, wz
      
      double precision dx2, dy2, dz2
       
      integer i, j, k, m
      
!     For Lapack
      integer info 
      integer ipiv(meqn)

      dx2 = 2*dx ; dy2 = 2*dy ; dz2 = 2*dz ; 
      
      ! Interface velocities for Riemann solvers
      
      aux = 0d0
      
      do i = 2 - mbc, mx + mbc 
        do j = 2 - mbc, my + mbc  
          do k = 2 - mbc, mz + mbc 
            
            aux(i,j,k,1) = ( uvw(i-1,j  ,k  ,1) + uvw(i,j,k,1) )/2 ! Left   interface
            aux(i,j,k,2) = ( uvw(i  ,j-1,k  ,2) + uvw(i,j,k,2) )/2 ! Front  interface
            aux(i,j,k,3) = ( uvw(i  ,j  ,k-1,3) + uvw(i,j,k,3) )/2 ! Bottom interface
            
          enddo
        enddo
      enddo      	  

      do i = 2 - mbc , mx + mbc - 1
        do j = 2 - mbc , my + mbc - 1
          do k = 2 - mbc , mz + mbc - 1
        
            ! First order derivatives (cell centred)

            ux = (uvw(i+1,j  ,k  ,1) - uvw(i-1,j  ,k  ,1)) / dx2
            uy = (uvw(i  ,j+1,k  ,1) - uvw(i  ,j-1,k  ,1)) / dy2
            uz = (uvw(i  ,j  ,k+1,1) - uvw(i  ,j  ,k-1,1)) / dz2
            
            vx = (uvw(i+1,j  ,k  ,2) - uvw(i-1,j  ,k  ,2)) / dx2
            vy = (uvw(i  ,j+1,k  ,2) - uvw(i  ,j-1,k  ,2)) / dy2
            vz = (uvw(i  ,j  ,k+1,2) - uvw(i  ,j  ,k-1,2)) / dz2
            
            wx = (uvw(i+1,j  ,k  ,3) - uvw(i-1,j  ,k  ,3)) / dx2
            wy = (uvw(i  ,j+1,k  ,3) - uvw(i  ,j-1,k  ,3)) / dy2
            wz = (uvw(i  ,j  ,k+1,3) - uvw(i  ,j  ,k-1,3)) / dz2

            ! A = D(grad(u)) + Dr * E.
           
            call compute_drift_diffusion_matrix(N_order, A, Dr, meqn, ux, uy, uz, vx, vy, vz, wx, wy, wz)

            ! Initialise Y = Id
            
            Y = 0d0
            do m = 1, meqn
              Y(m, m) = 1d0
            end do

	        ! Compute (I - dt/2 * A)

            Y = Y - dt/2 * A
	 		 
            ! rhs= q_old + dt/2 * A * q_old

            v = q(i,j,k,:)   ! v = q_old            
            Av = matmul(A,v)		 

            rhs(:,1) = q(i,j,k,:) + dt/2 * Av

            ! Solve (I - dt/2 * A) * q_new = rhs

            call dgesv(meqn, 1, Y, meqn, ipiv, rhs, meqn, info)	  	  

            ! Update q with the new values
            
            q(i,j,k,:) = rhs(:,1)

          enddo
        enddo
      enddo
		
      return
      end
