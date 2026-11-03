      subroutine projection(maxmx,maxmy,maxmz,mbc,mx,my,mz,xlower,ylower,zlower,maux,mvel,dx,dy,dz,dt,told,uvw,aux,mthbc,phi)

!     Projection method for the 3D incompressible Navier-Stokes equations
!
!     uvw: Cell-averaged fluid velocity components (u, v, w)
!     aux: Face-centered velocity components
!     phi: Scalar potential used for the velocity correction

      integer,          intent(in) :: maxmx, maxmy, maxmz, mbc, mx, my, mz
      double precision, intent(in) :: xlower,ylower,zlower
      integer,          intent(in) :: maux, mvel, mthbc(6)
      double precision, intent(in) :: dx, dy, dz, dt, told
         
      double precision, intent(in) :: uvw(1-mbc:maxmx+mbc, 1-mbc:maxmy+mbc, 1-mbc:maxmz+mbc, mvel)
      
      double precision, intent(out) :: aux(1-mbc:maxmx+mbc, 1-mbc:maxmy+mbc, 1-mbc:maxmz+mbc, maux)
      double precision, intent(out) :: phi(1-mbc:maxmx+mbc, 1-mbc:maxmy+mbc, 1-mbc:maxmz+mbc)
      
      double precision phi_dummy(1-mbc:maxmx+mbc, 1-mbc:maxmy+mbc, 1-mbc:maxmz+mbc, 1) ! Add fourth component in order to use bc3
      
      double precision dU(1:2*mx*my*mz),  div
      integer dm(3)
      
      integer i, j, k, fn
      
      double precision pi2
      common /compro/  pi2
      
      aux = 0d0 ; phi = 0d0 ; phi_dummy = 0d0
     
!----------
!     set up the aux values.
!----------

      do k = 1, mz+1
        do j = 1, my+1    
          do i = 1, mx+1    
         
            aux(i,j,k,1) = ( uvw(i-1,j  ,k  ,1) + uvw(i,j,k,1) )/2
            aux(i,j,k,2) = ( uvw(i  ,j-1,k  ,2) + uvw(i,j,k,2) )/2
            aux(i,j,k,3) = ( uvw(i  ,j  ,k-1,3) + uvw(i,j,k,3) )/2
            
          enddo   
        enddo
      enddo     
      
!-----------
!      set up DU*
!-----------

      do k = 1, mz
        do j = 1, my    
          do i = 1, mx  
         
            fn = 2*( (k-1)*mx*my + (j-1)*mx + i ) - 1
            
            dU(fn  ) =  ( aux(i+1,j  ,k  ,1) - aux(i,j,k,1) )/dx &
                      + ( aux(i  ,j+1,k  ,2) - aux(i,j,k,2) )/dy &
                      + ( aux(i  ,j  ,k+1,3) - aux(i,j,k,3) )/dz 
     
            dU(fn+1) = 0d0
            
          enddo   
        enddo
      enddo      

!---------------------
!     call FFT routine
!---------------------

      dm(1) = mx ; dm(2) = my ; dm(3) = mz

      call fourn(dU,dm,3,1)
      
      do k = 1, mz
        do j = 1, my    
          do i = 1, mx  
         
            fn = 2*( (k-1)*mx*my + (j-1)*mx + i ) - 1
            div = 2/dx**2 * ( Dcos(pi2*(i-1)/mx) - 1 ) &
                + 2/dy**2 * ( Dcos(pi2*(j-1)/my) - 1 ) &
                + 2/dz**2 * ( Dcos(pi2*(k-1)/mz) - 1 ) 
                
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

      call fourn(dU,dm,3,-1)

      do k = 1, mz
        do j = 1, my    
          do i = 1, mx  
            fn = 2*( (k-1)*mx*my + (j-1)*mx + i ) - 1
            phi_dummy(i,j,k,1) = dU(fn) / (mx*my*mz)
          enddo   
        enddo
      enddo
      
!----------
!       set up ghost cell value for phi
!----------   

      call bc3(maxmx,maxmy,maxmz,1,mbc,mx,my,mz,xlower,ylower,zlower,dx,dy,dz,phi_dummy,maux,aux,told,dt,mthbc)
      phi = phi_dummy(:,:,:,1)

!----------
!       update aux value
!---------    

      do k = 1, mz
        do j = 1, my    
          do i = 1, mx 
          
            aux(i,j,k,1) = aux(i,j,k,1) - ( phi(i,j,k) - phi(i-1,j  ,k  ) )/dx
            aux(i,j,k,2) = aux(i,j,k,2) - ( phi(i,j,k) - phi(i  ,j-1,k  ) )/dy
            aux(i,j,k,3) = aux(i,j,k,3) - ( phi(i,j,k) - phi(i  ,j  ,k-1) )/dz
            
          enddo  
        enddo    
      enddo

!--------
!       set up ghost cell value for aux
!--------

      call bc3(maxmx,maxmy,maxmz,maux,mbc,mx,my,mz,xlower,ylower,zlower,dx,dy,dz,aux,maux,aux,told,dt,mthbc)

!     compute divergence

      div = 0d0
      
      do k = 1, mz
        do j = 1, my    
          do i = 1, mx 
         
            div = div + ( aux(i+1,j  ,k  ,1) - aux(i,j,k,1) )/dx &
                      + ( aux(i  ,j+1,k  ,2) - aux(i,j,k,2) )/dy &
                      + ( aux(i  ,j  ,k+1,3) - aux(i,j,k,3) )/dz 
                      
          enddo  
        enddo    
      enddo 
      
      write(6,*) "div = ", div
      
      return    
      end
