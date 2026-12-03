subroutine div_free_cell_ave(maxmx,maxmy,maxmz,mvel,mbc,mx,my,mz,dx,dy,dz,phi,uvw)

! Correct the cell-averaged velocity field to make it divergence-free up to second order
! and account for the pressure term in the Navier Stokes equation

! phi: Scalar potential used in the projection step
! uvw: Cell-averaged fluid velocity components (u, v, w)

integer, intent(in) :: maxmx, maxmy, maxmz, mvel, mbc
integer, intent(in) :: mx, my, mz
      
double precision, intent(in) :: dx, dy, dz
double precision, intent(in) :: phi(1-mbc:maxmx+mbc, 1-mbc:maxmy+mbc, 1-mbc:maxmz+mbc)
double precision, intent(inout) :: uvw(1-mbc:maxmx+mbc, 1-mbc:maxmy+mbc, 1-mbc:maxmz+mbc, mvel)

integer i, j, k

! Subtract the gradient of phi from the velocity field.
do k = 1, mz
  do j = 1, my
    do i = 1, mx
      uvw(i,j,k,1) = uvw(i,j,k,1) - ( phi(i+1,j  ,k  ) - phi(i-1,j  ,k  ) )/(2*dx)  
      uvw(i,j,k,2) = uvw(i,j,k,2) - ( phi(i  ,j+1,k  ) - phi(i  ,j-1,k  ) )/(2*dy)  
      uvw(i,j,k,3) = uvw(i,j,k,3) - ( phi(i  ,j  ,k+1) - phi(i  ,j  ,k-1) )/(2*dz)  
    enddo
  enddo
enddo
return
end
