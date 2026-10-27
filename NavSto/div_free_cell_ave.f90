subroutine div_free_cell_ave(maxmx,maxmy,maxmz,mvel,mbc,mx,my,mz,dx,dy,dz,phi,uvw)

integer, intent(in) :: maxmx, maxmy, maxmz, mvel, mbc
integer, intent(in) :: mx, my, mz
      
double precision, intent(in) :: dx, dy, dz

double precision, intent(in) :: phi(1-mbc:maxmx+mbc, 1-mbc:maxmy+mbc, 1-mbc:maxmz+mbc)
      
double precision, intent(inout) :: uvw(1-mbc:maxmx+mbc, 1-mbc:maxmy+mbc, 1-mbc:maxmz+mbc, mvel)

integer i, j, k

!write(6,*) "A",uvw(:,:,1,3)
do k = 1, mz
  do j = 1, my
    do i = 1, mx
            
      uvw(i,j,k,1) = uvw(i,j,k,1) - ( phi(i+1,j  ,k  ) - phi(i-1,j  ,k  ) )/(2*dx)  
      uvw(i,j,k,2) = uvw(i,j,k,2) - ( phi(i  ,j+1,k  ) - phi(i  ,j-1,k  ) )/(2*dy)  
      uvw(i,j,k,3) = uvw(i,j,k,3) - ( phi(i  ,j  ,k+1) - phi(i  ,j  ,k-1) )/(2*dz)  
      
    enddo
  enddo
enddo
!write(6,*) "B",uvw(:,:,1,3)
return
end
