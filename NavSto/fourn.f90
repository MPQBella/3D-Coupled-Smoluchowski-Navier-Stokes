subroutine fourn(data, nn, ndim, isign)

! Compute a multidimensional Fast Fourier Transform (FFT).

   implicit none

   integer, intent(in) :: ndim
   integer, intent(in) :: nn(ndim)
   integer, intent(in) :: isign

   double precision, intent(inout) :: data(*)

   integer :: ntot
   integer :: nprev
   integer :: idim
   integer :: n
   integer :: nrem
   integer :: ip1, ip2, ip3
   integer :: ifp1, ifp2
   integer :: i1, i2, i3
   integer :: i2rev, i3rev
   integer :: ibit
   integer :: k1, k2

   double precision :: wr, wi
   double precision :: wpr, wpi
   double precision :: wtemp
   double precision :: theta
   double precision :: tempr, tempi

!--------------------------------------------------------
! total number of complex points
!--------------------------------------------------------

   ntot = 1
   do idim = 1, ndim
      ntot = ntot * nn(idim)
   end do

   nprev = 1

!--------------------------------------------------------
! loop over dimensions
!--------------------------------------------------------

   do idim = 1, ndim

      n    = nn(idim)
      nrem = ntot/(n*nprev)

      ip1 = 2*nprev
      ip2 = ip1*n
      ip3 = ip2*nrem

!--------------------------------------------------------
! bit reversal
!--------------------------------------------------------

      i2rev = 1

      do i2 = 1, ip2, ip1

         if (i2 < i2rev) then

            do i1 = i2, i2+ip1-2, 2

               do i3 = i1, ip3, ip2

                  i3rev = i3 + i2rev - i2

                  tempr = data(i3)
                  tempi = data(i3+1)

                  data(i3)   = data(i3rev)
                  data(i3+1) = data(i3rev+1)

                  data(i3rev)   = tempr
                  data(i3rev+1) = tempi

               end do
            end do
         end if

         ibit = ip2/2

         do while (ibit >= ip1 .and. i2rev > ibit)
            i2rev = i2rev - ibit
            ibit  = ibit/2
         end do

         i2rev = i2rev + ibit

      end do

!--------------------------------------------------------
! Danielson-Lanczos
!--------------------------------------------------------

      ifp1 = ip1

      do while (ifp1 < ip2)

         ifp2 = 2*ifp1

         theta = dble(isign) * 6.2831853071795864769d0 &
                 / dble(ifp2/ip1)

         wpr = -2.d0 * dsin(0.5d0*theta)**2
         wpi = dsin(theta)

         wr = 1.d0
         wi = 0.d0

         do i3 = 1, ifp1, ip1

            do i1 = i3, i3+ip1-2, 2

               do i2 = i1, ip3, ifp2

                  k1 = i2
                  k2 = k1 + ifp1

                  tempr = wr*data(k2)   - wi*data(k2+1)
                  tempi = wr*data(k2+1) + wi*data(k2)

                  data(k2)   = data(k1)   - tempr
                  data(k2+1) = data(k1+1) - tempi

                  data(k1)   = data(k1)   + tempr
                  data(k1+1) = data(k1+1) + tempi

               end do

            end do

            wtemp = wr
            wr = wr*wpr - wi*wpi + wr
            wi = wi*wpr + wtemp*wpi + wi

         end do

         ifp1 = ifp2

      end do

      nprev = n*nprev

   end do

end subroutine fourn
