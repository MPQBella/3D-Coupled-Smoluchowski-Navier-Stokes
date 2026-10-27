!     ========================================================================================================
      subroutine rpt3_mom(ixyz,icoor,maxm,meqn,mwaves,mbc,mx,ql,qr,aux1,aux2,aux3,maux,imp,asdq,bmasdq,bpasdq)
!     ========================================================================================================

!     # This dummy routine can be used if transverse solves are not being
!     # used, i.e. if method(3) = 0.
!     #
!     # On input,
!
!     #    ql,qr is the data along some one-dimensional slice, as in rpn3
!     #         This slice is
!     #             in the x-direction if ixyz=1,
!     #             in the y-direction if ixyz=2, or
!     #             in the z-direction if ixyz=3.
!     #    asdq is an array of flux differences (A^*\Dq).
!     #         asdq(i,:) is the flux difference propagating away from
!     #         the interface between cells i-1 and i.
!     #    Note that asdq represents B^*\Dq if ixyz=2 or C^*\Dq if ixyz=3.

!     #    ixyz indicates the direction of the original Riemann solve,
!     #         called the x-like direction in the table below:

!     #               x-like direction   y-like direction   z-like direction
!     #      ixyz=1:        x                  y                  z         
!     #      ixyz=2:        y                  z                  x         
!     #      ixyz=3:        z                  x                  y         

!     #    icoor indicates direction in which the transverse solve should 
!     #         be performed.
!     #      icoor=2: split in the y-like direction.
!     #      icoor=3: split in the z-like direction.

!     #    For example,
!     #      ixyz=1, icoor=2 means asdq=A^*\Dq, and should be split in y into
!     #                        bmasdq = B^-A^*\Dq,
!     #                        bpasdq = B^+A^*\Dq.
!     #
!     #      ixyz=2, icoor=2 means asdq=B^*\Dq, and should be split in z into 
!     #                        bmasdq = C^-B^*\Dq,
!     #                        bpasdq = C^+B^*\Dq.

!     #    The parameter imp is generally needed only if aux
!     #    arrays are being used, in order to access the appropriate
!     #    variable coefficients.

      implicit double precision (a-h,o-z)
      dimension     ql(1-mbc:maxm+mbc, meqn)
      dimension     qr(1-mbc:maxm+mbc, meqn)
      dimension   asdq(1-mbc:maxm+mbc, meqn)
      dimension bmasdq(1-mbc:maxm+mbc, meqn)
      dimension bpasdq(1-mbc:maxm+mbc, meqn)
      dimension   aux1(1-mbc:maxm+mbc, maux, 3)
      dimension   aux2(1-mbc:maxm+mbc, maux, 3)
      dimension   aux3(1-mbc:maxm+mbc, maux, 3)
      
!     Local arrays
!     ------------
      integer, parameter :: n = 6
      dimension beta(n) 
	  
      common /RandRinvA/ R_A(n,n), Rinv_A(n,n)
      common /RandRinvB/ R_B(n,n), Rinv_B(n,n)
      common /RandRinvC/ R_C(n,n), Rinv_C(n,n)
      common /Evalue/ Ew_A(n), Ew_B(n), Ew_C(n)

!     Compute the transverse fluctuations
!     -----------------------------------

!     .....................................................
!     Case 1: ixyz = 1, icoor = 2: slice is in x, split in y -> use B 
!     .....................................................
      if (ixyz == 1 .and. icoor == 2) then
        do 20 i = 2-mbc, mx+mbc
         ! Compute beta  = Rinv_B* asdq
          do k = 1, mwaves
            beta(k) = 0.0d0
            do j = 1, meqn
              beta(k) = beta(k) + Rinv_B(k, j) * asdq(i, j) !asdq = A * ΔQ
            enddo
          enddo


         ! Split the transverse fluctuations into up-going and down-going parts
          do m = 1, meqn
            bmasdq(i, m) = 0.0d0
            bpasdq(i, m) = 0.0d0
            do mw = 1, mwaves 
               vface = aux2(i,2,imp)
               speed = Ew_B(mw) + vface
               bmasdq(i,m) = bmasdq(i,m)+ min(speed,0.d0)*beta(mw)*R_B(m,mw)
               bpasdq(i,m) = bpasdq(i,m)+ max(speed,0.d0)*beta(mw)*R_B(m,mw)
            enddo
          enddo
20      continue


!     .....................................................
!     Case 2: ixyz = 1, icoor = 3: slice is in x, split in z -> use C
!     .....................................................
      else if (ixyz == 1 .and. icoor == 3) then
        do 21 i = 2-mbc, mx+mbc
         ! Compute beta  = Rinv_C * asdq
          do k = 1, mwaves
            beta(k) = 0.0d0
            do j = 1, meqn
              beta(k) = beta(k) + Rinv_C(k, j) * asdq(i, j) !asdq = A * ΔQ
            enddo
          enddo


         ! Split the transverse fluctuations into up-going and down-going parts
          do m = 1, meqn
            bmasdq(i, m) = 0.0d0
            bpasdq(i, m) = 0.0d0
            do mw = 1, mwaves 
               wface = aux3(i,3,imp)
               speed = Ew_C(mw) + wface
               bmasdq(i,m) = bmasdq(i,m)+ min(speed,0.d0)*beta(mw)*R_C(m,mw)
               bpasdq(i,m) = bpasdq(i,m)+ max(speed,0.d0)*beta(mw)*R_C(m,mw)     
            enddo
          enddo
21      continue


!     ..........................................................
!     Case 3: ixyz = 2, icoor = 2: slice is in y, split in z -> use C
!     ..........................................................
      else if (ixyz == 2 .and. icoor == 2) then
        do 22 i = 2-mbc, mx+mbc
         ! Compute beta  = Rinv_C * asdq
          do k = 1, mwaves
            beta(k) = 0.0d0
            do j = 1, meqn
              beta(k) = beta(k) + Rinv_C(k, j) * asdq(i, j) !asdq = B * ΔQ
            enddo
          enddo


         ! Split the transverse fluctuations into up-going and down-going parts
          do m = 1, meqn
            bmasdq(i, m) = 0.0d0
            bpasdq(i, m) = 0.0d0
            do mw = 1, mwaves 
               wface = aux3(i,3,imp)
               speed = Ew_C(mw) + wface
               bmasdq(i,m) = bmasdq(i,m)+ min(speed,0.d0)*beta(mw)*R_C(m,mw)
               bpasdq(i,m) = bpasdq(i,m) + max(speed,0.d0)*beta(mw)*R_C(m,mw)
            enddo
          enddo
22      continue


!     .....................................................
!     Case 4: ixyz = 2, icoor = 3: slice is in y, split in x -> use A
!     .....................................................
      else if (ixyz == 2 .and. icoor == 3) then
        do 23 i = 2-mbc, mx+mbc
         ! Compute beta  = Rinv_A * asdq
          do k = 1, mwaves
            beta(k) = 0.0d0
            do j = 1, meqn
              beta(k) = beta(k) + Rinv_A(k, j) * asdq(i, j) !asdq = B * ΔQ
            enddo
          enddo


         ! Split the transverse fluctuations into up-going and down-going parts
          do m = 1, meqn
            bmasdq(i, m) = 0.0d0
            bpasdq(i, m) = 0.0d0
            do mw = 1, mwaves 
               uface = aux1(i,1,imp)
               speed = Ew_A(mw) + uface
               bmasdq(i,m) = bmasdq(i,m) + min(speed,0.d0)*beta(mw)*R_A(m,mw)
               bpasdq(i,m) = bpasdq(i,m) + max(speed,0.d0)*beta(mw)*R_A(m,mw) 
            enddo
          enddo
23      continue


!     ..........................................................
!     Case 5: ixyz = 3, icoor = 2: slice is in z, split in x -> use A
!     ..........................................................
      else if (ixyz == 3 .and. icoor == 2) then
        do 24 i = 2-mbc, mx+mbc
         ! Compute beta  = Rinv_C * asdq
          do k = 1, mwaves
            beta(k) = 0.0d0
            do j = 1, meqn
              beta(k) = beta(k) + Rinv_A(k, j) * asdq(i, j) !asdq = C * ΔQ
            enddo
          enddo


         ! Split the transverse fluctuations into up-going and down-going parts
          do m = 1, meqn
            bmasdq(i, m) = 0.0d0
            bpasdq(i, m) = 0.0d0
            do mw = 1, mwaves           
               uface = aux1(i,1,imp)
               speed = Ew_A(mw) + uface
               bmasdq(i,m) = bmasdq(i,m) + min(speed,0.d0)*beta(mw)*R_A(m,mw)
               bpasdq(i,m) = bpasdq(i,m) + max(speed,0.d0)*beta(mw)*R_A(m,mw)
            enddo
          enddo
24      continue


!     .....................................................
!     Case 6: ixyz = 3, icoor = 3: slice is in z, split in y -> use B
!     .....................................................
      else if (ixyz == 3 .and. icoor == 3) then
        do 25 i = 2-mbc, mx+mbc
         ! Compute beta  = Rinv_B * asdq
          do k = 1, mwaves
            beta(k) = 0.0d0
            do j = 1, meqn
              beta(k) = beta(k) + Rinv_B(k, j) * asdq(i, j) !asdq = C * ΔQ
            enddo
          enddo


         ! Split the transverse fluctuations into up-going and down-going parts
          do m = 1, meqn
            bmasdq(i, m) = 0.0d0
            bpasdq(i, m) = 0.0d0
            do mw = 1, mwaves
               vface = aux2(i,2,imp)
               speed = Ew_B(mw) + vface
               bmasdq(i,m) = bmasdq(i,m) + min(speed,0.d0)*beta(mw)*R_B(m,mw)
               bpasdq(i,m) = bpasdq(i,m) + max(speed,0.d0)*beta(mw)*R_B(m,mw)         
            enddo
          enddo
25      continue


      end if

        
      return 
      end 
