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

!     # set iuvw = 1 for u, 2 for v, 3 for w component of velocity
!     # depending on transverse direction:

      iuvw = ixyz + icoor - 1
      if ( iuvw .gt. 3 ) iuvw = iuvw - 3

!     .....................................................
!     Case 1: ixyz = 1, icoor = 2: slice is in x, split in y -> use B 
!     .....................................................
      if     (ixyz == 1 .and. icoor == 2) then
      
        call riemann_t(mx,maxm,mbc,meqn,mwaves,asdq,aux2,aux3,maux,imp,iuvw,icoor,R_B,Rinv_B,Ew_B,bmasdq,bpasdq)

!     .....................................................
!     Case 2: ixyz = 1, icoor = 3: slice is in x, split in z -> use C
!     .....................................................
      elseif (ixyz == 1 .and. icoor == 3) then

        call riemann_t(mx,maxm,mbc,meqn,mwaves,asdq,aux2,aux2,maux,imp,iuvw,icoor,R_C,Rinv_C,Ew_C,bmasdq,bpasdq)

!     ..........................................................
!     Case 3: ixyz = 2, icoor = 2: slice is in y, split in z -> use C
!     ..........................................................
      elseif (ixyz == 2 .and. icoor == 2) then
      
        call riemann_t(mx,maxm,mbc,meqn,mwaves,asdq,aux2,aux3,maux,imp,iuvw,icoor,R_C,Rinv_C,Ew_C,bmasdq,bpasdq)

!     .....................................................
!     Case 4: ixyz = 2, icoor = 3: slice is in y, split in x -> use A
!     .....................................................
      elseif (ixyz == 2 .and. icoor == 3) then
      
        call riemann_t(mx,maxm,mbc,meqn,mwaves,asdq,aux2,aux2,maux,imp,iuvw,icoor,R_A,Rinv_A,Ew_A,bmasdq,bpasdq)

!     ..........................................................
!     Case 5: ixyz = 3, icoor = 2: slice is in z, split in x -> use A
!     ..........................................................
      elseif (ixyz == 3 .and. icoor == 2) then
      
        call riemann_t(mx,maxm,mbc,meqn,mwaves,asdq,aux2,aux3,maux,imp,iuvw,icoor,R_A,Rinv_A,Ew_A,bmasdq,bpasdq)

!     .....................................................
!     Case 6: ixyz = 3, icoor = 3: slice is in z, split in y -> use B
!     .....................................................
      elseif (ixyz == 3 .and. icoor == 3) then
      
        call riemann_t(mx,maxm,mbc,meqn,mwaves,asdq,aux2,aux2,maux,imp,iuvw,icoor,R_B,Rinv_B,Ew_B,bmasdq,bpasdq)

      endif

      return
      end
      
      subroutine riemann_t(mx,maxm,mbc,meqn,mwaves,asdq,auxm,auxp,maux,imp,iuvw,icoor,R,Rinv,lambda,bmasdq,bpasdq)
      
      implicit none
      
      integer, intent(in) :: mx, maxm, mbc, meqn, mwaves, maux, imp, iuvw, icoor  
      double precision, intent(in) :: asdq(1-mbc:maxm+mbc, meqn)
      double precision, intent(in) :: auxm(1-mbc:maxm+mbc, maux,3)
      double precision, intent(in) :: auxp(1-mbc:maxm+mbc, maux,3)
      
      double precision, intent(in) :: R(meqn,meqn), Rinv(meqn,meqn), lambda(mwaves)
      
      double precision, intent(out) :: bmasdq(1-mbc:maxm+mbc,meqn), bpasdq(1-mbc:maxm+mbc,meqn)

      double precision beta(mwaves), beta_minus(mwaves), beta_plus(mwaves)
      integer i, i1
      
      bmasdq = 0d0 ; bpasdq = 0d0

      do i = 2-mbc, mx+mbc
      
        i1 = i - 2 + imp

        ! Compute beta  = Rinv* asdq

        beta = matmul(Rinv, asdq(i,:))

        ! Split the transverse fluctuations into up-going and down-going parts
        
        beta_minus = min(lambda + auxm(i1,iuvw,  2  ),0.d0) * beta
        beta_plus  = max(lambda + auxp(i1,iuvw,icoor),0.d0) * beta

        bmasdq(i,:) = matmul(R, beta_minus)
        bpasdq(i,:) = matmul(R, beta_plus)
        
      enddo
        
      return 
      end 
