!     =======================================================================================
      subroutine rpn3_mom(ixyz,maxm,meqn,mwaves,mbc,mx,ql,qr,auxl,auxr,maux,wave,s,amdq,apdq)
!     =======================================================================================

!     # solve Riemann problems along one slice of data.
!     # This data is along a slice in the x-direction if ixyz=1
!     #                               the y-direction if ixyz=2.
!     #                               the z-direction if ixyz=3.

!     # On input, ql contains the state vector at the left edge of each cell
!     #           qr contains the state vector at the right edge of each cell

!     # On output, wave contains the waves, s the speeds,
!     # and amdq, apdq the left-going and right-going flux differences,
!     # respectively.  

!     # Note that the i'th Riemann problem has left state qr(i-1,:)
!     #                                    and right state ql(i,:)
!     # From the basic clawpack routines, this routine is called with ql = qr

      implicit double precision (a-h,o-z)
      dimension wave(1-mbc:maxm+mbc, meqn, mwaves)
      dimension    s(1-mbc:maxm+mbc, mwaves)
      dimension   ql(1-mbc:maxm+mbc, meqn)
      dimension   qr(1-mbc:maxm+mbc, meqn)
      dimension amdq(1-mbc:maxm+mbc, meqn)
      dimension apdq(1-mbc:maxm+mbc, meqn)
      dimension auxl(1-mbc:maxm+mbc, maux)
      dimension auxr(1-mbc:maxm+mbc, maux)
      
      double precision :: sm(mwaves), sp(mwaves)


!     local arrays
!     ------------

      integer, parameter :: n = 6
      dimension delta(n)
      dimension a(n)
      
      common /RandRinvA/ R_A(n,n), Rinv_A(n,n)
      common /RandRinvB/ R_B(n,n), Rinv_B(n,n)
      common /RandRinvC/ R_C(n,n), Rinv_C(n,n)
      common /Evalue/    Ew_A(n), Ew_B(n), Ew_C(n)

!     split the jump in q at each interface into waves
!     find a1 to a6, the coefficients of the 6 eigenvectors:

      ! for x direction

      if (ixyz == 1) then
        do 20 i = 2-mbc, mx+mbc
          do m = 1, meqn
            delta(m) = ql(i,m) - qr(i-1,m)
          enddo


        do k = 1, meqn
          a(k) = 0.0d0
          do j = 1, meqn
            a(k) = a(k) + Rinv_A(k,j) * delta(j)
          end do
        end do


       ! Compute the waves
        do k = 1, meqn 
          do j = 1, mwaves
            wave(i,k,j) = a(j) * R_A(k,j)
          end do
        end do

       ! Compute the speeds      
        do mw = 1,mwaves
          uface = auxr(i,1)    
          s(i,mw) = Ew_A(mw) + uface
        end do


   20    continue


  
   ! for y direction

      else if (ixyz == 2) then
        do 21 i = 2-mbc, mx+mbc
          do m = 1, meqn
            delta(m) = ql(i, m) - qr(i-1, m)
          end do
  
        do k = 1, meqn
          a(k) = 0.0d0
          do j = 1, meqn
            a(k) = a(k) + Rinv_B(k,j) * delta(j) 
          end do
        end do

       ! Compute the waves
        do k = 1, meqn 
          do j = 1, mwaves
            wave(i,k,j) = a(j) * R_B(k,j)
          end do
        end do

       ! Compute the speeds      
        do mw = 1,mwaves
          vface = auxr(i,2)
          s(i,mw) = Ew_B(mw) + vface
        end do

   21    continue

      
   ! for z direction

      else if (ixyz == 3) then
        do 22 i = 2-mbc, mx+mbc
          do m = 1, meqn
            delta(m) = ql(i, m) - qr(i-1, m)
          end do
  
        do k = 1, meqn
          a(k) = 0.0d0
          do j = 1, meqn
            a(k) = a(k) + Rinv_C(k,j) * delta(j) 
          end do
        end do

       ! Compute the waves
        do k = 1, meqn 
          do j = 1, mwaves
            wave(i,k,j) = a(j) * R_C(k,j)
          end do
        end do

       ! Compute the speeds      
        do mw = 1,mwaves
          wface = auxr(i,3)
          s(i,mw) = Ew_C(mw) + wface
        end do

   22    continue


      end if

       ! compute the leftgoing and rightgoing flux differences:
        do 222 i = 2-mbc, mx+mbc
          do  m=1,meqn
            amdq(i,m) = 0.d0
            apdq(i,m) = 0.d0
            do mw=1, mwaves
               amdq(i,m) =amdq(i,m) +min(s(i,mw),0.d0)*wave(i,m,mw)
               apdq(i,m) =apdq(i,m) +max(s(i,mw),0.d0)*wave(i,m,mw)
            enddo
          enddo   
  222       continue
  
        
      return 
      end 
