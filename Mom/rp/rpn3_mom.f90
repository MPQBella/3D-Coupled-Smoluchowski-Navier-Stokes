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
      
        call riemann_n(mx,maxm,mbc,meqn,mwaves,ixyz,ql,qr,auxl,maux,R_A,Rinv_A,EW_A,wave,s) ! s. below
          
      ! for y direction

      elseif (ixyz == 2) then
      
        call riemann_n(mx,maxm,mbc,meqn,mwaves,ixyz,ql,qr,auxl,maux,R_B,Rinv_B,EW_B,wave,s)
    
      ! for z direction

      elseif (ixyz == 3) then
      
        call riemann_n(mx,maxm,mbc,meqn,mwaves,ixyz,ql,qr,auxl,maux,R_C,Rinv_C,EW_C,wave,s)

      endif

     ! compute the leftgoing and rightgoing flux differences:

      amdq = 0d0 ; apdq = 0d0

      do i = 2-mbc, mx+mbc 
             
        sm = min(s(i,:),0.d0)
        sp = max(s(i,:),0.d0)

        amdq(i,:) = matmul(wave(i,:,:), sm)
        apdq(i,:) = matmul(wave(i,:,:), sp)     
               
      enddo    
   
      return
      end
           
      subroutine riemann_n(mx,maxm,mbc,meqn,mwaves,ixyz,ql,qr,auxl,maux,R,Rinv,lambda,wave,s)
      
      implicit none
      
      integer, intent(in) :: mx, maxm, mbc, meqn, mwaves,ixyz, maux 
      double precision, intent(in) :: ql(1-mbc:maxm+mbc, meqn)
      double precision, intent(in) :: qr(1-mbc:maxm+mbc, meqn)
      double precision, intent(in) :: auxl(1-mbc:maxm+mbc, maux)
      
      double precision, intent(in) :: R(meqn,meqn), Rinv(meqn,meqn), lambda(mwaves)
      
      double precision, intent(out) :: wave(1-mbc:maxm+mbc, meqn, mwaves)
      double precision, intent(out) :: s(1-mbc:maxm+mbc, mwaves)

      double precision a(meqn), delta(meqn)
      integer i
      
      do i = 2-mbc, mx+mbc
                   
        delta = ql(i,:) - qr(i-1,:)
        
        a = matmul(Rinv,delta)

        wave(i,:,:) = spread(a,1,meqn) * R
        s(i,:) = lambda + auxl(i,ixyz)
          
      enddo
        
      return 
      end 
