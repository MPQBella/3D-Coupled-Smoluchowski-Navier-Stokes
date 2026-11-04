      subroutine rptt3_mom(ixyz,icoor,maxm,meqn,mwaves,mbc,mx,ql,qr,aux1,aux2,aux3,maux,imp,impt,bsasdq,cmbsasdq,cpbsasdq)

!     Double transverse Riemann solver.
!     This routine performs the transverse splitting of flux differences.
!     See comments below for details.

      implicit double precision (a-h,o-z)
      dimension       ql(1-mbc:maxm+mbc, meqn)
      dimension       qr(1-mbc:maxm+mbc, meqn)
      dimension   bsasdq(1-mbc:maxm+mbc, meqn)
      dimension cmbsasdq(1-mbc:maxm+mbc, meqn)
      dimension cpbsasdq(1-mbc:maxm+mbc, meqn)
      dimension     aux1(1-mbc:maxm+mbc, maux, 3)
      dimension     aux2(1-mbc:maxm+mbc, maux, 3)
      dimension     aux3(1-mbc:maxm+mbc, maux, 3)

!     Local arrays
!     ------------
      integer, parameter :: n = 6
      dimension beta(n) 

      common /RandRinvA/ R_A(n,n), Rinv_A(n,n)
      common /RandRinvB/ R_B(n,n), Rinv_B(n,n)
      common /RandRinvC/ R_C(n,n), Rinv_C(n,n)
      common /Evalue/ Ew_A(n), Ew_B(n), Ew_C(n)
      
!     # set iuvw = 1 for u, 2 for v, 3 for w component of velocity
!     # depending on transverse direction:

      iuvw = ixyz + icoor - 1
      if ( iuvw .gt. 3 ) iuvw = iuvw - 3
      
!     .....................................................
!     Case 1: ixyz = 1, icoor = 2: slice is in x, split in y -> use B 
!     .....................................................
      if     (ixyz == 1 .and. icoor == 2) then
      
        call riemann_tt(mx,maxm,mbc,meqn,mwaves,bsasdq,aux2,aux3,maux,imp,impt,iuvw,icoor,R_B,Rinv_B,Ew_B,cmbsasdq,cpbsasdq)

!     .....................................................
!     Case 2: ixyz = 1, icoor = 3: slice is in x, split in z -> use C
!     .....................................................
      elseif (ixyz == 1 .and. icoor == 3) then

      if     ( impt .eq. 1 ) then
      
        call riemann_tt(mx,maxm,mbc,meqn,mwaves,bsasdq,aux1,aux1,maux,imp,impt,iuvw,icoor,R_C,Rinv_C,Ew_C,cmbsasdq,cpbsasdq)
        
      elseif ( impt .eq. 2 ) then  
      
        call riemann_tt(mx,maxm,mbc,meqn,mwaves,bsasdq,aux3,aux3,maux,imp,impt,iuvw,icoor,R_C,Rinv_C,Ew_C,cmbsasdq,cpbsasdq)

      endif
!     ..........................................................
!     Case 3: ixyz = 2, icoor = 2: slice is in y, split in z -> use C
!     ..........................................................
      elseif (ixyz == 2 .and. icoor == 2) then
      
        call riemann_tt(mx,maxm,mbc,meqn,mwaves,bsasdq,aux2,aux3,maux,imp,impt,iuvw,icoor,R_C,Rinv_C,Ew_C,cmbsasdq,cpbsasdq)

!     .....................................................
!     Case 4: ixyz = 2, icoor = 3: slice is in y, split in x -> use A
!     .....................................................
      elseif (ixyz == 2 .and. icoor == 3) then
      
      if     ( impt .eq. 1 ) then
      
        call riemann_tt(mx,maxm,mbc,meqn,mwaves,bsasdq,aux1,aux1,maux,imp,impt,iuvw,icoor,R_A,Rinv_A,Ew_A,cmbsasdq,cpbsasdq)
        
      elseif ( impt .eq. 2 ) then  
        
        call riemann_tt(mx,maxm,mbc,meqn,mwaves,bsasdq,aux3,aux3,maux,imp,impt,iuvw,icoor,R_A,Rinv_A,Ew_A,cmbsasdq,cpbsasdq)
        
      endif  
!     ..........................................................
!     Case 5: ixyz = 3, icoor = 2: slice is in z, split in x -> use A
!     ..........................................................
      elseif (ixyz == 3 .and. icoor == 2) then
      
        call riemann_tt(mx,maxm,mbc,meqn,mwaves,bsasdq,aux2,aux3,maux,imp,impt,iuvw,icoor,R_A,Rinv_A,Ew_A,cmbsasdq,cpbsasdq)

!     .....................................................
!     Case 6: ixyz = 3, icoor = 3: slice is in z, split in y -> use B
!     .....................................................
      elseif (ixyz == 3 .and. icoor == 3) then
      
      if     ( impt .eq. 1 ) then
      
        call riemann_tt(mx,maxm,mbc,meqn,mwaves,bsasdq,aux1,aux1,maux,imp,impt,iuvw,icoor,R_B,Rinv_B,Ew_B,cmbsasdq,cpbsasdq)
        
      elseif ( impt .eq. 2 ) then  
        
        call riemann_tt(mx,maxm,mbc,meqn,mwaves,bsasdq,aux3,aux3,maux,imp,impt,iuvw,icoor,R_B,Rinv_B,Ew_B,cmbsasdq,cpbsasdq)
        
      endif  
        
      endif

      return
      end
      
      subroutine riemann_tt(mx,maxm,mbc,meqn,mwaves,bsasdq,auxm,auxp,maux,imp,impt,iuvw,icoor,R,Rinv,lambda,cmbsasdq,cpbsasdq)
      
      implicit none
      
      integer, intent(in) :: mx, maxm, mbc, meqn, mwaves, maux, imp, impt, iuvw, icoor    
      double precision, intent(in) :: bsasdq(1-mbc:maxm+mbc, meqn)
      double precision, intent(in) :: auxm(1-mbc:maxm+mbc, maux,3)
      double precision, intent(in) :: auxp(1-mbc:maxm+mbc, maux,3)
      
      double precision, intent(in) :: R(meqn,meqn), Rinv(meqn,meqn), lambda(mwaves)
      
      double precision, intent(out) :: cmbsasdq(1-mbc:maxm+mbc,meqn), cpbsasdq(1-mbc:maxm+mbc,meqn)

      double precision beta(mwaves), beta_minus(mwaves), beta_plus(mwaves)
      integer i, i1
      
      integer im, ip, i_mat(2:3,1:2,1:2) ! Index-Matrix
      
      i_mat(2,1,:) = (/1,1/) ; i_mat(2,2,:) = (/3,3/) 
      i_mat(3,1,:) = (/2,3/) ; i_mat(3,2,:) = (/2,3/) 
      
      im = i_mat(icoor,impt,1) ; ip = i_mat(icoor,impt,2)
      
      cmbsasdq = 0d0 ; cpbsasdq = 0d0
      
      do i = 2-mbc, mx+mbc
      
        i1 = i - 2 + imp
      
        ! Compute beta  = Rinv* asdq

        beta = matmul(Rinv, bsasdq(i,:))

        ! Split the transverse fluctuations into up-going and down-going parts
        
        beta_minus = min(lambda + auxm(i1,iuvw,im),0.d0) * beta
        beta_plus  = max(lambda + auxp(i1,iuvw,ip),0.d0) * beta

        cmbsasdq(i,:) = matmul(R, beta_minus)
        cpbsasdq(i,:) = matmul(R, beta_plus)
        
      enddo
        
      return 
      end 
