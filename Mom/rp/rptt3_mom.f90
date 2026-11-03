!     ========================================================================================================
      subroutine rptt3_mom(ixyz,icoor,maxm,meqn,mwaves,mbc,mx,ql,qr,aux1,aux2,aux3,maux,imp,impt,bsasdq,cmbsasdq,cpbsasdq)
!     ========================================================================================================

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
      
!     Initialisierung der Ausgabearrays mit Null
      do i = 2 - mbc, mx + mbc
         do m = 1, meqn
            cmbsasdq(i,m) = 0.d0
            cpbsasdq(i,m) = 0.d0
         end do
      end do

!
!     Case 1: ixyz = 1 
      if (ixyz == 1) then

         if (icoor == 2) then
!           Split in y-Richtung -> verwende Ew_B
            do i = 2 - mbc, mx + mbc
               do k = 1, meqn
                  beta(k) = 0.d0
                  do j = 1, meqn
                     beta(k) = beta(k) + Rinv_B(k,j) * bsasdq(i,j)
                  end do
               end do

               do m = 1, meqn
                 do mw = 1, mwaves
                     vface = aux2(i,2,imp)
                     speed = Ew_B(mw) + vface
                     if (speed < 0.d0) then
                        cmbsasdq(i,m) = cmbsasdq(i,m)+ speed*beta(mw)*R_B(m,mw)
                     else
                        cpbsasdq(i,m) = cpbsasdq(i,m)+ speed*beta(mw)*R_B(m,mw)
                     end if
                  end do
               end do
            end do

         else if (icoor == 3) then
!           Split in z-Richtung -> verwende Ew_C
            do i = 2 - mbc, mx + mbc
               do k = 1, meqn
                  beta(k) = 0.d0
                  do j = 1, meqn
                     beta(k) = beta(k) + Rinv_C(k,j) * bsasdq(i,j)
                  end do
               end do

               do m = 1, meqn
                  do mw = 1, mwaves
                     wface = aux3(i,3,imp)
                     speed = Ew_C(mw) + wface
                     if (speed < 0.d0) then
                        cmbsasdq(i,m) = cmbsasdq(i,m)+ speed*beta(mw)*R_C(m,mw)
                     else
                        cpbsasdq(i,m) = cpbsasdq(i,m)+ speed*beta(mw)*R_C(m,mw)
                     end if
                  end do
               end do
            end do
         end if


!     Case 2: ixyz = 2 
      else if (ixyz == 2) then

         if (icoor == 2) then
!           Split in z-Richtung -> verwende Ew_C
            do i = 2 - mbc, mx + mbc
               do k = 1, meqn
                  beta(k) = 0.d0
                  do j = 1, meqn
                     beta(k) = beta(k) + Rinv_C(k,j) * bsasdq(i,j)
                  end do
               end do

               do m = 1, meqn
                  do mw = 1, mwaves
                     wface = aux3(i,3,imp)
                     speed = Ew_C(mw) + wface

                     if (speed < 0.d0) then
                        cmbsasdq(i,m) = cmbsasdq(i,m)+ speed*beta(mw)*R_C(m,mw)
                     else
                        cpbsasdq(i,m) = cpbsasdq(i,m)+ speed*beta(mw)*R_C(m,mw)
                     end if
                  end do
               end do
            end do

         else if (icoor == 3) then
!           Split in x-Richtung -> verwende Ew_A
            do i = 2 - mbc, mx + mbc
               do k = 1, meqn
                  beta(k) = 0.d0
                  do j = 1, meqn
                     beta(k) = beta(k) + Rinv_A(k,j) * bsasdq(i,j)
                  end do
               end do

               do m = 1, meqn
                  do mw = 1, mwaves
                     uface = aux1(i,1,imp)
                     speed = Ew_A(mw) + uface

                     if (speed < 0.d0) then
                        cmbsasdq(i,m) = cmbsasdq(i,m)+ speed*beta(mw)*R_A(m,mw)
                     else
                        cpbsasdq(i,m) = cpbsasdq(i,m)+ speed*beta(mw)*R_A(m,mw)
                     end if
                  end do
               end do
            end do
         end if

!     Case 3: ixyz = 3 
      else if (ixyz == 3) then

         if (icoor == 2) then
!           Split in x-Richtung -> verwende Ew_A
            do i = 2 - mbc, mx + mbc
               do k = 1, meqn
                  beta(k) = 0.d0
                  do j = 1, meqn
                     beta(k) = beta(k) + Rinv_A(k,j) * bsasdq(i,j)
                  end do
               end do

               do m = 1, meqn
                  do mw = 1, mwaves
                     uface = aux1(i,1,imp)
                     speed = Ew_A(mw) + uface

                     if (speed < 0.d0) then
                        cmbsasdq(i,m) = cmbsasdq(i,m)+ speed*beta(mw)*R_A(m,mw)
                     else
                        cpbsasdq(i,m) = cpbsasdq(i,m)+ speed*beta(mw)*R_A(m,mw)
                     end if
                  end do
               end do
            end do

         else if (icoor == 3) then
!           Split in y-Richtung -> verwende Ew_B
            do i = 2 - mbc, mx + mbc
               do k = 1, meqn
                  beta(k) = 0.d0
                  do j = 1, meqn
                     beta(k) = beta(k) + Rinv_B(k,j) * bsasdq(i,j)
                  end do
               end do

               do m = 1, meqn
                  do mw = 1, mwaves
                     vface = aux2(i,2,imp)
                     speed = Ew_B(mw) + vface

                     if (speed < 0.d0) then
                        cmbsasdq(i,m) = cmbsasdq(i,m)+ speed*beta(mw)*R_B(m,mw)
                     else
                        cpbsasdq(i,m) = cpbsasdq(i,m)+ speed*beta(mw)*R_B(m,mw)
                     end if
                  end do
               end do
            end do
         end if

      end if
        
      return 
      end 
