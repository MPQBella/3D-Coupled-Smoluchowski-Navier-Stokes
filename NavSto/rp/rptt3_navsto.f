      subroutine rptt3_navsto(ixyz,icoor,maxm,meqn,mwaves,mbc,mx,
     &                  ql,qr,aux1,aux2,aux3,maux,imp,impt,bsasdq,
     &                  cmbsasdq,cpbsasdq)
c     ===========================================================
c
c     Double transverse Riemann solver for 3D advection equation.
c
c     ixyz   : normale Richtung (1=x, 2=y, 3=z)
c     icoor  : erste transversale Richtung, in der bsasdq bereits vorliegt
c     bsasdq : transversale Fluktuation (Ergebnis aus rpt3)
c
c
c     #               x-like direction   y-like direction   z-like direction
c     #      ixyz=1:        x                  y                  z
c     #      ixyz=2:        y                  z                  x
c     #      ixyz=3:        z                  x                  y
c
c     #    icoor indicates direction in which the transverse solve should
c     #         be performed.
c     #      icoor=2: split in the y-like direction.
c     #      icoor=3: split in the z-like direction.
c
c     #    For example,
c     #        ixyz=1, icoor=3 means bsasdq=B^*A^*\Dq, and should be
c     #                        split in z into
c     #                           cmbsasdq = C^-B^*A^*\Dq,
c     #                           cpbsasdq = C^+B^*A^*\Dq.
c     #
c     #        ixyz=2, icoor=3 means bsasdq=C^*B^*\Dq, and should be
c     #                        split in x into
c     #                           cmbsasdq = A^-C^*B^*\Dq,
c     #                           cpbsasdq = A^+C^*B^*\Dq.
c
c     #    The parameters imp and impt are generally needed only if aux
c     #    arrays are being used, in order to access the appropriate
c     #    variable coefficients:

c     #    imp =  1 if bsasdq = B^*A^- \Dq, a left-going flux difference
c     #           2 if bsasdq = B^*A^+ \Dq, a right-going flux difference
c     #    impt = 1 if bsasdq = B^-A^* \Dq, a down-going flux difference
c     #           2 if bsasdq = B^+A^* \Dq, an up-going flux difference
c
c     #    aux2(:,:,2) is a 1d slice of the aux array along the row
c     #                 where the data ql, qr lie.   
c     #    aux1(:,:,2) and aux3(:,:,2) are neighboring rows in the 
c     #                 y-like direction
c     #    aux2(:,:,1) and aux2(:,:,3) are neighboring rows in the 
c     #                z-like direction
c
c     aux1,aux2,aux3 : Hilfsfelder (Geschwindigkeiten u,v,w)
c                     an denselben Zellpositionen wie asdq
c
c
c      C^± ( B^± ( A^± Δq ) )
c
c    =============================================================

      implicit double precision (a-h,o-z)
      dimension       ql(1-mbc:maxm+mbc, meqn)
      dimension       qr(1-mbc:maxm+mbc, meqn)
      dimension   bsasdq(1-mbc:maxm+mbc, meqn)
      dimension cmbsasdq(1-mbc:maxm+mbc, meqn)
      dimension cpbsasdq(1-mbc:maxm+mbc, meqn)
      dimension     aux1(1-mbc:maxm+mbc, maux, 3)
      dimension     aux2(1-mbc:maxm+mbc, maux, 3)
      dimension     aux3(1-mbc:maxm+mbc, maux, 3)


      do i = 1-mbc, mx+mbc
         do m = 1, meqn
            cmbsasdq(i,m) = 0.d0
            cpbsasdq(i,m) = 0.d0
         enddo
      enddo

c     Bestimme y-like und z-like direction nach clawuser
      y_like = mod(ixyz,3) + 1
      z_like = mod(ixyz+1,3) + 1

c     Bestimme transversale Richtung wie in rpt3
      if (icoor .eq. 2) then
         iuvw = y_like
      else
         iuvw = z_like
      endif
      
      
      do i = 2-mbc, mx+mbc
         i1 = i - 2 + imp
         do m = 1, meqn
      if (icoor .eq. 2) then
         if (impt .eq. 1) then
            cmbsasdq(i,m) = dmin1(aux2(i1,iuvw,1),0.d0) * bsasdq(i,m)
            cpbsasdq(i,m) = dmax1(aux3(i1,iuvw,1),0.d0) * bsasdq(i,m)
         else
            cmbsasdq(i,m) = dmin1(aux2(i1,iuvw,3),0.d0) * bsasdq(i,m)
            cpbsasdq(i,m) = dmax1(aux3(i1,iuvw,3),0.d0) * bsasdq(i,m)
         endif
      else
         if (impt .eq. 1) then
            cmbsasdq(i,m) = dmin1(aux1(i1,iuvw,2),0.d0) * bsasdq(i,m)
            cpbsasdq(i,m) = dmax1(aux1(i1,iuvw,3),0.d0) * bsasdq(i,m)
         else
            cmbsasdq(i,m) = dmin1(aux3(i1,iuvw,2),0.d0) * bsasdq(i,m)
            cpbsasdq(i,m) = dmax1(aux3(i1,iuvw,3),0.d0) * bsasdq(i,m)
         endif
      endif
         enddo
      enddo

      return
      end

