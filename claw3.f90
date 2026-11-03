!     =========================================================================================================
      subroutine claw3(maxmx,maxmy,maxmz,meqn,mvel,mwaves1,mwaves2,mbc,mx,my,mz,q,uvw,aux,xlower,ylower,zlower,dx,dy,dz, &
                       tstart,tend,dtv,cflv,nv,method,mthlim1,mthlim2,mthbc,work,mwork,info,                             &
                       rpn3_mom,rpt3_mom,rptt3_mom,rpn3_navsto,rpt3_navsto,rptt3_navsto)
!     =========================================================================================================


!     Time integration of the coupled 3D Smoluchowski-Navier-Stokes system
!
!     q: Cell-averaged moments of the particle distribution
!     uvw: Cell-averaged fluid velocity components (u, v, w)
!     aux: Auxiliary array used by the Riemann solvers
!     work: Workspace for temporary arrays
!     dt: Time-step size

      implicit double precision (a-h,o-z)
      external rpn3_mom, rpt3_mom, rptt3_mom
      external rpn3_navsto, rpt3_navsto, rptt3_navsto
      
      dimension    q(1-mbc:maxmx+mbc, 1-mbc:maxmy+mbc, 1-mbc:maxmz+mbc, meqn)
      dimension  uvw(1-mbc:maxmx+mbc, 1-mbc:maxmy+mbc, 1-mbc:maxmz+mbc, mvel)
      
      dimension  uvw_old(1-mbc:maxmx+mbc, 1-mbc:maxmy+mbc, 1-mbc:maxmz+mbc, mvel)
            
      dimension  aux(1-mbc:maxmx+mbc, 1-mbc:maxmy+mbc, 1-mbc:maxmz+mbc, *)
      
      dimension work(mwork)
      dimension mthlim1(mwaves1), mthlim2(mwaves2)
      dimension method(7), dtv(5), cflv(4), nv(2), mthbc(6)
      
      common /comxyt/ dtcom, dxcom, dycom, dzcom, tcom, icom, jcom, kcom

      maxm = max0(maxmx, maxmy, maxmz)

      info = 0
      t = tstart 
      maxn = nv(1)
      dt = dtv(1)   !# initial dt
      cflmax = 0d0
      dtmin = dt
      dtmax = dt
      nv(2) = 0
      maux = method(7) 
      
      uvw_old = uvw

!     # fixed size time steps.  Compute the number of steps:

      if (method(1) .eq. 0) then

        if (tend .lt. tstart) then
         
          maxn = 1 !single step mode 
              
        else
         
          maxn = nint((tend - tstart) / dt)

          if (dabs(maxn*dt - (tend-tstart)) .gt. 1d-5*(tend-tstart)) then ! dt doesn't divide time interval integer number of times

            info = 2
            
            write(6,*) 'CLAW3 ERROR... dt does not divide (tend-tstart)'
            go to 900
                 
          endif
                 
        endif
        
      endif

      if ( method(1) .eq. 1 .and. cflv(2) .gt. cflv(1) ) then
      
        info = 3
         
        write(6,*) 'CLAW3 ERROR...  cflv(2) > cflv(1)'
        go to 900
         
      endif

      if ( method(6) .gt. method(7) ) then
      
        info = 5
         
        write(6,*) 'CLAW3 ERROR...  method(6) > method(7)'
        go to 900
         
      endif

      if ( method(5) .lt. 2 ) then
      
        narray = 1   ! only need one qwork array
        
      else
      
        narray = 2   ! need two qwork arrays for Strang splitting
          
      endif

      mwork0 = ( maxm+2*mbc )*( 46*meqn + mwaves1 + meqn*mwaves1 + 9*maux + 3 ) &
     &       + narray * ( maxmx + 2*mbc ) * ( maxmy + 2*mbc ) * ( maxmz + 2*mbc ) * meqn

      if (mwork .lt. mwork0) then
      
        info = 4
         
        write(6,*) 'CLAW3 ERROR... mwork should be increased to ', mwork0
        go to 900
         
      endif

!     # partition work array into pieces needed for local storage in 
!     # step3 routine. Find starting index of each piece:

      i0qadd   = 1
      i0fadd   = i0qadd   +   (maxm+2*mbc)*meqn
      i0gadd   = i0fadd   +   (maxm+2*mbc)*meqn
      i0hadd   = i0gadd   + 6*(maxm+2*mbc)*meqn
      i0q1d    = i0hadd   + 6*(maxm+2*mbc)*meqn
      i0dtdx1d = i0q1d    +   (maxm+2*mbc)*meqn
      i0dtdy1d = i0dtdx1d +   (maxm+2*mbc)
      i0dtdz1d = i0dtdy1d +   (maxm+2*mbc)
      i0qwrk1  = i0dtdz1d +   (maxm+2*mbc)

      nqwork = (maxmx + 2*mbc) * (maxmy + 2*mbc) * (maxmz + 2*mbc) * meqn  ! size of q array
     
      if ( method(5) .lt. 2 ) then
      
        i0qwrk2 = i0qwrk1           ! qwrk2 points to same storage as qwrk1
          
      else
      
        i0qwrk2 = i0qwrk1 + nqwork  ! second qwork array with source term
          
      endif

      i0aux1 = i0qwrk2 + nqwork
      i0aux2 = i0aux1  + 3*(maxm+2*mbc)*maux
      i0aux3 = i0aux2  + 3*(maxm+2*mbc)*maux

      i0next = i0aux3  + 3*(maxm+2*mbc)*maux  ! next free space
      mused  = i0next  - 1                    ! space already used
      mwork1 = mwork   - mused                ! remaining space (passed to step3)
      
!     -----------
!     Main time-stepping loop.
!     -----------

      if ( maxn .eq. 0 ) go to 900
      
      do 100 n = 1, maxn

         told = t   !# time at beginning of time step.

!        # adjust dt to hit tend exactly if we're near end of computation
!        #  (unless tend < tstart, which is a flag to take only a single step)

         if ( told+dt .gt. tend .and. tstart .lt. tend ) dt = tend - told

   40    continue ! Go here again, if time step was to big

         tcom = told
         dtcom = dt
         dxcom = dx
         dycom = dy
         dzcom = dz
         
!       ================================================================
!
!        -------------------------
!        # main steps in algorithm
!        -------------------------
!
!        # extend data from grid to bordering boundary cells:

         call bc3(maxmx,maxmy,maxmz,meqn,mbc,mx,my,mz,xlower,ylower,zlower,dx,dy,dz,q,maux,aux,told,dt,mthbc)

         if ( method(5) .eq. 2 ) then
         
!        # with Strang splitting for source term:
!        # First need to store solution before taking
!        # step on source terms in case we need to redo everything with
!        # a smaller time step if the Courant number is too large in 
!        # subroutine step2.

           call copy3(maxmx,maxmy,maxmz,meqn,mbc,q,work(i0qwrk2))

           dt2 = dt/2 ! source terms over a half time step:

           call src3_mom(maxmx,maxmy,maxmz,meqn,mvel,mbc,mx,my,mz,dx,dy,dz,q,uvw,maux,aux,dt2) ! Diffusion part with dt/2

         endif
         
         call bc3(maxmx,maxmy,maxmz,meqn,mbc,mx,my,mz,xlower,ylower,zlower,dx,dy,dz,q,maux,aux,told,dt,mthbc)

!  ---
!       Navier-Stokes: Depends only on first moment
!       Solve the Navier-Stokes equations for half a time step.		
!  ---
         call navsto(maxmx,maxmy,maxmz,mvel,mwaves2,mbc,mx,my,mz,q(:,:,:,1),uvw,xlower,ylower,zlower,dx,dy,dz, &
                     dt/2,cflv,nv,method,mthlim2,mthbc,work,mwork,info,rpn3_navsto,rpt3_navsto,rptt3_navsto)

! #########################################################################

!  ---
!        # Advection part
!  ---

!        # copy q into qwork1.  q is updated in step2 and qwork1 is
!        # preserved to provide data for Riemann problems.
!        # qwork1 can also be used to restart if the Courant number is 
!        # too large, unless Strang splitting is used in which case we
!        # must use the values already stored above before
!        # taking the source term step.

!        # take one step on the conservation law:

         call copy3(maxmx,maxmy,maxmz,meqn,mbc,q,work(i0qwrk1))

         if ( method(3) .ge. 0 ) then

         call  step3(maxm,maxmx,maxmy,maxmz,meqn,mwaves1,mbc,mx,my,mz,work(i0qwrk1),q,aux,dx,dy,dz,dt,method,mthlim1,cfl,          &
                     work(i0qadd),work(i0fadd),work(i0gadd),work(i0hadd),work(i0q1d),work(i0dtdx1d),work(i0dtdy1d),work(i0dtdz1d), &
                     work(i0aux1),work(i0aux2),work(i0aux3),maux,work(i0next),mwork1,rpn3_mom,rpt3_mom,rptt3_mom) 
                      
         else 
         
         call dimsp3(maxm,maxmx,maxmy,maxmz,meqn,mwaves1,mbc,mx,my,mz,work(i0qwrk1),q,aux,dx,dy,dz,dt,method,mthlim1,cfl,cflv,     &
                     work(i0qadd),work(i0fadd),work(i0gadd),work(i0hadd),work(i0q1d),work(i0dtdx1d),work(i0dtdy1d),work(i0dtdz1d), &
                     work(i0aux1),work(i0aux2),work(i0aux3),maux,work(i0next),mwork1,rpn3_mom,rpt3_mom,rptt3_mom)
         
         endif             
         
         call bc3(maxmx,maxmy,maxmz,meqn,mbc,mx,my,mz,xlower,ylower,zlower,dx,dy,dz,q,maux,aux,told,dt,mthbc)
           
         t = told + dt

         if ( method(4) .eq. 1 ) then

!        # verbose mode
           write(6,601) n,cfl,dt,t
  601      format('CLAW3... Step',i6,'   Courant number =',f6.3,'  dt =',d12.4,'  t =',d12.4)
  
         endif

!        # check to see if the Courant number was too large:

         if ( cfl .le. cflv(1) ) then

           cflmax = dmax1(cfl,cflmax) ! accept this step
              
         else
         
!        # Reject this step.  Reset q to qwork from previous time:
!        # Note that i0qwrk2 points to work space where previous
!        # solution is stored in all cases method(5) = 0,1, or 2. 

           t = told
           
           call copy3(maxmx,maxmy,maxmz,meqn,mbc,work(i0qwrk2),q)
           uvw = uvw_old
           
           if ( method(4) .eq. 1 ) then
           
!          # verbose mode
             write(6,602)
  602        format('CLAW3 rejecting step... Courant number too large')
  
           endif

           if ( method(1) .eq. 1 ) then
           
!          # if variable dt, go back and take a smaller step.

             dt = dmin1(dtv(2), dt * cflv(2)/cfl)
             go to 40
                  
           else
           
!          # if fixed dt, give up and return

             cflmax = dmax1(cfl,cflmax)
             go to 900
                  
           endif
           
         endif
         
!        Solve the Navier-Stokes equations for half a time step.

         call navsto(maxmx,maxmy,maxmz,mvel,mwaves2,mbc,mx,my,mz,q(:,:,:,1),uvw,xlower,ylower,zlower,dx,dy,dz, &
                     dt/2,cflv,nv,method,mthlim2,mthbc,work,mwork,info,rpn3_navsto,rpt3_navsto,rptt3_navsto)

! ###########################################         

!        # claw3 step is accepted
!        # now apply source terms:
 
         if     ( method(5) .eq. 2 ) then
         
!        # source terms over a second half time step for Strang splitting:
!        # Note it is not so clear what time t should be used here if
!        # the source terms are time-dependent!
             
           call src3_mom(maxmx,maxmy,maxmz,meqn,mvel,mbc,mx,my,mz,dx,dy,dz,q,uvw,maux,aux,dt2) ! Diffusion part with dt/2

         elseif ( method(5) .eq. 1 ) then
         
!        # source terms over a full time step:

           call src3_mom(maxmx,maxmy,maxmz,meqn,mvel,mbc,mx,my,mz,dx,dy,dz,q,uvw,maux,aux,dt ) ! Diffusion part with dt
     
         endif
         
!        # extend data from grid to bordering boundary cells:

         call bc3(maxmx,maxmy,maxmz,meqn,mbc,mx,my,mz,xlower,ylower,zlower,dx,dy,dz,q,maux,aux,told,dt,mthbc)

!      ================================================================

         if ( method(1) .eq. 1 ) then
         
!        # choose new time step if variable time step

           if ( cfl .eq. 0d0 ) then 
            
             dt = dtv(2)
                
           else
            
             dt = dmin1(dtv(2), dt * cflv(2)/cfl)
                
           endif
              
           dtmin = dmin1(dt,dtmin)
           dtmax = dmax1(dt,dtmax)
            
         endif

!        # see if we are done:

         nv(2) = nv(2) + 1
         if ( t .ge. tend )  go to 900
         
  100    continue

  900    continue

!      # return information

       if ( method(1) .eq. 1 .and. t .lt. tend .and. nv(2) .eq. maxn ) then
       
!      # too many timesteps

         write(6,*) 'CLAW3 ERROR...  too many timesteps'
         info = 11
          
       endif
          
       if ( method(1) .eq. 0 .and. cflmax .gt. cflv(1) ) then
       
!      # Courant number too large with fixed dt

         write(6,*) 'CLAW3 ERROR...  Courant number too large'
         info = 12
         
       endif
          
       tend = t
       cflv(3) = cflmax
       cflv(4) = cfl
       dtv(3) = dtmin
       dtv(4) = dtmax
       dtv(5) = dt
!
       return 
       end
