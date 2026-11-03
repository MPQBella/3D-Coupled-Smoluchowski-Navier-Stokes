!     =========================================================================================================
      subroutine navsto(maxmx,maxmy,maxmz,mvel,mwaves,mbc,mx,my,mz,mom1st,uvw,xlower,ylower,zlower,dx,dy,dz,dt, &
                        cflv,nv,method,mthlim,mthbc,work,mwork,info,rpn3,rpt3,rptt3)
!     =========================================================================================================

!     Solve the 3D incompressible Navier-Stokes equations for one time step.
!
!     uvw: Cell-averaged fluid velocity components (u, v, w).
!     mom1st: Zeroth moment of the particle distribution.
!     aux: Auxiliary array containing fluid velocity components.
!     phi: Scalar potential used in the projection step.

      implicit double precision (a-h,o-z)
      external rpn3, rpt3, rptt3
      
      double precision, intent(in)    :: mom1st(1-mbc:maxmx+mbc, 1-mbc:maxmy+mbc, 1-mbc:maxmz+mbc)
      double precision, intent(inout) :: uvw(1-mbc:maxmx+mbc, 1-mbc:maxmy+mbc, 1-mbc:maxmz+mbc, mvel)
      
      double precision aux(1-mbc:maxmx+mbc, 1-mbc:maxmy+mbc, 1-mbc:maxmz+mbc, mvel)
      double precision phi(1-mbc:maxmx+mbc, 1-mbc:maxmy+mbc, 1-mbc:maxmz+mbc)
      
      dimension work(mwork)
      dimension mthlim(mwaves), method(7), dtv(5), cflv(4), nv(2), mthbc(6)
      
      maxm = max0(maxmx, maxmy, maxmz)
      maux = method(7) 


      if ( method(5) .lt. 2 ) then
      
        narray = 1   ! only need one qwork array
        
      else
      
        narray = 2   ! need two qwork arrays for Strang splitting
          
      endif

      mwork0 = ( maxm+2*mbc )*( 46*mvel + mwaves + mvel*mwaves + 9*maux + 3 ) &
     &       + narray * ( maxmx + 2*mbc ) * ( maxmy + 2*mbc ) * ( maxmz + 2*mbc ) * mvel

      if ( mwork .lt. mwork0 ) then
      
        info = 4
         
        write(6,*) 'CLAW3 ERROR... mwork should be increased to ', mwork0
        
        return 
         
      endif

!      partition work array into pieces needed for local storage in 
!      step3 routine. Find starting index of each piece:

      i0qadd   = 1
      i0fadd   = i0qadd   +   (maxm+2*mbc)*mvel
      i0gadd   = i0fadd   +   (maxm+2*mbc)*mvel
      i0hadd   = i0gadd   + 6*(maxm+2*mbc)*mvel
      i0q1d    = i0hadd   + 6*(maxm+2*mbc)*mvel
      i0dtdx1d = i0q1d    +   (maxm+2*mbc)*mvel
      i0dtdy1d = i0dtdx1d +   (maxm+2*mbc)
      i0dtdz1d = i0dtdy1d +   (maxm+2*mbc)
      i0qwrk1  = i0dtdz1d +   (maxm+2*mbc)

      nqwork = (maxmx + 2*mbc) * (maxmy + 2*mbc) * (maxmz + 2*mbc) * mvel  ! size of q array
     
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

!     Apply boundary conditions

      call bc3(maxmx,maxmy,maxmz,mvel,mbc,mx,my,mz,xlower,ylower,zlower,dx,dy,dz,uvw,maux,aux,told,dt,mthbc)

      if ( method(5) .eq. 2 ) then
         
!      with Strang splitting for source term:
!      First need to store solution before taking
!      step on source terms in case we need to redo everything with
!      a smaller time step if the Courant number is too large in 
!      subroutine step2.

        call copy3(maxmx,maxmy,maxmz,mvel,mbc,uvw,work(i0qwrk2))

        dt2 = dt/2 ! source terms over a half time step:

        call src3_navsto(maxmx,maxmy,maxmz,mvel,mbc,mx,my,mz,dx,dy,dz,dt2,mom1st,uvw) ! Diffusion part with dt/2

      endif

!      copy q into qwork1.  q is updated in step2 and qwork1 is
!      preserved to provide data for Riemann problems.
!      qwork1 can also be used to restart if the Courant number is 
!      too large, unless Strang splitting is used in which case we
!      must use the values already stored above before
!      taking the source term step.

!      take one step on the conservation law:

      call copy3(maxmx,maxmy,maxmz,mvel,mbc,uvw,work(i0qwrk1))

!  ---
!     projection step.
!  ---

      call bc3(maxmx,maxmy,maxmz,mvel,mbc,mx,my,mz,xlower,ylower,zlower,dx,dy,dz,uvw,maux,aux,told,dt,mthbc)
      
      call projection(maxmx,maxmy,maxmz,mbc,mx,my,mz,xlower,ylower,zlower,maux,mvel,dx,dy,dz,dt,told,uvw,aux,mthbc,phi)
      
!  ---
!     update cell center uvw values
!  ---

      call div_free_cell_ave(maxmx,maxmy,maxmz,mvel,mbc,mx,my,mz,dx,dy,dz,phi,uvw)
         
      call bc3(maxmx,maxmy,maxmz,mvel,mbc,mx,my,mz,xlower,ylower,zlower,dx,dy,dz,uvw,maux,aux,told,dt,mthbc)
         
!  ---
!      Advection part
!  ---

      if ( method(3) .ge. 0 ) then
		
        call  step3(maxm,maxmx,maxmy,maxmz,mvel,mwaves,mbc,mx,my,mz,work(i0qwrk1),uvw,aux,dx,dy,dz,dt,method,mthlim,cfl,          &
                    work(i0qadd),work(i0fadd),work(i0gadd),work(i0hadd),work(i0q1d),work(i0dtdx1d),work(i0dtdy1d),work(i0dtdz1d), &
                    work(i0aux1),work(i0aux2),work(i0aux3),maux,work(i0next),mwork1,rpn3,rpt3,rptt3) 
                      
      else 
         
        call dimsp3(maxm,maxmx,maxmy,maxmz,mvel,mwaves,mbc,mx,my,mz,work(i0qwrk1),uvw,aux,dx,dy,dz,dt,method,mthlim,cfl,cflv,     &
                    work(i0qadd),work(i0fadd),work(i0gadd),work(i0hadd),work(i0q1d),work(i0dtdx1d),work(i0dtdy1d),work(i0dtdz1d), &
                    work(i0aux1),work(i0aux2),work(i0aux3),maux,work(i0next),mwork1,rpn3,rpt3,rptt3)
         
      endif        
      
      call bc3(maxmx,maxmy,maxmz,mvel,mbc,mx,my,mz,xlower,ylower,zlower,dx,dy,dz,uvw,maux,aux,told,dt,mthbc)
      
!   ################ CFL check ###########################           
                    
!   # check to see if the Courant number was too large:

!      if ( cfl .le. cflv(1) ) then

!        cflmax = dmax1(cfl,cflmax) ! accept this step
              
!      else
         
!   # Reject this step.  Reset q to qwork from previous time:
!   # Note that i0qwrk2 points to work space where previous
!   # solution is stored in all cases method(5) = 0,1, or 2. 
           
!        call copy3(maxmx,maxmy,maxmz,mvel,mbc,work(i0qwrk2),uvw)
           
!        if ( method(4) .eq. 1 ) then
           
!   # verbose mode

!          write(6,602)
!  602     format('CLAW3 rejecting step... Courant number too large')
  
!        endif

!        if ( method(1) .eq. 1 ) then
           
!   # if variable dt, go back and take a smaller step.

!          dt = dmin1(dtv(2), dt * cflv(2)/cfl)
            
!          return
                  
!        else
           
!   # if fixed dt, give up and return

!          cflmax = dmax1(cfl,cflmax)
             
!          return
                  
!        endif
           
!      endif
        
!   ######################################################         

!     # claw3 step is accepted
!     # now apply source terms:

!     Nochmal Wärmeleitung dt/2
 
      if     ( method(5) .eq. 2 ) then
          
!     # source terms over a second half time step for Strang splitting:
!     # Note it is not so clear what time t should be used here if
!     # the source terms are time-dependent!
             
        call src3_navsto(maxmx,maxmy,maxmz,mvel,mbc,mx,my,mz,dx,dy,dz,dt2,mom1st,uvw) ! Diffusion part with dt/2
     
      elseif ( method(5) .eq. 1 ) then
         
!     # source terms over a full time step:

        call src3_navsto(maxmx,maxmy,maxmz,mvel,mbc,mx,my,mz,dx,dy,dz,dt ,mom1st,uvw) ! Diffusion part with dt
     
      endif
         
!     # extend data from grid to bordering boundary cells:

      call bc3(maxmx,maxmy,maxmz,mvel,mbc,mx,my,mz,xlower,ylower,zlower,dx,dy,dz,uvw,maux,aux,told,dt,mthbc)

!  ---
!      projection step.
!  ---

      call projection(maxmx,maxmy,maxmz,mbc,mx,my,mz,xlower,ylower,zlower,maux,mvel,dx,dy,dz,dt,told,uvw,aux,mthbc,phi)     

!  ---
!      update cell center q values
!  ---

      call div_free_cell_ave(maxmx,maxmy,maxmz,mvel,mbc,mx,my,mz,dx,dy,dz,phi,uvw)
         
      call bc3(maxmx,maxmy,maxmz,mvel,mbc,mx,my,mz,xlower,ylower,zlower,dx,dy,dz,uvw,maux,aux,told,dt,mthbc)

!      ================================================================
          
!      tend = t
!      cflv(3) = cflmax
!      cflv(4) = cfl
!      dtv(3) = dtmin
!      dtv(4) = dtmax
!      dtv(5) = dt
!
      return 
      end
