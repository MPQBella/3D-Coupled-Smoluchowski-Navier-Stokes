!     =================================================================================================================
      subroutine claw3ez(maxmx,maxmy,maxmz,meqn,mvel,mwaves1,mwaves2,mbc,maux,mwork,mthlim1,mthlim2,q,uvw,work,aux,phi)
!     =================================================================================================================

!     q: Cell-averaged particle moments
!     uvw: Cell-averaged fluid velocity components
!     aux: Auxiliary array for the Riemann solvers
!     phi: Scalar potential for the projection method
!     work: Workspace for temporary arrays

      implicit double precision (a-h,o-z)
      
      external rpn3_mom,    rpt3_mom,    rptt3_mom
      external rpn3_navsto, rpt3_navsto, rptt3_navsto

      dimension   q(1-mbc:maxmx+mbc, 1-mbc:maxmy+mbc, 1-mbc:maxmz+mbc, meqn) 
      dimension uvw(1-mbc:maxmx+mbc, 1-mbc:maxmy+mbc, 1-mbc:maxmz+mbc, mvel)
      
      dimension  aux(1-mbc:maxmx+mbc, 1-mbc:maxmy+mbc, 1-mbc:maxmz+mbc, maux)
      dimension  phi(1-mbc:maxmx+mbc, 1-mbc:maxmy+mbc, 1-mbc:maxmz+mbc)
     
      dimension work(mwork)
      dimension mthlim1(mwaves1), mthlim2(mwaves2)

      dimension method(7), dtv(5), cflv(4), nv(2), mthbc(6)
      dimension tout(100)

      common /restrt_block/ tinitial, iframe

      open(55,file='claw3ez.data',status='old',form='formatted')
      open(10,file='fort.info',status='unknown',form='formatted')

!     # Read the input in standard form from claw3ez.data:

!     domain variables

      read(55,*) mx ; read(55,*) my ; read(55,*) mz

!     i/o variables

      read(55,*) nout ; read(55,*) outstyle
      
      if     ( outstyle .eq. 1 ) then
      
        read(55,*) tfinal
        nstepout = 1
          
      elseif ( outstyle .eq. 2 ) then
      
        read(55,*) (tout(i), i=1,nout)
        nstepout = 1
          
      elseif ( outstyle .eq. 3 ) then
      
        read(55,*) nstepout, nstop
        nout = nstop
          
      endif

!     timestepping variables

      read(55,*) dtv(1)  ; read(55,*) dtv(2)
      read(55,*) cflv(1) ; read(55,*) cflv(2)
      read(55,*) nv(1)

!     input parameters for clawpack routines

      do i = 1, 7
      
        read(55,*) method(i) 

      enddo
      
      read(55,*) meqn1 ; read(55,*) mvel1
      
      read(55,*) mwaves1c
      read(55,*) (mthlim1(mw), mw=1,mwaves1c)

      read(55,*) mwaves2c
      read(55,*) (mthlim2(mw), mw=1,mwaves2c)

      read(55,*) t0
      read(55,*) xlower ; read(55,*) xupper
      read(55,*) ylower ; read(55,*) yupper
      read(55,*) zlower ; read(55,*) zupper

      read(55,*) mbc1  
      
      do i = 1, 6
      
        read(55,*) mthbc(i)
      
      enddo
      
      do i = 1, 5, 2
      
        if ( ( mthbc(i) .eq. 2 .and. mthbc(i+1) .ne. 2 ) .or. ( mthbc(i+1) .eq. 2 .and. mthbc(i) .ne. 2 ) ) then
        
         write(6,*) '*** ERROR ***  periodic boundary conditions'       
         stop
         
        endif
         
      enddo

!     # These values were passed in, but check for consistency:

      if ( method(7) .ne. maux ) then
      
         write(6,*) '*** ERROR ***  method(7) should equal maux'
         stop
         
      endif
      
      if ( meqn1 .ne. meqn ) then
      
         write(6,*) '*** ERROR ***  meqn set wrong in input or driver'
         stop
         
      endif
      
      if ( mvel1 .ne. mvel ) then
      
         write(6,*) '*** ERROR ***  mvel set wrong in input or driver'
         stop
         
      endif
      
      if ( mwaves1c .ne. mwaves1 .or. mwaves2c .ne. mwaves2 ) then
      
         write(6,*) '*** ERROR ***  mwaves set wrong in input or driver'
         stop
         
      endif
      
      if ( mbc1 .ne. mbc ) then
      
         write(6,*) '*** ERROR ***  mbc set wrong in input or driver'
         stop
         
      endif

!     check that enough storage has been allocated:

      narray = merge(1,2, method(5) .lt. 2 )

      maxm = max0(maxmx, maxmy, maxmz)
      
      mwork1 = (maxm + 2*mbc)*(46*meqn + mwaves1 + meqn*mwaves1 + 9*maux + 3) &
    + narray * (maxmx + 2*mbc) * (maxmy + 2*mbc) * (maxmz + 2*mbc) * meqn

      if ( mx .gt. maxmx .or. my .gt. maxmy .or. mz .gt. maxmz .or. mwork .lt. mwork1 ) then
     
!       insufficient storage

        maxmx1 = max0(mx,maxmx) ; maxmy1 = max0(my,maxmy) ; maxmz1 = max0(mz,maxmz)
        maxm1 = max0(maxmx1,maxmy1,maxmz1)

        mwork1 = (maxm1 + 2*mbc)*(46*meqn + mwaves1 + meqn*mwaves1 + 9*maux + 3) &
      + narray * (maxmx + 2*mbc) * (maxmy + 2*mbc) * (maxmz + 2*mbc) * meqn

         write(6,*) ' '
         write(6,*) '*** ERROR *** Insufficient storage allocated'
         write(6,*) 'Recompile after increasing values in driver.f:'
         
         write(6,611) maxmx1
         write(6,612) maxmy1
         write(6,613) maxmz1
         write(6,614) mwork1
         
 611     format(/,'parameter (maxmx = ',i5,')')
 612     format('parameter (maxmy = ',i5,')')
 613     format('parameter (maxmz = ',i5,')')
 614     format('parameter (mwork = ',i9,')',/)
 
         stop
         
      endif

      call chkmth(method,info)
      
      if ( info .eq. 6 ) stop

      write(6,*) 'running...'
      write(6,*) ' '

!     grid spacing

      dx = (xupper - xlower) / float(mx) ; dy = (yupper - ylower) / float(my) ; dz = (zupper - zlower) / float(mz)

!     time increments between outputing solution:

      if ( outstyle .eq. 1 ) dtout = (tfinal - t0) / float(nout)

!     call user's routine setprob to set any specific parameters or other initialization required

      call setprob

!     set aux array:

      if ( maux .gt. 0 )  then
      
        call setaux(maxmx,maxmy,maxmz,mbc,mx,my,mz,xlower,ylower,zlower,dx,dy,dz,maux,aux)
         
      endif

!     set initial conditions:

      call   q_init(maxmx,maxmy,maxmz,meqn,mbc,mx,my,mz,xlower,ylower,zlower,dx,dy,dz,q  ,maux,aux)
      call vel_init(maxmx,maxmy,maxmz,mvel,mbc,mx,my,mz,xlower,ylower,zlower,dx,dy,dz,uvw,maux,aux)

      call out3(maxmx,maxmy,maxmz,meqn,mvel,mbc,mx,my,mz,xlower,ylower,zlower,dx,dy,dz,q,uvw,t0,iframe,aux,maux)
      write(6,601) iframe, t0

!     ----------
!     Main loop:
!     ----------

      tend = t0
      n0   = iframe*nstepout + 1
      
      do n = n0, nout
      
        tstart = tend
         
        if ( outstyle .eq. 1 )  tend = tstart + dtout
        if ( outstyle .eq. 2 )  tend = tout(n)
        if ( outstyle .eq. 3 )  tend = tstart - 1.d0  ! single-step mode

        call claw3(maxmx,maxmy,maxmz,meqn,mvel,mwaves1,mwaves2,mbc,mx,my,mz,q,uvw,aux,xlower,ylower,zlower,dx,dy,dz, &
                   tstart,tend,dtv,cflv,nv,method,mthlim1,mthlim2,mthbc,work,mwork,info,                             &
                   rpn3_mom,rpt3_mom,rptt3_mom,rpn3_navsto,rpt3_navsto,rptt3_navsto)

!        # check to see if an error occured:

         if ( info .ne. 0 ) then
         
           write(6,*) 'claw3ez aborting: Error return from claw3',' with info =', info
           go to 999
            
         endif

         dtv(1) = dtv(5)  ! use final dt as starting value on next call

!        # output solution at this time
!        ------------------------------

!        # if outstyle=1 or 2, then nstepout=1 and we output every time
!        # we reach this point, since claw1 was called for the entire time
!        # increment between outputs.

!        # if outstyle=3 then we only output if we have taken nstepout
!        # time steps since the last output.

!        # iframe is the frame number used to form file names in out3

         if ( mod(n,nstepout) .eq. 0 ) then
         
           iframe = iframe + 1
           call out3(maxmx,maxmy,maxmz,meqn,mvel,mbc,mx,my,mz,xlower,ylower,zlower,dx,dy,dz,q,uvw,tend,iframe,aux,maux)

           write(6,601)   iframe, tend
           write(10,1010) tend, info, dtv(3), dtv(4), dtv(5), cflv(3) ,cflv(4), nv(2)
           
         endif

!        # formats for writing out information about this call to claw:

  601    format('CLAW3EZ: Frame ',i4,' matlab plot files done at time t =',d12.4,/)

 1010    format('tend =',d15.4,/,'info =',i5,/,'smallest dt =',d15.4,/,           &
                'largest dt =',d15.4,/, 'last dt =',d15.4,/,                      &
                'largest cfl =',d15.4,/,'last cfl =',d15.4,/,'steps taken =',i4,/)

        enddo

  999 continue

      return
      end
