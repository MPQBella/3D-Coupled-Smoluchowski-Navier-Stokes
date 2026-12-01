      program driver

      implicit double precision (a-h,o-z)

      integer, parameter :: mbc  = 2    ! Number of ghost cells
      integer, parameter :: mvel = 3    ! Velocities in x, y and z-direction
      integer, parameter :: mwaves2 = 1 ! One wave in navier stokes solver
      integer, parameter :: mcapa = 0   ! Capacity function index                 ( method(6) in orginal code, is fixed here )
      integer, parameter :: maux = 3    ! Face velocities in x, y and z-direction ( method(7) in orginal code, is fixed here )

      integer :: maxmx, maxmy, maxmz
      integer :: N_order, meqn, mwaves1, ios, mwork
      integer :: maxdim, maxmxyz

      double precision, allocatable :: q(:,:,:,:)
      double precision, allocatable :: uvw(:,:,:,:)
      double precision, allocatable :: aux(:,:,:,:)

      double precision, allocatable :: work(:)

!     Read grid dimensions from claw3ez.data
      maxmx = 128
      maxmy = 128
      maxmz = 128
      open(unit=55, file='claw3ez.data', status='old', form='formatted', iostat=ios)
      if (ios .eq. 0) then
         read(55, *, iostat=ios) maxmx
         read(55, *, iostat=ios) maxmy
         read(55, *, iostat=ios) maxmz
         close(55)
      end if

!     Read moment truncation order N from setprob.data
      N_order = 1
      open(unit=7, file='setprob.data', status='old', form='formatted', iostat=ios)
      if (ios .eq. 0) then
         read(7, *, iostat=ios) N_order
         close(7)
         if (ios .ne. 0 .or. N_order .lt. 1 .or. N_order .gt. 7) then
            write(6,*) 'Warning: Invalid or missing N_order in setprob.data. Defaulting to N=1.'
            N_order = 1
         end if
      else
         write(6,*) 'Warning: Could not open setprob.data. Defaulting to N=1.'
      end if

      meqn = (N_order + 1) * (2 * N_order + 1)
      mwaves1 = meqn  ! Number of waves in moment system == Number of equations

      write(6,'(A,I0,A,I0,A)') 'Driver: Initializing with N = ', N_order, &
                               ' (meqn = ', meqn, ' moments).'

      allocate(q(1-mbc:maxmx+mbc, 1-mbc:maxmy+mbc, 1-mbc:maxmz+mbc, meqn))
      allocate(uvw(1-mbc:maxmx+mbc, 1-mbc:maxmy+mbc, 1-mbc:maxmz+mbc, mvel))
      allocate(aux(1-mbc:maxmx+mbc, 1-mbc:maxmy+mbc, 1-mbc:maxmz+mbc, maux))

      maxdim = max(mvel, meqn)
      maxmxyz = max(maxmx, maxmy, maxmz)
      
      mwork = (maxmxyz + 2*mbc)*(46*maxdim + mwaves1 + maxdim*mwaves1 + 9*maux + 3) &
        + 2 * (maxmx + 2*mbc) * (maxmy + 2*mbc) * (maxmz + 2*mbc) * maxdim

      allocate(work(mwork))
      
      call claw3ez(maxmx,maxmy,maxmz,meqn,mvel,mwaves1,mwaves2,mbc,mcapa,maux,mwork,q,uvw,work,aux)

      deallocate(work)
      deallocate(aux)
      deallocate(uvw)
      deallocate(q)

      stop 
      end program driver
