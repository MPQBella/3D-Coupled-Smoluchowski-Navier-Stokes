      subroutine setprob
      implicit double precision (a-h,o-z)
      include 'moments.i'
      
      common /compro/ pi2
      common /comsrc/ eta, Dr, delta

      open(unit=7, file='setprob.data', status='old', form='formatted')
      read(7,*) N_order
      read(7,*) eta
      read(7,*) Dr
      read(7,*) delta
      close(7)

      pi2 = 8d0*datan(1d0)  ! = 2 * pi

      call load_moments_system(N_order)

      return
      end subroutine setprob
