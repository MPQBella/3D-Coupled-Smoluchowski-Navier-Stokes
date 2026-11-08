      subroutine setprob
      implicit double precision (a-h,o-z)
      
      integer, parameter :: n = 6 ! Number of Basis functions
      
      common /compro/ pi2
      common /comsrc/ eta
      
      common /RandRinvA/ R_A(n,n), Rinv_A(n,n)
      common /RandRinvB/ R_B(n,n), Rinv_B(n,n)
      common /RandRinvC/ R_C(n,n), Rinv_C(n,n)
      common /Evalue/ Ew_A(n), Ew_B(n), Ew_C(n)

      open( 20, file='./Mom/Mat/R_wx_A2_values.txt', status='old')
      open( 30, file='./Mom/Mat/inv_R_wx_A2_values.txt', status='old')
      open( 40, file='./Mom/Mat/sort_eigenvalue_wx_A2.txt', status='old')
      
      open( 50, file='./Mom/Mat/R_Bmatrix_A2.txt', status='old')
      open( 60, file='./Mom/Mat/inv_R_Bmatrix_A2.txt', status='old')
      open( 70, file='./Mom/Mat/sort_eigenvalue_Bmatrix_A2.txt', status='old')
      
      open( 80, file='./Mom/Mat/R_Cmatrix_A2.txt', status='old')
      open( 90, file='./Mom/Mat/inv_R_Cmatrix_A2.txt', status='old')
      open(100, file='./Mom/Mat/sort_eigenvalue_Cmatrix_A2.txt', status='old')

      ! Matrices:
      call read_matrix(20, R_A,    n) ; call read_matrix(50, R_B,    n) ; call read_matrix(80, R_C,    n)
      call read_matrix(30, Rinv_A, n) ; call read_matrix(60, Rinv_B, n) ; call read_matrix(90, Rinv_C, n)
       
      ! Eigenvalues:
      
      read( 40, *) Ew_A ; close( 40)
      read( 70, *) Ew_B ; close( 70)
      read(100, *) Ew_C ; close(100)

      open(unit=7,file='setprob.data',status='old',form='formatted')

      pi2 = 8d0*datan(1d0)  ! = 2 * pi

      read(7,*) ! skip ro (unused legacy parameter)
      read(7,*) ! skip delta (unused legacy parameter)
      read(7,*) ! skip iflag (unused legacy parameter)
      read(7,*) eta
      
      close(7)
            
      return
      end
      
!     #######################################      
      
      ! Auxiliary routine to read in matrices
      
      subroutine read_matrix(unit, A, n)
      
      implicit none
      
      integer unit, n, i
      double precision A(n,n)

      do i = 1, n
      
        read(unit,*) A(i,1:n)
        
      enddo
      
      close(unit)
      
      end
