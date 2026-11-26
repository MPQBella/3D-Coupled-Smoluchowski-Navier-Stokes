!     Common block for storing the eigenvalues and eigenvector
!     matrices of the moment transport matrices A, B, and C (N=1..7, up to 120 moments)
      integer, parameter :: MAX_MOM = 120
      integer :: N_order, meqn_mom
      double precision :: R_A(MAX_MOM, MAX_MOM), Rinv_A(MAX_MOM, MAX_MOM)
      double precision :: R_B(MAX_MOM, MAX_MOM), Rinv_B(MAX_MOM, MAX_MOM)
      double precision :: R_C(MAX_MOM, MAX_MOM), Rinv_C(MAX_MOM, MAX_MOM)
      double precision :: Ew_A(MAX_MOM), Ew_B(MAX_MOM), Ew_C(MAX_MOM)
      common /moments_comm/ R_A, Rinv_A, R_B, Rinv_B, R_C, Rinv_C, &
                            Ew_A, Ew_B, Ew_C, N_order, meqn_mom

