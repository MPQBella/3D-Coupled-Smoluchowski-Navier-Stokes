subroutine read_matrix_file(filename, A, n, lda)
  implicit none
  character(len=*), intent(in) :: filename
  integer, intent(in) :: n, lda
  double precision, intent(out) :: A(lda, n)
  integer :: u, i, ios

  open(newunit=u, file=trim(filename), status='old', action='read', iostat=ios)
  if (ios .ne. 0) then
    write(6, '(A,A)') 'Error: Unable to open matrix file: ', trim(filename)
    stop
  end if
  do i = 1, n
    read(u, *, iostat=ios) A(i, 1:n)
    if (ios .ne. 0) then
      write(6, '(A,I0,A,A)') 'Error: Failed reading line ', i, ' from: ', trim(filename)
      close(u)
      stop
    end if
  end do
  close(u)
end subroutine read_matrix_file

subroutine read_eigenvalues_file(filename, lambda, n)
  implicit none
  character(len=*), intent(in) :: filename
  integer, intent(in) :: n
  double precision, intent(out) :: lambda(n)
  integer :: u, ios

  open(newunit=u, file=trim(filename), status='old', action='read', iostat=ios)
  if (ios .ne. 0) then
    write(6, '(A,A)') 'Error: Unable to open eigenvalue file: ', trim(filename)
    stop
  end if
  read(u, *, iostat=ios) lambda(1:n)
  if (ios .ne. 0) then
    write(6, '(A,A)') 'Error: Failed reading eigenvalues from: ', trim(filename)
    close(u)
    stop
  end if
  close(u)
end subroutine read_eigenvalues_file

subroutine load_moments_system(n)
  implicit none
  include 'moments.i'
  integer, intent(in) :: n
  integer :: nmat
  character(len=256) :: prefix
  character(len=256) :: file_RA, file_invRA, file_EwA
  character(len=256) :: file_RB, file_invRB, file_EwB
  character(len=256) :: file_RC, file_invRC, file_EwC
  character(len=8)   :: str_N, str_A
  logical            :: file_exists

  if (n < 1 .or. n > 7) then
    write(6, '(A,I0,A)') 'Error: Moment order N = ', n, ' is outside supported range [1, 7].'
    stop
  end if

  N_order = n
  meqn_mom = (n + 1) * (2 * n + 1)
  nmat = meqn_mom

  ! Construct paths dynamically
  write(str_N, '(I0)') N_order
  write(str_A, '(I0)') 2 * N_order
  prefix = './Mom/Mat/N=' // trim(str_N) // '/'

  file_RA    = trim(prefix) // 'R_wx_A' // trim(str_A) // '.txt'
  inquire(file=trim(file_RA), exist=file_exists)
  if (.not. file_exists) then
    file_RA = trim(prefix) // 'R_wx_A' // trim(str_A) // '_values.txt'
  end if

  file_invRA = trim(prefix) // 'inv_R_wx_A' // trim(str_A) // '.txt'
  inquire(file=trim(file_invRA), exist=file_exists)
  if (.not. file_exists) then
    file_invRA = trim(prefix) // 'inv_R_wx_A' // trim(str_A) // '_values.txt'
  end if

  file_EwA   = trim(prefix) // 'sort_eigenvalue_wx_A' // trim(str_A) // '.txt'

  file_RB    = trim(prefix) // 'R_Bmatrix_A' // trim(str_A) // '.txt'
  file_invRB = trim(prefix) // 'inv_R_Bmatrix_A' // trim(str_A) // '.txt'
  file_EwB   = trim(prefix) // 'sort_eigenvalue_Bmatrix_A' // trim(str_A) // '.txt'

  file_RC    = trim(prefix) // 'R_Cmatrix_A' // trim(str_A) // '.txt'
  file_invRC = trim(prefix) // 'inv_R_Cmatrix_A' // trim(str_A) // '.txt'
  file_EwC   = trim(prefix) // 'sort_eigenvalue_Cmatrix_A' // trim(str_A) // '.txt'
  inquire(file=trim(file_EwC), exist=file_exists)
  if (.not. file_exists) then
    file_EwC = trim(prefix) // 'sort_eigenvalues_Cmatrix_A' // trim(str_A) // '.txt'
  end if

  ! Read matrices
  call read_matrix_file(file_RA,    R_A,    nmat, MAX_MOM)
  call read_matrix_file(file_invRA, Rinv_A, nmat, MAX_MOM)
  call read_matrix_file(file_RB,    R_B,    nmat, MAX_MOM)
  call read_matrix_file(file_invRB, Rinv_B, nmat, MAX_MOM)
  call read_matrix_file(file_RC,    R_C,    nmat, MAX_MOM)
  call read_matrix_file(file_invRC, Rinv_C, nmat, MAX_MOM)

  ! Read eigenvalues
  call read_eigenvalues_file(file_EwA, Ew_A, nmat)
  call read_eigenvalues_file(file_EwB, Ew_B, nmat)
  call read_eigenvalues_file(file_EwC, Ew_C, nmat)

  write(6, '(A,I0,A,I0,A)') 'Moments: Loaded eigensystems for N = ', N_order, ' (meqn = ', nmat, ').'
end subroutine load_moments_system

