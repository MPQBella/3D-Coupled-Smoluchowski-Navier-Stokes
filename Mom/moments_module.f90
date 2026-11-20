module moments_module
  implicit none

  ! Maximum number of moments for N up to 7: (7+1)*(2*7+1) = 120
  integer, parameter :: MAX_MOMENTS = 120

  integer :: N_order = 1
  integer :: meqn_mom = 6

  ! Storage for transformation matrices and eigenvalues for active N
  double precision, allocatable :: R_A(:, :)
  double precision, allocatable :: Rinv_A(:, :)
  double precision, allocatable :: R_B(:, :)
  double precision, allocatable :: Rinv_B(:, :)
  double precision, allocatable :: R_C(:, :)
  double precision, allocatable :: Rinv_C(:, :)

  double precision, allocatable :: Ew_A(:)
  double precision, allocatable :: Ew_B(:)
  double precision, allocatable :: Ew_C(:)

contains

  pure function get_num_moments(n) result(num)
    integer, intent(in) :: n
    integer :: num
    num = (n + 1) * (2 * n + 1)
  end function get_num_moments

  subroutine init_moments(n)
    integer, intent(in) :: n
    meqn_mom = n
    if (allocated(R_A)) deallocate(R_A)
    if (allocated(Rinv_A)) deallocate(Rinv_A)
    if (allocated(R_B)) deallocate(R_B)
    if (allocated(Rinv_B)) deallocate(Rinv_B)
    if (allocated(R_C)) deallocate(R_C)
    if (allocated(Rinv_C)) deallocate(Rinv_C)
    if (allocated(Ew_A)) deallocate(Ew_A)
    if (allocated(Ew_B)) deallocate(Ew_B)
    if (allocated(Ew_C)) deallocate(Ew_C)

    allocate(R_A(n, n))
    allocate(Rinv_A(n, n))
    allocate(R_B(n, n))
    allocate(Rinv_B(n, n))
    allocate(R_C(n, n))
    allocate(Rinv_C(n, n))
    allocate(Ew_A(n))
    allocate(Ew_B(n))
    allocate(Ew_C(n))
  end subroutine init_moments

  subroutine read_matrix_file(filename, A, n)
    character(len=*), intent(in) :: filename
    integer, intent(in) :: n
    double precision, intent(out) :: A(n, n)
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
    integer, intent(in) :: n
    integer :: nmat
    character(len=256) :: prefix
    character(len=256) :: file_RA, file_invRA, file_EwA
    character(len=256) :: file_RB, file_invRB, file_EwB
    character(len=256) :: file_RC, file_invRC, file_EwC
    character(len=8)   :: str_N, str_A

    if (n < 1 .or. n > 7) then
      write(6, '(A,I0,A)') 'Error: Moment order N = ', n, ' is outside supported range [1, 7].'
      stop
    end if

    N_order = n
    meqn_mom = get_num_moments(n)
    nmat = meqn_mom

    ! Allocate module arrays to exact nmat x nmat dimension
    call init_moments(nmat)

    ! Construct paths dynamically
    write(str_N, '(I0)') N_order
    write(str_A, '(I0)') 2 * N_order
    prefix = './Mom/Mat/N=' // trim(str_N) // '/'

    file_RA    = trim(prefix) // 'R_wx_A' // trim(str_A) // '.txt'
    file_invRA = trim(prefix) // 'inv_R_wx_A' // trim(str_A) // '.txt'
    file_EwA   = trim(prefix) // 'sort_eigenvalue_wx_A' // trim(str_A) // '.txt'

    file_RB    = trim(prefix) // 'R_Bmatrix_A' // trim(str_A) // '.txt'
    file_invRB = trim(prefix) // 'inv_R_Bmatrix_A' // trim(str_A) // '.txt'
    file_EwB   = trim(prefix) // 'sort_eigenvalue_Bmatrix_A' // trim(str_A) // '.txt'

    file_RC    = trim(prefix) // 'R_Cmatrix_A' // trim(str_A) // '.txt'
    file_invRC = trim(prefix) // 'inv_R_Cmatrix_A' // trim(str_A) // '.txt'
    file_EwC   = trim(prefix) // 'sort_eigenvalue_Cmatrix_A' // trim(str_A) // '.txt'

    ! Read matrices
    call read_matrix_file(file_RA,    R_A,    nmat)
    call read_matrix_file(file_invRA, Rinv_A, nmat)
    call read_matrix_file(file_RB,    R_B,    nmat)
    call read_matrix_file(file_invRB, Rinv_B, nmat)
    call read_matrix_file(file_RC,    R_C,    nmat)
    call read_matrix_file(file_invRC, Rinv_C, nmat)

    ! Read eigenvalues
    call read_eigenvalues_file(file_EwA, Ew_A, nmat)
    call read_eigenvalues_file(file_EwB, Ew_B, nmat)
    call read_eigenvalues_file(file_EwC, Ew_C, nmat)

    write(6, '(A,I0,A,I0,A)') 'Moments module: Loaded eigensystems for N = ', N_order, ' (meqn = ', nmat, ').'
  end subroutine load_moments_system

end module moments_module
