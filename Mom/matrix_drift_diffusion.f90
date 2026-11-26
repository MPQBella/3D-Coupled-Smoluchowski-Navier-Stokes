subroutine compute_drift_diffusion_matrix(N, A, Dr, meqn, ux, uy, uz, vx, vy, vz, wx, wy, wz)
  implicit none
  integer, intent(in) :: N, meqn
  double precision, intent(in) :: Dr
  double precision, intent(in) :: ux, uy, uz, vx, vy, vz, wx, wy, wz
  double precision, intent(out) :: A(meqn, meqn)

  select case (N)
    case (1)
      call MatrixN1_driftdiffusion(A, Dr, ux, uy, uz, vx, vy, vz, wx, wy, wz)
    case (2)
      call MatrixN2_driftdiffusion(A, Dr, ux, uy, uz, vx, vy, vz, wx, wy, wz)
    case (3)
      call MatrixN3_driftdiffusion(A, Dr, ux, uy, uz, vx, vy, vz, wx, wy, wz)
    case (4)
      call MatrixN4_driftdiffusion(A, Dr, ux, uy, uz, vx, vy, vz, wx, wy, wz)
    case (5)
      call MatrixN5_driftdiffusion(A, Dr, ux, uy, uz, vx, vy, vz, wx, wy, wz)
    case (6)
      call MatrixN6_driftdiffusion(A, Dr, ux, uy, uz, vx, vy, vz, wx, wy, wz)
    case (7)
      call MatrixN7_driftdiffusion(A, Dr, ux, uy, uz, vx, vy, vz, wx, wy, wz)
    case default
      write(6, '(A,I0,A)') 'Error: unsupported moment order N = ', N
      stop
  end select
end subroutine compute_drift_diffusion_matrix

