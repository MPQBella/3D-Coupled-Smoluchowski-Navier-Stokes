subroutine compute_drift_diffusion_matrix(N, A, Dr, meqn, ux, uy, uz, vx, vy, vz, wx, wy, wz)
  implicit none
  integer, intent(in) :: N, meqn
  double precision, intent(in) :: Dr
  double precision, intent(in) :: ux, uy, uz, vx, vy, vz, wx, wy, wz
  double precision, intent(out) :: A(meqn, meqn)

  select case (N)
    case (1)
      call matrix_N1_drift_diffusion(A, Dr, ux, uy, uz, vx, vy, vz, wx, wy, wz)
    case (2)
      call defineAllgMatrixN2_driftdiffusion(A, Dr, ux, uy, uz, vx, vy, vz, wx, wy, wz)
    case (3)
      call defineAllgMatrixN3_driftdiffusion(A, Dr, ux, uy, uz, vx, vy, vz, wx, wy, wz)
    case (4)
      call defineAllgMatrixN4_driftdiffusion(A, Dr, ux, uy, uz, vx, vy, vz, wx, wy, wz)
    case (5)
      call defineAllgMatrixN5_driftdiffusion(A, Dr, ux, uy, uz, vx, vy, vz, wx, wy, wz)
    case (6)
      call defineAllgMatrixN6_driftdiffusion(A, Dr, ux, uy, uz, vx, vy, vz, wx, wy, wz)
    case (7)
      call defineAllgMatrixN7_driftdiffusion(A, Dr, ux, uy, uz, vx, vy, vz, wx, wy, wz)
    case default
      write(6, '(A,I0,A)') 'Error: unsupported moment order N = ', N
      stop
  end select
end subroutine compute_drift_diffusion_matrix

