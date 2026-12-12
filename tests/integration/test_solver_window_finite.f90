program test_solver_window_finite
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf, ieee_negative_inf
  use definitions, only: dp
  use eigensolver, only: eigensolver_config, eigensolver_config_validate, eigensolver_result, &
    eigensolver_base, make_eigensolver, EIGEN_MODE_ENERGY, EIGEN_MODE_FULL, EIGEN_STATUS_INVALID, &
    auto_compute_energy_window, apply_solver_window
  use sparse_matrices, only: csr_matrix, csr_build_from_coo
  implicit none
  type(eigensolver_config) :: cfg
  type(csr_matrix) :: matrix
  type(eigensolver_result) :: result
  class(eigensolver_base), allocatable :: solver
  complex(dp) :: entries(2)
  real(dp) :: lo, hi
  character(len=16) :: kind, method
  call get_command_argument(1, kind)
  call get_command_argument(2, method)
  cfg%method = method
  cfg%mode = EIGEN_MODE_ENERGY
  select case (kind)
  case ('nan_lo')
    cfg%emin = ieee_value(0._dp, ieee_quiet_nan)
  case ('nan_hi')
    cfg%emax = ieee_value(0._dp, ieee_quiet_nan)
  case ('inf_lo')
    cfg%emin = ieee_value(0._dp, ieee_negative_inf)
  case ('inf_hi')
    cfg%emax = ieee_value(0._dp, ieee_positive_inf)
  case ('valid')
  case ('nan_matrix')
    entries = [cmplx(0._dp, 0._dp, dp), cmplx(ieee_value(0._dp, ieee_quiet_nan), 0._dp, dp)]
    call csr_build_from_coo(matrix, 2, 2, 2, [1,2], [1,2], entries)
    call auto_compute_energy_window(matrix, lo, hi)
    stop
  case ('nan_evals')
    call apply_solver_window([0._dp, ieee_value(0._dp, ieee_quiet_nan)], 0._dp, 0._dp, lo, hi)
    stop
  case ('bad_full', 'bad_energy', 'bad_dense')
    entries = [cmplx(0._dp, 0._dp, dp), cmplx(0._dp, ieee_value(0._dp, ieee_positive_inf), dp)]
    call csr_build_from_coo(matrix, 2, 2, 2, [1,2], [1,2], entries)
    if (kind == 'bad_dense') then
      cfg%method = 'DENSE'
      cfg%mode = EIGEN_MODE_FULL
    else
      cfg%method = 'FEAST'
      if (kind == 'bad_full') cfg%mode = EIGEN_MODE_FULL
    end if
    solver = make_eigensolver(cfg)
    ! A non-MKL build intentionally substitutes the DENSE backend for FEAST.
    if (kind /= 'bad_dense' .and. solver%backend_name() /= 'FEAST') stop
    call solver%solve_sparse(matrix, cfg, result)
    if (result%status_quality /= EIGEN_STATUS_INVALID) error stop 'expected INVALID result'
    if (allocated(result%eigenvalues)) error stop 'invalid result contains eigenvalues'
    stop
  case default
    error stop 'unknown test case'
  end select
  call eigensolver_config_validate(cfg)
end program test_solver_window_finite
