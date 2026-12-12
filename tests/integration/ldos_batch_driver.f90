module ldos_batch_mock
  integer :: solves = 0, symbolic = 0, numeric = 0
  character(len=32) :: mode = ''
end module

program ldos_batch_driver
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  use definitions, only: dp, pi_dp
  use sparse_matrices, only: csr_matrix, csr_build_from_coo, csr_free
  use green_functions, only: compute_ldos_csr, compute_ldos_sweep_csr
  use ldos_batch_mock, only: solves, symbolic, numeric, mode
  implicit none
  type(csr_matrix) :: matrix
  integer :: indices(18), i
  complex(dp) :: values(18)
  real(dp) :: ldos(18), sweep(18,2), totals(2), zero(18), energy, eta
  logical :: found_zero
  call get_command_argument(1, mode)
  energy = 0.0_dp
  eta = 1.0_dp
  if (mode == 'bad_eta') eta = -1.0_dp
  if (mode == 'nan_eta') eta = ieee_value(0.0_dp, ieee_quiet_nan)
  if (mode == 'nan_energy') energy = ieee_value(0.0_dp, ieee_quiet_nan)
  indices = [(i,i=1,18)]
  values = cmplx(0.0_dp,0.0_dp,dp)
  call csr_build_from_coo(matrix, 18, 18, 18, indices, indices, values)
  if (mode == 'duplicate_diagonal') then
    deallocate(matrix%values, matrix%colind)
    allocate(matrix%values(19), matrix%colind(19))
    matrix%nnz = 19
    matrix%rowptr = [1, (i, i=3,20)]
    matrix%colind = [1, 1, (i, i=2,18)]
    matrix%values = cmplx(0.0_dp, 0.0_dp, dp)
    matrix%values(1:2) = [cmplx(0.1_dp,0.0_dp,dp), cmplx(0.2_dp,0.0_dp,dp)]
  end if
  if (mode == 'nan_matrix') matrix%values(1) = cmplx(ieee_value(0.0_dp, ieee_quiet_nan), 0.0_dp, dp)
  if (mode == 'nonsquare') matrix%ncols = 17
  if (mode == 'bad_rowptr') matrix%rowptr(2) = 0
  if (mode == 'bad_col') matrix%colind(1) = 19
  if (mode == 'repeat_zero') then
    call compute_ldos_sweep_csr(matrix, [0.0_dp, 0.0_dp], eta, totals=totals, zero_ldos=zero, zero_found=found_zero)
    if (.not. found_zero .or. abs(zero(1)-1.0_dp/pi_dp) > 1.0e-12_dp) error stop 'first zero result was not retained'
    call csr_free(matrix)
    stop
  end if
  if (mode == 'sweep' .or. mode == 'fail_second_energy' .or. mode == 'duplicate_diagonal') then
    call compute_ldos_sweep_csr(matrix, [0.0_dp, 0.5_dp], eta, sweep)
    if (symbolic /= 1 .or. numeric /= 2 .or. solves /= 4) error stop 'incorrect sweep phases'
    if (any(abs(sweep - 1.0_dp/pi_dp) > 1.0e-12_dp)) error stop 'incorrect sweep output'
    call csr_free(matrix)
    stop
  end if
  call compute_ldos_csr(matrix, energy, eta, ldos)
  if (solves /= 2) error stop 'LDOS solves were not batched'
  if (any(abs(ldos - 1.0_dp/pi_dp) > 1.0e-12_dp)) error stop 'incorrect batch layout'
  call csr_free(matrix)
end program

subroutine test_pardiso(pt, maxfct, mnum, mtype, phase, n, a, ia, ja, perm, nrhs, iparm, msglvl, b, x, error) &
    bind(c, name='PARDISO')
  use, intrinsic :: iso_c_binding, only: c_int, c_intptr_t, c_double_complex
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  use ldos_batch_mock, only: solves, symbolic, numeric, mode
  implicit none
  integer(c_intptr_t), intent(inout) :: pt(64)
  integer(c_int), intent(in) :: maxfct, mnum, mtype, phase, n, nrhs, msglvl
  complex(c_double_complex), intent(in) :: a(*)
  integer(c_int), intent(in) :: ia(*), ja(*), perm(*)
  integer(c_int), intent(inout) :: iparm(64)
  complex(c_double_complex), intent(inout) :: b(*), x(*)
  integer(c_int), intent(out) :: error
  integer :: i
  error = 0
  if (phase == 11) symbolic = symbolic + 1
  if (phase == 22) then
    numeric = numeric + 1
    if (mode == 'duplicate_diagonal') then
      if (abs(a(1) - cmplx(0.5d0*(numeric-1)-0.1d0,1.0d0,c_double_complex)) > 1.0d-12 .or. &
          abs(a(2) - cmplx(0.5d0*(numeric-1)-0.2d0,1.0d0,c_double_complex)) > 1.0d-12) &
        error stop 'duplicate diagonal shifts changed'
    end if
    if (mode == 'fail_second_energy' .and. numeric == 2) then
      error = -99
      return
    end if
  end if
  if (phase == 33) then
    solves = solves + 1
    if (mode == 'fail_second' .and. solves == 2) then
      error = -77
      return
    end if
    do i = 1, n*nrhs
      x(i) = cmplx(0.0d0,-1.0d0,c_double_complex) * b(i)
    end do
    if (mode == 'repeat_zero' .and. solves > 2) x(1:n*nrhs) = 2.0d0*x(1:n*nrhs)
    if (mode == 'nan_second' .and. solves == 2) &
      x(1) = cmplx(ieee_value(0.0d0, ieee_quiet_nan), 0.0d0, c_double_complex)
  else if (phase == -1) then
    print '(A)', 'mock release called'
    if (mode == 'fail_release') error = -88
  end if
end subroutine
