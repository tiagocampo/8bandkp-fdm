program bdg_spectral_solver_failure
  use definitions, only: dp
  use sparse_matrices, only: csr_matrix, csr_build_from_coo, csr_free
  use spectral_bdg_wire, only: compute_spectral_function_bdg_wire
  implicit none
  type(csr_matrix) :: matrix
  real(dp), allocatable :: spectrum(:,:)
  integer :: status
  call csr_build_from_coo(matrix, 2, 2, 2, [1,2], [1,2], &
    & [cmplx(-1.0_dp,0.0_dp,dp), cmplx(1.0_dp,0.0_dp,dp)])
  call compute_spectral_function_bdg_wire(matrix, [0.0_dp], [0.0_dp], 0.1_dp, spectrum, status)
  if (status /= 7 .or. size(spectrum) /= 0) error stop 'zheev failure was not propagated'
  call csr_free(matrix)
end program
