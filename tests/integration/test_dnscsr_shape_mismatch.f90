! Standalone contract test for the legacy dnscsr_z_mkl facade.
! pFUnit cannot catch Fortran error stop, so the shell wrapper checks the
! nonzero exit and the dimension-contract diagnostic.
program test_dnscsr_shape_mismatch
  use definitions, only: dp
  use sparse_matrices, only: csr_free, csr_matrix
  use utils, only: dnscsr_z_mkl
  implicit none

  complex(kind=dp) :: dense(3,3)
  type(csr_matrix) :: csr
  integer :: nzmax

  dense = cmplx(0.0_dp, 0.0_dp, kind=dp)
  dense(1,1) = cmplx(1.0_dp, 0.0_dp, kind=dp)
  nzmax = 9
  call dnscsr_z_mkl(nzmax, 2, dense, csr)

  call csr_free(csr)
  error stop 'dnscsr_z_mkl shape mismatch was not rejected'
end program test_dnscsr_shape_mismatch
