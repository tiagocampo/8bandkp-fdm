! Test-only replacement for the LAPACK nonconvergence path.
subroutine zheev(jobz, uplo, n, a, lda, w, work, lwork, rwork, info)
  use definitions, only: dp
  implicit none
  character, intent(in) :: jobz, uplo
  integer, intent(in) :: n, lda, lwork
  complex(dp), intent(inout) :: a(lda,*), work(*)
  real(dp), intent(out) :: w(*), rwork(*)
  integer, intent(out) :: info
  info = 7
end subroutine
