! Test-only PARDISO replacement: fail on the second symbolic factorization (the no-zero fallback).
subroutine test_pardiso(pt, maxfct, mnum, mtype, phase, n, a, ia, ja, perm, nrhs, iparm, msglvl, b, x, error) &
    bind(c, name='PARDISO')
  use, intrinsic :: iso_c_binding, only: c_int, c_intptr_t, c_double_complex
  implicit none
  integer(c_intptr_t), intent(inout) :: pt(64)
  integer(c_int), intent(in) :: maxfct, mnum, mtype, phase, n, nrhs, msglvl
  complex(c_double_complex), intent(in) :: a(*)
  integer(c_int), intent(in) :: ia(*), ja(*), perm(*)
  integer(c_int), intent(inout) :: iparm(64)
  complex(c_double_complex), intent(inout) :: b(*), x(*)
  integer(c_int), intent(out) :: error
  integer, save :: factors = 0, numerics = 0
  integer :: i
  error = 0
  if (phase == 11) then
    factors = factors + 1
  else if (phase == 22) then
    numerics = numerics + 1
    if (numerics == 3) then
      print '(A,I0)', 'mock symbolic phases=', factors
      error = -1
    end if
  else if (phase == 33) then
    do i = 1, n*nrhs
      x(i) = b(i)
    end do
  end if
end subroutine
