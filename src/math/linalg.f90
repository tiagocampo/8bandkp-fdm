module linalg
  ! Centralized explicit interface blocks for LAPACK, BLAS, MKL utility,
  ! MKL PARDISO, and MKL FEAST routines.  Replaces loose
  ! `external` declarations scattered across the codebase, giving the
  ! compiler proper type-checking and eliminating gfortran strict-aliasing
  ! warnings.

  use definitions, only: dp
  use, intrinsic :: iso_c_binding, only: c_int, c_intptr_t, c_double, c_double_complex, c_char
  implicit none
  private

  ! Standard LAPACK
  public :: zheev
  public :: zheevx
  public :: zheevd
  public :: dgesv
  public :: zgetrf
  public :: zgetri
  public :: zgetrs
  public :: ilaenv
  public :: dlamch

  ! BLAS
  public :: zdotc
  public :: dger
  public :: zgemm
  public :: dgemm
  public :: zgemv

  ! MKL-specific
  public :: mkl_set_num_threads_local

  ! MKL PARDISO
  public :: pardiso_real
  public :: pardiso_c

  ! MKL FEAST (guarded)
#ifdef USE_MKL_FEAST
  public :: feastinit
  public :: zfeast_hcsrev
#endif

  ! ================================================================
  ! Interface blocks
  ! ================================================================

  ! zheev - LAPACK Hermitian eigensolver (all eigenvalues/vectors)
  interface
    subroutine zheev(jobz, uplo, n, a, lda, w, work, lwork, rwork, info)
      use definitions, only: dp
      character(len=1), intent(in) :: jobz, uplo
      integer, intent(in) :: n, lda, lwork
      complex(kind=dp), intent(inout) :: a(lda, *)
      real(kind=dp), intent(out) :: w(*)
      complex(kind=dp), intent(inout) :: work(*)
      real(kind=dp), intent(out) :: rwork(*)
      integer, intent(out) :: info
    end subroutine
  end interface

  ! zgetri - inverse from an LU factorization, with workspace query support.
  interface
    subroutine zgetri(n, a, lda, ipiv, work, lwork, info)
      use definitions, only: dp
      integer, intent(in) :: n, lda, lwork, ipiv(*)
      complex(dp), intent(inout) :: a(lda,*)
      complex(dp), intent(out) :: work(*)
      integer, intent(out) :: info
    end subroutine
  end interface

  ! zgetrs - solve from a factorization returned by zgetrf
  interface
    subroutine zgetrs(trans, n, nrhs, a, lda, ipiv, b, ldb, info)
      use definitions, only: dp
      character(len=1), intent(in) :: trans
      integer, intent(in) :: n, nrhs, lda, ldb
      complex(kind=dp), intent(in) :: a(lda, *)
      integer, intent(in) :: ipiv(*)
      complex(kind=dp), intent(inout) :: b(ldb, *)
      integer, intent(out) :: info
    end subroutine
  end interface

  ! zheevx - LAPACK Hermitian eigensolver (selected eigenvalues/vectors)
  interface
    subroutine zheevx(jobz, range, uplo, n, a, lda, vl, vu, il, iu, &
                      abstol, m, w, z, ldz, work, lwork, rwork, iwork, &
                      ifail, info)
      use definitions, only: dp
      character(len=1), intent(in) :: jobz, range, uplo
      integer, intent(in) :: n, lda, il, iu, ldz
      real(kind=dp), intent(in) :: vl, vu, abstol
      complex(kind=dp), intent(inout) :: a(lda, *)
      real(kind=dp), intent(out) :: w(*)
      complex(kind=dp), intent(out) :: z(ldz, *)
      complex(kind=dp), intent(inout) :: work(*)
      integer, intent(in) :: lwork
      real(kind=dp), intent(out) :: rwork(*)
      integer, intent(out) :: iwork(*), ifail(*)
      integer, intent(out) :: m, info
    end subroutine
  end interface

  ! dgesv - LAPACK general linear system (double precision)
  interface
    subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
      use definitions, only: dp
      integer, intent(in) :: n, nrhs, lda, ldb
      real(kind=dp), intent(inout) :: a(lda, *), b(ldb, *)
      integer, intent(out) :: ipiv(*)
      integer, intent(out) :: info
    end subroutine
  end interface

  ! zgetrf - LAPACK complex LU factorization (partial pivoting)
  interface
    subroutine zgetrf(m, n, a, lda, ipiv, info)
      use definitions, only: dp
      integer, intent(in) :: m, n, lda
      complex(kind=dp), intent(inout) :: a(lda, *)
      integer, intent(out) :: ipiv(*)
      integer, intent(out) :: info
    end subroutine
  end interface

  ! ilaenv - LAPACK block size query
  interface
    function ilaenv(ispec, name, opts, n1, n2, n3, n4) result(value)
      character(len=*), intent(in) :: name, opts
      integer, intent(in) :: ispec, n1, n2, n3, n4
      integer :: value
    end function
  end interface

  ! dlamch - LAPACK machine constants
  interface
    function dlamch(cmach) result(value)
      use definitions, only: dp
      character(len=1), intent(in) :: cmach
      real(kind=dp) :: value
    end function
  end interface

  ! mkl_set_num_threads_local - MKL per-thread thread count
  interface
    function mkl_set_num_threads_local(nt) result(previous) bind(C, name="MKL_Set_Num_Threads_Local")
      import :: c_int
      integer(c_int), value :: nt
      integer(c_int) :: previous
    end function
  end interface

  ! zdotc - BLAS complex dot product (conjugated first vector)
  interface
    function zdotc(n, zx, incx, zy, incy) result(res)
      import :: dp
      integer, intent(in) :: n, incx, incy
      complex(kind=dp), intent(in) :: zx(*), zy(*)
      complex(kind=dp) :: res
    end function zdotc
  end interface

  ! dger - real rank-one update used by pivoted skew elimination.
  interface
    subroutine dger(m,n,alpha,x,incx,y,incy,a,lda)
      use definitions, only: dp
      integer, intent(in) :: m,n,incx,incy,lda
      real(dp), intent(in) :: alpha,x(*),y(*)
      real(dp), intent(inout) :: a(lda,*)
    end subroutine
  end interface

  ! zgemm - BLAS complex matrix product, including conjugate-transpose operands.
  ! dgemm - BLAS real matrix product.
  interface
    subroutine dgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
      use definitions, only: dp
      character(len=1), intent(in) :: transa, transb
      integer, intent(in) :: m, n, k, lda, ldb, ldc
      real(dp), intent(in) :: alpha, beta, a(lda,*), b(ldb,*)
      real(dp), intent(inout) :: c(ldc,*)
    end subroutine
  end interface

  interface
    subroutine zgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
      use definitions, only: dp
      character(len=1), intent(in) :: transa, transb
      integer, intent(in) :: m, n, k, lda, ldb, ldc
      complex(dp), intent(in) :: alpha, beta, a(lda,*), b(ldb,*)
      complex(dp), intent(inout) :: c(ldc,*)
    end subroutine
  end interface

  ! zgemv - BLAS complex matrix-vector product
  interface
    subroutine zgemv(trans, m, n, alpha, a, lda, x, incx, beta, y, incy)
      import :: dp
      character(len=1), intent(in) :: trans
      integer, intent(in) :: m, n, lda, incx, incy
      complex(kind=dp), intent(in) :: alpha, beta
      complex(kind=dp), intent(in) :: a(lda, *), x(*)
      complex(kind=dp), intent(inout) :: y(*)
    end subroutine
  end interface

  ! zheevd - LAPACK Hermitian eigensolver (divide-and-conquer, all eigenvalues/vectors)
  interface
    subroutine zheevd(jobz, uplo, n, a, lda, w, work, lwork, rwork, lrwork, &
                      iwork, liwork, info)
      use definitions, only: dp
      character(len=1), intent(in) :: jobz, uplo
      integer, intent(in) :: n, lda, lwork, lrwork, liwork
      complex(kind=dp), intent(inout) :: a(lda, *)
      real(kind=dp), intent(out) :: w(*)
      complex(kind=dp), intent(inout) :: work(*)
      real(kind=dp), intent(inout) :: rwork(*)
      integer, intent(inout) :: iwork(*)
      integer, intent(out) :: info
    end subroutine
  end interface

  ! pardiso_c - MKL PARDISO direct solver (iso_c_binding)
  !
  ! NOTE: Binds to "PARDISO" — same C symbol as pardiso_real.  MKL dispatches
  ! by argument types at runtime (mtype selects real/complex/complex-Hermitian).
  ! See comment above pardiso_real regarding -Wlto-type-mismatch warning safety.
  interface
    subroutine pardiso_c(pt, maxfct, mnum, mtype, phase, n, a, ia, ja, perm, &
                         nrhs, iparm, msglvl, b, x, error) bind(C, name="PARDISO")
      import :: c_int, c_intptr_t, c_double_complex
      integer(c_intptr_t), intent(inout) :: pt(64)
      integer(c_int), intent(in) :: maxfct, mnum, mtype, phase, n, nrhs, msglvl
      complex(c_double_complex), intent(in) :: a(*)
      integer(c_int), intent(in) :: ia(*), ja(*), perm(*)
      integer(c_int), intent(inout) :: iparm(64)
      complex(c_double_complex), intent(inout) :: b(*), x(*)
      integer(c_int), intent(out) :: error
    end subroutine pardiso_c
  end interface

  ! pardiso_real - MKL PARDISO for real-valued matrices (iso_c_binding)
  !
  ! NOTE: Both pardiso_real and pardiso_c bind to the same C symbol "PARDISO".
  ! MKL dispatches to the correct routine internally based on the mtype argument
  ! (11=real symmetric, 13=complex Hermitian, etc.) and the actual argument types
  ! at runtime.  The linker warning -Wlto-type-mismatch is therefore benign: the
  ! type mismatch is intentional.  -fno-strict-aliasing (set in both
  ! CMAKE_Fortran_FLAGS and CMAKE_Fortran_FLAGS_RELEASE) ensures the compiler
  ! does not assume distinct pointers cannot alias, which is relevant for the
  ! void*-like a/b/x arrays.
  interface
    subroutine pardiso_real(pt, maxfct, mnum, mtype, phase, n, a, ia, ja, perm, &
                         nrhs, iparm, msglvl, b, x, error) bind(C, name="PARDISO")
      import :: c_int, c_intptr_t, c_double
      integer(c_intptr_t), intent(inout) :: pt(64)
      integer(c_int), intent(in) :: maxfct, mnum, mtype, phase, n, nrhs, msglvl
      real(c_double), intent(in) :: a(*)
      integer(c_int), intent(in) :: ia(*), ja(*), perm(*)
      integer(c_int), intent(inout) :: iparm(64)
      real(c_double), intent(inout) :: b(*), x(*)
      integer(c_int), intent(out) :: error
    end subroutine pardiso_real
  end interface

#ifdef USE_MKL_FEAST
  ! FEAST interfaces use bind(C) binding to MKL's C-exported symbols.
  ! Safe on x86-64 Linux where C and Fortran pointer-passing ABIs are identical.
  ! May require adjustment for other platforms.

  ! feastinit - FEAST initialization (iso_c_binding)
  interface
    subroutine feastinit(fpm) bind(C, name="feastinit")
      import :: c_int
      integer(c_int), intent(inout) :: fpm(128)
    end subroutine
  end interface

  ! zfeast_hcsrev - FEAST complex Hermitian CSR eigensolver (iso_c_binding)
  interface
    subroutine zfeast_hcsrev(uplo, n, a, ia, ja, fpm, epsout, loop, &
                             emin, emax, m0, e, x, m, res, info) bind(C, name="zfeast_hcsrev")
      import :: c_int, c_double, c_double_complex, c_char
      character(c_char), intent(in) :: uplo
      integer(c_int), intent(in) :: n, m0
      complex(c_double_complex), intent(in) :: a(*)
      integer(c_int), intent(in) :: ia(*), ja(*)
      integer(c_int), intent(inout) :: fpm(128)
      real(c_double), intent(out) :: epsout
      integer(c_int), intent(out) :: loop, m, info
      real(c_double), intent(in) :: emin, emax
      real(c_double), intent(inout) :: e(m0), res(m0)
      complex(c_double_complex), intent(inout) :: x(n, m0)
    end subroutine
  end interface
#endif

contains
  ! (empty - this module provides only interface blocks)
end module
