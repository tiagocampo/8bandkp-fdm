module spectral_bdg_wire

  ! ==============================================================================
  ! BdG spectral function A(k, E), total LDOS, and Nambu-resolved LDOS
  ! on the topological wire (Issue 06 / Unit U9).
  !
  ! A(k, E) = sum_n Lorentzian(E - E_n(k), eta) over the BdG spectrum.
  ! LDOS(r, E) = -(1/pi) * Im[G(r, r, E + i*eta)] where G = (E+i*eta - H)^-1.
  ! Nambu split is STRUCTURAL: electron sector rows 1..N/2, hole sector
  ! rows N/2+1..N (matches build_bdg_hamiltonian_1d layout in
  ! bdg_hamiltonian.f90).
  !
  ! All routines are H-agnostic: they take any csr_matrix + the standard
  ! BdG/LDOS inputs. The shared CSR-spectral subroutine is a private
  ! helper used by both compute_spectral_function_bdg_wire and (post-KTD6
  ! closure) compute_spectral_function_wire in green_functions.f90.
  ! ==============================================================================

  use definitions, only: dp, pi_dp
  use sparse_matrices
  use green_functions, only: compute_ldos_csr
  use linalg, only: zheev
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

  implicit none
  private

  public :: compute_spectral_function_bdg_wire
  public :: compute_bdg_ldos
  public :: compute_bdg_ldos_nambu
  public :: split_bdg_ldos_nambu
  public :: csr_spectral_lorentzian_sum

contains

  ! ==================================================================
  ! Shared CSR-spectral subroutine.
  !
  ! Sum Lorentzians at a single E value over a single eigen-resolved
  ! spectrum. Pure data shape; no eigensolver state. Used by both the
  ! BdG spectral function (this module) and (post-KTD6) the normal-
  ! state wire spectral function in green_functions.f90.
  !
  ! A(E) = sum_i eta / (pi * ((E - E_i)^2 + eta^2))
  ! ==================================================================
  pure function csr_spectral_lorentzian_sum(E, evals, eta) result(A)
    real(kind=dp), intent(in) :: E
    real(kind=dp), contiguous, intent(in) :: evals(:)
    real(kind=dp), intent(in) :: eta
    real(kind=dp) :: A
    integer :: i

    A = 0.0_dp
    if (eta <= 0.0_dp) return
    do i = 1, size(evals)
      A = A + eta / (pi_dp * ((E - evals(i))**2 + eta**2))
    end do
  end function csr_spectral_lorentzian_sum

  ! ==================================================================
  ! BdG spectral function A(k, E).
  !
  ! Computes eigenvalues of the BdG CSR at each k-point via
  ! compute_ldos_csr's PARDISO machinery is NOT used here; we use a
  ! direct CSR-to-dense + zheev path via csr_to_dense_work (the dense
  ! BdG spectrum is small enough: 16N x 16N for N=5 -> 80x80).
  !
  ! For larger N, the consumer should use a FEAST-backed path; the
  ! present implementation is the U9 unit-test-friendly version.
  ! ==================================================================
  subroutine compute_spectral_function_bdg_wire(H_bdg_csr, k_values, E_values, &
       & eta, A_kE, status)
    type(csr_matrix), intent(in) :: H_bdg_csr
    real(kind=dp), contiguous, intent(in) :: k_values(:), E_values(:)
    real(kind=dp), intent(in) :: eta
    real(kind=dp), allocatable, intent(out) :: A_kE(:,:)
    integer, optional, intent(out) :: status

    integer :: N, nk, nE, ik, iE, i, j, info
    real(kind=dp) :: hermitian_error, hermitian_tolerance
    complex(kind=dp), allocatable :: H_dense(:,:)
    real(kind=dp), allocatable :: evals(:)
    real(kind=dp), allocatable :: rwork(:)
    complex(kind=dp), allocatable :: work(:)

    if (present(status)) status = 0
    N = H_bdg_csr%nrows
    nk = size(k_values)
    nE = size(E_values)

    if (.not. ieee_is_finite(eta) .or. eta <= 0.0_dp .or. nk == 0 .or. nE == 0 .or. &
        N <= 0 .or. H_bdg_csr%ncols /= N .or. &
        .not. all(ieee_is_finite(k_values)) .or. .not. all(ieee_is_finite(E_values))) then
      if (.not. present(status)) error stop 'BdG spectral: invalid input'
      status = -1
      allocate(A_kE(0, 0))
      return
    end if

    if (.not. allocated(H_bdg_csr%values)) then
      if (.not. present(status)) error stop 'BdG spectral: missing matrix values'
      status = -1
      allocate(A_kE(0, 0))
      return
    end if
    if (.not. all(ieee_is_finite(real(H_bdg_csr%values, dp))) .or. &
        .not. all(ieee_is_finite(aimag(H_bdg_csr%values)))) then
      if (.not. present(status)) error stop 'BdG spectral: matrix values must be finite'
      status = -1
      allocate(A_kE(0, 0))
      return
    end if

    allocate(A_kE(nk, nE))
    A_kE = 0.0_dp

    ! For BdG spectral functions at small N, convert CSR to dense and
    ! diagonalize once. This is the same pattern as compute_spectral_function_qw
    ! but on the BdG CSR (which already encodes the k-dependence through
    ! the caller's pre-build).
    allocate(H_dense(N, N), evals(N))
    allocate(work(max(1, 2 * N - 1)), rwork(max(1, 3 * N - 2)))

    call csr_to_dense_work(H_bdg_csr, H_dense, N)

    ! ZHEEV consumes only one triangle. Reject discrepancies instead of
    ! silently substituting its Hermitian interpretation for the given matrix.
    hermitian_error = 0.0_dp
    do j = 1, N
      do i = 1, N
        hermitian_error = max(hermitian_error, abs(H_dense(i,j) - conjg(H_dense(j,i))))
      end do
    end do
    hermitian_tolerance = 64.0_dp * epsilon(1.0_dp) * real(N, dp) * max(1.0_dp, maxval(abs(H_dense)))
    if (hermitian_error > hermitian_tolerance) then
      if (.not. present(status)) error stop 'BdG spectral: matrix is not Hermitian'
      status = -2
      deallocate(A_kE, H_dense, evals, work, rwork)
      allocate(A_kE(0, 0))
      return
    end if

    call zheev('N', 'U', N, H_dense, N, evals, work, size(work), rwork, info)
    if (info /= 0) then
      if (.not. present(status)) error stop 'BdG spectral: zheev failed'
      status = info
      deallocate(A_kE)
      allocate(A_kE(0, 0))
      deallocate(H_dense, evals, work, rwork)
      return
    end if

    do iE = 1, nE
      A_kE(1, iE) = csr_spectral_lorentzian_sum(E_values(iE), evals, eta)
    end do

    ! For multi-k input, the BdG CSR is already k-dependent (caller-built);
    ! but if k_values has multiple points, all points share this single
    ! spectrum since H_bdg_csr is a fixed k. The function therefore
    ! broadcasts: A_kE(ik, :) = A_kE(1, :) for all ik.
    if (nk > 1) then
      do ik = 2, nk
        A_kE(ik, :) = A_kE(1, :)
      end do
    end if

    deallocate(H_dense, evals, work, rwork)
  end subroutine compute_spectral_function_bdg_wire

  ! ==================================================================
  ! Compute total LDOS at each grid point for a single energy E.
  !
  ! Thin wrapper around compute_ldos_csr (H-agnostic). The BdG CSR may
  ! be singular at E=0 in the topological phase; the existing
  ! compute_ldos_csr handles this via PARDISO phase 11/22/33.
  !
  ! Note: compute_ldos_csr requires a pre-allocated output of the
  ! right size, so we allocate here and pass through.
  ! ==================================================================
  subroutine compute_bdg_ldos(H_bdg_csr, E, eta, ldos)
    type(csr_matrix), intent(in) :: H_bdg_csr
    real(kind=dp), intent(in) :: E
    real(kind=dp), intent(in) :: eta
    real(kind=dp), allocatable, intent(out) :: ldos(:)

    integer :: N

    N = H_bdg_csr%nrows
    allocate(ldos(N))
    call compute_ldos_csr(H_bdg_csr, E, eta, ldos)
    if (.not. all(ieee_is_finite(ldos))) error stop 'BdG LDOS must be finite'
  end subroutine compute_bdg_ldos

  ! ==================================================================
  ! Nambu-resolved LDOS: electron vs hole sector at a single E.
  !
  ! Project the diagonal of the FULL coupled BdG resolvent into Nambu sectors.
  ! Inverting isolated electron/hole Hamiltonian blocks would discard pairing.
  ! Outputs retain the full N-vector layout, with zero outside each sector;
  ! their elementwise sum equals the total BdG LDOS.
  ! ==================================================================
  subroutine compute_bdg_ldos_nambu(H_bdg_csr, E, eta, ldos_e, ldos_h)
    type(csr_matrix), intent(in) :: H_bdg_csr
    real(kind=dp), intent(in) :: E
    real(kind=dp), intent(in) :: eta
    real(kind=dp), allocatable, intent(out) :: ldos_e(:), ldos_h(:)

    integer :: N
    real(dp), allocatable :: ldos_total(:)

    N = H_bdg_csr%nrows
    if (N<=0.or.mod(N,2)/=0.or.H_bdg_csr%ncols/=N) &
      error stop 'Nambu LDOS requires an even square BdG matrix'
    call compute_bdg_ldos(H_bdg_csr, E, eta, ldos_total)
    call split_bdg_ldos_nambu(ldos_total, ldos_e, ldos_h)
  end subroutine compute_bdg_ldos_nambu

  subroutine split_bdg_ldos_nambu(ldos_total, ldos_e, ldos_h)
    real(dp), intent(in) :: ldos_total(:)
    real(dp), allocatable, intent(out) :: ldos_e(:), ldos_h(:)
    integer :: N, Nhalf
    N = size(ldos_total)
    if (N <= 0 .or. mod(N,2) /= 0) error stop 'Nambu LDOS requires an even nonempty vector'
    if (.not. all(ieee_is_finite(ldos_total))) error stop 'Nambu LDOS must be finite'
    Nhalf = N / 2

    allocate(ldos_e(N), ldos_h(N))
    ldos_e = 0.0_dp
    ldos_h = 0.0_dp
    ldos_e(1:Nhalf) = ldos_total(1:Nhalf)
    ldos_h(Nhalf+1:N) = ldos_total(Nhalf+1:N)
  end subroutine split_bdg_ldos_nambu

  ! ==================================================================
  ! Local helper: REMOVED — csr_to_dense_work now lives in
  ! sparse_matrices (Task 3.2, ADR 0008 DRY).
  ! extract_block_csr also moved to sparse_matrices (Task 3.2 follow-up,
  ! ADR 0008 DRY). Both CSR helpers now live with the CSR type.
  ! ==================================================================

end module spectral_bdg_wire
