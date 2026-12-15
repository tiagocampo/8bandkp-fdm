module eigensolver

  use definitions, only: dp
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use sparse_matrices, only: csr_matrix, csr_free, csr_to_dense_work, csr_spmv, dense_to_csr
  use linalg, only: zheevx, zheev
#ifdef USE_MKL_FEAST
  use linalg, only: feastinit, zfeast_hcsrev
#endif
  implicit none

  private
  public :: eigensolver_config, eigensolver_result
  public :: feast_workspace, feast_workspace_free
  public :: solve_feast
  public :: auto_compute_energy_window, eigensolver_result_free
  public :: apply_solver_window
  public :: eigensolver_base, dense_lapack_solver_t
#ifdef USE_MKL_FEAST
  public :: feast_solver_t
#endif
  public :: make_eigensolver, solve_dense_index_inplace
  public :: eigensolver_config_validate
  public :: reconcile_band_slice
  public :: select_certified_dense_eigenpairs
  public :: select_certified_sparse_eigenpairs
  public :: select_certified_wire_eigenpairs
  public :: certify_dense_eigenpairs
  public :: certify_sparse_eigenpairs
  public :: EIGEN_MODE_FULL, EIGEN_MODE_INDEX, EIGEN_MODE_ENERGY
  public :: EIGEN_PROVENANCE_UNKNOWN, EIGEN_PROVENANCE_FULL, EIGEN_PROVENANCE_INDEX
  public :: EIGEN_PROVENANCE_ENERGY
  public :: EIGEN_STATUS_UNSET, EIGEN_STATUS_CONVERGED, EIGEN_STATUS_WARNING
  public :: EIGEN_STATUS_INVALID, EIGEN_STATUS_NUMERICAL_FAILURE, EIGEN_STATUS_FAILED
  public :: EIGEN_RESIDUAL_TOL, EIGEN_NUMERICAL_TOL

  ! ------------------------------------------------------------------
  ! Mode constants for eigensolver dispatch.
  ! ------------------------------------------------------------------
  integer, parameter :: EIGEN_MODE_FULL   = 1  ! all eigenvalues
  integer, parameter :: EIGEN_MODE_INDEX  = 2  ! eigenvalues il:iu
  integer, parameter :: EIGEN_MODE_ENERGY = 3  ! eigenvalues in [emin, emax]

  ! ------------------------------------------------------------------
  ! Result provenance and acceptance status.  Provenance is carried by
  ! the result itself; consumers must not infer it from nev_found.
  ! ------------------------------------------------------------------
  integer, parameter :: EIGEN_PROVENANCE_UNKNOWN = 0
  integer, parameter :: EIGEN_PROVENANCE_FULL    = 1
  integer, parameter :: EIGEN_PROVENANCE_INDEX   = 2
  integer, parameter :: EIGEN_PROVENANCE_ENERGY  = 3

  integer, parameter :: EIGEN_STATUS_UNSET             = 0
  integer, parameter :: EIGEN_STATUS_CONVERGED         = 1
  integer, parameter :: EIGEN_STATUS_WARNING           = 2
  integer, parameter :: EIGEN_STATUS_INVALID           = 3
  integer, parameter :: EIGEN_STATUS_NUMERICAL_FAILURE = 4
  integer, parameter :: EIGEN_STATUS_FAILED            = 5

  real(kind=dp), parameter :: EIGEN_RESIDUAL_TOL = 1.0e-10_dp
  real(kind=dp), parameter :: EIGEN_NUMERICAL_TOL = 1.0e-10_dp

  ! ------------------------------------------------------------------
  ! Energy-window authority (ADR 0005, issue #03).
  !
  ! Single source of [emin, emax] for every FEAST consumer. The user
  ! [solver] window (nonzero user_emin/user_emax) is honored verbatim;
  ! otherwise the bound is derived from the supplied source:
  !   - envelope (two CSR): the Gershgorin bounds at the sweep's two
  !     endpoints (k=0 and k_max), UNIONED into ONE stable window per
  !     sweep — the dispersion-aware envelope. Per-k moving windows are
  !     REJECTED by design (ADR 0005): branch tracking needs a stable
  !     eigenvalue set point-to-point.
  !   - single (one CSR):   the one-k Gershgorin bound (g-factor Γ /
  !     single-H init paths).
  !   - evals (array):      min/max over an eigenvalue array already
  !     held by the caller (optics accumulation, Green's LDOS).
  !
  ! The auto_compute_energy_window Gershgorin row-sum stays as the
  ! primitive; this authority orchestrates it. The primitive already
  ! pads with max(0.1*|bound|, 0.5 eV); the envelope unions the two
  ! already-padded endpoint bounds (no double-padding), and the evals
  ! variant applies the same margin convention so the sources are
  ! interchangeable.
  ! ------------------------------------------------------------------
  interface apply_solver_window
    module procedure :: asw_envelope
    module procedure :: asw_single
    module procedure :: asw_evals
  end interface apply_solver_window

  ! ------------------------------------------------------------------
  ! Configuration for the sparse eigensolver.
  ! ------------------------------------------------------------------
  type :: eigensolver_config
    character(len=10)  :: method   = 'DENSE'
    integer            :: mode     = EIGEN_MODE_FULL   ! default: FULL (valid for all methods)
    integer            :: nev      = 8
    integer            :: il       = 1
    integer            :: iu       = 8
    real(kind=dp)      :: emin     = -1.0_dp
    real(kind=dp)      :: emax     =  1.0_dp
    integer            :: max_iter = 100
    real(kind=dp)      :: tol      = 1.0e-10_dp
    integer            :: m0 = 0
  end type eigensolver_config

  ! ------------------------------------------------------------------
  ! Result from sparse eigensolver.
  ! ------------------------------------------------------------------
  type :: eigensolver_result
    integer                       :: matrix_dimension = 0
    integer                       :: nev_found = 0
    integer                       :: returned_count = 0
    integer                       :: m0_used = 0
    real(kind=dp), allocatable    :: eigenvalues(:)
    complex(kind=dp), allocatable :: eigenvectors(:,:)
    integer, allocatable           :: global_indices(:)
    integer                       :: iterations = 0
    logical                       :: converged = .false.
    integer                       :: provenance = EIGEN_PROVENANCE_UNKNOWN
    integer                       :: requested_mode = 0
    integer                       :: requested_il = 0
    integer                       :: requested_iu = 0
    integer                       :: requested_count = 0
    real(kind=dp)                 :: requested_emin = 0.0_dp
    real(kind=dp)                 :: requested_emax = 0.0_dp
    integer                       :: returned_il = 0
    integer                       :: returned_iu = 0
    integer                       :: status_quality = EIGEN_STATUS_UNSET
    integer                       :: backend_info = 0
    logical                       :: selection_complete = .false.
    logical                       :: numerically_certified = .false.
    real(kind=dp)                 :: max_scaled_residual = huge(1.0_dp)
    real(kind=dp)                 :: max_normalization_error = huge(1.0_dp)
    real(kind=dp)                 :: max_orthogonality_error = huge(1.0_dp)
    character(len=32)             :: backend_name = ''
    character(len=512)            :: diagnostic = ''
    logical                       :: was_freed = .false.
  contains
    final :: eigensolver_result_finalize
  end type eigensolver_result

  ! ------------------------------------------------------------------
  ! Abstract base type for polymorphic eigensolver dispatch.
  !
  ! One method per matrix format: solve_dense for a dense 2D array,
  ! solve_sparse for a CSR matrix. The backend (FEAST vs dense LAPACK)
  ! is fixed at construction (make_eigensolver) and never named at the
  ! call site; backend_name() exposes the resolved backend for honest
  ! diagnostics ("backend X did not converge").
  ! ------------------------------------------------------------------
  type, abstract :: eigensolver_base
  contains
    procedure(solve_dense_interface), deferred :: solve_dense
    procedure(solve_sparse_interface), deferred :: solve_sparse
    procedure(backend_name_interface), deferred :: backend_name
  end type eigensolver_base

  abstract interface
    subroutine solve_dense_interface(self, H, config, result)
      import :: eigensolver_base, dp, eigensolver_config, eigensolver_result
      class(eigensolver_base), intent(inout) :: self
      complex(kind=dp), contiguous, intent(in) :: H(:,:)
      type(eigensolver_config), intent(in) :: config
      type(eigensolver_result), intent(out) :: result
    end subroutine solve_dense_interface

    subroutine solve_sparse_interface(self, H_csr, config, result)
      import :: eigensolver_base, csr_matrix, eigensolver_config, eigensolver_result
      class(eigensolver_base), intent(inout) :: self
      type(csr_matrix), intent(in) :: H_csr
      type(eigensolver_config), intent(in) :: config
      type(eigensolver_result), intent(out) :: result
    end subroutine solve_sparse_interface

    ! Returns the resolved backend name for honest diagnostics.
    ! 'FEAST' or 'dense LAPACK' (fixed at construction).
    function backend_name_interface(self) result(name)
      import :: eigensolver_base
      class(eigensolver_base), intent(in) :: self
      character(len=:), allocatable :: name
    end function backend_name_interface
  end interface

  ! ------------------------------------------------------------------
  ! Cached upper-triangle CSR structure for repeated FEAST calls.
  ! Avoids O(NNZ) scan + 3 allocations per k-point in wire kz-sweeps.
  ! ------------------------------------------------------------------
  type :: feast_workspace
    integer, allocatable          :: rowptr_loc(:)   ! (N+1) upper-triangle row pointers
    integer, allocatable          :: colind_loc(:)   ! (nnz_upper) column indices
    integer                       :: nnz_upper = 0
    integer                       :: M0 = 0
    integer                       :: N = 0
    logical                       :: initialized = .false.
    logical                       :: was_freed = .false.
    ! Persisted subspace seed: the M0 that last produced a converged solve.
    ! A subsequent call seeds M0 from this value (capped at N, >= nev+1) so the
    ! info=3 retry tax is not re-paid on every k-point of a sweep where the
    ! eigenvalue count in the fixed energy window is ~constant. The existing
    ! info=3 retry loop remains as the backstop for any point needing more.
    integer                       :: last_successful_m0 = 0
  contains
    final :: feast_workspace_finalize
  end type feast_workspace

  ! ------------------------------------------------------------------
  ! Concrete solver types for polymorphic dispatch.
  ! ------------------------------------------------------------------
#ifdef USE_MKL_FEAST
  type, extends(eigensolver_base) :: feast_solver_t
    type(feast_workspace) :: ws
  contains
    procedure :: solve_dense => feast_solve_dense
    procedure :: solve_sparse => feast_solve_sparse_dispatch
    procedure :: backend_name => feast_backend_name
    final :: feast_solver_finalize
  end type feast_solver_t
#endif

  type, extends(eigensolver_base) :: dense_lapack_solver_t
    ! Cached LAPACK workspace — sized on first call (or when N grows),
    ! reused thereafter. Thread-safe because each OpenMP thread allocates
    ! its own solver instance (main.f90 QW sweep).
    integer                       :: cached_n = 0
    complex(kind=dp), allocatable :: A_buf(:,:), Z_buf(:,:), work(:)
    real(kind=dp), allocatable    :: W_buf(:), rwork(:)
    integer, allocatable          :: iwork(:), ifail(:)
  contains
    procedure :: solve_dense => dense_solve_dense_dispatch
    procedure :: solve_sparse => dense_solve_sparse_dispatch
    procedure :: backend_name => dense_lapack_backend_name
    final     :: dense_lapack_solver_finalize
  end type dense_lapack_solver_t

contains

  ! ==================================================================
  ! Check whether a cached feast_workspace matches the upper-triangle
  ! sparsity pattern of the current CSR matrix.
  ! ==================================================================
  logical function feast_workspace_matches_pattern(H_csr, fw, N, M0)
    type(csr_matrix), intent(in) :: H_csr
    type(feast_workspace), intent(in) :: fw
    integer, intent(in) :: N, M0

    integer :: i, j, k

    feast_workspace_matches_pattern = .false.
    if (.not. fw%initialized) return
    if (fw%N /= N .or. fw%M0 /= M0) return
    if (.not. allocated(fw%rowptr_loc)) return
    if (.not. allocated(fw%colind_loc)) return
    if (size(fw%rowptr_loc) /= N + 1) return

    do i = 1, N
      k = fw%rowptr_loc(i)
      do j = H_csr%rowptr(i), H_csr%rowptr(i+1) - 1
        if (H_csr%colind(j) >= i) then
          if (k >= fw%rowptr_loc(i + 1)) return
          if (k > fw%nnz_upper) return
          if (fw%colind_loc(k) /= H_csr%colind(j)) return
          k = k + 1
        end if
      end do
      if (k /= fw%rowptr_loc(i + 1)) return
    end do

    feast_workspace_matches_pattern = .true.
  end function feast_workspace_matches_pattern

  logical function csr_values_finite(matrix) result(ok)
    type(csr_matrix), intent(in) :: matrix
    integer :: k
    ok = .false.
    if (.not. allocated(matrix%values)) return
    do k = 1, size(matrix%values)
      if (.not. ieee_is_finite(real(matrix%values(k), dp)) .or. &
          .not. ieee_is_finite(aimag(matrix%values(k)))) return
    end do
    ok = .true.
  end function csr_values_finite

#ifdef USE_MKL_FEAST
  ! ==================================================================
  ! MKL FEAST wrapper for complex Hermitian CSR matrix.
  !
  ! Uses zfeast_hcsrev which finds all eigenvalues in [emin, emax].
  ! CSR must use 1-based indexing.  UPLO='U' (upper triangle).
  !
  ! Explicit interface from linalg module provides proper type signatures
  ! so gfortran generates correct calls without wrapper indirection.
  ! ==================================================================
  subroutine solve_feast(H_csr, config, result, fw)
    type(csr_matrix), intent(in)          :: H_csr
    type(eigensolver_config), intent(in)  :: config
    type(eigensolver_result), intent(out) :: result
    type(feast_workspace), intent(inout), optional :: fw

    integer :: N, M0, M, loop, info, i, j, k, nnz
    integer :: fpm(128)
    real(kind=dp) :: epsout
    real(kind=dp), allocatable  :: E(:), res(:)
    complex(kind=dp), allocatable :: X(:,:)
    ! Contiguous local copies for FEAST (avoids allocatable component issues)
    complex(kind=dp), allocatable :: val_loc(:)
    integer, allocatable :: rowptr_loc(:), colind_loc(:)
    logical :: fw_match
    ! Retry loop for info=3 (subspace too small)
    integer, parameter :: MAX_RETRY = 3
    integer :: retry, M0_initial
    character(len=512) :: message
    logical :: cache_is_fresh

    N = H_csr%nrows
    call initialize_result_metadata(result, config, N, 'FEAST')
    if (N <= 0) then
      call mark_result_failure(result, EIGEN_STATUS_INVALID, &
        'FEAST received an empty CSR matrix')
      return
    end if
    if (.not. csr_values_finite(H_csr)) then
      call mark_result_failure(result, EIGEN_STATUS_INVALID, 'FEAST matrix values must be finite')
      return
    end if
    if (.not. ieee_is_finite(config%emin) .or. .not. ieee_is_finite(config%emax)) then
      call mark_result_failure(result, EIGEN_STATUS_INVALID, 'invalid FEAST ENERGY window: bounds must be finite')
      return
    end if
    if (config%emin >= config%emax) then
      call mark_result_failure(result, EIGEN_STATUS_INVALID, 'invalid FEAST ENERGY window: emin must be less than emax')
      return
    end if

    call feastinit(fpm)
    fpm(4) = config%max_iter  ! max FEAST refinement iterations

    if (config%tol > 0.0_dp) then
      fpm(3) = max(1, min(15, int(-log10(config%tol))))
    end if

    fpm(1) = 0  ! silent mode
    fpm(2) = 16 ! contour quadrature points (12-16 recommended for degenerate spectra)

    M0 = config%m0
    if (M0 <= 0) M0 = 2 * config%nev
    M0 = max(M0, config%nev + 1)
    M0 = min(M0, N)  ! FEAST requires M0 <= N

    ! Seed from a previously-converged subspace size (if any) so a k-sweep does
    ! not re-pay the info=3 retry tax on every point. Never smaller than the
    ! user's setting (M0 is already >= that here), never larger than N. The
    ! persisted seed is only used when the caller passed a reusable workspace.
    if (present(fw)) then
      if (fw%last_successful_m0 > M0) then
        M0 = fw%last_successful_m0
        M0 = max(M0, config%nev + 1)
        M0 = min(M0, N)
      end if
    end if

    M0_initial = M0

    ! ------------------------------------------------------------------
    ! Retry loop: on info=3 (subspace too small), double M0 and retry.
    ! Free cached workspace on retry since the pattern no longer matches.
    ! ------------------------------------------------------------------
    cache_is_fresh = .false.
    do retry = 1, MAX_RETRY
      if (retry > 1) then
        ! Double M0, capped at N
        M0 = min(2 * M0, N)
        print *, '  FEAST info=3 retry ', retry, '/', MAX_RETRY, ': M0 increased to ', M0
        ! Invalidate workspace cache (M0 changed)
        if (present(fw)) then
          if (fw%initialized) call feast_workspace_free(fw)
        end if
        cache_is_fresh = .false.
      end if

      ! Reallocate arrays if M0 changed
      if (allocated(E)) deallocate(E)
      if (allocated(X)) deallocate(X)
      if (allocated(res)) deallocate(res)
      allocate(E(M0))
      allocate(X(N, M0))
      allocate(res(M0))
      E = 0.0_dp
      X = cmplx(0.0_dp, 0.0_dp, kind=dp)
      res = 0.0_dp

      ! Extract upper triangle only (FEAST UPLO='U' requires col >= row).
      fw_match = .false.
      if (present(fw)) fw_match = feast_workspace_matches_pattern(H_csr, fw, N, M0)
      if (fw_match) then
        ! Fast path: reuse cached upper-triangle structure, just update values
        allocate(val_loc(fw%nnz_upper))
        do i = 1, N
          k = fw%rowptr_loc(i)
          do j = H_csr%rowptr(i), H_csr%rowptr(i+1) - 1
            if (H_csr%colind(j) >= i) then
              val_loc(k) = H_csr%values(j)
              k = k + 1
            end if
          end do
        end do
        ! Use cached rowptr and colind directly
        call zfeast_hcsrev('U', N, val_loc, fw%rowptr_loc, fw%colind_loc, &
                           fpm, epsout, loop, config%emin, config%emax, M0, &
                           E, X, M, res, info)
        deallocate(val_loc)
        cache_is_fresh = .true.
      else
        ! Free stale cache before rebuilding
        if (present(fw)) then
          if (fw%initialized .and. .not. cache_is_fresh) call feast_workspace_free(fw)
        end if
        ! Original path: count, allocate, fill
        allocate(rowptr_loc(N+1))
        rowptr_loc = 0
        do i = 1, N
          do k = H_csr%rowptr(i), H_csr%rowptr(i+1) - 1
            if (H_csr%colind(k) >= i) then
              rowptr_loc(i+1) = rowptr_loc(i+1) + 1
            end if
          end do
        end do
        rowptr_loc(1) = 1
        do i = 1, N
          rowptr_loc(i+1) = rowptr_loc(i) + rowptr_loc(i+1)
        end do
        nnz = rowptr_loc(N+1) - 1

        allocate(val_loc(nnz), colind_loc(nnz))
        do i = 1, N
          k = rowptr_loc(i)
          do j = H_csr%rowptr(i), H_csr%rowptr(i+1) - 1
            if (H_csr%colind(j) >= i) then
              val_loc(k) = H_csr%values(j)
              colind_loc(k) = H_csr%colind(j)
              k = k + 1
            end if
          end do
        end do

        call zfeast_hcsrev('U', N, val_loc, rowptr_loc, colind_loc, &
                           fpm, epsout, loop, config%emin, config%emax, M0, &
                           E, X, M, res, info)

        ! Cache for future calls
        if (present(fw)) then
          call move_alloc(rowptr_loc, fw%rowptr_loc)
          call move_alloc(colind_loc, fw%colind_loc)
          fw%nnz_upper = nnz
          fw%M0 = M0
          fw%N = N
          fw%initialized = .true.
          fw%was_freed = .false.
          cache_is_fresh = .true.
        else
          deallocate(rowptr_loc, colind_loc)
        end if

        deallocate(val_loc)
      end if

      ! Check convergence: exit loop unless info=3 (subspace too small)
      if (info /= 3) exit

      ! If M0 already equals N, no point retrying
      if (M0 >= N) exit
    end do

    result%iterations = loop
    result%m0_used = M0
    result%backend_info = info
    result%converged = info == 0
    if (info == 0) then
      result%status_quality = EIGEN_STATUS_CONVERGED
    else if (info == 2) then
      result%status_quality = EIGEN_STATUS_WARNING
    else
      result%status_quality = EIGEN_STATUS_FAILED
    end if

    ! Persist the subspace size that actually produced a converged solve, so
    ! the next call can seed from it and avoid re-paying the retry tax. The
    ! energy window is fixed across a k-sweep, so the needed subspace is
    ! ~constant; seeding avoids repeated info=3 retries without changing which
    ! eigenpairs FEAST returns.
    if (info < 0) then
      print *, 'FEAST error: info =', info
    else if (info == 2) then
      print *, 'FEAST warning: max iterations reached, results may be inaccurate.'
    else if (info == 3) then
      if (M0_initial /= M0) then
        print *, '  WARNING: FEAST subspace still too small after retries.'
        print *, '  M0 grew from ', M0_initial, ' to ', M0, '. Increase m0 or narrow energy window.'
      else
        print *, '  WARNING: FEAST subspace too small (info=3). Missing eigenvalues.'
        print *, '  Increase m0 or narrow the energy window.'
      end if
    end if

    ! FEAST's warning and failure statuses are never strict results.  Keep
    ! the backend info and retry context in the result diagnostic, but discard
    ! the converged-so-far arrays so no consumer can continue positionally.
    if (info /= 0) then
      if (info == 2) then
        result%diagnostic = 'FEAST warning status: info=2 (maximum iterations reached)'
        call mark_result_failure(result, EIGEN_STATUS_WARNING, trim(result%diagnostic))
      else if (info == 3) then
        result%diagnostic = 'FEAST incomplete after retries: info=3 (subspace too small)'
        call mark_result_failure(result, EIGEN_STATUS_FAILED, trim(result%diagnostic))
      else
        write(result%diagnostic, '(A,I0)') 'FEAST backend failure: info=', info
        call mark_result_failure(result, EIGEN_STATUS_FAILED, trim(result%diagnostic))
      end if
      deallocate(E, X, res)
      return
    end if

    if (M <= 0 .or. M > M0) then
      call mark_result_failure(result, EIGEN_STATUS_FAILED, &
        'FEAST returned an invalid eigenpair count after convergence')
      deallocate(E, X, res)
      return
    end if

    ! info=0 certifies FEAST convergence for the eigenpairs it found.  A
    ! FULL result must cover the complete matrix, while an ENERGY result
    ! may intentionally be a partial spectrum only when its exact requested
    ! count is returned.  Wire consumers apply the stronger energy-window
    ! identity check before branch tracking; no consumer may infer a count
    ! from a partial result.
    if (M < N) then
      if (config%mode /= EIGEN_MODE_ENERGY .or. (config%nev > 0 .and. M /= config%nev)) then
        write(message, '(A,I0,A,I0,A)') &
          'FEAST incomplete: info=0 returned ', M, ' of ', N, &
          ' eigenpairs and not the exact ENERGY count'
        call mark_result_failure(result, EIGEN_STATUS_FAILED, trim(message))
        deallocate(E, X, res)
        return
      end if
    end if

    result%nev_found = M
    result%returned_count = M
    allocate(result%eigenvalues(M))
    allocate(result%eigenvectors(N, M))
    do i = 1, M
      result%eigenvalues(i) = E(i)
      result%eigenvectors(:, i) = X(:, i)
    end do
    call sort_eigenpairs_ascending(result%eigenvalues, result%eigenvectors)

    ! For a complete result, cardinality proves global identity.  For an
    ! exact ENERGY subset, the result carries only the ordered states in the
    ! configured window; their local order is intentionally not treated as a
    ! global-index band slice by the wire selector.
    allocate(result%global_indices(M))
    do i = 1, M
      result%global_indices(i) = i
    end do
    result%returned_il = 1
    result%returned_iu = M
    result%selection_complete = .true.
    call certify_sparse_result_numerics(H_csr, result)
    if (result%selection_complete .and. result%numerically_certified) then
      if (present(fw)) fw%last_successful_m0 = M0
      if (M == N) then
        result%diagnostic = 'FEAST result converged with complete global provenance'
      else
        result%diagnostic = 'FEAST ENERGY result converged with exact requested count'
      end if
    end if

    deallocate(E, X, res)
  end subroutine solve_feast
#endif /* USE_MKL_FEAST */

  ! ==================================================================
  ! Gershgorin energy window estimation.
  !
  ! Row-sum bounds: emin <= lambda_min, emax >= lambda_max.
  ! 10% margin for safety.
  ! ==================================================================
  subroutine auto_compute_energy_window(H_csr, emin, emax)
    type(csr_matrix), intent(in)  :: H_csr
    real(kind=dp), intent(out) :: emin, emax

    integer :: row, k, N
    real(kind=dp) :: row_sum, diag_val, rmin, rmax
    real(kind=dp), parameter :: margin_frac = 0.1_dp
    real(kind=dp), parameter :: margin_floor = 0.5_dp  ! eV

    N = H_csr%nrows
    if (N == 0) then
      emin = -1.0_dp
      emax = 1.0_dp
      return
    end if

    rmin = 0.0_dp
    rmax = 0.0_dp

    do row = 1, N
      diag_val = 0.0_dp
      row_sum = 0.0_dp
      do k = H_csr%rowptr(row), H_csr%rowptr(row + 1) - 1
        if (.not. ieee_is_finite(real(H_csr%values(k), dp)) .or. &
            .not. ieee_is_finite(aimag(H_csr%values(k)))) then
          error stop 'auto_compute_energy_window: matrix values must be finite'
        end if
        if (H_csr%colind(k) == row) then
          diag_val = real(H_csr%values(k), kind=dp)
        else
          row_sum = row_sum + abs(H_csr%values(k))
        end if
      end do
      if (row == 1) then
        rmin = diag_val - row_sum
        rmax = diag_val + row_sum
      else
        rmin = min(rmin, diag_val - row_sum)
        rmax = max(rmax, diag_val + row_sum)
      end if
    end do

    emin = rmin - max(margin_frac * abs(rmin), margin_floor)
    emax = rmax + max(margin_frac * abs(rmax), margin_floor)
  end subroutine auto_compute_energy_window

  ! ==================================================================
  ! Energy-window authority implementations (ADR 0005, issue #03).
  !
  ! Three specific procedures, one generic interface (apply_solver_window
  ! above). Each honors a user-override window (nonzero user_emin /
  ! user_emax) directly; otherwise derives the bound from its source.
  ! ==================================================================

  ! ------------------------------------------------------------------
  ! Apply the documented margin convention to a raw [lo, hi] spectral
  ! extent. Used by the evals variant so it matches the Gershgorin
  ! primitive's padding (max(10%, 0.5 eV)), keeping the two bound
  ! sources interchangeable. Private helper.
  ! ------------------------------------------------------------------
  subroutine asw_apply_margin(lo, hi, emin_out, emax_out)
    real(kind=dp), intent(in)  :: lo, hi
    real(kind=dp), intent(out) :: emin_out, emax_out
    real(kind=dp), parameter :: margin_frac  = 0.1_dp
    real(kind=dp), parameter :: margin_floor = 0.5_dp  ! eV

    emin_out = lo - max(margin_frac * abs(lo), margin_floor)
    emax_out = hi + max(margin_frac * abs(hi), margin_floor)
  end subroutine asw_apply_margin

  ! ------------------------------------------------------------------
  ! Variant 1 — sweep envelope (dispersion-aware).
  !
  ! Takes the Hamiltonian CSRs at the sweep's two endpoints (k=0 and
  ! k_max). Computes the Gershgorin bound at each via the primitive
  ! (which already pads each bound with the documented margin), then
  ! UNIONS them: emin = min over endpoints, emax = max over endpoints.
  ! The result is ONE stable window per sweep — the invariant that
  ! lets the wire kz-sweep do per-k branch tracking (ADR 0005).
  !
  ! If the user set a window (both nonzero), honor it verbatim and do
  ! not touch either matrix. This collapses the if-override boilerplate
  ! that was previously copy-pasted across main.f90 / simulation_setup /
  ! green_functions.
  ! ------------------------------------------------------------------
  subroutine asw_envelope(H_k0, H_kmax, user_emin, user_emax, emin_out, emax_out)
    type(csr_matrix), intent(in) :: H_k0, H_kmax
    real(kind=dp), intent(in)    :: user_emin, user_emax
    real(kind=dp), intent(out)   :: emin_out, emax_out

    real(kind=dp) :: emin_k0, emax_k0, emin_kmax, emax_kmax

    if (user_emin /= 0.0_dp .or. user_emax /= 0.0_dp) then
      emin_out = user_emin
      emax_out = user_emax
      return
    end if

    call auto_compute_energy_window(H_k0,   emin_k0,   emax_k0)
    call auto_compute_energy_window(H_kmax, emin_kmax, emax_kmax)
    emin_out = min(emin_k0, emin_kmax)
    emax_out = max(emax_k0, emax_kmax)
  end subroutine asw_envelope

  ! ------------------------------------------------------------------
  ! Variant 2 — single-k bound (one CSR).
  !
  ! The g-factor Γ path and every single-H init block. Reduces to the
  ! one-k Gershgorin primitive (+ its margin). Override honored.
  ! ------------------------------------------------------------------
  subroutine asw_single(H, user_emin, user_emax, emin_out, emax_out)
    type(csr_matrix), intent(in) :: H
    real(kind=dp), intent(in)    :: user_emin, user_emax
    real(kind=dp), intent(out)   :: emin_out, emax_out

    if (user_emin /= 0.0_dp .or. user_emax /= 0.0_dp) then
      emin_out = user_emin
      emax_out = user_emax
      return
    end if
    call auto_compute_energy_window(H, emin_out, emax_out)
  end subroutine asw_single

  ! ------------------------------------------------------------------
  ! Variant 3 — spectral (eigenvalue-array) source.
  !
  ! Consumers that already hold an eigenvalue array (optics
  ! accumulation, Green's-function LDOS) accept it as the bound source.
  ! Applies the SAME margin convention as the Gershgorin primitive so
  ! the two sources are interchangeable. Override honored.
  ! ------------------------------------------------------------------
  subroutine asw_evals(evals, user_emin, user_emax, emin_out, emax_out)
    real(kind=dp), intent(in)  :: evals(:)
    real(kind=dp), intent(in)  :: user_emin, user_emax
    real(kind=dp), intent(out) :: emin_out, emax_out

    if (user_emin /= 0.0_dp .or. user_emax /= 0.0_dp) then
      emin_out = user_emin
      emax_out = user_emax
      return
    end if
    if (size(evals) == 0) then
      ! Degenerate: no eigenvalues. Return a tiny window centered at 0
      ! (the caller will see no eigenvalues in it either, which is the
      ! honest result). Matches auto_compute_energy_window's empty guard.
      emin_out = -1.0_dp
      emax_out =  1.0_dp
      return
    end if
    if (.not. all(ieee_is_finite(evals))) then
      error stop 'apply_solver_window: eigenvalues must be finite'
    end if
    call asw_apply_margin(minval(evals), maxval(evals), emin_out, emax_out)
  end subroutine asw_evals

  ! ==================================================================
  ! Initialize the public result contract before a backend call.
  ! ==================================================================
  subroutine initialize_result_metadata(result, config, n, backend)
    type(eigensolver_result), intent(out) :: result
    type(eigensolver_config), intent(in) :: config
    integer, intent(in) :: n
    character(len=*), intent(in) :: backend

    result%was_freed = .false.
    result%matrix_dimension = n
    result%backend_name = ''
    result%backend_name(1:min(len(result%backend_name), len_trim(backend))) = &
      backend(1:min(len(result%backend_name), len_trim(backend)))
    result%requested_mode = config%mode
    result%requested_emin = config%emin
    result%requested_emax = config%emax
    result%requested_il = 0
    result%requested_iu = 0
    result%requested_count = 0
    result%provenance = EIGEN_PROVENANCE_UNKNOWN
    select case (config%mode)
    case (EIGEN_MODE_FULL)
      result%provenance = EIGEN_PROVENANCE_FULL
      result%requested_il = 1
      result%requested_iu = n
      result%requested_count = n
    case (EIGEN_MODE_INDEX)
      result%provenance = EIGEN_PROVENANCE_INDEX
      result%requested_il = config%il
      result%requested_iu = config%iu
      if (config%iu >= config%il) then
        result%requested_count = config%iu - config%il + 1
      end if
    case (EIGEN_MODE_ENERGY)
      result%provenance = EIGEN_PROVENANCE_ENERGY
      result%requested_count = max(0, config%nev)
    end select

    result%nev_found = 0
    result%returned_count = 0
    result%returned_il = 0
    result%returned_iu = 0
    result%m0_used = 0
    result%iterations = 0
    result%converged = .false.
    result%selection_complete = .false.
    result%numerically_certified = .false.
    result%max_scaled_residual = huge(1.0_dp)
    result%max_normalization_error = huge(1.0_dp)
    result%max_orthogonality_error = huge(1.0_dp)
    result%status_quality = EIGEN_STATUS_UNSET
    result%backend_info = 0
    result%diagnostic = ''
    if (allocated(result%eigenvalues)) deallocate(result%eigenvalues)
    if (allocated(result%eigenvectors)) deallocate(result%eigenvectors)
    if (allocated(result%global_indices)) deallocate(result%global_indices)
  end subroutine initialize_result_metadata

  ! ==================================================================
  ! Mark a backend result as a hard failure and discard partial arrays.
  ! ==================================================================
  subroutine mark_result_failure(result, status, message)
    type(eigensolver_result), intent(inout) :: result
    integer, intent(in) :: status
    character(len=*), intent(in) :: message

    result%status_quality = status
    result%converged = .false.
    result%selection_complete = .false.
    result%numerically_certified = .false.
    result%provenance = EIGEN_PROVENANCE_UNKNOWN
    result%nev_found = 0
    result%returned_count = 0
    result%returned_il = 0
    result%returned_iu = 0
    result%diagnostic = trim(message)
    if (allocated(result%eigenvalues)) deallocate(result%eigenvalues)
    if (allocated(result%eigenvectors)) deallocate(result%eigenvectors)
    if (allocated(result%global_indices)) deallocate(result%global_indices)
  end subroutine mark_result_failure

  logical function complex_is_finite(value)
    complex(kind=dp), intent(in) :: value

    complex_is_finite = ieee_is_finite(real(value, kind=dp)) .and. &
      ieee_is_finite(aimag(value))
  end function complex_is_finite

  ! ==================================================================
  ! Check dense eigenpairs against the matrix held by the caller.
  ! ==================================================================
  subroutine certify_dense_result_numerics(H, result)
    complex(kind=dp), contiguous, intent(in) :: H(:,:)
    type(eigensolver_result), intent(inout) :: result

    integer :: i, j, n, m
    real(kind=dp) :: matrix_scale, vector_norm, residual_norm, denominator
    real(kind=dp) :: residual_error, normalization_error, orthogonality_error
    complex(kind=dp), allocatable :: residual(:)
    logical :: status_failed, residual_failed, normalization_failed, orthogonality_failed
    character(len=256) :: failed_gates

    result%max_scaled_residual = 0.0_dp
    result%max_normalization_error = 0.0_dp
    result%max_orthogonality_error = 0.0_dp
    result%numerically_certified = .false.

    n = size(H, 1)
    m = result%nev_found
    if (size(H, 2) /= n .or. m < 0 .or. .not. allocated(result%eigenvalues) .or. &
        .not. allocated(result%eigenvectors) .or. .not. allocated(result%global_indices)) then
      call mark_result_failure(result, EIGEN_STATUS_NUMERICAL_FAILURE, &
        'dense eigenpair storage is incomplete for certification')
      return
    end if
    if (size(result%eigenvalues) /= m .or. size(result%eigenvectors, 1) /= n .or. &
        size(result%eigenvectors, 2) /= m .or. size(result%global_indices) /= m) then
      call mark_result_failure(result, EIGEN_STATUS_NUMERICAL_FAILURE, &
        'dense eigenpair dimensions are inconsistent for certification')
      return
    end if

    do j = 1, n
      do i = 1, n
        if (.not. complex_is_finite(H(i, j))) then
          call mark_result_failure(result, EIGEN_STATUS_NUMERICAL_FAILURE, &
            'dense eigenpair numerical certification failed: non-finite matrix value')
          return
        end if
      end do
    end do
    do i = 1, m
      if (.not. ieee_is_finite(result%eigenvalues(i))) then
        call mark_result_failure(result, EIGEN_STATUS_NUMERICAL_FAILURE, &
          'dense eigenpair numerical certification failed: non-finite eigenvalue')
        return
      end if
      do j = 1, n
        if (.not. complex_is_finite(result%eigenvectors(j, i))) then
          call mark_result_failure(result, EIGEN_STATUS_NUMERICAL_FAILURE, &
            'dense eigenpair numerical certification failed: non-finite eigenvector')
          return
        end if
      end do
    end do

    if (m == 0) then
      call mark_result_failure(result, EIGEN_STATUS_NUMERICAL_FAILURE, &
        'dense eigenpair result is empty for certification')
      return
    end if

    matrix_scale = max(1.0_dp, maxval(sum(abs(H), dim=1)))
    if (.not. ieee_is_finite(matrix_scale)) then
      call mark_result_failure(result, EIGEN_STATUS_NUMERICAL_FAILURE, &
        'dense eigenpair numerical certification failed: non-finite matrix scale')
      return
    end if
    allocate(residual(n))
    do i = 1, m
      vector_norm = sqrt(sum(abs(result%eigenvectors(:, i))**2))
      residual = matmul(H, result%eigenvectors(:, i)) - &
        result%eigenvalues(i) * result%eigenvectors(:, i)
      residual_norm = sqrt(sum(abs(residual)**2))
      denominator = max(1.0_dp, matrix_scale * vector_norm + &
        abs(result%eigenvalues(i)) * vector_norm)
      residual_error = residual_norm / denominator
      normalization_error = abs(vector_norm - 1.0_dp)
      if (.not. ieee_is_finite(vector_norm) .or. .not. ieee_is_finite(residual_norm) .or. &
          .not. ieee_is_finite(denominator) .or. .not. ieee_is_finite(residual_error) .or. &
          .not. ieee_is_finite(normalization_error)) then
        deallocate(residual)
        call mark_result_failure(result, EIGEN_STATUS_NUMERICAL_FAILURE, &
          'dense eigenpair numerical certification failed: non-finite residual metric')
        return
      end if
      result%max_scaled_residual = max(result%max_scaled_residual, residual_error)
      result%max_normalization_error = max(result%max_normalization_error, normalization_error)
    end do

    do i = 1, m - 1
      do j = i + 1, m
        orthogonality_error = abs(dot_product(result%eigenvectors(:, i), &
          result%eigenvectors(:, j)))
        if (.not. ieee_is_finite(orthogonality_error)) then
          deallocate(residual)
          call mark_result_failure(result, EIGEN_STATUS_NUMERICAL_FAILURE, &
            'dense eigenpair numerical certification failed: non-finite orthogonality metric')
          return
        end if
        result%max_orthogonality_error = max(result%max_orthogonality_error, &
          orthogonality_error)
      end do
    end do
    deallocate(residual)

    status_failed = result%status_quality /= EIGEN_STATUS_CONVERGED
    residual_failed = result%max_scaled_residual > EIGEN_RESIDUAL_TOL
    normalization_failed = result%max_normalization_error > EIGEN_NUMERICAL_TOL
    orthogonality_failed = result%max_orthogonality_error > EIGEN_NUMERICAL_TOL
    result%numerically_certified = result%status_quality == EIGEN_STATUS_CONVERGED .and. &
      .not. residual_failed .and. .not. normalization_failed .and. &
      .not. orthogonality_failed
    if (.not. result%numerically_certified) then
      failed_gates = ''
      if (status_failed) then
        failed_gates = 'solver status gate failed'
      end if
      if (residual_failed) then
        if (len_trim(failed_gates) > 0) failed_gates = trim(failed_gates) // '; '
        failed_gates = trim(failed_gates) // 'residual gate failed'
      end if
      if (normalization_failed) then
        if (len_trim(failed_gates) > 0) failed_gates = trim(failed_gates) // '; '
        failed_gates = trim(failed_gates) // 'normalization gate failed'
      end if
      if (orthogonality_failed) then
        if (len_trim(failed_gates) > 0) failed_gates = trim(failed_gates) // '; '
        failed_gates = trim(failed_gates) // 'orthogonality gate failed'
      end if
      call mark_result_failure(result, EIGEN_STATUS_NUMERICAL_FAILURE, &
        'dense eigenpair numerical certification failed: ' // trim(failed_gates))
    end if
  end subroutine certify_dense_result_numerics

  ! ==================================================================
  ! Check sparse eigenpairs against the CSR matrix held by the caller.
  ! The gate deliberately uses the repository CSR SpMV primitive so the
  ! accepted result is tested against the exact operator FEAST consumed.
  ! ==================================================================
  ! FEAST reads the upper triangle, but residuals use the complete CSR.
  ! Walk sorted rows in transpose order, once per entry. Missing partners
  ! represent implicit zeros, including for explicitly stored zero entries.
  logical function csr_is_hermitian(h) result(ok)
    type(csr_matrix), intent(in) :: h
    integer, allocatable :: cursor(:)
    integer :: row, col, k, j
    complex(dp) :: partner

    ok = .false.
    cursor = h%rowptr(:h%nrows)
    do row = 1, h%nrows
      do k = h%rowptr(row), h%rowptr(row+1)-1
        col = h%colind(k)
        if (k > h%rowptr(row)) then
          if (col <= h%colind(k-1)) return
        end if
        j = cursor(col)
        do while (j < h%rowptr(col+1))
          if (h%colind(j) >= row) exit
          j = j+1
        end do
        cursor(col) = j
        partner = (0.0_dp,0.0_dp)
        if (j < h%rowptr(col+1)) then
          if (h%colind(j) == row) partner = conjg(h%values(j))
        end if
        if (abs(h%values(k)-partner) > EIGEN_RESIDUAL_TOL * max(1.0_dp,abs(h%values(k)),abs(partner))) return
      end do
    end do
    ok = .true.
  end function csr_is_hermitian

  subroutine certify_sparse_result_numerics(H, result)
    type(csr_matrix), intent(in) :: H
    type(eigensolver_result), intent(inout) :: result

    integer :: i, j, k, row, n, m
    real(kind=dp) :: matrix_scale, row_sum, vector_norm, residual_norm
    real(kind=dp) :: denominator, residual_error, normalization_error
    real(kind=dp) :: orthogonality_error
    complex(kind=dp), allocatable :: action(:), residual(:)
    logical :: status_failed, residual_failed, normalization_failed
    logical :: orthogonality_failed
    character(len=256) :: failed_gates

    result%max_scaled_residual = 0.0_dp
    result%max_normalization_error = 0.0_dp
    result%max_orthogonality_error = 0.0_dp
    result%numerically_certified = .false.

    n = H%nrows
    m = result%nev_found
    if (n <= 0 .or. H%ncols /= n .or. .not. allocated(H%rowptr) .or. &
        .not. allocated(H%colind) .or. .not. allocated(H%values)) then
      call mark_result_failure(result, EIGEN_STATUS_NUMERICAL_FAILURE, &
        'sparse operator storage is incomplete for certification')
      return
    end if
    if (size(H%rowptr) /= n + 1 .or. size(H%colind) /= H%nnz .or. &
        size(H%values) /= H%nnz) then
      call mark_result_failure(result, EIGEN_STATUS_NUMERICAL_FAILURE, &
        'sparse operator dimensions are inconsistent for certification')
      return
    end if
    do i = 1, n + 1
      if (H%rowptr(i) < 1 .or. H%rowptr(i) > H%nnz + 1) then
        call mark_result_failure(result, EIGEN_STATUS_NUMERICAL_FAILURE, &
          'sparse operator CSR row pointers are out of bounds')
        return
      end if
    end do
    do i = 1, n
      if (H%rowptr(i) > H%rowptr(i + 1)) then
        call mark_result_failure(result, EIGEN_STATUS_NUMERICAL_FAILURE, &
          'sparse operator CSR row pointers are not monotone')
        return
      end if
    end do
    if (H%rowptr(1) /= 1 .or. H%rowptr(n + 1) /= H%nnz + 1) then
      call mark_result_failure(result, EIGEN_STATUS_NUMERICAL_FAILURE, &
        'sparse operator CSR row pointers have invalid endpoints')
      return
    end if
    do k = 1, H%nnz
      if (H%colind(k) < 1 .or. H%colind(k) > n) then
        call mark_result_failure(result, EIGEN_STATUS_NUMERICAL_FAILURE, &
          'sparse operator CSR column index is out of bounds')
        return
      end if
    end do
    if (m <= 0 .or. .not. allocated(result%eigenvalues) .or. &
        .not. allocated(result%eigenvectors)) then
      call mark_result_failure(result, EIGEN_STATUS_NUMERICAL_FAILURE, &
        'sparse eigenpair storage is incomplete for certification')
      return
    end if
    if (size(result%eigenvalues) /= m .or. size(result%eigenvectors, 1) /= n .or. &
        size(result%eigenvectors, 2) /= m) then
      call mark_result_failure(result, EIGEN_STATUS_NUMERICAL_FAILURE, &
        'sparse eigenpair dimensions are inconsistent for certification')
      return
    end if

    matrix_scale = 1.0_dp
    do row = 1, n
      row_sum = 0.0_dp
      do k = H%rowptr(row), H%rowptr(row + 1) - 1
        if (.not. complex_is_finite(H%values(k))) then
          call mark_result_failure(result, EIGEN_STATUS_NUMERICAL_FAILURE, &
            'sparse eigenpair numerical certification failed: non-finite CSR value')
          return
        end if
        row_sum = row_sum + abs(H%values(k))
        if (.not. ieee_is_finite(row_sum)) then
          call mark_result_failure(result, EIGEN_STATUS_NUMERICAL_FAILURE, &
            'sparse eigenpair numerical certification failed: non-finite CSR row scale')
          return
        end if
      end do
      matrix_scale = max(matrix_scale, row_sum)
    end do
    if (.not. ieee_is_finite(matrix_scale)) then
      call mark_result_failure(result, EIGEN_STATUS_NUMERICAL_FAILURE, &
        'sparse eigenpair numerical certification failed: non-finite CSR matrix scale')
      return
    end if

    if (.not. csr_is_hermitian(H)) then
      call mark_result_failure(result, EIGEN_STATUS_NUMERICAL_FAILURE, &
        'sparse certification requires a Hermitian matrix with strictly sorted CSR rows')
      return
    end if

    allocate(action(n), residual(n))
    do i = 1, m
      if (.not. ieee_is_finite(result%eigenvalues(i))) then
        deallocate(action, residual)
        call mark_result_failure(result, EIGEN_STATUS_NUMERICAL_FAILURE, &
          'sparse eigenpair numerical certification failed: non-finite eigenvalue')
        return
      end if
      do row = 1, n
        if (.not. complex_is_finite(result%eigenvectors(row, i))) then
          deallocate(action, residual)
          call mark_result_failure(result, EIGEN_STATUS_NUMERICAL_FAILURE, &
            'sparse eigenpair numerical certification failed: non-finite eigenvector')
          return
        end if
      end do
      action = cmplx(0.0_dp, 0.0_dp, kind=dp)
      call csr_spmv(H, result%eigenvectors(:, i), action, &
        cmplx(1.0_dp, 0.0_dp, kind=dp), cmplx(0.0_dp, 0.0_dp, kind=dp))
      do row = 1, n
        if (.not. complex_is_finite(action(row))) then
          deallocate(action, residual)
          call mark_result_failure(result, EIGEN_STATUS_NUMERICAL_FAILURE, &
            'sparse eigenpair numerical certification failed: non-finite operator action')
          return
        end if
      end do
      residual = action - result%eigenvalues(i) * result%eigenvectors(:, i)
      do row = 1, n
        if (.not. complex_is_finite(residual(row))) then
          deallocate(action, residual)
          call mark_result_failure(result, EIGEN_STATUS_NUMERICAL_FAILURE, &
            'sparse eigenpair numerical certification failed: non-finite residual')
          return
        end if
      end do
      vector_norm = sqrt(sum(abs(result%eigenvectors(:, i))**2))
      residual_norm = sqrt(sum(abs(residual)**2))
      denominator = max(1.0_dp, matrix_scale * vector_norm + &
        abs(result%eigenvalues(i)) * vector_norm)
      residual_error = residual_norm / denominator
      normalization_error = abs(vector_norm - 1.0_dp)
      if (.not. ieee_is_finite(vector_norm) .or. .not. ieee_is_finite(residual_norm) .or. &
          .not. ieee_is_finite(denominator) .or. .not. ieee_is_finite(residual_error) .or. &
          .not. ieee_is_finite(normalization_error)) then
        deallocate(action, residual)
        call mark_result_failure(result, EIGEN_STATUS_NUMERICAL_FAILURE, &
          'sparse eigenpair numerical certification failed: non-finite residual metric')
        return
      end if
      result%max_scaled_residual = max(result%max_scaled_residual, residual_error)
      result%max_normalization_error = max(result%max_normalization_error, normalization_error)
    end do

    do i = 1, m - 1
      do j = i + 1, m
        orthogonality_error = abs(dot_product(result%eigenvectors(:, i), &
          result%eigenvectors(:, j)))
        if (.not. ieee_is_finite(orthogonality_error)) then
          deallocate(action, residual)
          call mark_result_failure(result, EIGEN_STATUS_NUMERICAL_FAILURE, &
            'sparse eigenpair numerical certification failed: non-finite orthogonality metric')
          return
        end if
        result%max_orthogonality_error = max(result%max_orthogonality_error, &
          orthogonality_error)
      end do
    end do
    deallocate(action, residual)

    status_failed = result%status_quality /= EIGEN_STATUS_CONVERGED
    residual_failed = result%max_scaled_residual > EIGEN_RESIDUAL_TOL
    normalization_failed = result%max_normalization_error > EIGEN_NUMERICAL_TOL
    orthogonality_failed = result%max_orthogonality_error > EIGEN_NUMERICAL_TOL
    result%numerically_certified = result%status_quality == EIGEN_STATUS_CONVERGED .and. &
      .not. residual_failed .and. .not. normalization_failed .and. &
      .not. orthogonality_failed
    if (.not. result%numerically_certified) then
      failed_gates = ''
      if (status_failed) failed_gates = 'solver status gate failed'
      if (residual_failed) then
        if (len_trim(failed_gates) > 0) failed_gates = trim(failed_gates) // '; '
        failed_gates = trim(failed_gates) // 'residual gate failed'
      end if
      if (normalization_failed) then
        if (len_trim(failed_gates) > 0) failed_gates = trim(failed_gates) // '; '
        failed_gates = trim(failed_gates) // 'normalization gate failed'
      end if
      if (orthogonality_failed) then
        if (len_trim(failed_gates) > 0) failed_gates = trim(failed_gates) // '; '
        failed_gates = trim(failed_gates) // 'orthogonality gate failed'
      end if
      call mark_result_failure(result, EIGEN_STATUS_NUMERICAL_FAILURE, &
        'sparse eigenpair numerical certification failed: ' // trim(failed_gates))
    end if
  end subroutine certify_sparse_result_numerics

  ! ------------------------------------------------------------------
  ! Re-certification adapters for callers that already own selected arrays.
  ! Keep the numerical gate in one place: these wrappers populate the same
  ! result contract consumed by the solver selectors, then return its metrics.
  ! ------------------------------------------------------------------
  subroutine certify_dense_eigenpairs(H, eigenvalues, eigenvectors, ok, diagnostic, &
      max_residual, max_normalization, max_orthogonality)
    complex(kind=dp), contiguous, intent(in) :: H(:,:)
    real(kind=dp), contiguous, intent(in) :: eigenvalues(:)
    complex(kind=dp), contiguous, intent(in) :: eigenvectors(:,:)
    logical, intent(out) :: ok
    character(len=*), intent(out) :: diagnostic
    real(kind=dp), intent(out), optional :: max_residual, max_normalization, max_orthogonality

    type(eigensolver_result) :: result
    integer :: n, m, i

    n = size(H, 1)
    m = size(eigenvalues)
    result%matrix_dimension = n
    result%nev_found = m
    result%returned_count = m
    result%converged = .true.
    result%selection_complete = .true.
    result%status_quality = EIGEN_STATUS_CONVERGED
    allocate(result%eigenvalues(m), result%eigenvectors(n, m), result%global_indices(m))
    result%eigenvalues = eigenvalues
    result%eigenvectors = eigenvectors
    result%global_indices = [(i, i=1,m)]
    call certify_dense_result_numerics(H, result)
    ok = result%numerically_certified
    diagnostic = result%diagnostic
    if (present(max_residual)) max_residual = result%max_scaled_residual
    if (present(max_normalization)) max_normalization = result%max_normalization_error
    if (present(max_orthogonality)) max_orthogonality = result%max_orthogonality_error
    call eigensolver_result_free(result)
  end subroutine certify_dense_eigenpairs


  subroutine certify_sparse_eigenpairs(H, eigenvalues, eigenvectors, ok, diagnostic, &
      max_residual, max_normalization, max_orthogonality)
    type(csr_matrix), intent(in) :: H
    real(kind=dp), contiguous, intent(in) :: eigenvalues(:)
    complex(kind=dp), contiguous, intent(in) :: eigenvectors(:,:)
    logical, intent(out) :: ok
    character(len=*), intent(out) :: diagnostic
    real(kind=dp), intent(out), optional :: max_residual, max_normalization, max_orthogonality

    type(eigensolver_result) :: result
    integer :: n, m

    n = H%nrows
    m = size(eigenvalues)
    result%matrix_dimension = n
    result%nev_found = m
    result%returned_count = m
    result%converged = .true.
    result%selection_complete = .true.
    result%status_quality = EIGEN_STATUS_CONVERGED
    allocate(result%eigenvalues(m), result%eigenvectors(n, m))
    result%eigenvalues = eigenvalues
    result%eigenvectors = eigenvectors
    call certify_sparse_result_numerics(H, result)
    ok = result%numerically_certified
    diagnostic = result%diagnostic
    if (present(max_residual)) max_residual = result%max_scaled_residual
    if (present(max_normalization)) max_normalization = result%max_normalization_error
    if (present(max_orthogonality)) max_orthogonality = result%max_orthogonality_error
    call eigensolver_result_free(result)
  end subroutine certify_sparse_eigenpairs

  ! ==================================================================
  ! Enforce the exact provenance shape promised by each selection mode.
  ! ==================================================================
  subroutine validate_result_provenance(result, n, valid, reason)
    type(eigensolver_result), intent(in) :: result
    integer, intent(in) :: n
    logical, intent(out) :: valid
    character(len=*), intent(out) :: reason

    integer :: i, m, expected_count

    valid = .false.
    reason = ''
    m = result%nev_found
    if (result%provenance < EIGEN_PROVENANCE_FULL .or. &
        result%provenance > EIGEN_PROVENANCE_ENERGY) then
      reason = 'result provenance is unknown or invalid'
      return
    end if
    if (result%requested_mode < EIGEN_MODE_FULL .or. &
        result%requested_mode > EIGEN_MODE_ENERGY) then
      reason = 'requested selection mode is unknown or invalid'
      return
    end if
    if (result%returned_count /= m) then
      reason = 'returned count does not match nev_found'
      return
    end if
    if (.not. allocated(result%global_indices)) then
      reason = 'global-index metadata does not match returned count'
      return
    end if
    if (size(result%global_indices) /= m) then
      reason = 'global-index metadata does not match returned count'
      return
    end if

    select case (result%provenance)
    case (EIGEN_PROVENANCE_FULL)
      if (result%requested_mode /= EIGEN_MODE_FULL) then
        reason = 'FULL provenance has a non-FULL requested mode'
        return
      end if
      if (result%requested_il /= 1 .or. result%requested_iu /= n .or. &
          result%requested_count /= n) then
        reason = 'FULL provenance has an inconsistent requested range/count'
        return
      end if
      if (m /= n .or. result%returned_il /= 1 .or. result%returned_iu /= n) then
        reason = 'FULL provenance is not the complete global [1,N] result'
        return
      end if
      do i = 1, n
        if (result%global_indices(i) /= i) then
          reason = 'FULL provenance global indices are not exactly [1,N]'
          return
        end if
      end do

    case (EIGEN_PROVENANCE_INDEX)
      if (result%requested_mode /= EIGEN_MODE_INDEX) then
        reason = 'INDEX provenance has a non-INDEX requested mode'
        return
      end if
      if (result%requested_il < 1 .or. result%requested_iu < result%requested_il .or. &
          result%requested_iu > n) then
        reason = 'INDEX provenance has an invalid requested range'
        return
      end if
      expected_count = result%requested_iu - result%requested_il + 1
      if (result%requested_count /= expected_count .or. m /= expected_count .or. &
          result%returned_il /= result%requested_il .or. &
          result%returned_iu /= result%requested_iu) then
        reason = 'INDEX provenance does not have the exact requested range/count'
        return
      end if
      do i = 1, expected_count
        if (result%global_indices(i) /= result%requested_il + i - 1) then
          reason = 'INDEX provenance global indices are not exactly the requested range'
          return
        end if
      end do

    case (EIGEN_PROVENANCE_ENERGY)
      if (result%requested_mode /= EIGEN_MODE_ENERGY) then
        reason = 'ENERGY provenance has a non-ENERGY requested mode'
        return
      end if
      if (.not. (result%requested_emin < result%requested_emax)) then
        reason = 'ENERGY provenance has an invalid requested energy window'
        return
      end if
      if (result%requested_count < 0) then
        reason = 'ENERGY provenance has a negative requested count'
        return
      end if
      if (m == 0) then
        if (result%returned_il /= 0 .or. result%returned_iu /= 0) then
          reason = 'empty ENERGY provenance has a nonempty returned range'
          return
        end if
      else
        if (result%returned_il < 1 .or. result%returned_iu > n .or. &
            result%returned_iu - result%returned_il + 1 /= m) then
          reason = 'ENERGY provenance has an inconsistent returned range/count'
          return
        end if
        do i = 1, m
          if (result%global_indices(i) /= result%returned_il + i - 1) then
            reason = 'ENERGY provenance global indices are not contiguous'
            return
          end if
          if (.not. (result%eigenvalues(i) >= result%requested_emin .and. &
                     result%eigenvalues(i) <= result%requested_emax)) then
            reason = 'ENERGY provenance contains a state outside its requested window'
            return
          end if
        end do
      end if
    end select

    valid = .true.
  end subroutine validate_result_provenance

  ! ==================================================================
  ! Reject a selector input with one disposal policy.  Caller-invalid
  ! windows/shapes may arrive before a solver has populated RESULT; in
  ! that case retain the untouched result and only return a diagnostic.
  ! A populated or failed solver result is made unconsumable, while the
  ! certification metrics already recorded on it remain intact.
  ! ==================================================================
  subroutine reject_selector_result(result, requested_il, requested_iu, reason, &
                                    diagnostic, context)
    type(eigensolver_result), intent(inout) :: result
    integer, intent(in) :: requested_il, requested_iu
    character(len=*), intent(in) :: reason
    character(len=*), intent(out) :: diagnostic
    character(len=*), intent(in), optional :: context

    integer :: failure_status

    call compose_result_diagnostic(result, requested_il, requested_iu, reason, &
      diagnostic, context)
    if (.not. selector_result_is_populated(result)) return

    failure_status = result%status_quality
    if (failure_status == EIGEN_STATUS_UNSET .or. &
        failure_status == EIGEN_STATUS_CONVERGED) then
      failure_status = EIGEN_STATUS_INVALID
    end if
    call mark_result_failure(result, failure_status, trim(reason))
  end subroutine reject_selector_result

  logical function selector_result_is_populated(result)
    type(eigensolver_result), intent(in) :: result

    selector_result_is_populated = result%converged .or. result%selection_complete .or. &
      result%numerically_certified .or. result%nev_found /= 0 .or. &
      result%returned_count /= 0 .or. result%status_quality /= EIGEN_STATUS_UNSET .or. &
      result%provenance /= EIGEN_PROVENANCE_UNKNOWN .or. &
      allocated(result%eigenvalues) .or. allocated(result%eigenvectors) .or. &
      allocated(result%global_indices) .or. len_trim(result%backend_name) > 0
  end function selector_result_is_populated

  ! ==================================================================
  ! Dense-only consumer seam: certify a result and select an exact global
  ! index window.  The result's global_indices are authoritative; the
  ! returned count is never used to infer an offset.  CSR consumers have
  ! separate contracts and do not call this routine.
  ! ==================================================================
  subroutine select_certified_dense_eigenpairs(H, result, requested_il, requested_iu, &
                                         selected_values, selected_vectors, ok, diagnostic, context)
    complex(kind=dp), contiguous, intent(in) :: H(:,:)
    type(eigensolver_result), intent(inout) :: result
    integer, intent(in) :: requested_il, requested_iu
    real(kind=dp), allocatable, intent(out) :: selected_values(:)
    complex(kind=dp), allocatable, intent(out) :: selected_vectors(:,:)
    logical, intent(out) :: ok
    character(len=*), intent(out) :: diagnostic
    character(len=*), intent(in), optional :: context

    integer :: i, j, n, m, target_count, found
    logical :: present_target, provenance_valid
    character(len=512) :: reason

    ok = .false.
    diagnostic = ''
    n = size(H, 1)
    if (size(H, 2) /= n) then
      call reject_selector_result(result, requested_il, requested_iu, &
        'dense matrix is not square', diagnostic, context)
      return
    end if
    if (requested_il < 1 .or. requested_iu < requested_il .or. requested_iu > n) then
      call reject_selector_result(result, requested_il, requested_iu, &
        'invalid requested global index window', diagnostic, context)
      return
    end if
    target_count = requested_iu - requested_il + 1
    if (.not. result%converged .or. result%status_quality /= EIGEN_STATUS_CONVERGED) then
      reason = 'solver status is not accepted: ' // trim(result%diagnostic)
      call reject_selector_result(result, requested_il, requested_iu, reason, diagnostic, context)
      return
    end if
    if (.not. result%selection_complete) then
      call reject_selector_result(result, requested_il, requested_iu, &
        'selection provenance is incomplete', diagnostic, context)
      return
    end if

    call certify_dense_result_numerics(H, result)
    if (.not. result%numerically_certified) then
      call reject_selector_result(result, requested_il, requested_iu, &
        trim(result%diagnostic), diagnostic, context)
      return
    end if

    m = result%nev_found
    if (result%returned_count /= m .or. .not. allocated(result%global_indices) .or. &
        .not. allocated(result%eigenvalues) .or. .not. allocated(result%eigenvectors)) then
      call reject_selector_result(result, requested_il, requested_iu, &
        'returned spectrum metadata is incomplete', diagnostic, context)
      return
    end if
    if (size(result%global_indices) /= m .or. size(result%eigenvalues) /= m .or. &
        size(result%eigenvectors, 1) /= n .or. size(result%eigenvectors, 2) /= m) then
      call reject_selector_result(result, requested_il, requested_iu, &
        'returned spectrum dimensions are inconsistent', diagnostic, context)
      return
    end if
    call validate_result_provenance(result, n, provenance_valid, reason)
    if (.not. provenance_valid) then
      call reject_selector_result(result, requested_il, requested_iu, trim(reason), &
        diagnostic, context)
      return
    end if
    if (trim(result%backend_name) == 'FEAST' .and. &
        result%provenance == EIGEN_PROVENANCE_ENERGY .and. &
        (result%nev_found /= n .or. result%returned_il /= 1 .or. &
         result%returned_iu /= n)) then
      call reject_selector_result(result, requested_il, requested_iu, &
        'FEAST ENERGY result lacks full global coverage', diagnostic, context)
      return
    end if
    if (result%provenance == EIGEN_PROVENANCE_INDEX) then
      if (result%requested_il /= requested_il .or. result%requested_iu /= requested_iu) then
        call reject_selector_result(result, requested_il, requested_iu, &
          'INDEX provenance does not exactly match the consumer requested range', &
          diagnostic, context)
        return
      end if
    end if

    if (m < target_count) then
      call reject_selector_result(result, requested_il, requested_iu, &
        'under-delivery: returned fewer states than requested', diagnostic, context)
      return
    end if
    do i = requested_il, requested_iu
      present_target = .false.
      do j = 1, m
        if (result%global_indices(j) == i) then
          present_target = .true.
          exit
        end if
      end do
      if (.not. present_target) then
        write(reason, '(A,I0,A)') 'global index ', i, ' is missing from returned provenance'
        call reject_selector_result(result, requested_il, requested_iu, &
          trim(reason), diagnostic, context)
        return
      end if
    end do

    allocate(selected_values(target_count), selected_vectors(n, target_count))
    do i = 1, target_count
      found = 0
      do j = 1, m
        if (result%global_indices(j) == requested_il + i - 1) then
          found = j
          exit
        end if
      end do
      selected_values(i) = result%eigenvalues(found)
      selected_vectors(:, i) = result%eigenvectors(:, found)
    end do
    ok = .true.
    diagnostic = 'certified eigenpairs selected for requested global window'
  end subroutine select_certified_dense_eigenpairs

  ! ==================================================================
  ! Sparse consumer seam: certify a CSR result and select an exact global
  ! index window.  FEAST ENERGY results are accepted only when their
  ! provenance proves complete global coverage (normally the full
  ! envelope spectrum); returned count alone is never an offset signal.
  ! ==================================================================
  subroutine select_certified_sparse_eigenpairs(H, result, requested_il, requested_iu, &
                                         selected_values, selected_vectors, ok, diagnostic, context)
    type(csr_matrix), intent(in) :: H
    type(eigensolver_result), intent(inout) :: result
    integer, intent(in) :: requested_il, requested_iu
    real(kind=dp), allocatable, intent(out) :: selected_values(:)
    complex(kind=dp), allocatable, intent(out) :: selected_vectors(:,:)
    logical, intent(out) :: ok
    character(len=*), intent(out) :: diagnostic
    character(len=*), intent(in), optional :: context

    integer :: i, j, n, m, target_count, found
    logical :: present_target, provenance_valid
    character(len=512) :: reason

    ok = .false.
    diagnostic = ''
    n = H%nrows
    if (H%ncols /= n) then
      call reject_selector_result(result, requested_il, requested_iu, &
        'sparse matrix is not square', diagnostic, context)
      return
    end if
    if (requested_il < 1 .or. requested_iu < requested_il .or. requested_iu > n) then
      call reject_selector_result(result, requested_il, requested_iu, &
        'invalid requested global index window', diagnostic, context)
      return
    end if
    target_count = requested_iu - requested_il + 1

    if (.not. result%converged .or. result%status_quality /= EIGEN_STATUS_CONVERGED) then
      reason = 'solver status is not accepted: ' // trim(result%diagnostic)
      call reject_selector_result(result, requested_il, requested_iu, reason, diagnostic, context)
      return
    end if
    if (.not. result%selection_complete) then
      call reject_selector_result(result, requested_il, requested_iu, &
        'selection provenance is incomplete', diagnostic, context)
      return
    end if

    call certify_sparse_result_numerics(H, result)
    if (.not. result%numerically_certified) then
      call reject_selector_result(result, requested_il, requested_iu, &
        trim(result%diagnostic), diagnostic, context)
      return
    end if

    m = result%nev_found
    if (result%returned_count /= m .or. .not. allocated(result%global_indices) .or. &
        .not. allocated(result%eigenvalues) .or. .not. allocated(result%eigenvectors)) then
      call reject_selector_result(result, requested_il, requested_iu, &
        'returned spectrum metadata is incomplete', diagnostic, context)
      return
    end if
    if (size(result%global_indices) /= m .or. size(result%eigenvalues) /= m .or. &
        size(result%eigenvectors, 1) /= n .or. size(result%eigenvectors, 2) /= m) then
      call reject_selector_result(result, requested_il, requested_iu, &
        'returned spectrum dimensions are inconsistent', diagnostic, context)
      return
    end if
    call validate_result_provenance(result, n, provenance_valid, reason)
    if (.not. provenance_valid) then
      call reject_selector_result(result, requested_il, requested_iu, trim(reason), &
        diagnostic, context)
      return
    end if
    if (trim(result%backend_name) == 'FEAST' .and. &
        result%provenance == EIGEN_PROVENANCE_ENERGY .and. &
        (result%nev_found /= n .or. result%returned_il /= 1 .or. &
         result%returned_iu /= n)) then
      call reject_selector_result(result, requested_il, requested_iu, &
        'FEAST ENERGY result lacks full global coverage', diagnostic, context)
      return
    end if
    if (result%provenance == EIGEN_PROVENANCE_INDEX) then
      if (result%requested_il /= requested_il .or. result%requested_iu /= requested_iu) then
        call reject_selector_result(result, requested_il, requested_iu, &
          'INDEX provenance does not exactly match the consumer requested range', &
          diagnostic, context)
        return
      end if
    end if

    if (m < target_count) then
      call reject_selector_result(result, requested_il, requested_iu, &
        'under-delivery: returned fewer states than requested', diagnostic, context)
      return
    end if
    do i = requested_il, requested_iu
      present_target = .false.
      do j = 1, m
        if (result%global_indices(j) == i) then
          present_target = .true.
          exit
        end if
      end do
      if (.not. present_target) then
        write(reason, '(A,I0,A)') 'global index ', i, ' is missing from returned provenance'
        call reject_selector_result(result, requested_il, requested_iu, &
          trim(reason), diagnostic, context)
        return
      end if
    end do

    allocate(selected_values(target_count), selected_vectors(n, target_count))
    do i = 1, target_count
      found = 0
      do j = 1, m
        if (result%global_indices(j) == requested_il + i - 1) then
          found = j
          exit
        end if
      end do
      selected_values(i) = result%eigenvalues(found)
      selected_vectors(:, i) = result%eigenvectors(:, found)
    end do
    ok = .true.
    diagnostic = 'certified eigenpairs selected for requested global window'
  end subroutine select_certified_sparse_eigenpairs

  ! ==================================================================
  ! Wire consumer seam: certify the exact public wire state set.
  !
  ! Wire owns a CSR Hamiltonian regardless of backend.  DENSE-LAPACK's
  ! solve_sparse adapter and FEAST therefore meet here with the same CSR
  ! numerical certification.  FULL selects explicit global indices
  ! [1:expected_count], INDEX requires that exact DENSE range, and ENERGY
  ! accepts the complete returned window only when its count and window
  ! identity match the configured contract.  No positional prefix or
  ! minimum-common-count fallback is allowed.
  ! ==================================================================
  subroutine select_certified_wire_eigenpairs(H, result, expected_count, expected_emin, &
                                              expected_emax, selected_values, selected_vectors, &
                                              ok, diagnostic, context)
    type(csr_matrix), intent(in) :: H
    type(eigensolver_result), intent(inout) :: result
    integer, intent(in) :: expected_count
    real(kind=dp), intent(in) :: expected_emin, expected_emax
    real(kind=dp), allocatable, intent(out) :: selected_values(:)
    complex(kind=dp), allocatable, intent(out) :: selected_vectors(:,:)
    logical, intent(out) :: ok
    character(len=*), intent(out) :: diagnostic
    character(len=*), intent(in), optional :: context

    integer :: i, j, n, m, found
    logical :: provenance_valid
    character(len=512) :: reason

    ok = .false.
    diagnostic = ''
    n = H%nrows
    if (H%ncols /= n) then
      call reject_selector_result(result, 1, expected_count, &
        'wire CSR operator is not square', diagnostic, context)
      return
    end if
    if (expected_count < 1 .or. expected_count > n) then
      call reject_selector_result(result, 1, expected_count, &
        'wire requested count is outside the CSR matrix dimension', diagnostic, context)
      return
    end if
    if (.not. result%converged .or. result%status_quality /= EIGEN_STATUS_CONVERGED) then
      reason = 'solver status is not accepted: ' // trim(result%diagnostic)
      call reject_selector_result(result, 1, expected_count, reason, diagnostic, context)
      return
    end if
    if (.not. result%selection_complete) then
      call reject_selector_result(result, 1, expected_count, &
        'wire solver selection provenance is incomplete', diagnostic, context)
      return
    end if

    call certify_sparse_result_numerics(H, result)
    if (.not. result%numerically_certified) then
      call reject_selector_result(result, 1, expected_count, trim(result%diagnostic), &
        diagnostic, context)
      return
    end if

    m = result%nev_found
    if (result%returned_count /= m .or. .not. allocated(result%eigenvalues) .or. &
        .not. allocated(result%eigenvectors) .or. .not. allocated(result%global_indices)) then
      call reject_selector_result(result, 1, expected_count, &
        'wire solver returned incomplete spectrum storage', diagnostic, context)
      return
    end if
    if (size(result%eigenvalues) /= m .or. size(result%eigenvectors, 1) /= n .or. &
        size(result%eigenvectors, 2) /= m .or. size(result%global_indices) /= m) then
      call reject_selector_result(result, 1, expected_count, &
        'wire solver returned inconsistent spectrum dimensions', diagnostic, context)
      return
    end if
    call validate_result_provenance(result, n, provenance_valid, reason)
    if (.not. provenance_valid) then
      call reject_selector_result(result, 1, expected_count, trim(reason), diagnostic, context)
      return
    end if

    select case (result%requested_mode)
    case (EIGEN_MODE_FULL)
      if (result%provenance /= EIGEN_PROVENANCE_FULL .or. m /= n) then
        call reject_selector_result(result, 1, expected_count, &
          'wire FULL result is not a complete global spectrum', diagnostic, context)
        return
      end if
      allocate(selected_values(expected_count), selected_vectors(n, expected_count))
      do i = 1, expected_count
        found = 0
        do j = 1, m
          if (result%global_indices(j) == i) then
            found = j
            exit
          end if
        end do
        if (found == 0) then
          deallocate(selected_values, selected_vectors)
          call reject_selector_result(result, 1, expected_count, &
            'wire FULL result is missing an explicit requested global index', diagnostic, context)
          return
        end if
        selected_values(i) = result%eigenvalues(found)
        selected_vectors(:, i) = result%eigenvectors(:, found)
      end do

    case (EIGEN_MODE_INDEX)
      if (trim(result%backend_name) /= 'dense LAPACK' .or. &
          result%provenance /= EIGEN_PROVENANCE_INDEX .or. m /= expected_count .or. &
          result%requested_il /= 1 .or. result%requested_iu /= expected_count) then
        call reject_selector_result(result, 1, expected_count, &
          'wire INDEX result does not exactly match the requested DENSE range', diagnostic, context)
        return
      end if
      allocate(selected_values(expected_count), selected_vectors(n, expected_count))
      do i = 1, expected_count
        if (result%global_indices(i) /= i) then
          deallocate(selected_values, selected_vectors)
          call reject_selector_result(result, 1, expected_count, &
            'wire INDEX result has non-exact global-index provenance', diagnostic, context)
          return
        end if
        selected_values(i) = result%eigenvalues(i)
        selected_vectors(:, i) = result%eigenvectors(:, i)
      end do

    case (EIGEN_MODE_ENERGY)
      if (result%provenance /= EIGEN_PROVENANCE_ENERGY .or. &
          result%requested_count /= expected_count .or. &
          (m /= expected_count .and. m /= n)) then
        call reject_selector_result(result, 1, expected_count, &
          'wire ENERGY result did not return the exact requested count or a complete spectrum', &
          diagnostic, context)
        return
      end if
      if (abs(result%requested_emin - expected_emin) > EIGEN_NUMERICAL_TOL .or. &
          abs(result%requested_emax - expected_emax) > EIGEN_NUMERICAL_TOL) then
        call reject_selector_result(result, 1, expected_count, &
          'wire ENERGY result window identity does not match the configured window', &
          diagnostic, context)
        return
      end if
      do i = 1, m
        if (result%eigenvalues(i) < result%requested_emin .or. &
            result%eigenvalues(i) > result%requested_emax) then
          call reject_selector_result(result, 1, expected_count, &
            'wire ENERGY result contains a state outside the configured window', &
            diagnostic, context)
          return
        end if
      end do
      allocate(selected_values(expected_count), selected_vectors(n, expected_count))
      if (m == n) then
        ! An auto full-spectrum window may return every state even though
        ! the consumer requested only its exact public band count.  Global
        ! provenance makes selecting [1:expected_count] unambiguous; a
        ! positional prefix from a partial ENERGY result is never accepted.
        do i = 1, expected_count
          found = 0
          do j = 1, m
            if (result%global_indices(j) == i) then
              found = j
              exit
            end if
          end do
          if (found == 0) then
            deallocate(selected_values, selected_vectors)
            call reject_selector_result(result, 1, expected_count, &
              'complete wire ENERGY result is missing a requested global index', &
              diagnostic, context)
            return
          end if
          selected_values(i) = result%eigenvalues(found)
          selected_vectors(:, i) = result%eigenvectors(:, found)
        end do
      else
        selected_values = result%eigenvalues
        selected_vectors = result%eigenvectors
      end if

    case default
      call reject_selector_result(result, 1, expected_count, &
        'wire solver returned an unknown selection mode', diagnostic, context)
      return
    end select

    ok = .true.
    diagnostic = 'certified wire eigenpairs selected with exact count and provenance'
  end subroutine select_certified_wire_eigenpairs

  ! ==================================================================
  ! Format context-rich diagnostics at the solver/consumer seam.
  ! ==================================================================
  subroutine compose_result_diagnostic(result, requested_il, requested_iu, reason, &
                                       diagnostic, context)
    type(eigensolver_result), intent(in) :: result
    integer, intent(in) :: requested_il, requested_iu
    character(len=*), intent(in) :: reason
    character(len=*), intent(out) :: diagnostic
    character(len=*), intent(in), optional :: context

    character(len=1024) :: message
    character(len=64) :: prefix
    character(len=8) :: mode
    character(len=128) :: energy_window

    prefix = ''
    if (present(context)) prefix = trim(context) // ':'
    mode = result_mode_label(result%requested_mode)
    write(message, '(A,A,A,A,A,A,I0,A,I0,A,I0,A,I0,A,I0)') trim(prefix), &
      ' backend=', trim(result%backend_name), ' mode=', trim(mode), &
      ' requested global window=[', requested_il, ',', requested_iu, &
      '] returned=', result%returned_count, ' status=', result%status_quality, &
      ' info=', result%backend_info
    if (result%requested_mode == EIGEN_MODE_ENERGY) then
      write(energy_window, '(A,ES12.4,A,ES12.4,A)') ' requested energy window=[', &
        result%requested_emin, ',', result%requested_emax, ']'
      message = trim(message) // trim(energy_window)
    end if
    diagnostic = trim(message) // ' reason: ' // trim(reason)
  end subroutine compose_result_diagnostic

  character(len=8) function result_mode_label(mode)
    integer, intent(in) :: mode

    select case (mode)
    case (EIGEN_MODE_FULL)
      result_mode_label = 'FULL'
    case (EIGEN_MODE_INDEX)
      result_mode_label = 'INDEX'
    case (EIGEN_MODE_ENERGY)
      result_mode_label = 'ENERGY'
    case default
      result_mode_label = 'UNKNOWN'
    end select
  end function result_mode_label

  ! ==================================================================
  ! Finalizer: automatically called when an eigensolver_result goes out of scope.
  ! Delegates to eigensolver_result_free so existing manual frees remain valid.
  ! ==================================================================
  subroutine eigensolver_result_finalize(er)
    type(eigensolver_result), intent(inout) :: er
    call eigensolver_result_free(er)
  end subroutine eigensolver_result_finalize

  ! ==================================================================
  ! Deallocate result arrays.
  ! ==================================================================
  subroutine eigensolver_result_free(result)
    type(eigensolver_result), intent(inout) :: result

    if (result%was_freed) return
    result%was_freed = .true.
    if (allocated(result%eigenvalues))  deallocate(result%eigenvalues)
    if (allocated(result%eigenvectors)) deallocate(result%eigenvectors)
    if (allocated(result%global_indices)) deallocate(result%global_indices)
    result%nev_found = 0
    result%returned_count = 0
    result%matrix_dimension = 0
    result%returned_il = 0
    result%returned_iu = 0
    result%converged = .false.
    result%iterations = 0
    result%selection_complete = .false.
    result%numerically_certified = .false.
    result%status_quality = EIGEN_STATUS_UNSET
    result%backend_info = 0
    result%diagnostic = ''
  end subroutine eigensolver_result_free

  ! ==================================================================
  ! Finalizer: automatically called when a feast_workspace goes out of scope.
  ! Delegates to feast_workspace_free so existing manual frees remain valid.
  ! ==================================================================
  subroutine feast_workspace_finalize(fw)
    type(feast_workspace), intent(inout) :: fw
    call feast_workspace_free(fw)
  end subroutine feast_workspace_finalize

  ! ==================================================================
  ! Deallocate feast_workspace cached arrays.
  ! ==================================================================
  subroutine feast_workspace_free(fw)
    type(feast_workspace), intent(inout) :: fw

    if (fw%was_freed) return
    fw%was_freed = .true.
    if (allocated(fw%rowptr_loc)) deallocate(fw%rowptr_loc)
    if (allocated(fw%colind_loc)) deallocate(fw%colind_loc)
    fw%nnz_upper = 0
    fw%M0 = 0
    fw%N = 0
    fw%initialized = .false.
    fw%last_successful_m0 = 0
  end subroutine feast_workspace_free


  ! ------------------------------------------------------------------
  ! Sort eigenvalues in ascending order, rearranging eigenvectors to match.
  ! Simple selection sort (sufficient for typical nev << N).
  ! ------------------------------------------------------------------
  subroutine sort_eigenpairs_ascending(evals, evecs)
    real(kind=dp), intent(inout) :: evals(:)
    complex(kind=dp), intent(inout), contiguous :: evecs(:,:)

    integer :: i, j, jmin, n
    real(kind=dp) :: tmp_eval
    complex(kind=dp), allocatable :: tmp_vec(:)

    n = size(evals)
    if (n <= 1) return

    allocate(tmp_vec(size(evecs, 1)))

    do i = 1, n - 1
      jmin = i
      do j = i + 1, n
        if (evals(j) < evals(jmin)) jmin = j
      end do
      if (jmin /= i) then
        tmp_eval = evals(i)
        evals(i) = evals(jmin)
        evals(jmin) = tmp_eval
        tmp_vec = evecs(:, i)
        evecs(:, i) = evecs(:, jmin)
        evecs(:, jmin) = tmp_vec
      end if
    end do

    deallocate(tmp_vec)
  end subroutine sort_eigenpairs_ascending

  ! ==================================================================
  ! Validate eigensolver config — rejects invalid mode/method combos.
  ! ==================================================================
  subroutine eigensolver_config_validate(config)
    type(eigensolver_config), intent(in) :: config
    character(len=256) :: msg

    if (trim(config%method) == 'FEAST' .and. config%mode == EIGEN_MODE_INDEX) then
      error stop 'eigensolver_config_validate: FEAST solver does not support INDEX mode.'
    end if
    if (config%mode == EIGEN_MODE_ENERGY) then
      if (.not. ieee_is_finite(config%emin) .or. .not. ieee_is_finite(config%emax)) then
        error stop 'eigensolver_config_validate: ENERGY bounds must be finite'
      end if
      if (config%emin >= config%emax) then
        write(msg, '(A,ES12.4,A,ES12.4)') &
          'emin (', config%emin, ') must be < emax (', config%emax, ')'
        error stop 'eigensolver_config_validate: ' // trim(msg)
      end if
    end if
    if (config%mode == EIGEN_MODE_INDEX) then
      if (config%il < 1 .or. config%iu < config%il) then
        error stop 'eigensolver_config_validate: invalid il/iu range for INDEX mode.'
      end if
    end if
  end subroutine eigensolver_config_validate

  ! ==================================================================
  ! Reconcile a solver result to the DENSE+INDEX [il, iu] band window and
  ! return the offset into result%eigenvalues/eigenvectors to copy from.
  ! Single source of the reconciliation decision (was copy-pasted — and had
  ! diverged into an OOB + a wrong-bands bug — across the three k-sweeps).
  !
  ! Two result shapes are handled:
  !   - FEAST+ENERGY full in-window spectrum (nev_found >= iu): the global
  !     [il, iu] slice lives at offset il.
  !   - DENSE+INDEX pre-sliced result (nev_found == iu-il+1): already the
  !     requested slice; offset 1.
  !   - partial (nev_target < nev_found < iu): the FEAST window truncated
  !     the spectrum — refuse rather than read out of bounds. (pFUnit 4.x
  !     cannot assert error-stop; this branch is defense-in-depth, verified
  !     by the call sites' nev_found < nev_target guards that fire first.)
  ! ==================================================================
  subroutine reconcile_band_slice(nev_found, il, iu, idx_lo)
    integer, intent(in)  :: nev_found, il, iu
    integer, intent(out) :: idx_lo
    integer :: nev_target
    character(len=160) :: msg

    nev_target = iu - il + 1

    if (nev_found >= iu) then
      idx_lo = il
    else if (nev_found == nev_target) then
      idx_lo = 1
    else
      write(msg, '(A,I0,A,I0,A,I0,A,I0,A)') &
        'solver returned ', nev_found, ' eigenvalues; need >= ', iu, &
        ' to extract global bands [', il, ',', iu, ']. Widen the FEAST energy window.'
      error stop 'reconcile_band_slice: FEAST window truncated — ' // trim(msg)
    end if
  end subroutine reconcile_band_slice

  ! ==================================================================
  ! Polymorphic dispatch implementations.
  ! ==================================================================

  ! ------------------------------------------------------------------
  ! FEAST solver: backend_name.
  ! ------------------------------------------------------------------
#ifdef USE_MKL_FEAST
  function feast_backend_name(self) result(name)
    class(feast_solver_t), intent(in) :: self
    character(len=:), allocatable :: name
    name = 'FEAST'
  end function feast_backend_name

  ! ------------------------------------------------------------------
  ! FEAST solver: solve_sparse with mode dispatch.
  ! ------------------------------------------------------------------
  subroutine feast_solve_sparse_dispatch(self, H_csr, config, result)
    class(feast_solver_t), intent(inout) :: self
    type(csr_matrix), intent(in) :: H_csr
    type(eigensolver_config), intent(in) :: config
    type(eigensolver_result), intent(out) :: result
    type(eigensolver_config) :: cfg_local

    select case (config%mode)
    case (EIGEN_MODE_ENERGY)
      ! Native FEAST: energy window search
      call solve_feast(H_csr, config, result, fw=self%ws)
    case (EIGEN_MODE_FULL)
      ! Gershgorin-bounded window -> FEAST energy search
      if (.not. csr_values_finite(H_csr)) then
        call initialize_result_metadata(result, config, H_csr%nrows, 'FEAST')
        call mark_result_failure(result, EIGEN_STATUS_INVALID, 'FEAST matrix values must be finite')
        return
      end if
      cfg_local = config
      call auto_compute_energy_window(H_csr, cfg_local%emin, cfg_local%emax)
      call solve_feast(H_csr, cfg_local, result, fw=self%ws)
    case (EIGEN_MODE_INDEX)
      error stop 'feast_solve_sparse_dispatch: FEAST does not support INDEX mode.'
    case default
      error stop 'feast_solve_sparse_dispatch: unknown mode.'
    end select
  end subroutine feast_solve_sparse_dispatch

  ! ------------------------------------------------------------------
  ! FEAST solver: solve_dense converts dense -> CSR, then calls sparse.
  ! ------------------------------------------------------------------
  subroutine feast_solve_dense(self, H, config, result)
    class(feast_solver_t), intent(inout) :: self
    complex(kind=dp), contiguous, intent(in) :: H(:,:)
    type(eigensolver_config), intent(in) :: config
    type(eigensolver_result), intent(out) :: result
    type(csr_matrix) :: H_csr

    call dense_to_csr(H_csr, H)
    call self%solve_sparse(H_csr, config, result)
    call csr_free(H_csr)
  end subroutine feast_solve_dense

  subroutine feast_solver_finalize(self)
    type(feast_solver_t), intent(inout) :: self
    ! ws component auto-finalizes via feast_workspace_finalize
  end subroutine feast_solver_finalize
#endif

  ! ------------------------------------------------------------------
  ! Dense LAPACK solver: backend_name.
  ! ------------------------------------------------------------------
  function dense_lapack_backend_name(self) result(name)
    class(dense_lapack_solver_t), intent(in) :: self
    character(len=:), allocatable :: name
    name = 'dense LAPACK'
  end function dense_lapack_backend_name

  ! ------------------------------------------------------------------
  ! Dense LAPACK solver: solve_sparse converts CSR -> dense.
  ! Convenience path for CSR inputs; not a hot path (no current caller
  ! routes a large dense matrix through CSR). All large dense solves go
  ! via solve_dense directly; all large CSR solves use FEAST.
  ! ------------------------------------------------------------------
  subroutine dense_solve_sparse_dispatch(self, H_csr, config, result)
    class(dense_lapack_solver_t), intent(inout) :: self
    type(csr_matrix), intent(in) :: H_csr
    type(eigensolver_config), intent(in) :: config
    type(eigensolver_result), intent(out) :: result
    integer :: N
    complex(kind=dp), allocatable :: H_dense(:,:)

    N = H_csr%nrows
    call initialize_result_metadata(result, config, N, 'dense LAPACK')
    if (N <= 0) then
      call mark_result_failure(result, EIGEN_STATUS_INVALID, &
        'dense LAPACK received an empty CSR matrix')
      return
    end if
    if (.not. csr_values_finite(H_csr)) then
      call mark_result_failure(result, EIGEN_STATUS_INVALID, 'dense LAPACK matrix values must be finite')
      return
    end if

    allocate(H_dense(N, N))
    call csr_to_dense_work(H_csr, H_dense, N)
    call self%solve_dense(H_dense, config, result)
    deallocate(H_dense)
  end subroutine dense_solve_sparse_dispatch

  ! ------------------------------------------------------------------
  ! Dense LAPACK solver: solve_dense with mode dispatch.
  ! ------------------------------------------------------------------
  logical function valid_dense_matrix(H, result)
    complex(dp), contiguous, intent(in) :: H(:,:)
    type(eigensolver_result), intent(inout) :: result
    integer :: N, i, j

    valid_dense_matrix = .false.
    N = size(H, 1)
    if (size(H, 2) /= N) then
      call mark_result_failure(result, EIGEN_STATUS_INVALID, &
        'dense LAPACK requires a square matrix')
      return
    end if
    if (N <= 0) then
      call mark_result_failure(result, EIGEN_STATUS_INVALID, &
        'dense LAPACK received an empty matrix')
      return
    end if
    do j = 1, N
      do i = 1, N
        if (.not. complex_is_finite(H(i,j))) then
          call mark_result_failure(result, EIGEN_STATUS_INVALID, 'dense LAPACK matrix values must be finite')
          return
        end if
      end do
    end do
    valid_dense_matrix = .true.
  end function valid_dense_matrix

  ! Diagonalize an INDEX window by overwriting the LAPACK matrix workspace.
  logical function lapack_index(H, config, values, vectors, work, rwork, iwork, ifail, count, result)
    complex(dp), contiguous, intent(inout) :: H(:,:)
    type(eigensolver_config), intent(in) :: config
    real(dp), intent(out) :: values(:), rwork(:)
    complex(dp), intent(out) :: vectors(:,:)
    complex(dp), allocatable, intent(inout) :: work(:)
    integer, intent(out) :: iwork(:), ifail(:), count
    type(eigensolver_result), intent(inout) :: result

    integer :: n, info, lwork
    complex(dp) :: query(1)
    character(len=256) :: message

    lapack_index = .false.
    n = size(H, 1)
    call zheevx('V', 'I', 'U', n, H, n, 0.0_dp, 0.0_dp, config%il, config%iu, &
                0.0_dp, count, values, vectors, n, query, -1, rwork, iwork, ifail, info)
    if (info /= 0) then
      result%backend_info = info
      write(message, '(A,I0)') 'DENSE zheevx(INDEX) workspace query failed, info=', info
      call mark_result_failure(result, EIGEN_STATUS_FAILED, trim(message))
      return
    end if
    lwork = max(1, nint(real(query(1))))
    if (allocated(work)) then
      if (size(work) < lwork) deallocate(work)
    end if
    if (.not. allocated(work)) allocate(work(lwork))
    call zheevx('V', 'I', 'U', n, H, n, 0.0_dp, 0.0_dp, config%il, config%iu, &
                0.0_dp, count, values, vectors, n, work, lwork, rwork, iwork, ifail, info)
    result%backend_info = info
    if (info /= 0) then
      write(message, '(A,I0)') 'DENSE eigensolver failed, info=', info
      call mark_result_failure(result, EIGEN_STATUS_FAILED, trim(message))
      return
    end if
    lapack_index = .true.
  end function lapack_index

  ! The caller owns this workspace and must restore the original matrix
  ! before certifying or using the returned eigenpairs.
  subroutine solve_dense_index_inplace(H, config, result)
    complex(dp), contiguous, intent(inout) :: H(:,:)
    type(eigensolver_config), intent(in) :: config
    type(eigensolver_result), intent(out) :: result

    integer :: n, count, width, i
    real(dp), allocatable :: values(:), rwork(:)
    complex(dp), allocatable :: vectors(:,:), work(:)
    integer, allocatable :: iwork(:), ifail(:)

    n = size(H, 1)
    call initialize_result_metadata(result, config, n, 'dense LAPACK')
    if (.not. valid_dense_matrix(H, result)) return
    if (config%mode /= EIGEN_MODE_INDEX .or. config%il < 1 .or. config%iu < config%il .or. config%iu > n) then
      call mark_result_failure(result, EIGEN_STATUS_INVALID, &
        'invalid DENSE INDEX range: il/iu must satisfy 1 <= il <= iu <= N')
      return
    end if

    width = config%iu - config%il + 1
    allocate(values(n), vectors(n, width), rwork(7*n), iwork(5*n), ifail(n))
    if (.not. lapack_index(H, config, values, vectors, work, rwork, iwork, ifail, count, result)) return
    if (count /= width) then
      call mark_result_failure(result, EIGEN_STATUS_FAILED, 'DENSE INDEX returned an incomplete range')
      return
    end if

    result%eigenvalues = values(:count)
    call move_alloc(vectors, result%eigenvectors)
    result%global_indices = [(i, i=config%il, config%iu)]
    result%returned_il = config%il
    result%returned_iu = config%iu
    result%nev_found = count
    result%returned_count = count
    result%m0_used = n
    result%iterations = 1
    result%converged = .true.
    result%selection_complete = .true.
    result%status_quality = EIGEN_STATUS_CONVERGED
  end subroutine solve_dense_index_inplace

  subroutine dense_solve_dense_dispatch(self, H, config, result)
    class(dense_lapack_solver_t), intent(inout) :: self
    complex(kind=dp), contiguous, intent(in) :: H(:,:)
    type(eigensolver_config), intent(in) :: config
    type(eigensolver_result), intent(out) :: result

    integer :: N, lda, ldz, lwork, info, nb, full_count, vector_columns
    integer :: il_local, iu_local, energy_il, energy_iu, energy_count, i
    complex(kind=dp), allocatable :: wq(:)   ! 1-element workspace-query scratch
    real(kind=dp) :: vl, vu, abstol
    character(len=256) :: message

    N = size(H, 1)
    call initialize_result_metadata(result, config, N, 'dense LAPACK')
    if (.not. valid_dense_matrix(H, result)) return
    if (config%mode == EIGEN_MODE_INDEX) then
      if (config%il < 1 .or. config%iu < config%il .or. config%iu > N) then
        call mark_result_failure(result, EIGEN_STATUS_INVALID, &
          'invalid DENSE INDEX range: il/iu must satisfy 1 <= il <= iu <= N')
        return
      end if
    else if (config%mode == EIGEN_MODE_ENERGY) then
      if (.not. ieee_is_finite(config%emin) .or. .not. ieee_is_finite(config%emax)) then
        call mark_result_failure(result, EIGEN_STATUS_INVALID, 'invalid DENSE ENERGY window: bounds must be finite')
        return
      end if
      if (config%emin >= config%emax) then
        call mark_result_failure(result, EIGEN_STATUS_INVALID, &
          'invalid DENSE ENERGY window: emin must be less than emax')
        return
      end if
    else if (config%mode /= EIGEN_MODE_FULL) then
      call mark_result_failure(result, EIGEN_STATUS_INVALID, &
        'invalid DENSE selection mode')
      return
    end if

    lda = N
    ldz = N
    abstol = 0.0_dp
    nb = 0

    ! (Re)allocate N-dependent buffers whenever N changes (grow OR shrink).
    ! The previous grow-only policy left oversized buffers and then did a
    ! non-conformable A_buf = H assignment if a solver was ever reused at a
    ! smaller N. Same-N (the hot sweep path) still reuses the buffers.
    if (N /= self%cached_n) then
      if (allocated(self%A_buf)) then
        deallocate(self%A_buf, self%W_buf, self%rwork, self%iwork, self%ifail)
      end if
      if (allocated(self%Z_buf)) deallocate(self%Z_buf)
      allocate(self%A_buf(N,N), self%W_buf(N))
      allocate(self%rwork(7*N), self%iwork(5*N), self%ifail(N))
      self%cached_n = N
    end if

    ! ZHEEVX with RANGE='I' needs exactly IU-IL+1 output columns.
    ! The same solver can change selection or mode at fixed matrix size.
    vector_columns = N
    if (config%mode == EIGEN_MODE_INDEX) vector_columns = config%iu - config%il + 1
    if (allocated(self%Z_buf)) then
      if (size(self%Z_buf, 2) /= vector_columns) deallocate(self%Z_buf)
    end if
    if (.not. allocated(self%Z_buf)) allocate(self%Z_buf(N, vector_columns))

    ! Copy H (zheev/zheevx destroys input)
    self%A_buf = H

    select case (config%mode)
    case (EIGEN_MODE_FULL)
      allocate(wq(1))
      call zheev('V', 'U', N, self%A_buf, lda, self%W_buf, wq, -1, self%rwork, info)
      if (info /= 0) then
        result%backend_info = info
        write(message, '(A,I0)') 'DENSE zheev workspace query failed, info=', info
        call mark_result_failure(result, EIGEN_STATUS_FAILED, trim(message))
        deallocate(wq)
        return
      end if
      lwork = max(1, nint(real(wq(1))))
      deallocate(wq)
      if (.not. allocated(self%work)) then
        allocate(self%work(lwork))
      else if (size(self%work) < lwork) then
        deallocate(self%work)
        allocate(self%work(lwork))
      end if
      call zheev('V', 'U', N, self%A_buf, lda, self%W_buf, self%work, lwork, self%rwork, info)
      if (info == 0) then
        self%Z_buf = self%A_buf   ! zheev returns eigenvectors in A
        nb = N
      end if

    case (EIGEN_MODE_ENERGY)
      ! Establish exact global indices with an eigenvalues-only full-spectrum
      ! pass.  Only the selected index range receives eigenvectors below.
      allocate(wq(1))
      il_local = 1
      iu_local = N
      call zheevx('N', 'A', 'U', N, self%A_buf, lda, vl, vu, &
                   il_local, iu_local, abstol, full_count, self%W_buf, self%Z_buf, ldz, &
                   wq, -1, self%rwork, self%iwork, self%ifail, info)
      if (info /= 0) then
        result%backend_info = info
        write(message, '(A,I0)') 'DENSE zheevx(ENERGY) eigenvalue workspace query failed, info=', info
        call mark_result_failure(result, EIGEN_STATUS_FAILED, trim(message))
        deallocate(wq)
        return
      end if
      lwork = max(1, nint(real(wq(1))))
      deallocate(wq)
      if (.not. allocated(self%work)) then
        allocate(self%work(lwork))
      else if (size(self%work) < lwork) then
        deallocate(self%work)
        allocate(self%work(lwork))
      end if
      call zheevx('N', 'A', 'U', N, self%A_buf, lda, vl, vu, &
                   il_local, iu_local, abstol, full_count, self%W_buf, self%Z_buf, ldz, &
                   self%work, lwork, self%rwork, self%iwork, self%ifail, info)
      if (info /= 0) then
        result%backend_info = info
        write(message, '(A,I0)') 'DENSE zheevx(ENERGY) eigenvalue pass failed, info=', info
        call mark_result_failure(result, EIGEN_STATUS_FAILED, trim(message))
        return
      end if
      if (full_count /= N) then
        call mark_result_failure(result, EIGEN_STATUS_FAILED, &
          'DENSE ENERGY eigenvalue pass did not return the complete spectrum')
        return
      end if

      energy_il = 0
      energy_iu = 0
      do i = 1, N
        if (self%W_buf(i) >= config%emin .and. self%W_buf(i) <= config%emax) then
          if (energy_il == 0) energy_il = i
          energy_iu = i
        end if
      end do
      if (energy_il == 0) then
        call mark_result_failure(result, EIGEN_STATUS_FAILED, &
          'DENSE ENERGY window contains no eigenpairs')
        return
      end if
      energy_count = energy_iu - energy_il + 1

      ! Restore the original matrix because the eigenvalue pass overwrote it.
      self%A_buf = H
      allocate(wq(1))
      call zheevx('V', 'I', 'U', N, self%A_buf, lda, vl, vu, &
                   energy_il, energy_iu, abstol, nb, self%W_buf, self%Z_buf, ldz, &
                   wq, -1, self%rwork, self%iwork, self%ifail, info)
      if (info /= 0) then
        result%backend_info = info
        write(message, '(A,I0)') 'DENSE zheevx(ENERGY) vector workspace query failed, info=', info
        call mark_result_failure(result, EIGEN_STATUS_FAILED, trim(message))
        deallocate(wq)
        return
      end if
      lwork = max(1, nint(real(wq(1))))
      deallocate(wq)
      if (.not. allocated(self%work)) then
        allocate(self%work(lwork))
      else if (size(self%work) < lwork) then
        deallocate(self%work)
        allocate(self%work(lwork))
      end if
      call zheevx('V', 'I', 'U', N, self%A_buf, lda, vl, vu, &
                   energy_il, energy_iu, abstol, nb, self%W_buf, self%Z_buf, ldz, &
                   self%work, lwork, self%rwork, self%iwork, self%ifail, info)
      if (info == 0 .and. nb /= energy_count) then
        call mark_result_failure(result, EIGEN_STATUS_FAILED, &
          'DENSE ENERGY vector pass returned an inconsistent selected count')
        return
      end if

    case (EIGEN_MODE_INDEX)
      if (.not. lapack_index(H=self%A_buf, config=config, values=self%W_buf, vectors=self%Z_buf, &
                             work=self%work, rwork=self%rwork, iwork=self%iwork, ifail=self%ifail, &
                             count=nb, result=result)) return
      info = 0

    case default
      call mark_result_failure(result, EIGEN_STATUS_INVALID, &
        'invalid DENSE selection mode')
      return
    end select

    result%backend_info = info
    if (info /= 0) then
      write(message, '(A,I0)') 'DENSE eigensolver failed, info=', info
      call mark_result_failure(result, EIGEN_STATUS_FAILED, trim(message))
      return
    end if

    result%converged = .true.
    result%status_quality = EIGEN_STATUS_CONVERGED
    result%selection_complete = .true.
    result%nev_found = nb
    result%returned_count = nb
    result%m0_used = size(H, 1)
    result%iterations = 1
    allocate(result%eigenvalues(nb), result%eigenvectors(N, nb), result%global_indices(nb))
    if (config%mode == EIGEN_MODE_FULL) then
      do i = 1, N
        result%eigenvalues(i) = self%W_buf(i)
        result%eigenvectors(:, i) = self%Z_buf(:, i)
        result%global_indices(i) = i
      end do
    else if (config%mode == EIGEN_MODE_INDEX) then
      do i = 1, nb
        result%eigenvalues(i) = self%W_buf(i)
        result%eigenvectors(:, i) = self%Z_buf(:, i)
        result%global_indices(i) = config%il + i - 1
      end do
    else
      do i = 1, nb
        result%eigenvalues(i) = self%W_buf(i)
        result%eigenvectors(:, i) = self%Z_buf(:, i)
        result%global_indices(i) = energy_il + i - 1
      end do
    end if
    if (nb > 0) then
      result%returned_il = result%global_indices(1)
      result%returned_iu = result%global_indices(nb)
    end if
    call certify_dense_result_numerics(H, result)
  end subroutine dense_solve_dense_dispatch

  ! ==================================================================
  ! Finalizer: frees the cached LAPACK workspace buffers owned by the
  ! solver object. Called automatically when the solver goes out of
  ! scope; manual deallocate also triggers it.
  ! ==================================================================
  subroutine dense_lapack_solver_finalize(self)
    type(dense_lapack_solver_t), intent(inout) :: self
    if (allocated(self%A_buf))  deallocate(self%A_buf)
    if (allocated(self%Z_buf))  deallocate(self%Z_buf)
    if (allocated(self%work))   deallocate(self%work)
    if (allocated(self%W_buf))  deallocate(self%W_buf)
    if (allocated(self%rwork))  deallocate(self%rwork)
    if (allocated(self%iwork))  deallocate(self%iwork)
    if (allocated(self%ifail))  deallocate(self%ifail)
    self%cached_n = 0
  end subroutine dense_lapack_solver_finalize

  function make_eigensolver(config) result(solver)
    class(eigensolver_base), allocatable :: solver
    type(eigensolver_config), intent(in) :: config

    select case (trim(config%method))
    case ('DENSE')
      allocate(dense_lapack_solver_t :: solver)
#ifdef USE_MKL_FEAST
    case ('FEAST')
      allocate(feast_solver_t :: solver)
#else
    case ('FEAST')
      print *, 'WARNING: FEAST requested but not compiled; using dense LAPACK'
      allocate(dense_lapack_solver_t :: solver)
#endif
    case default
      error stop 'make_eigensolver: Unknown eigensolver method: ' // trim(config%method)
    end select
  end function make_eigensolver

end module eigensolver
