module optical_certificate

  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use definitions, only: dp, hbar2O2m0
  use eigensolver, only: eigensolver_result, EIGEN_MODE_ENERGY, &
    EIGEN_PROVENANCE_ENERGY, EIGEN_STATUS_CONVERGED
  use linalg, only: zdotc, zheev
  use sparse_matrices, only: csr_matrix, csr_spmv
  use utils, only: ensure_output_dir, get_unit

  implicit none

  private
  public :: optical_certificate_data
  public :: optical_certificate_init
  public :: optical_certificate_accumulate
  public :: optical_certificate_write
  public :: compute_qw_trk_residual
  public :: canonicalize_optical_eigenpairs
  public :: derive_gamma_metadata
  public :: select_optical_feast_candidates

  character(len=*), parameter :: CERTIFICATE_SCHEMA = 'qw-optical-certificate-v1'
  real(kind=dp), parameter :: ZERO_COMPLEX = 0.0_dp
  real(kind=dp), parameter, public :: OPTICAL_CERTIFICATE_ENERGY_TOL = 1.0e-8_dp

  type :: optical_certificate_data
    integer :: npts = 0
    integer :: next_row = 0
    real(kind=dp), allocatable :: rows(:,:)
    real(kind=dp), allocatable :: te_by_k(:)
    complex(kind=dp), allocatable :: velocity_images(:,:,:)
    logical :: was_freed = .false.
  contains
    final :: optical_certificate_finalize
  end type optical_certificate_data

contains

  ! ------------------------------------------------------------------
  ! Optics-local FEAST consumer contract.  The generic sparse selector
  ! intentionally requires global-index coverage and is not suitable for
  ! this bounded ENERGY candidate solve.  Here the ordered returned energy
  ! set is accepted only when it proves a unique gap with two states on
  ! either side and is not capacity-saturated.
  ! ------------------------------------------------------------------
  subroutine select_optical_feast_candidates(result, window_emin, window_emax, capacity, &
      selected_values, selected_vectors, ok, diagnostic, context)
    type(eigensolver_result), intent(in) :: result
    real(kind=dp), intent(in) :: window_emin, window_emax
    integer, intent(in) :: capacity
    real(kind=dp), allocatable, intent(out) :: selected_values(:)
    complex(kind=dp), allocatable, intent(out) :: selected_vectors(:,:)
    logical, intent(out) :: ok
    character(len=*), intent(out) :: diagnostic
    character(len=*), intent(in), optional :: context

    real(kind=dp), parameter :: WINDOW_TOL = 1.0e-10_dp
    real(kind=dp), parameter :: PAIR_TOL = 1.0e-6_dp
    real(kind=dp), parameter :: GAP_MIN = 5.0e-2_dp
    real(kind=dp), parameter :: GAP_AMBIGUITY_TOL = 1.0e-7_dp
    integer :: n, m, i, j, gap_index, second_gap_index
    real(kind=dp) :: gap, max_gap, second_gap, margin, width
    character(len=512) :: reason

    ok = .false.
    diagnostic = ''
    if (present(context)) diagnostic = trim(context) // ': '
    n = result%matrix_dimension
    m = result%nev_found

    if (trim(result%backend_name) /= 'FEAST') then
      reason = 'candidate consumer requires the FEAST backend'
      diagnostic = trim(diagnostic) // trim(reason)
      return
    end if
    if (.not. result%converged .or. result%status_quality /= EIGEN_STATUS_CONVERGED .or. &
        .not. result%selection_complete .or. .not. result%numerically_certified) then
      reason = 'candidate solver status/certification is not accepted'
      diagnostic = trim(diagnostic) // trim(reason)
      return
    end if
    if (result%requested_mode /= EIGEN_MODE_ENERGY .or. &
        result%provenance /= EIGEN_PROVENANCE_ENERGY .or. result%requested_count /= 0) then
      reason = 'candidate result does not carry unconstrained ENERGY provenance'
      diagnostic = trim(diagnostic) // trim(reason)
      return
    end if
    if (window_emin >= window_emax .or. capacity < 4 .or. n <= 0 .or. m < 4) then
      reason = 'candidate window, capacity, or returned cardinality is invalid'
      diagnostic = trim(diagnostic) // trim(reason)
      return
    end if
    if (abs(result%requested_emin - window_emin) > WINDOW_TOL .or. &
        abs(result%requested_emax - window_emax) > WINDOW_TOL) then
      reason = 'candidate result window does not match the configured window'
      diagnostic = trim(diagnostic) // trim(reason)
      return
    end if
    if (result%m0_used <= 0 .or. result%m0_used > capacity) then
      reason = 'candidate solver capacity exceeded the bounded contract'
      diagnostic = trim(diagnostic) // trim(reason)
      return
    end if
    if (m >= result%m0_used .or. m > capacity) then
      reason = 'candidate result is capacity-saturated'
      diagnostic = trim(diagnostic) // trim(reason)
      return
    end if
    if (result%returned_count /= m .or. result%returned_il /= 1 .or. &
        result%returned_iu /= m .or. .not. allocated(result%eigenvalues) .or. &
        .not. allocated(result%eigenvectors) .or. .not. allocated(result%global_indices)) then
      reason = 'candidate returned cardinality/provenance storage is incomplete'
      diagnostic = trim(diagnostic) // trim(reason)
      return
    end if
    if (size(result%eigenvalues) /= m .or. size(result%eigenvectors, 1) /= n .or. &
        size(result%eigenvectors, 2) /= m .or. size(result%global_indices) /= m) then
      reason = 'candidate returned dimensions are inconsistent'
      diagnostic = trim(diagnostic) // trim(reason)
      return
    end if

    do i = 1, m
      if (result%global_indices(i) < 1 .or. result%global_indices(i) > n) then
        reason = 'candidate global-index provenance is out of range'
        diagnostic = trim(diagnostic) // trim(reason)
        return
      end if
      do j = 1, i - 1
        if (result%global_indices(i) == result%global_indices(j)) then
          reason = 'candidate global-index provenance contains duplicate entries'
          diagnostic = trim(diagnostic) // trim(reason)
          return
        end if
      end do
    end do

    do i = 1, m
      if (.not. ieee_is_finite(result%eigenvalues(i)) .or. &
          result%eigenvalues(i) < window_emin - WINDOW_TOL .or. &
          result%eigenvalues(i) > window_emax + WINDOW_TOL) then
        reason = 'candidate contains a non-finite or out-of-window eigenvalue'
        diagnostic = trim(diagnostic) // trim(reason)
        return
      end if
      if (.not. all(ieee_is_finite(real(result%eigenvectors(:, i), kind=dp))) .or. &
          .not. all(ieee_is_finite(aimag(result%eigenvectors(:, i))))) then
        reason = 'candidate contains a non-finite eigenvector'
        diagnostic = trim(diagnostic) // trim(reason)
        return
      end if
      if (i == 1) cycle
      if (result%eigenvalues(i) < result%eigenvalues(i - 1) - &
          OPTICAL_CERTIFICATE_ENERGY_TOL) then
        reason = 'candidate eigenvalues are not ordered'
        diagnostic = trim(diagnostic) // trim(reason)
        return
      end if
    end do

    max_gap = -huge(1.0_dp)
    second_gap = -huge(1.0_dp)
    gap_index = 0
    second_gap_index = 0
    do i = 1, m - 1
      gap = result%eigenvalues(i + 1) - result%eigenvalues(i)
      if (gap > max_gap) then
        second_gap = max_gap
        second_gap_index = gap_index
        max_gap = gap
        gap_index = i
      else if (gap > second_gap) then
        second_gap = gap
        second_gap_index = i
      end if
    end do
    if (gap_index < 2 .or. gap_index + 2 > m .or. max_gap < GAP_MIN .or. &
        (second_gap_index > 0 .and. max_gap - second_gap <= GAP_AMBIGUITY_TOL)) then
      reason = 'candidate valence/conduction gap is missing or ambiguous'
      diagnostic = trim(diagnostic) // trim(reason)
      return
    end if
    width = window_emax - window_emin
    margin = max(1.0e-6_dp, 0.01_dp * width)
    if (result%eigenvalues(gap_index - 1) <= window_emin + margin .or. &
        result%eigenvalues(gap_index + 2) >= window_emax - margin) then
      reason = 'selected manifolds lack the required candidate-window margin'
      diagnostic = trim(diagnostic) // trim(reason)
      return
    end if
    if (abs(result%eigenvalues(gap_index) - result%eigenvalues(gap_index - 1)) > PAIR_TOL .or. &
        abs(result%eigenvalues(gap_index + 2) - result%eigenvalues(gap_index + 1)) > PAIR_TOL) then
      reason = 'candidate valence/conduction classification is not a two-state manifold'
      diagnostic = trim(diagnostic) // trim(reason)
      return
    end if

    allocate(selected_values(4), selected_vectors(n, 4))
    selected_values = [result%eigenvalues(gap_index - 1), result%eigenvalues(gap_index), &
      result%eigenvalues(gap_index + 1), result%eigenvalues(gap_index + 2)]
    selected_vectors(:, 1) = result%eigenvectors(:, gap_index - 1)
    selected_vectors(:, 2) = result%eigenvectors(:, gap_index)
    selected_vectors(:, 3) = result%eigenvectors(:, gap_index + 1)
    selected_vectors(:, 4) = result%eigenvectors(:, gap_index + 2)
    if (.not. ieee_is_finite(selected_values(3) - selected_values(2)) .or. &
        selected_values(3) <= selected_values(2)) then
      deallocate(selected_values, selected_vectors)
      reason = 'candidate valence/conduction ordering has no positive gap'
      diagnostic = trim(diagnostic) // trim(reason)
      return
    end if
    ok = .true.
    write(reason, '(A,I0,A,I0,A,I0)') 'validated candidate count=', m, &
      ' gap_index=', gap_index, ' capacity=', result%m0_used
    diagnostic = trim(diagnostic) // trim(reason)
  end subroutine select_optical_feast_candidates

  ! ------------------------------------------------------------------
  ! Canonicalize the phase and basis of the selected optical states.
  ! A degenerate eigenspace is represented by diagonalizing a deterministic
  ! coordinate-weighted operator projected into that subspace.  This is
  ! basis-invariant and avoids making the optical table depend on the
  ! backend's arbitrary degenerate rotation.
  ! ------------------------------------------------------------------
  subroutine canonicalize_optical_eigenpairs(eigenvalues, eigenvectors, numerical_manifold_tolerance, &
      cluster_count)
    real(kind=dp), intent(in), contiguous :: eigenvalues(:)
    complex(kind=dp), intent(inout), contiguous :: eigenvectors(:,:)
    real(kind=dp), intent(in), optional :: numerical_manifold_tolerance
    integer, intent(out), optional :: cluster_count

    ! Rotating a merely near-degenerate pair would destroy its individual
    ! eigenpair residual.  This tolerance is limited to numerical equality;
    ! distinct physical levels remain in their solver-provided basis.
    real(kind=dp) :: energy_tol
    real(kind=dp), parameter :: VECTOR_TOL = 1.0e-12_dp
    real(kind=dp), parameter :: TIE_TOL = 1.0e-10_dp
    integer :: n, m, start, stop, cluster_size, coordinate, source
    integer :: column, pivot, info, lwork
    real(kind=dp) :: pivot_norm
    real(kind=dp), allocatable :: tie_values(:), tie_rwork(:)
    complex(kind=dp), allocatable :: canonical(:,:), projected(:,:), tie_work(:)
    complex(kind=dp) :: pivot_value

    energy_tol = 100.0_dp * epsilon(1.0_dp)
    if (present(cluster_count)) cluster_count = 0
    if (present(numerical_manifold_tolerance)) then
      if (.not. ieee_is_finite(numerical_manifold_tolerance) .or. &
          numerical_manifold_tolerance < 0.0_dp) then
        error stop 'canonicalize_optical_eigenpairs: numerical manifold tolerance must be finite and non-negative'
      end if
      energy_tol = numerical_manifold_tolerance
    end if

    n = size(eigenvectors, 1)
    m = size(eigenvectors, 2)
    if (size(eigenvalues) /= m .or. n <= 0 .or. m <= 0) then
      error stop 'canonicalize_optical_eigenpairs: inconsistent eigenpair dimensions'
    end if
    if (.not. all(ieee_is_finite(eigenvalues))) then
      error stop 'canonicalize_optical_eigenpairs: non-finite eigenvalue'
    end if

    start = 1
    do while (start <= m)
      stop = start
      do while (stop < m)
        if (abs(eigenvalues(stop + 1) - eigenvalues(start)) > energy_tol) exit
        stop = stop + 1
      end do
      cluster_size = stop - start + 1
      if (cluster_size > 1 .and. present(cluster_count)) cluster_count = cluster_count + 1
      allocate(canonical(n, cluster_size))
      canonical = cmplx(0.0_dp, 0.0_dp, kind=dp)

      if (cluster_size == 1) then
        canonical(:, 1) = eigenvectors(:, start)
      else
        ! Diagonalize the deterministic projected tie-breaker D=diag(0,...,n-1).
        allocate(projected(cluster_size, cluster_size), tie_values(cluster_size), &
          tie_work(1), tie_rwork(max(1, 3 * cluster_size - 2)))
        projected = cmplx(0.0_dp, 0.0_dp, kind=dp)
        do source = 1, cluster_size
          do column = 1, cluster_size
            do coordinate = 1, n
              projected(column, source) = projected(column, source) + &
                real(coordinate - 1, dp) * conjg(eigenvectors(coordinate, start + column - 1)) * &
                eigenvectors(coordinate, start + source - 1)
            end do
          end do
        end do
        projected = 0.5_dp * (projected + conjg(transpose(projected)))
        call zheev('V', 'U', cluster_size, projected, cluster_size, tie_values, tie_work, -1, &
          tie_rwork, info)
        if (info /= 0) then
          deallocate(canonical, projected, tie_values, tie_work, tie_rwork)
          error stop 'canonicalize_optical_eigenpairs: projected tie-breaker workspace query failed'
        end if
        lwork = max(1, nint(real(tie_work(1), kind=dp)))
        deallocate(tie_work)
        allocate(tie_work(lwork))
        call zheev('V', 'U', cluster_size, projected, cluster_size, tie_values, tie_work, lwork, &
          tie_rwork, info)
        if (info /= 0) then
          deallocate(canonical, projected, tie_values, tie_work, tie_rwork)
          error stop 'canonicalize_optical_eigenpairs: projected tie-breaker diagonalization failed'
        end if
        if (.not. all(ieee_is_finite(tie_values)) .or. any(abs(tie_values(2:) - &
            tie_values(:cluster_size - 1)) <= TIE_TOL)) then
          deallocate(canonical, projected, tie_values, tie_work, tie_rwork)
          error stop 'canonicalize_optical_eigenpairs: projected tie-breaker remains degenerate'
        end if
        canonical = matmul(eigenvectors(:, start:stop), projected)
        deallocate(projected, tie_values, tie_work, tie_rwork)
      end if

      do column = 1, cluster_size
        pivot = 1
        pivot_norm = abs(canonical(1, column))
        do coordinate = 2, n
          if (abs(canonical(coordinate, column)) > pivot_norm) then
            pivot = coordinate
            pivot_norm = abs(canonical(coordinate, column))
          end if
        end do
        if (pivot_norm <= VECTOR_TOL) then
          deallocate(canonical)
          error stop 'canonicalize_optical_eigenpairs: selected eigenvector has no phase pivot'
        end if
        pivot_value = canonical(pivot, column)
        canonical(:, column) = canonical(:, column) * conjg(pivot_value) / pivot_norm
      end do

      eigenvectors(:, start:stop) = canonical
      deallocate(canonical)
      start = stop + 1
    end do
  end subroutine canonicalize_optical_eigenpairs

  ! ------------------------------------------------------------------
  ! Derive the Gamma-point metadata recorded by the optical certificate.
  ! The selected valence pair must be HH-leading by its actual basis weight,
  ! and both selected valence and conduction pairs must be Kramers-degenerate.
  ! ------------------------------------------------------------------
  subroutine derive_gamma_metadata(eigenvalues, eigenvectors, n_grid, gamma_selection, &
      gamma_kramers, ok, diagnostic)
    real(kind=dp), intent(in), contiguous :: eigenvalues(:)
    complex(kind=dp), intent(in), contiguous :: eigenvectors(:,:)
    integer, intent(in) :: n_grid
    character(len=*), intent(out) :: gamma_selection
    logical, intent(out) :: gamma_kramers, ok
    character(len=*), intent(out) :: diagnostic

    real(kind=dp), parameter :: CHARACTER_TOL = 1.0e-10_dp
    real(kind=dp) :: hh_weight, valence_weight
    integer :: state

    gamma_selection = ''
    gamma_kramers = .false.
    ok = .false.
    diagnostic = ''
    if (n_grid <= 0 .or. size(eigenvalues) < 4 .or. size(eigenvectors, 2) < 4 .or. &
        size(eigenvectors, 1) /= 8 * n_grid) then
      diagnostic = 'Gamma metadata dimensions do not match an 8-band QW'
      return
    end if
    if (.not. all(ieee_is_finite(eigenvalues)) .or. &
        .not. all(ieee_is_finite(real(eigenvectors, kind=dp))) .or. &
        .not. all(ieee_is_finite(aimag(eigenvectors)))) then
      diagnostic = 'Gamma metadata contains a non-finite eigenpair'
      return
    end if

    do state = 1, 2
      hh_weight = sum(abs(eigenvectors(1:n_grid, state))**2) + &
        sum(abs(eigenvectors(3 * n_grid + 1:4 * n_grid, state))**2)
      valence_weight = sum(abs(eigenvectors(1:6 * n_grid, state))**2)
      if (valence_weight <= 0.0_dp .or. hh_weight <= 0.5_dp * valence_weight + CHARACTER_TOL) then
        diagnostic = 'Gamma selected valence manifold is not HH-leading'
        return
      end if
    end do

    if (abs(eigenvalues(2) - eigenvalues(1)) > OPTICAL_CERTIFICATE_ENERGY_TOL .or. &
        abs(eigenvalues(4) - eigenvalues(3)) > OPTICAL_CERTIFICATE_ENERGY_TOL) then
      diagnostic = 'Gamma selected manifolds are not Kramers-degenerate'
      return
    end if

    gamma_selection = 'HH-leading'
    gamma_kramers = .true.
    ok = .true.
    diagnostic = 'Gamma metadata validated from selected eigenvectors'
  end subroutine derive_gamma_metadata

  subroutine optical_certificate_init(cert, npts)
    type(optical_certificate_data), intent(inout) :: cert
    integer, intent(in) :: npts

    if (npts < 3 .or. mod(npts, 2) == 0) then
      error stop 'optical_certificate_init: kx grid must have an odd count >= 3'
    end if
    call optical_certificate_free(cert)
    cert%npts = npts
    cert%next_row = 0
    allocate(cert%rows(6, 4 * npts), cert%te_by_k(npts))
    cert%rows = 0.0_dp
    cert%te_by_k = 0.0_dp
    cert%was_freed = .false.
  end subroutine optical_certificate_init


  subroutine optical_certificate_accumulate(cert, k_index, kx, eigvals, eigvecs, vel)
    type(optical_certificate_data), intent(inout) :: cert
    integer, intent(in) :: k_index
    real(kind=dp), intent(in) :: kx
    real(kind=dp), intent(in), contiguous :: eigvals(:)
    complex(kind=dp), intent(in), contiguous :: eigvecs(:,:)
    type(csr_matrix), intent(in) :: vel(3)

    integer :: vb_ordinal, cb_ordinal, state, row, dim
    real(kind=dp) :: delta_e, mx2, my2, mz2, f_te, f_tm
    complex(kind=dp) :: matrix_element

    if (cert%was_freed .or. .not. allocated(cert%rows)) then
      error stop 'optical_certificate_accumulate: certificate is not initialized'
    end if
    if (k_index < 1 .or. k_index > cert%npts) then
      error stop 'optical_certificate_accumulate: k-index is outside the configured sweep'
    end if
    if (size(eigvals) /= 4 .or. size(eigvecs, 2) /= 4 .or. &
        size(eigvecs, 1) <= 0) then
      error stop 'optical_certificate_accumulate: exactly two VB and two CB states are required'
    end if
    dim = size(eigvecs, 1)
    ! Each valence state is used for two conduction transitions.  Build the
    ! three current-k velocity images once and reuse them for both channels;
    ! this keeps the exact raw-M contractions while halving the CSR SpMVs.
    if (.not. allocated(cert%velocity_images)) then
      allocate(cert%velocity_images(dim, 3, 2))
    else if (size(cert%velocity_images, 1) /= dim) then
      error stop 'optical_certificate_accumulate: velocity scratch dimension changed'
    end if
    cert%velocity_images = cmplx(0.0_dp, 0.0_dp, kind=dp)
    cert%te_by_k(k_index) = 0.0_dp

    do vb_ordinal = 1, 2
      do state = 1, 3
        call csr_spmv(vel(state), eigvecs(:, vb_ordinal), cert%velocity_images(:, state, vb_ordinal), &
          cmplx(1.0_dp, ZERO_COMPLEX, kind=dp), cmplx(ZERO_COMPLEX, ZERO_COMPLEX, kind=dp))
      end do
      do cb_ordinal = 1, 2
        state = 2 + cb_ordinal
        delta_e = eigvals(state) - eigvals(vb_ordinal)
        if (.not. ieee_is_finite(delta_e) .or. delta_e <= 0.0_dp) then
          error stop 'optical_certificate_accumulate: transition energy is not positive and finite'
        end if

        matrix_element = zdotc(dim, eigvecs(:, state), 1, cert%velocity_images(:, 1, vb_ordinal), 1)
        mx2 = abs(matrix_element)**2
        matrix_element = zdotc(dim, eigvecs(:, state), 1, cert%velocity_images(:, 2, vb_ordinal), 1)
        my2 = abs(matrix_element)**2
        matrix_element = zdotc(dim, eigvecs(:, state), 1, cert%velocity_images(:, 3, vb_ordinal), 1)
        mz2 = abs(matrix_element)**2

        f_te = (mx2 + my2) / (hbar2O2m0 * delta_e)
        f_tm = mz2 / (hbar2O2m0 * delta_e)
        if (.not. all(ieee_is_finite([f_te, f_tm])) .or. &
            f_te < 0.0_dp .or. f_tm < 0.0_dp) then
          error stop 'optical_certificate_accumulate: oscillator strength is invalid'
        end if

        row = 4 * (k_index - 1) + 2 * (vb_ordinal - 1) + cb_ordinal
        cert%rows(:, row) = [kx, real(vb_ordinal, dp), real(cb_ordinal, dp), &
          delta_e, f_te, f_tm]
        cert%te_by_k(k_index) = cert%te_by_k(k_index) + f_te
      end do
    end do

    cert%next_row = max(cert%next_row, 4 * k_index)
  end subroutine optical_certificate_accumulate


  subroutine optical_certificate_write(cert, simpson_weights, gamma_trk_residual, &
      gamma_tm_te_ratio, gamma_selection, gamma_kramers)
    type(optical_certificate_data), intent(in) :: cert
    real(kind=dp), intent(in), contiguous :: simpson_weights(:)
    real(kind=dp), intent(in) :: gamma_trk_residual, gamma_tm_te_ratio
    character(len=*), intent(in) :: gamma_selection
    logical, intent(in) :: gamma_kramers

    integer :: i, unit
    real(kind=dp) :: i_te

    if (cert%was_freed .or. .not. allocated(cert%rows) .or. &
        .not. allocated(cert%te_by_k)) then
      error stop 'optical_certificate_write: certificate is not initialized'
    end if
    if (size(simpson_weights) /= cert%npts .or. cert%next_row /= 4 * cert%npts) then
      error stop 'optical_certificate_write: transition table is incomplete'
    end if
    if (.not. all(ieee_is_finite(cert%rows)) .or. &
        .not. all(ieee_is_finite(cert%te_by_k)) .or. &
        .not. all(ieee_is_finite(simpson_weights))) then
      error stop 'optical_certificate_write: transition table contains non-finite values'
    end if
    if (any(cert%rows(4, :) <= 0.0_dp) .or. any(cert%rows(5:6, :) < 0.0_dp)) then
      error stop 'optical_certificate_write: transition table contains invalid values'
    end if
    i_te = dot_product(simpson_weights, cert%te_by_k)
    if (.not. ieee_is_finite(i_te) .or. .not. ieee_is_finite(gamma_trk_residual) .or. &
        .not. ieee_is_finite(gamma_tm_te_ratio)) then
      error stop 'optical_certificate_write: derived certificate values are non-finite'
    end if

    call ensure_output_dir()
    call get_unit(unit)
    open(unit=unit, file='output/optical_transition_sweep.dat', status='replace', action='write')
    write(unit, '(A)') '# QW finite-kx optical transition certificate'
    write(unit, '(A)') &
      '# columns: kx(Angstrom^-1) vb_ordinal(1-based) cb_ordinal(1-based) ' // &
      'DeltaE(eV) f_TE(dimensionless) f_TM(dimensionless)'
    do i = 1, 4 * cert%npts
      write(unit, '(ES24.16,1X,I0,1X,I0,1X,ES24.16,1X,ES24.16,1X,ES24.16)') &
        cert%rows(1, i), int(cert%rows(2, i)), int(cert%rows(3, i)), &
        cert%rows(4, i), cert%rows(5, i), cert%rows(6, i)
    end do
    close(unit)

    call get_unit(unit)
    open(unit=unit, file='output/optical_certificate.dat', status='replace', action='write')
    write(unit, '(A,A)') 'schema=', CERTIFICATE_SCHEMA
    write(unit, '(A)') 'status=produced'
    write(unit, '(A)') 'confinement=QW'
    write(unit, '(A)') 'operator_provenance=current-k_raw-M'
    write(unit, '(A)') 'formula_f_TE=(abs(M_x)^2+abs(M_y)^2)/(hbar2O2m0*DeltaE)'
    write(unit, '(A)') 'formula_f_TM=abs(M_z)^2/(hbar2O2m0*DeltaE)'
    write(unit, '(A)') 'quadrature=ordinary-dkx-Simpson'
    write(unit, '(A)') 'derived_absorption_measure=2*pi*kx-retained'
    write(unit, '(A,I0)') 'kx_points=', cert%npts
    write(unit, '(A,I0)') 'transition_rows=', 4 * cert%npts
    write(unit, '(A,ES24.16)') 'I_TE=', i_te
    write(unit, '(A,ES24.16)') 'gamma_TM_TE_ratio=', gamma_tm_te_ratio
    write(unit, '(A,A)') 'gamma_selection=', trim(gamma_selection)
    if (gamma_kramers) then
      write(unit, '(A)') 'gamma_kramers=true'
    else
      write(unit, '(A)') 'gamma_kramers=false'
    end if
    write(unit, '(A)') 'finite_k_state_label=mixed'
    write(unit, '(A)') 'selected_four_channel_trk_complete=false'
    write(unit, '(A,ES24.16)') 'complete_gamma_trk_residual=', gamma_trk_residual
    close(unit)
  end subroutine optical_certificate_write


  subroutine compute_qw_trk_residual(hamiltonian, velocity_z, z_grid, eigvals, eigvecs, &
      target_state, residual, lhs, rhs)
    complex(kind=dp), intent(in), contiguous :: hamiltonian(:,:)
    type(csr_matrix), intent(in) :: velocity_z
    real(kind=dp), intent(in), contiguous :: z_grid(:)
    real(kind=dp), intent(in), contiguous :: eigvals(:)
    complex(kind=dp), intent(in), contiguous :: eigvecs(:,:)
    integer, intent(in) :: target_state
    real(kind=dp), intent(out) :: residual, lhs, rhs

    integer :: n, ngrid, row, col, m, sr, sc
    real(kind=dp) :: denominator, position_difference
    complex(kind=dp), allocatable :: velocity_state(:)
    complex(kind=dp) :: matrix_element

    n = size(eigvals)
    if (size(hamiltonian, 1) /= n .or. size(hamiltonian, 2) /= n .or. &
        size(eigvecs, 1) /= n .or. size(eigvecs, 2) /= n .or. &
        size(z_grid) <= 0 .or. target_state < 1 .or. target_state > n) then
      error stop 'compute_qw_trk_residual: inconsistent complete spectrum dimensions'
    end if
    ngrid = size(z_grid)
    if (mod(n, ngrid) /= 0 .or. velocity_z%nrows /= n .or. velocity_z%ncols /= n) then
      error stop 'compute_qw_trk_residual: spectrum is not a QW band-major system'
    end if

    allocate(velocity_state(n))
    call csr_spmv(velocity_z, eigvecs(:, target_state), velocity_state, &
      cmplx(1.0_dp, ZERO_COMPLEX, kind=dp), cmplx(ZERO_COMPLEX, ZERO_COMPLEX, kind=dp))
    lhs = 0.0_dp
    do m = 1, n
      denominator = eigvals(target_state) - eigvals(m)
      if (m == target_state .or. abs(denominator) <= 1.0e-10_dp) cycle
      matrix_element = zdotc(n, eigvecs(:, m), 1, velocity_state, 1)
      lhs = lhs + abs(matrix_element)**2 / denominator
    end do

    rhs = 0.0_dp
    do row = 1, n
      sr = mod(row - 1, ngrid) + 1
      do col = 1, n
        sc = mod(col - 1, ngrid) + 1
        position_difference = z_grid(sr) - z_grid(sc)
        rhs = rhs + 0.5_dp * position_difference**2 * &
          real(hamiltonian(row, col) * conjg(eigvecs(row, target_state)) * &
          eigvecs(col, target_state), kind=dp)
      end do
    end do
    residual = abs(lhs - rhs) / max(abs(lhs), abs(rhs), 1.0e-15_dp)
    if (.not. all(ieee_is_finite([lhs, rhs, residual]))) then
      error stop 'compute_qw_trk_residual: non-finite TRK result'
    end if
    deallocate(velocity_state)
  end subroutine compute_qw_trk_residual


  subroutine optical_certificate_free(cert)
    type(optical_certificate_data), intent(inout) :: cert
    if (allocated(cert%rows)) deallocate(cert%rows)
    if (allocated(cert%te_by_k)) deallocate(cert%te_by_k)
    if (allocated(cert%velocity_images)) deallocate(cert%velocity_images)
    cert%npts = 0
    cert%next_row = 0
    cert%was_freed = .true.
  end subroutine optical_certificate_free


  subroutine optical_certificate_finalize(cert)
    type(optical_certificate_data), intent(inout) :: cert
    call optical_certificate_free(cert)
  end subroutine optical_certificate_finalize

end module optical_certificate
