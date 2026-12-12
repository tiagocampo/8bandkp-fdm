module gfactor_certification

  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use omp_lib, only: omp_get_max_threads
  use definitions, only: dp, g_free, hbar2O2m0, to_upper_trim
  use linalg, only: zgemv
  use sparse_matrices, only: csr_matrix, csr_conjugate_transpose, csr_free, csr_spmv
  use kramers_convention, only: kramers_partner, kramers_phase
  use velocity_observables, only: VELOCITY_RAW_UNITS, velocity_adapter_name, &
    VELOCITY_CSR, VELOCITY_DENSE, velocity_operator, velocity_operator_apply, &
    validate_velocity_operator
  use eigensolver, only: eigensolver_result, EIGEN_MODE_FULL, EIGEN_MODE_INDEX, &
    EIGEN_MODE_ENERGY, EIGEN_PROVENANCE_FULL, EIGEN_PROVENANCE_INDEX, &
    EIGEN_PROVENANCE_ENERGY, EIGEN_STATUS_CONVERGED, EIGEN_RESIDUAL_TOL, &
    EIGEN_NUMERICAL_TOL

  implicit none

  private

  integer, parameter, public :: GF_CB = 0
  integer, parameter, public :: GF_VB = 1

  real(kind=dp), parameter, public :: GF_TARGET_ENERGY_TOL = 1.0e-10_dp
  real(kind=dp), parameter, public :: GF_TARGET_CLOSURE_TOL = 1.0e-10_dp
  real(kind=dp), parameter, public :: GF_CHARACTER_TOL = 1.0e-12_dp
  real(kind=dp), parameter, public :: GF_OPERATOR_TOL = 1.0e-12_dp
  real(kind=dp), parameter, public :: GF_DENOMINATOR_TOL = 1.0e-10_dp
  real(kind=dp), parameter, public :: GF_SPIN_NORM_TOL = 1.0e-12_dp
  real(kind=dp), parameter, public :: GF_COVARIANCE_TOL = 1.0e-8_dp
  ! Wire partner-overlap floor (squared overlap).  Random Haar-unitaries
  ! in an N=8 band space give expected |<v,TR(v)>|^2 ~= 1/8 = 0.125; the
  ! FD mesh at Gamma spreads the Kramers partner across the (nx*ny)-fold
  ! near-degenerate manifold, so the per-state overlap drops well below
  ! the QW tight bound of 0.5.  Admit the partner whenever its squared
  ! overlap exceeds this conservative floor (below the random expectation)
  ! and the pair
  ! passes strict CB/VB character dominance + orthonormal reconstruction.
  ! See `select_certified_wire_gfactor_target` and ticket 11.
  real(kind=dp), parameter, public :: GF_WIRE_PARTNER_OVERLAP_FLOOR = 0.1_dp

  type, public :: gfactor_target
    logical :: certified = .false.
    integer :: which_band = -1
    integer :: band_idx = 0
    integer :: state_indices(2) = 0
    real(kind=dp) :: state_energies(2) = 0.0_dp
    real(kind=dp) :: cb_weights(2) = 0.0_dp
    real(kind=dp) :: vb_weights(2) = 0.0_dp
    real(kind=dp) :: cb_pair_weight = 0.0_dp
    real(kind=dp) :: vb_pair_weight = 0.0_dp
    real(kind=dp) :: pair_spread = huge(1.0_dp)
    real(kind=dp) :: time_reversal_residual = huge(1.0_dp)
    real(kind=dp) :: energy_tolerance = GF_TARGET_ENERGY_TOL
    real(kind=dp) :: closure_tolerance = GF_TARGET_CLOSURE_TOL
    real(kind=dp) :: dominance_tolerance = GF_CHARACTER_TOL
    ! Optional constructed pair (state_dim, 2).  When allocated, the consumer
    ! uses these vectors instead of eigenvectors(:, state_indices) so an
    ! orthogonalized Kramers pair survives a degenerate manifold.
    complex(kind=dp), allocatable :: pair_vectors(:,:)
    character(len=16) :: identity = ''
    character(len=160) :: context = ''
    character(len=4096) :: diagnostic = ''
  end type gfactor_target

  type, public :: gfactor_result
    logical :: certified = .false.
    logical :: complete_complement = .false.
    logical :: solver_complete = .false.
    integer :: complement_count = 0
    integer :: parallel_threads = 1
    integer :: which_band = -1
    integer :: band_idx = 0
    integer :: state_indices(2) = 0
    real(kind=dp) :: state_energies(2) = 0.0_dp
    real(kind=dp) :: target_energy = 0.0_dp
    real(kind=dp) :: cb_weights(2) = 0.0_dp
    real(kind=dp) :: vb_weights(2) = 0.0_dp
    real(kind=dp) :: cb_pair_weight = 0.0_dp
    real(kind=dp) :: vb_pair_weight = 0.0_dp
    real(kind=dp) :: pair_spread = huge(1.0_dp)
    real(kind=dp) :: time_reversal_residual = huge(1.0_dp)
    character(len=16) :: target_identity = ''
    real(kind=dp) :: g_components(3) = 0.0_dp
    complex(kind=dp) :: response(2,2,3) = cmplx(0.0_dp, 0.0_dp, kind=dp)
    complex(kind=dp) :: spin_projection(2,2,3) = cmplx(0.0_dp, 0.0_dp, kind=dp)
    real(kind=dp) :: response_hermitian_residual(3) = huge(1.0_dp)
    real(kind=dp) :: covariance_residual = huge(1.0_dp)
    character(len=24) :: evidence_status = 'expected-rejection'
    character(len=160) :: context = ''
    character(len=160) :: completeness_certificate = ''
    character(len=8) :: symmetry_zero_spin_axes = ''
    real(kind=dp) :: denominator_tolerance = GF_DENOMINATOR_TOL
    real(kind=dp) :: hermitian_tolerance = GF_OPERATOR_TOL
    real(kind=dp) :: spin_norm_tolerance = GF_SPIN_NORM_TOL
    real(kind=dp) :: covariance_tolerance = GF_COVARIANCE_TOL
    character(len=384) :: operator_provenance = ''
    character(len=4096) :: diagnostic = ''
  end type gfactor_result

  public :: apply_time_reversal
  public :: select_certified_gfactor_target
  public :: select_certified_wire_gfactor_target
  public :: compute_certified_lowdin_gfactor
  public :: linear_response_splitting_g

contains

  pure function linear_response_splitting_g(response) result(gap)
    ! Eigenvalue gap of a finite Hermitian 2x2 linear-response matrix.
    ! H(B) = H(0) + mu_B*B*response.  This nonnegative splitting differs
    ! from the signed spin-projection coefficient for a mixed doublet.
    complex(kind=dp), intent(in) :: response(2,2)
    real(kind=dp) :: gap, half_difference

    half_difference = 0.5_dp*real(response(1,1),dp) - 0.5_dp*real(response(2,2),dp)
    gap = 2.0_dp*hypot(half_difference,abs(response(1,2)))
  end function linear_response_splitting_g

  subroutine apply_time_reversal(state, transformed, time_reversal_phase)
    complex(kind=dp), intent(in), contiguous :: state(:)
    complex(kind=dp), intent(out), contiguous :: transformed(:)
    complex(kind=dp), intent(in), optional :: time_reversal_phase(:)

    integer :: ngrid, band, site, source, destination
    complex(kind=dp) :: phase(8)

    if (size(state) /= size(transformed)) then
      error stop 'apply_time_reversal: input and output dimensions differ'
    end if
    if (mod(size(state), 8) /= 0) then
      error stop 'apply_time_reversal: state dimension is not a multiple of eight'
    end if
    phase = cmplx(kramers_phase, 0.0_dp, kind=dp)
    if (present(time_reversal_phase)) then
      if (size(time_reversal_phase) /= 8) then
        error stop 'apply_time_reversal: time-reversal phase table must have eight entries'
      end if
      phase = time_reversal_phase
    end if

    ngrid = size(state) / 8
    transformed = cmplx(0.0_dp, 0.0_dp, kind=dp)
    do band = 1, 8
      source = (band - 1) * ngrid
      destination = (kramers_partner(band) - 1) * ngrid
      do site = 1, ngrid
        transformed(destination + site) = phase(band) * &
          conjg(state(source + site))
      end do
    end do
  end subroutine apply_time_reversal

  subroutine select_certified_gfactor_target(energies, eigenvectors, which_band, band_idx, &
      target, ok, diagnostic, pair_energy_tolerance, closure_tolerance, dominance_tolerance, context, &
      time_reversal_phase)
    real(kind=dp), intent(in), contiguous :: energies(:)
    complex(kind=dp), intent(in), contiguous :: eigenvectors(:,:)
    integer, intent(in) :: which_band, band_idx
    type(gfactor_target), intent(out) :: target
    logical, intent(out) :: ok
    character(len=*), intent(out) :: diagnostic
    real(kind=dp), intent(in), optional :: pair_energy_tolerance
    real(kind=dp), intent(in), optional :: closure_tolerance
    real(kind=dp), intent(in), optional :: dominance_tolerance
    character(len=*), intent(in), optional :: context
    complex(kind=dp), intent(in), optional :: time_reversal_phase(:)

    real(kind=dp) :: energy_tol, closure_tol, character_tol
    integer :: nstates, state_dim, i, cluster_count, candidate_count
    integer, allocatable :: cluster(:)
    integer, allocatable :: candidate_first(:), candidate_second(:)
    real(kind=dp), allocatable :: candidate_energy(:), candidate_spread(:), candidate_cb(:), candidate_vb(:)
    real(kind=dp), allocatable :: unresolved_energy(:), unresolved_cb(:), unresolved_vb(:)
    real(kind=dp) :: cb_weight(2), vb_weight(2), closure_residual
    complex(kind=dp) :: tr_phase(8)
    logical, allocatable :: consumed(:)
    logical :: saw_dominance, saw_closure, saw_orthogonality, saw_unresolved, unresolved_blocks
    integer :: unresolved_count
    character(len=:), allocatable :: failure, candidate_summary, unresolved_summary
    character(len=256) :: target_metadata

    target = gfactor_target()
    if (present(context)) target%context = context
    if (len_trim(target%context) == 0) target%context = 'kpoint=unspecified; backend=unspecified'
    diagnostic = ''
    ok = .false.
    energy_tol = GF_TARGET_ENERGY_TOL
    closure_tol = GF_TARGET_CLOSURE_TOL
    character_tol = GF_CHARACTER_TOL
    if (present(pair_energy_tolerance)) energy_tol = pair_energy_tolerance
    if (present(closure_tolerance)) closure_tol = closure_tolerance
    if (present(dominance_tolerance)) character_tol = dominance_tolerance
    tr_phase = cmplx(kramers_phase, 0.0_dp, kind=dp)
    if (present(time_reversal_phase)) then
      if (size(time_reversal_phase) /= 8) then
        failure = 'time-reversal phase table must have eight entries'
        call target_failure(target, which_band, band_idx, failure, diagnostic)
        return
      end if
      tr_phase = time_reversal_phase
    end if
    target%energy_tolerance = energy_tol
    target%closure_tolerance = closure_tol
    target%dominance_tolerance = character_tol

    if (.not. valid_tolerance(energy_tol) .or. .not. valid_tolerance(closure_tol) .or. &
        .not. valid_tolerance(character_tol)) then
      failure = 'target certification tolerances must be finite and strictly positive'
      call target_failure(target, which_band, band_idx, failure, diagnostic)
      return
    end if

    if (which_band /= GF_CB .and. which_band /= GF_VB) then
      failure = 'which_band must be 0 (CB-leading) or 1 (VB-leading)'
      call target_failure(target, which_band, band_idx, failure, diagnostic)
      return
    end if
    if (band_idx < 1) then
      failure = 'band_idx is a one-based physical doublet ordinal and must be >= 1'
      call target_failure(target, which_band, band_idx, failure, diagnostic)
      return
    end if

    nstates = size(energies)
    state_dim = size(eigenvectors, 1)
    if (size(eigenvectors, 2) /= nstates .or. nstates < 2) then
      failure = 'energy/eigenvector dimensions are inconsistent or contain fewer than two states'
      call target_failure(target, which_band, band_idx, failure, diagnostic)
      return
    end if
    if (mod(state_dim, 8) /= 0) then
      failure = 'eigenvector dimension is not compatible with the fixed eight-band basis'
      call target_failure(target, which_band, band_idx, failure, diagnostic)
      return
    end if
    if (.not. array_is_finite(energies) .or. .not. matrix_is_finite(eigenvectors)) then
      failure = 'energies or eigenvectors contain a non-finite value'
      call target_failure(target, which_band, band_idx, failure, diagnostic)
      return
    end if
    if (.not. normalized_columns(eigenvectors, 1.0e-8_dp)) then
      failure = 'eigenvectors are not normalized to the certification tolerance'
      call target_failure(target, which_band, band_idx, failure, diagnostic)
      return
    end if

    allocate(cluster(nstates))
    allocate(candidate_first(nstates), candidate_second(nstates))
    allocate(candidate_energy(nstates), candidate_spread(nstates), candidate_cb(nstates), candidate_vb(nstates))
    allocate(unresolved_energy(nstates), unresolved_cb(nstates), unresolved_vb(nstates))
    allocate(consumed(nstates))
    consumed = .false.
    candidate_count = 0
    saw_dominance = .false.
    saw_closure = .false.
    saw_orthogonality = .false.
    saw_unresolved = .false.
    unresolved_count = 0

    do i = 1, nstates
      if (consumed(i)) cycle
      call energy_cluster(i, energies, energy_tol, cluster, cluster_count)
      consumed(cluster(1:cluster_count)) = .true.

      if (cluster_count > 2) then
        saw_unresolved = .true.
        unresolved_count = unresolved_count + 1
        unresolved_energy(unresolved_count) = sum(energies(cluster(1:cluster_count))) / &
          real(cluster_count, kind=dp)
        call cluster_character(eigenvectors, cluster, cluster_count, &
          unresolved_cb(unresolved_count), unresolved_vb(unresolved_count))
        cycle
      end if
      if (cluster_count /= 2) cycle

      call state_character(eigenvectors(:,cluster(1)), cb_weight(1), vb_weight(1))
      call state_character(eigenvectors(:,cluster(2)), cb_weight(2), vb_weight(2))
      if (.not. strict_identity(which_band, cb_weight, vb_weight, character_tol)) then
        saw_dominance = .true.
        cycle
      end if

      if (abs(dot_product(eigenvectors(:,cluster(1)), eigenvectors(:,cluster(2)))) > &
          1.0e-10_dp) then
        saw_orthogonality = .true.
        cycle
      end if

      call pair_time_reversal_residual(eigenvectors(:,cluster(1:2)), closure_residual, tr_phase)
      if (closure_residual > closure_tol) then
        saw_closure = .true.
        cycle
      end if

      candidate_count = candidate_count + 1
      candidate_first(candidate_count) = minval(cluster(1:2))
      candidate_second(candidate_count) = maxval(cluster(1:2))
      candidate_energy(candidate_count) = sum(energies(cluster(1:2))) / 2.0_dp
      candidate_spread(candidate_count) = abs(energies(cluster(1)) - energies(cluster(2)))
      candidate_cb(candidate_count) = sum(cb_weight) / 2.0_dp
      candidate_vb(candidate_count) = sum(vb_weight) / 2.0_dp
    end do

    if (candidate_count < band_idx) then
      if (saw_unresolved) then
        failure = 'unresolved energy cluster larger than a Kramers doublet'
      elseif (saw_dominance) then
        failure = 'no candidate satisfies strict CB/VB character dominance'
      elseif (saw_closure) then
        failure = 'candidate pair is not closed under the fixed time-reversal map'
      elseif (saw_orthogonality) then
        failure = 'candidate pair is not orthonormal'
      else
        failure = 'requested physical doublet ordinal is not present in the spectrum'
      end if
      call describe_candidates(candidate_count, candidate_first, candidate_second, candidate_energy, &
        candidate_spread, candidate_cb, candidate_vb, candidate_summary)
      call describe_unresolved_clusters(unresolved_count, unresolved_energy, unresolved_cb, &
        unresolved_vb, unresolved_summary)
      failure = trim(failure) // '; ' // trim(candidate_summary) // trim(unresolved_summary)
      call target_failure(target, which_band, band_idx, failure, diagnostic)
      deallocate(cluster, candidate_first, candidate_second, candidate_energy, candidate_spread, candidate_cb, &
        candidate_vb, unresolved_energy, unresolved_cb, unresolved_vb, consumed)
      return
    end if

    call sort_candidates(candidate_count, candidate_first, candidate_second, candidate_energy, &
      candidate_spread, candidate_cb, candidate_vb, which_band)

    unresolved_blocks = unresolved_blocks_target(which_band, candidate_energy(band_idx), &
      unresolved_energy, unresolved_cb, unresolved_vb, unresolved_count, energy_tol, character_tol)
    if (unresolved_blocks) then
      call describe_candidates(candidate_count, candidate_first, candidate_second, candidate_energy, &
        candidate_spread, candidate_cb, candidate_vb, candidate_summary)
      call describe_unresolved_clusters(unresolved_count, unresolved_energy, unresolved_cb, &
        unresolved_vb, unresolved_summary)
      failure = 'an unresolved energy cluster precedes the requested physical doublet; ' // &
        trim(candidate_summary) // trim(unresolved_summary)
      call target_failure(target, which_band, band_idx, failure, diagnostic)
      deallocate(cluster, candidate_first, candidate_second, candidate_energy, candidate_spread, candidate_cb, &
        candidate_vb, unresolved_energy, unresolved_cb, unresolved_vb, consumed)
      return
    end if

    target%certified = .true.
    target%which_band = which_band
    target%band_idx = band_idx
    target%state_indices = [candidate_first(band_idx), candidate_second(band_idx)]
    target%state_energies = energies(target%state_indices)
    target%cb_weights = [state_cb_weight(eigenvectors(:,target%state_indices(1))), &
      state_cb_weight(eigenvectors(:,target%state_indices(2)))]
    target%vb_weights = [state_vb_weight(eigenvectors(:,target%state_indices(1))), &
      state_vb_weight(eigenvectors(:,target%state_indices(2)))]
    target%cb_pair_weight = sum(target%cb_weights) / 2.0_dp
    target%vb_pair_weight = sum(target%vb_weights) / 2.0_dp
    target%pair_spread = abs(target%state_energies(1) - target%state_energies(2))
    call pair_time_reversal_residual(eigenvectors(:,target%state_indices), &
      target%time_reversal_residual, tr_phase)
    if (which_band == GF_CB) then
      target%identity = 'CB-leading'
    else
      target%identity = 'VB-leading'
    end if
    write(target%diagnostic, '(A,A,A,A,A,I0,A,I0,A,2(ES12.5,1X),A,2(ES12.5,1X),A,2(ES12.5,1X),A,ES12.5,A,2(ES12.5,1X))') &
      'certified ', trim(target%identity), ' target: context=', trim(target%context), &
      ', which_band=', which_band, &
      ', band_idx=', band_idx, ', energies=', target%state_energies, &
      ', CB weights=', target%cb_weights, ', VB weights=', target%vb_weights, &
      ', pair spread=', target%pair_spread, ', pair CB/VB=', &
      [target%cb_pair_weight, target%vb_pair_weight]
    write(target_metadata, '(A,I0,A,I0,A,3(ES12.5,1X))') &
      'state_indices=', target%state_indices(1), ',', target%state_indices(2), &
      '; tolerances=', target%energy_tolerance, target%closure_tolerance, target%dominance_tolerance
    target%diagnostic = trim(target%diagnostic) // '; ' // trim(target_metadata)
    diagnostic = target%diagnostic
    ok = .true.

    deallocate(cluster, candidate_first, candidate_second, candidate_energy, candidate_spread, candidate_cb, &
      candidate_vb, unresolved_energy, unresolved_cb, unresolved_vb, consumed)
  end subroutine select_certified_gfactor_target

  ! ----------------------------------------------------------------------
  ! Wire-specific physical-doublet selector.
  ! Select by CB/VB character and physical energy-manifold ordinal. A returned
  ! degenerate basis may distribute a Kramers partner among several columns,
  ! but the partner must remain in that same energy eigensubspace before any
  ! basis reconstruction. Nondegenerate boundary/model artifacts reject.
  ! ----------------------------------------------------------------------
  subroutine select_certified_wire_gfactor_target(energies, eigenvectors, which_band, band_idx, &
      target, ok, diagnostic, character_tolerance, context, time_reversal_phase)
    real(kind=dp), intent(in), contiguous :: energies(:)
    complex(kind=dp), intent(in), contiguous :: eigenvectors(:,:)
    integer, intent(in) :: which_band, band_idx
    type(gfactor_target), intent(out) :: target
    logical, intent(out) :: ok
    character(len=*), intent(out) :: diagnostic
    real(kind=dp), intent(in), optional :: character_tolerance
    character(len=*), intent(in), optional :: context
    complex(kind=dp), intent(in), optional :: time_reversal_phase(:)

    real(kind=dp) :: char_tol, energy_tol
    integer :: nstates, state_dim, i, first_cb_idx, first_edge_idx, partner_idx
    integer :: leading_idx, partner_candidate, cluster_count, j
    integer :: candidate_count
    integer, allocatable :: cluster(:)
    real(kind=dp), allocatable :: candidate_energies(:)
    real(kind=dp) :: cb_w, vb_w, partner_overlap, best_overlap
    real(kind=dp) :: chosen_energy, manifold_overlap, energy_closure_residual
    complex(kind=dp) :: overlap_phase
    real(kind=dp) :: cb_weight(2), vb_weight(2)
    complex(kind=dp), allocatable :: partner_state(:), energy_projection(:)
    complex(kind=dp), allocatable :: tr_image(:), constructed_pair(:,:)
    complex(kind=dp) :: tr_phase(8)
    logical :: used_degenerate_fallback
    character(len=256) :: failure, context_str

    if (present(context)) then
      context_str = context
    else
      context_str = ''
    end if

    target = gfactor_target()
    if (len_trim(context_str) > 0) target%context = context_str
    if (len_trim(target%context) == 0) target%context = 'kpoint=unspecified; backend=unspecified'
    diagnostic = ''
    ok = .false.

    char_tol = GF_CHARACTER_TOL
    if (present(character_tolerance)) char_tol = character_tolerance

    tr_phase = cmplx(kramers_phase, 0.0_dp, kind=dp)
    if (present(time_reversal_phase)) then
      if (size(time_reversal_phase) /= 8) then
        failure = 'time-reversal phase table must have eight entries'
        call target_failure(target, which_band, band_idx, failure, diagnostic)
        return
      end if
      tr_phase = time_reversal_phase
    end if

    if (which_band /= GF_CB .and. which_band /= GF_VB) then
      failure = 'which_band must be 0 (CB-leading) or 1 (VB-leading)'
      call target_failure(target, which_band, band_idx, failure, diagnostic)
      return
    end if
    if (band_idx < 1) then
      failure = 'band_idx is a one-based physical doublet ordinal and must be >= 1'
      call target_failure(target, which_band, band_idx, failure, diagnostic)
      return
    end if

    nstates = size(energies)
    state_dim = size(eigenvectors, 1)
    if (size(eigenvectors, 2) /= nstates .or. nstates < 2) then
      failure = 'energy/eigenvector dimensions are inconsistent or contain fewer than two states'
      call target_failure(target, which_band, band_idx, failure, diagnostic)
      return
    end if
    if (mod(state_dim, 8) /= 0) then
      failure = 'eigenvector dimension is not compatible with the fixed eight-band basis'
      call target_failure(target, which_band, band_idx, failure, diagnostic)
      return
    end if
    if (.not. array_is_finite(energies) .or. .not. matrix_is_finite(eigenvectors)) then
      failure = 'energies or eigenvectors contain a non-finite value'
      call target_failure(target, which_band, band_idx, failure, diagnostic)
      return
    end if
    if (.not. normalized_columns(eigenvectors, 1.0e-8_dp)) then
      failure = 'eigenvectors are not normalized to the certification tolerance'
      call target_failure(target, which_band, band_idx, failure, diagnostic)
      return
    end if

    target%energy_tolerance = GF_TARGET_ENERGY_TOL
    target%closure_tolerance = GF_TARGET_CLOSURE_TOL
    target%dominance_tolerance = char_tol
    energy_tol = GF_TARGET_ENERGY_TOL

    ! Find the requested physical manifold by character.  The eigensolver may
    ! return several arbitrary vectors for one degenerate wire subband, so
    ! band_idx counts distinct energy manifolds rather than individual
    ! eigenvector columns.
    first_edge_idx = 0
    candidate_count = 0
    allocate(candidate_energies(nstates))
    if (which_band == GF_CB) then
      do i = 1, nstates
        call state_character(eigenvectors(:,i), cb_w, vb_w)
        if (cb_w < 0.5_dp) cycle
        if (candidate_count > 0) then
          if (abs(energies(i) - candidate_energies(candidate_count)) <= energy_tol) cycle
        end if
        candidate_count = candidate_count + 1
        candidate_energies(candidate_count) = energies(i)
        if (candidate_count == band_idx) then
          first_edge_idx = i
          exit
        end if
      end do
    else
      ! VB-leading: scan descending in energy (highest-energy VB state first)
      ! and count distinct energy manifolds whose VB character dominates.
      do i = nstates, 1, -1
        call state_character(eigenvectors(:,i), cb_w, vb_w)
        if (vb_w < cb_w) cycle
        if (candidate_count > 0) then
          if (abs(energies(i) - candidate_energies(candidate_count)) <= energy_tol) cycle
        end if
        candidate_count = candidate_count + 1
        candidate_energies(candidate_count) = energies(i)
        if (candidate_count == band_idx) then
          first_edge_idx = i
          exit
        end if
      end do
    end if
    deallocate(candidate_energies)

    if (first_edge_idx == 0) then
      if (candidate_count == 0) then
        if (which_band == GF_CB) then
          failure = 'no CB-leading state found in the spectrum; band edge is purely VB'
        else
          failure = 'no VB-leading state found in the spectrum; band edge is purely CB'
        end if
      else
        write(failure, '(A,I0,A,I0)') 'requested physical doublet ordinal ', band_idx, &
          ' exceeds available manifolds ', candidate_count
      end if
      call target_failure(target, which_band, band_idx, failure, diagnostic)
      return
    end if

    chosen_energy = energies(first_edge_idx)

    ! Collect the energy-degenerate cluster that contains the leading
    ! state.  Wire eigensolvers (dense LAPACK and FEAST) return an
    ! arbitrary orthonormal basis inside each degenerate manifold, so the
    ! TR image of one returned eigenstate is not generally a single
    ! returned eigenstate at Gamma: manifold multiplicity is nx*ny.
    allocate(cluster(nstates))
    cluster_count = 0
    do i = 1, nstates
      if (abs(energies(i) - chosen_energy) <= energy_tol) then
        cluster_count = cluster_count + 1
        cluster(cluster_count) = i
      end if
    end do

    ! Locate the Kramers partner of the leading state by searching the
    ! full spectrum for the state whose time-reversal image overlaps the
    ! leading state most strongly.  The TR convention and the FD basis
    ! pairing inside the wire diagonalization can pair across the cluster
    ! boundary, so a strict neighbor check is wrong here.
    allocate(partner_state(state_dim))
    call apply_time_reversal(eigenvectors(:,first_edge_idx), partner_state, tr_phase)
    best_overlap = -1.0_dp
    partner_idx = -1
    manifold_overlap = 0.0_dp
    do i = 1, nstates
      if (i == first_edge_idx) cycle
      partner_overlap = abs(dot_product(eigenvectors(:,i), partner_state))**2
      if (partner_overlap > best_overlap) then
        best_overlap = partner_overlap
        partner_idx = i
      end if
    end do
    if (cluster_count > 1) then
      do j = 1, cluster_count
        i = cluster(j)
        if (i == first_edge_idx) cycle
        manifold_overlap = manifold_overlap + abs(dot_product(eigenvectors(:,i), partner_state))**2
      end do
    end if
    deallocate(partner_state)

    used_degenerate_fallback = .false.
    ! A rotated partner may be reconstructed only inside the SAME energy
    ! eigensubspace. TR closure of an arbitrary constructed pair alone is
    ! insufficient: it must not hide a nondegenerate physical spectrum.
    if (best_overlap > GF_WIRE_PARTNER_OVERLAP_FLOOR) then
      allocate(energy_projection(state_dim), tr_image(state_dim))
      call apply_time_reversal(eigenvectors(:,first_edge_idx), tr_image, tr_phase)
      energy_projection = tr_image
      do j = 1, cluster_count
        i = cluster(j)
        energy_projection = energy_projection - &
          dot_product(eigenvectors(:,i), tr_image) * eigenvectors(:,i)
      end do
      energy_closure_residual = sqrt(sum(abs(energy_projection)**2))
      deallocate(energy_projection, tr_image)
      if (energy_closure_residual > GF_TARGET_CLOSURE_TOL) then
        write(failure, '(A,ES12.4)') 'wire TR partner outside target energy eigensubspace; residual=', &
          energy_closure_residual
        call target_failure(target, which_band, band_idx, failure, diagnostic)
        return
      end if
      allocate(tr_image(state_dim), constructed_pair(state_dim, 2))
      constructed_pair = cmplx(0.0_dp, 0.0_dp, kind=dp)
      call apply_time_reversal(eigenvectors(:,first_edge_idx), tr_image, tr_phase)
      ! Project the TR image onto the perpendicular of the leading state,
      ! then resolve the global phase so the partner is closed under TR.
      overlap_phase = dot_product(eigenvectors(:,first_edge_idx), tr_image)
      constructed_pair(:,1) = eigenvectors(:,first_edge_idx)
      constructed_pair(:,2) = tr_image - overlap_phase * constructed_pair(:,1)
      partner_overlap = sqrt(sum(abs(constructed_pair(:,2))**2))
      if (partner_overlap > tiny(1.0_dp)) then
        constructed_pair(:,2) = constructed_pair(:,2) / partner_overlap
      end if
      ! Re-phase the partner so that <psi_1|TR(psi_2)> is real-positive
      ! (Löwdin partitioning is gauge-invariant under this phase).
      call apply_time_reversal(constructed_pair(:,2), tr_image, tr_phase)
      overlap_phase = dot_product(constructed_pair(:,1), tr_image)
      if (abs(overlap_phase) > tiny(1.0_dp)) then
        overlap_phase = overlap_phase / abs(overlap_phase)
      else
        overlap_phase = cmplx(1.0_dp, 0.0_dp, kind=dp)
      end if
      constructed_pair(:,2) = conjg(overlap_phase) * constructed_pair(:,2)
      used_degenerate_fallback = .true.
      best_overlap = manifold_overlap
    end if
    deallocate(cluster)
    if (partner_idx < 0 .or. (best_overlap < GF_WIRE_PARTNER_OVERLAP_FLOOR .and. &
        .not. used_degenerate_fallback)) then
      write(failure, '(A,ES12.4)') 'no Kramers partner found for wire leading state; max TR overlap=', best_overlap
      call target_failure(target, which_band, band_idx, failure, diagnostic)
      return
    end if

    if (used_degenerate_fallback) then
      if (abs(dot_product(constructed_pair(:,1), constructed_pair(:,2))) > 1.0e-10_dp) then
        failure = 'wire Kramers pair is not orthonormal'
        if (allocated(constructed_pair)) deallocate(constructed_pair)
        if (allocated(tr_image)) deallocate(tr_image)
        call target_failure(target, which_band, band_idx, failure, diagnostic)
        return
      end if
      call pair_time_reversal_residual(constructed_pair, target%time_reversal_residual, tr_phase)
      if (target%time_reversal_residual > GF_TARGET_CLOSURE_TOL) then
        write(failure, '(A,ES12.4)') 'wire Kramers pair not closed under the fixed time-reversal map; residual=', &
          target%time_reversal_residual
        if (allocated(constructed_pair)) deallocate(constructed_pair)
        if (allocated(tr_image)) deallocate(tr_image)
        call target_failure(target, which_band, band_idx, failure, diagnostic)
        return
      end if
      call state_character(constructed_pair(:,1), cb_weight(1), vb_weight(1))
      call state_character(constructed_pair(:,2), cb_weight(2), vb_weight(2))
    else
      if (abs(dot_product(eigenvectors(:,first_edge_idx), eigenvectors(:,partner_idx))) > 1.0e-10_dp) then
        failure = 'wire Kramers pair is not orthonormal'
        call target_failure(target, which_band, band_idx, failure, diagnostic)
        return
      end if
      call pair_time_reversal_residual(eigenvectors(:,[first_edge_idx, partner_idx]), &
        target%time_reversal_residual, tr_phase)
      if (target%time_reversal_residual > GF_TARGET_CLOSURE_TOL) then
        write(failure, '(A,ES12.4)') 'wire Kramers pair not closed under the fixed time-reversal map; residual=', &
          target%time_reversal_residual
        call target_failure(target, which_band, band_idx, failure, diagnostic)
        return
      end if
      call state_character(eigenvectors(:,first_edge_idx), cb_weight(1), vb_weight(1))
      call state_character(eigenvectors(:,partner_idx), cb_weight(2), vb_weight(2))
    end if
    if (.not. strict_identity(which_band, cb_weight, vb_weight, char_tol)) then
      failure = 'wire Kramers pair does not satisfy strict CB/VB character dominance'
      if (allocated(constructed_pair)) deallocate(constructed_pair)
      if (allocated(tr_image)) deallocate(tr_image)
      call target_failure(target, which_band, band_idx, failure, diagnostic)
      return
    end if

    target%certified = .true.
    target%which_band = which_band
    target%band_idx = band_idx
    ! Retain the two actual returned columns so the complete complement
    ! excludes the whole target manifold, including after basis rotation.
    target%state_indices = [first_edge_idx, partner_idx]
    target%state_energies = energies(target%state_indices)
    target%cb_weights = cb_weight
    target%vb_weights = vb_weight
    target%cb_pair_weight = sum(cb_weight) / 2.0_dp
    target%vb_pair_weight = sum(vb_weight) / 2.0_dp
    target%pair_spread = abs(target%state_energies(2)-target%state_energies(1))
    if (which_band == GF_CB) then
      target%identity = 'CB-leading'
    else
      target%identity = 'VB-leading'
    end if
    if (used_degenerate_fallback) then
      target%pair_vectors = constructed_pair
      deallocate(constructed_pair, tr_image)
    end if
    write(target%diagnostic, '(A,I0,A,ES12.4,A,ES12.4)') 'wire: edge_idx=', first_edge_idx, &
      ' partner_overlap=', best_overlap, ' tr_residual=', target%time_reversal_residual

    diagnostic = target%diagnostic
    ok = .true.
  end subroutine select_certified_wire_gfactor_target

  subroutine compute_certified_lowdin_gfactor(target, solver_result, velocity, &
      spin_operators, confinement, result, ok, &
      diagnostic, denominator_tolerance, hermitian_tolerance, spin_norm_tolerance, covariance_tolerance, context, &
      allow_symmetry_zero_components, time_reversal_phase)
    type(gfactor_target), intent(in) :: target
    type(eigensolver_result), intent(in) :: solver_result
    type(velocity_operator), intent(inout) :: velocity(3)
    complex(kind=dp), intent(in), contiguous :: spin_operators(:,:,:)
    character(len=*), intent(in) :: confinement
    type(gfactor_result), intent(out) :: result
    logical, intent(out) :: ok
    character(len=*), intent(out) :: diagnostic
    real(kind=dp), intent(in), optional :: denominator_tolerance
    real(kind=dp), intent(in), optional :: hermitian_tolerance
    real(kind=dp), intent(in), optional :: spin_norm_tolerance
    real(kind=dp), intent(in), optional :: covariance_tolerance
    character(len=*), intent(in), optional :: context
    logical, intent(in), optional :: allow_symmetry_zero_components
    complex(kind=dp), intent(in), optional :: time_reversal_phase(:)

    real(kind=dp) :: denominator_tol, hermitian_tol, spin_tol, covariance_tol, target_energy
    integer :: n, state_dim, direction, rotation_case
    complex(kind=dp), allocatable :: target_vectors(:,:), rotated_vectors(:,:)
    complex(kind=dp) :: response(2,2,3), spin_projection(2,2,3)
    complex(kind=dp) :: rotated_response(2,2,3), rotated_spin(2,2,3)
    complex(kind=dp) :: rotation(2,2), expected_response(2,2), expected_spin(2,2)
    real(kind=dp) :: residual, spin_norm, response_norm
    logical :: valid, operator_ok, complete_ok
    logical :: allow_symmetry_zero
    character(len=512) :: detail, operator_diagnostic
    character(len=128) :: g_summary
    character(len=32) :: zero_spin_axes
    complex(kind=dp) :: tr_phase(8)

    result = gfactor_result()
    tr_phase = cmplx(kramers_phase, 0.0_dp, kind=dp)
    if (present(time_reversal_phase)) then
      if (size(time_reversal_phase) /= 8) then
        result%diagnostic = 'time-reversal phase table must have eight entries'
        diagnostic = result%diagnostic
        ok = .false.
        return
      end if
      tr_phase = time_reversal_phase
    end if
    result%which_band = target%which_band
    result%parallel_threads = omp_get_max_threads()
    result%band_idx = target%band_idx
    result%state_indices = target%state_indices
    result%state_energies = target%state_energies
    result%target_energy = sum(target%state_energies) / 2.0_dp
    result%cb_weights = target%cb_weights
    result%vb_weights = target%vb_weights
    result%cb_pair_weight = target%cb_pair_weight
    result%vb_pair_weight = target%vb_pair_weight
    result%pair_spread = target%pair_spread
    result%time_reversal_residual = target%time_reversal_residual
    result%target_identity = target%identity
    if (present(context)) result%context = context
    if (len_trim(result%context) > 0) then
      result%context = trim(result%context) // '; confinement=' // trim(confinement)
    else
      result%context = 'confinement=' // trim(confinement)
    end if
    if (index(to_upper_trim(result%context), 'KPOINT=') == 0) then
      result%context = trim(result%context) // '; kpoint=unspecified'
    end if
    if (index(to_upper_trim(result%context), 'BACKEND=') == 0) then
      result%context = trim(result%context) // '; backend=unspecified'
    end if
    call build_operator_provenance(velocity, result%operator_provenance)
    diagnostic = ''
    ok = .false.
    denominator_tol = GF_DENOMINATOR_TOL
    hermitian_tol = GF_OPERATOR_TOL
    spin_tol = GF_SPIN_NORM_TOL
    covariance_tol = GF_COVARIANCE_TOL
    if (present(denominator_tolerance)) denominator_tol = denominator_tolerance
    if (present(hermitian_tolerance)) hermitian_tol = hermitian_tolerance
    if (present(spin_norm_tolerance)) spin_tol = spin_norm_tolerance
    if (present(covariance_tolerance)) covariance_tol = covariance_tolerance
    result%solver_complete = .false.
    result%completeness_certificate = ''
    result%denominator_tolerance = denominator_tol
    result%hermitian_tolerance = hermitian_tol
    result%spin_norm_tolerance = spin_tol
    result%covariance_tolerance = covariance_tol
    zero_spin_axes = ''
    allow_symmetry_zero = .false.
    if (present(allow_symmetry_zero_components)) allow_symmetry_zero = allow_symmetry_zero_components

    if (.not. valid_tolerance(denominator_tol) .or. .not. valid_tolerance(hermitian_tol) .or. &
        .not. valid_tolerance(spin_tol) .or. .not. valid_tolerance(covariance_tol)) then
      detail = 'Lowdin certification tolerances must be finite and strictly positive'
      call result_failure(result, target, detail, diagnostic)
      return
    end if

    complete_ok = complete_complement_provenance(solver_result, detail)
    if (.not. complete_ok) then
      call result_failure(result, target, detail, diagnostic)
      return
    end if

    n = solver_result%returned_count
    state_dim = solver_result%matrix_dimension
    if (.not. target%certified) then
      detail = 'target was not certified'
      call result_failure(result, target, detail, diagnostic)
      return
    end if
    if (size(solver_result%eigenvectors, 2) /= n .or. n < 2 .or. mod(state_dim, 8) /= 0) then
      detail = 'eigenpair arrays have inconsistent state and spectrum dimensions'
      call result_failure(result, target, detail, diagnostic)
      return
    end if
    result%solver_complete = .true.
    result%completeness_certificate = complete_complement_certificate(solver_result, confinement)
    if (any(target%state_indices < 1) .or. any(target%state_indices > n) .or. &
        target%state_indices(1) == target%state_indices(2)) then
      if (.not. allocated(target%pair_vectors)) then
        detail = 'certified target indices are invalid'
        call result_failure(result, target, detail, diagnostic)
        return
      end if
    end if
    if (.not. array_is_finite(target%state_energies) .or. .not. array_is_finite(target%cb_weights) .or. &
        .not. array_is_finite(target%vb_weights) .or. &
        .not. ieee_is_finite(target%cb_pair_weight) .or. &
        .not. ieee_is_finite(target%vb_pair_weight) .or. &
        .not. ieee_is_finite(target%pair_spread) .or. &
        .not. ieee_is_finite(target%time_reversal_residual)) then
      detail = 'certified target metadata contains a non-finite value'
      call result_failure(result, target, detail, diagnostic)
      return
    end if
    if (.not. valid_tolerance(target%energy_tolerance) .or. &
        .not. valid_tolerance(target%closure_tolerance) .or. &
        .not. valid_tolerance(target%dominance_tolerance)) then
      detail = 'certified target tolerance policy is invalid'
      call result_failure(result, target, detail, diagnostic)
      return
    end if
    if (.not. allocated(target%pair_vectors)) then
      if (maxval(abs(target%state_energies - solver_result%eigenvalues(target%state_indices))) > &
          target%energy_tolerance .or. target%pair_spread > target%energy_tolerance) then
        detail = 'target energy metadata does not match the certified pair tolerance'
        call result_failure(result, target, detail, diagnostic)
        return
      end if
    end if
    if (.not. orthonormal_columns(solver_result%eigenvectors, 1.0e-10_dp)) then
      detail = 'complete spectrum eigenvectors are not orthonormal to the certification tolerance'
      call result_failure(result, target, detail, diagnostic)
      return
    end if
    call validate_target_metadata(target, solver_result%eigenvalues, solver_result%eigenvectors, valid, detail, tr_phase)
    if (.not. valid) then
      call result_failure(result, target, detail, diagnostic)
      return
    end if
    if (size(spin_operators, 1) /= state_dim .or. size(spin_operators, 2) /= state_dim .or. &
        size(spin_operators, 3) /= 3) then
      detail = 'spin-projection operators do not match the certified state dimension'
      call result_failure(result, target, detail, diagnostic)
      return
    end if
    if (.not. matrix_is_finite(spin_operators(:,:,1)) .or. &
        .not. matrix_is_finite(spin_operators(:,:,2)) .or. &
        .not. matrix_is_finite(spin_operators(:,:,3))) then
      detail = 'spin-projection operators contain a non-finite value'
      call result_failure(result, target, detail, diagnostic)
      return
    end if
    do direction = 1, 3
      if (hermitian_residual(spin_operators(:,:,direction)) > hermitian_tol) then
        detail = 'spin-projection operator is non-Hermitian on axis ' // axis_name(direction)
        call result_failure(result, target, detail, diagnostic)
        return
      end if
    end do
    result%complement_count = solver_result%matrix_dimension - 2

    allocate(target_vectors(state_dim,2), rotated_vectors(state_dim,2))
    do direction = 1, 3
      call validate_velocity_operator(velocity(direction), operator_ok, operator_diagnostic, hermitian_tol)
      if (.not. operator_ok) then
        detail = 'operator validation failed for axis ' // axis_name(direction) // ': ' // &
          trim(operator_diagnostic) // '; actual_adapter=' // trim(velocity(direction)%source_adapter) // &
          ', expected_adapter=' // trim(velocity_adapter_name(confinement, axis_name(direction)))
        call result_failure(result, target, detail, diagnostic)
        deallocate(target_vectors, rotated_vectors)
        return
      end if
      if (.not. velocity(direction)%available) then
        detail = 'operator is unavailable for axis ' // axis_name(direction)
        call result_failure(result, target, detail, diagnostic)
        deallocate(target_vectors, rotated_vectors)
        return
      end if
      if (velocity(direction)%hermitian_residual > hermitian_tol) then
        detail = 'operator Hermiticity residual exceeds threshold on axis ' // axis_name(direction)
        call result_failure(result, target, detail, diagnostic)
        deallocate(target_vectors, rotated_vectors)
        return
      end if
      if (trim(velocity(direction)%units) /= trim(VELOCITY_RAW_UNITS)) then
        detail = 'operator units are not the raw eV Angstrom contract for axis ' // axis_name(direction)
        call result_failure(result, target, detail, diagnostic)
        deallocate(target_vectors, rotated_vectors)
        return
      end if
      if (to_upper_trim(velocity(direction)%axis) /= to_upper_trim(axis_name(direction))) then
        detail = 'operator axis metadata does not match array slot: slot=' // axis_name(direction) // &
          ', metadata=' // velocity(direction)%axis
        call result_failure(result, target, detail, diagnostic)
        deallocate(target_vectors, rotated_vectors)
        return
      end if
      if (to_upper_trim(velocity(direction)%confinement) /= to_upper_trim(confinement)) then
        detail = 'operator confinement metadata does not match the requested calculation: axis=' // &
          axis_name(direction) // ', metadata=' // trim(velocity(direction)%confinement) // &
          ', requested=' // trim(confinement)
        call result_failure(result, target, detail, diagnostic)
        deallocate(target_vectors, rotated_vectors)
        return
      end if
      if (velocity(direction)%nrows /= state_dim .or. velocity(direction)%ncols /= state_dim) then
        detail = 'operator dimensions do not match the certified spectrum for axis ' // axis_name(direction)
        call result_failure(result, target, detail, diagnostic)
        deallocate(target_vectors, rotated_vectors)
        return
      end if
      if (trim(velocity(direction)%source_adapter) /= &
          trim(velocity_adapter_name(confinement, axis_name(direction)))) then
        detail = 'adapter mismatch: axis=' // axis_name(direction) // ', actual=' // &
          trim(velocity(direction)%source_adapter) // ', expected=' // &
          trim(velocity_adapter_name(confinement, axis_name(direction))) // ', units=' // &
          trim(velocity(direction)%units)
        call result_failure(result, target, detail, diagnostic)
        deallocate(target_vectors, rotated_vectors)
        return
      end if
    end do

    target_energy = sum(target%state_energies) / 2.0_dp
    if (allocated(target%pair_vectors)) then
      if (size(target%pair_vectors, 1) /= state_dim .or. size(target%pair_vectors, 2) /= 2) then
        detail = 'constructed pair_vectors have incompatible dimensions with the certified spectrum'
        call result_failure(result, target, detail, diagnostic)
        deallocate(target_vectors, rotated_vectors)
        return
      end if
      target_vectors = target%pair_vectors
    else
      target_vectors(:,1) = solver_result%eigenvectors(:,target%state_indices(1))
      target_vectors(:,2) = solver_result%eigenvectors(:,target%state_indices(2))
    end if
    call assemble_lowdin_response(target_vectors, target_energy, target%state_indices, &
      solver_result%eigenvalues, solver_result%eigenvectors, velocity, spin_operators, denominator_tol, response, &
      spin_projection, valid, detail)
    if (.not. valid) then
      call result_failure(result, target, detail, diagnostic)
      deallocate(target_vectors, rotated_vectors)
      return
    end if
    if (.not. tensor_is_finite(response) .or. .not. tensor_is_finite(spin_projection)) then
      call result_failure(result, target, 'Löwdin response or spin projection contains a non-finite value', diagnostic)
      deallocate(target_vectors, rotated_vectors)
      return
    end if

    result%response = response
    result%spin_projection = spin_projection
    do direction = 1, 3
      residual = hermitian_residual(response(:,:,direction))
      result%response_hermitian_residual(direction) = residual
      if (residual > hermitian_tol) then
        write(detail, '(A,A,A,ES12.5,A,ES12.5)') 'non-Hermitian response on axis ', &
          axis_name(direction), ': residual=', residual, ' threshold=', hermitian_tol
        call result_failure(result, target, detail, diagnostic)
        deallocate(target_vectors, rotated_vectors)
        return
      end if
      spin_norm = sum(abs(spin_projection(:,:,direction))**2)
      if (spin_norm <= spin_tol) then
        response_norm = sum(abs(response(:,:,direction))**2)
        ! A [001]-strained HH doublet can have a symmetry-forced zero
        ! transverse spin projection.  Accept it only when the orbital
        ! response is zero as well, and only when the caller opts into this
        ! physical-zero policy; unresolved/nonzero responses remain hard
        ! failures under the default contract.
        if (allow_symmetry_zero .and. target%which_band == GF_VB .and. &
            sqrt(response_norm) <= hermitian_tol) then
          if (len_trim(zero_spin_axes) == 0) then
            zero_spin_axes = axis_name(direction)
          else
            zero_spin_axes = trim(zero_spin_axes) // ',' // axis_name(direction)
          end if
          result%g_components(direction) = 0.0_dp
          cycle
        end if
        write(detail, '(A,A,A,ES12.5,A,ES12.5,A,ES12.5)') 'zero spin-projection norm on axis ', &
          axis_name(direction), ': norm=', spin_norm, ' threshold=', spin_tol, &
          ', response_norm=', response_norm
        call result_failure(result, target, detail, diagnostic)
        deallocate(target_vectors, rotated_vectors)
        return
      end if
      result%g_components(direction) = -2.0_dp * real(sum( &
        response(:,:,direction) * conjg(spin_projection(:,:,direction))), kind=dp) / spin_norm
    end do
    if (.not. array_is_finite(result%g_components)) then
      call result_failure(result, target, 'g-factor components contain a non-finite value', diagnostic)
      deallocate(target_vectors, rotated_vectors)
      return
    end if

    result%covariance_residual = 0.0_dp
    do rotation_case = 1, 3
      call set_covariance_rotation(rotation_case, rotation)
      rotated_vectors = matmul(target_vectors, rotation)
      call assemble_lowdin_response(rotated_vectors, target_energy, target%state_indices, &
        solver_result%eigenvalues, solver_result%eigenvectors, velocity, spin_operators, denominator_tol, rotated_response, &
        rotated_spin, valid, detail)
      if (.not. valid) then
        call result_failure(result, target, 'basis-rotated covariance probe failed: ' // trim(detail), diagnostic)
        deallocate(target_vectors, rotated_vectors)
        return
      end if
      if (.not. tensor_is_finite(rotated_response) .or. .not. tensor_is_finite(rotated_spin)) then
        call result_failure(result, target, 'basis-rotated response or spin projection is non-finite', diagnostic)
        deallocate(target_vectors, rotated_vectors)
        return
      end if
      do direction = 1, 3
        expected_response = matmul(conjg(transpose(rotation)), &
          matmul(response(:,:,direction), rotation))
        expected_spin = matmul(conjg(transpose(rotation)), &
          matmul(spin_projection(:,:,direction), rotation))
        result%covariance_residual = max(result%covariance_residual, &
          normalized_matrix_residual(rotated_response(:,:,direction), expected_response))
        result%covariance_residual = max(result%covariance_residual, &
          normalized_matrix_residual(rotated_spin(:,:,direction), expected_spin))
      end do
    end do
    if (.not. ieee_is_finite(result%covariance_residual)) then
      call result_failure(result, target, 'basis covariance residual is non-finite', diagnostic)
      deallocate(target_vectors, rotated_vectors)
      return
    end if
    if (result%covariance_residual > covariance_tol) then
      write(detail, '(A,ES12.5,A,ES12.5)') 'basis covariance residual=', &
        result%covariance_residual, ' threshold=', covariance_tol
      call result_failure(result, target, detail, diagnostic)
      deallocate(target_vectors, rotated_vectors)
      return
    end if

    result%certified = .true.
    result%complete_complement = .true.
    result%symmetry_zero_spin_axes = trim(zero_spin_axes)
    result%evidence_status = 'certified'
    write(g_summary, '(3(ES12.5,1X))') result%g_components
    result%diagnostic = 'certified g-factor: target=' // trim(target%identity) // ', context=' // &
      trim(result%context) // ', band_idx=' // trim(integer_text(target%band_idx)) // &
      ', state_indices=' // trim(integer_text(target%state_indices(1))) // ',' // &
      trim(integer_text(target%state_indices(2))) // ', target_energy=' // trim(real_text(result%target_energy)) // &
      ', pair_spread=' // trim(real_text(result%pair_spread)) // ', CB/VB weights=' // &
      trim(real_pair_text(result%cb_pair_weight, result%vb_pair_weight)) // &
      ', completeness=' // trim(result%completeness_certificate) // ', solver_complete=true' // &
      ', complement_count=' // trim(integer_text(result%complement_count)) // ', operators=' // &
      trim(result%operator_provenance) // ', g=' // trim(g_summary)
    if (len_trim(zero_spin_axes) > 0) result%diagnostic = trim(result%diagnostic) // &
      ', symmetry_zero_spin_axes=' // trim(zero_spin_axes)
    diagnostic = result%diagnostic
    ok = .true.

    deallocate(target_vectors, rotated_vectors)
  end subroutine compute_certified_lowdin_gfactor

  subroutine assemble_lowdin_response(target_vectors, target_energy, target_indices, energies, &
      eigenvectors, velocity, spin_operators, denominator_tol, response, spin_projection, &
      ok, diagnostic)
    complex(kind=dp), intent(in), contiguous :: target_vectors(:,:), eigenvectors(:,:)
    real(kind=dp), intent(in), contiguous :: energies(:)
    real(kind=dp), intent(in) :: target_energy
    integer, intent(in) :: target_indices(2)
    type(velocity_operator), intent(in) :: velocity(3)
    complex(kind=dp), intent(in), contiguous :: spin_operators(:,:,:)
    real(kind=dp), intent(in) :: denominator_tol
    complex(kind=dp), intent(out) :: response(2,2,3), spin_projection(2,2,3)
    logical, intent(out) :: ok
    character(len=*), intent(out) :: diagnostic

    integer :: i, j, l, direction, left_axis, right_axis, n
    real(kind=dp) :: delta
    complex(kind=dp) :: sum_value, first_product, second_product
    complex(kind=dp), allocatable :: bra(:,:,:), ket(:,:,:)
    complex(kind=dp), allocatable :: adjoint_target(:,:), forward_target(:,:)
    real(kind=dp), allocatable :: denominators(:)

    n = size(energies)
    response = cmplx(0.0_dp, 0.0_dp, kind=dp)
    spin_projection = cmplx(0.0_dp, 0.0_dp, kind=dp)
    ok = .false.
    diagnostic = ''
    if (size(target_vectors, 2) /= 2 .or. &
        size(eigenvectors, 1) /= size(target_vectors,1) .or. size(eigenvectors, 2) /= n) then
      diagnostic = 'target vectors have invalid dimensions for Löwdin assembly'
      return
    end if

    allocate(bra(2,n,3), ket(2,n,3), adjoint_target(size(target_vectors,1),2), &
      forward_target(size(target_vectors,1),2), denominators(n))

    ! The target is certified degenerate, so the Hermitian symmetrized
    ! denominator is 1/(target_energy - E_l) for every target matrix entry.
    ! Validate it once before entering the OpenMP reduction; the reduction then
    ! has no error path or shared mutable state.
    denominators = 0.0_dp
    do l = 1, n
      if (l == target_indices(1) .or. l == target_indices(2)) cycle
      delta = target_energy - energies(l)
      if (abs(delta) <= denominator_tol) then
        write(diagnostic, '(A,I0,A,ES12.5,A,ES12.5)') &
          'near-zero Löwdin denominator: intermediate=', l, ', delta=', delta, &
          ', threshold=', denominator_tol
        deallocate(bra, ket, adjoint_target, forward_target, denominators)
        return
      end if
      denominators(l) = 1.0_dp / delta
      if (abs(denominators(l)) <= denominator_tol) then
        write(diagnostic, '(A,I0,A,ES12.5,A,ES12.5)') &
          'near-zero symmetrized Löwdin denominator: intermediate=', l, ', denominator=', &
          denominators(l), ', threshold=', denominator_tol
        deallocate(bra, ket, adjoint_target, forward_target, denominators)
        return
      end if
    end do

    ! <p|V|e> = <V^H p|e>. Keep both actions, including when the
    ! Hermiticity check admits differences at the rounding tolerance.
    do direction = 1, 3
      call apply_velocity_adjoint(velocity(direction), target_vectors, adjoint_target)
      do i = 1, 2
        call velocity_operator_apply(velocity(direction), target_vectors(:,i), forward_target(:,i))
      end do
      do l = 1, n
        if (l == target_indices(1) .or. l == target_indices(2)) cycle
        do i = 1, 2
          bra(i,l,direction) = dot_product(adjoint_target(:,i), eigenvectors(:,l))
          ket(i,l,direction) = dot_product(eigenvectors(:,l), forward_target(:,i))
        end do
      end do
    end do

    do direction = 1, 3
      call cyclic_axes(direction, left_axis, right_axis)
      do i = 1, 2
        do j = 1, 2
          sum_value = cmplx(0.0_dp, 0.0_dp, kind=dp)
          !$omp parallel do private(l, first_product, second_product) &
          !$omp& reduction(+:sum_value) schedule(static)
          do l = 1, n
            if (l == target_indices(1) .or. l == target_indices(2)) cycle
            first_product = bra(i,l,left_axis) * ket(j,l,right_axis)
            second_product = bra(i,l,right_axis) * ket(j,l,left_axis)
            sum_value = sum_value + (first_product - second_product) * denominators(l)
          end do
          !$omp end parallel do
          ! The antisymmetric cross-direction response contains both Lowdin
          ! orderings; retain the conventional pair factor used by the
          ! established g-factor observable before the hbar^2/(2m0) scale.
          response(i,j,direction) = -0.5_dp * cmplx(0.0_dp, 1.0_dp, kind=dp) * &
            sum_value / hbar2O2m0
          spin_projection(i,j,direction) = matrix_element(target_vectors(:,i), &
            spin_operators(:,:,direction), target_vectors(:,j))
          response(i,j,direction) = response(i,j,direction) - &
            (g_free / 2.0_dp) * spin_projection(i,j,direction)
        end do
      end do
    end do
    ok = .true.
    deallocate(bra, ket, adjoint_target, forward_target, denominators)
  end subroutine assemble_lowdin_response

  subroutine apply_velocity_adjoint(op, targets, result)
    type(velocity_operator), intent(in) :: op
    complex(dp), intent(in), contiguous :: targets(:,:)
    complex(dp), intent(out), contiguous :: result(:,:)
    complex(dp), parameter :: one = cmplx(1._dp, 0._dp, dp), zero = cmplx(0._dp, 0._dp, dp)
    type(csr_matrix) :: adjoint
    integer :: column

    if (.not. op%validated) error stop 'Löwdin adjoint requires a validated velocity'
    result = zero
    select case(op%representation)
    case(VELOCITY_DENSE)
      do column = 1, size(targets,2)
        call zgemv('C', op%nrows, op%ncols, one, op%dense, op%nrows, &
          targets(:,column), 1, zero, result(:,column), 1)
      end do
    case(VELOCITY_CSR)
      call csr_conjugate_transpose(op%csr, adjoint)
      do column = 1, size(targets,2)
        call csr_spmv(adjoint, targets(:,column), result(:,column), one, zero)
      end do
      call csr_free(adjoint)
    case default
      error stop 'Löwdin adjoint has an unsupported representation'
    end select
  end subroutine apply_velocity_adjoint

  subroutine energy_cluster(seed, energies, energy_tol, cluster, cluster_count)
    integer, intent(in) :: seed
    real(kind=dp), intent(in), contiguous :: energies(:)
    real(kind=dp), intent(in) :: energy_tol
    integer, intent(out), contiguous :: cluster(:)
    integer, intent(out) :: cluster_count

    logical, allocatable :: included(:)
    integer :: i, j
    logical :: changed

    allocate(included(size(energies)))
    included = .false.
    included(seed) = .true.
    cluster_count = 1
    cluster(1) = seed
    changed = .true.
    do while (changed)
      changed = .false.
      do i = 1, size(energies)
        if (included(i)) cycle
        do j = 1, cluster_count
          if (abs(energies(i) - energies(cluster(j))) <= energy_tol) then
            cluster_count = cluster_count + 1
            cluster(cluster_count) = i
            included(i) = .true.
            changed = .true.
            exit
          end if
        end do
      end do
    end do
    deallocate(included)
  end subroutine energy_cluster

  subroutine pair_time_reversal_residual(pair_vectors, residual, time_reversal_phase)
    complex(kind=dp), intent(in), contiguous :: pair_vectors(:,:)
    real(kind=dp), intent(out) :: residual
    complex(kind=dp), intent(in), contiguous :: time_reversal_phase(:)

    complex(kind=dp), allocatable :: transformed(:), projection(:), error(:)
    integer :: i
    real(kind=dp) :: norm

    residual = huge(1.0_dp)
    if (size(pair_vectors, 2) /= 2) return
    allocate(transformed(size(pair_vectors,1)), projection(2), error(size(pair_vectors,1)))
    residual = 0.0_dp
    do i = 1, 2
      call apply_time_reversal(pair_vectors(:,i), transformed, time_reversal_phase)
      projection = matmul(conjg(transpose(pair_vectors)), transformed)
      error = transformed - matmul(pair_vectors, projection)
      norm = sqrt(sum(abs(transformed)**2))
      if (norm <= tiny(1.0_dp)) then
        residual = huge(1.0_dp)
      else
        residual = max(residual, sqrt(sum(abs(error)**2)) / norm)
      end if
    end do
    deallocate(transformed, projection, error)
  end subroutine pair_time_reversal_residual

  logical function strict_identity(which_band, cb_weight, vb_weight, character_tol)
    integer, intent(in) :: which_band
    real(kind=dp), intent(in) :: cb_weight(2), vb_weight(2), character_tol

    if (which_band == GF_CB) then
      strict_identity = sum(cb_weight) > sum(vb_weight) + 2.0_dp * character_tol
    else
      strict_identity = sum(vb_weight) > sum(cb_weight) + 2.0_dp * character_tol
    end if
  end function strict_identity

  subroutine cluster_character(eigenvectors, cluster, cluster_count, cb_weight, vb_weight)
    complex(kind=dp), intent(in), contiguous :: eigenvectors(:,:)
    integer, intent(in), contiguous :: cluster(:)
    integer, intent(in) :: cluster_count
    real(kind=dp), intent(out) :: cb_weight, vb_weight

    integer :: i
    real(kind=dp) :: cb_value, vb_value

    cb_weight = 0.0_dp
    vb_weight = 0.0_dp
    if (cluster_count <= 0) return
    do i = 1, cluster_count
      call state_character(eigenvectors(:,cluster(i)), cb_value, vb_value)
      cb_weight = cb_weight + cb_value
      vb_weight = vb_weight + vb_value
    end do
    cb_weight = cb_weight / real(cluster_count, kind=dp)
    vb_weight = vb_weight / real(cluster_count, kind=dp)
  end subroutine cluster_character

  logical function unresolved_blocks_target(which_band, selected_energy, unresolved_energy, &
      unresolved_cb, unresolved_vb, unresolved_count, energy_tol, character_tol)
    integer, intent(in) :: which_band, unresolved_count
    real(kind=dp), intent(in) :: selected_energy
    real(kind=dp), intent(in), contiguous :: unresolved_energy(:), unresolved_cb(:), unresolved_vb(:)
    real(kind=dp), intent(in) :: energy_tol, character_tol

    integer :: i
    logical :: target_like

    unresolved_blocks_target = .false.
    do i = 1, unresolved_count
      if (abs(unresolved_energy(i) - selected_energy) <= energy_tol) then
        unresolved_blocks_target = .true.
        return
      end if
      if (which_band == GF_CB) then
        target_like = unresolved_cb(i) >= unresolved_vb(i) - character_tol
        if (target_like .and. unresolved_energy(i) < selected_energy - energy_tol) then
          unresolved_blocks_target = .true.
          return
        end if
      else
        target_like = unresolved_vb(i) >= unresolved_cb(i) - character_tol
        if (target_like .and. unresolved_energy(i) > selected_energy + energy_tol) then
          unresolved_blocks_target = .true.
          return
        end if
      end if
    end do
  end function unresolved_blocks_target

  subroutine describe_candidates(count, first_index, second_index, candidate_energy, candidate_spread, &
      candidate_cb, candidate_vb, summary)
    integer, intent(in) :: count
    integer, intent(in), contiguous :: first_index(:), second_index(:)
    real(kind=dp), intent(in), contiguous :: candidate_energy(:), candidate_spread(:), &
      candidate_cb(:), candidate_vb(:)
    character(len=:), allocatable, intent(out) :: summary

    integer :: i
    character(len=256) :: item

    summary = 'available_pairs=' // trim(integer_text(count))
    do i = 1, count
      write(item, '(A,I0,A,I0,A,I0,A,4(ES12.5,1X))') 'candidate[', i, '] indices=', &
        first_index(i), ',', second_index(i), ' energy/spread/CB/VB=', candidate_energy(i), &
        candidate_spread(i), candidate_cb(i), candidate_vb(i)
      summary = summary // '; ' // trim(item)
    end do
    if (count == 0) summary = summary // '; no certified candidate pairs'
  end subroutine describe_candidates

  subroutine describe_unresolved_clusters(count, unresolved_energy, unresolved_cb, unresolved_vb, summary)
    integer, intent(in) :: count
    real(kind=dp), intent(in), contiguous :: unresolved_energy(:), unresolved_cb(:), unresolved_vb(:)
    character(len=:), allocatable, intent(out) :: summary

    integer :: i
    character(len=192) :: item

    summary = ''
    do i = 1, count
      write(item, '(A,I0,A,3(ES12.5,1X))') ' unresolved_cluster[', i, &
        '] energy/CB/VB=', unresolved_energy(i), unresolved_cb(i), unresolved_vb(i)
      summary = summary // ';' // trim(item)
    end do
  end subroutine describe_unresolved_clusters

  subroutine sort_candidates(count, first_index, second_index, candidate_energy, candidate_spread, &
      candidate_cb, candidate_vb, which_band)
    integer, intent(in) :: count, which_band
    integer, intent(inout), contiguous :: first_index(:), second_index(:)
    real(kind=dp), intent(inout), contiguous :: candidate_energy(:), candidate_spread(:), &
      candidate_cb(:), candidate_vb(:)

    integer :: i, j, integer_temp
    real(kind=dp) :: real_temp
    logical :: should_swap

    do i = 1, count - 1
      do j = i + 1, count
        if (which_band == GF_CB) then
          should_swap = candidate_energy(j) < candidate_energy(i)
        else
          should_swap = candidate_energy(j) > candidate_energy(i)
        end if
        if (.not. should_swap) cycle
        integer_temp = first_index(i); first_index(i) = first_index(j); first_index(j) = integer_temp
        integer_temp = second_index(i); second_index(i) = second_index(j); second_index(j) = integer_temp
        real_temp = candidate_energy(i); candidate_energy(i) = candidate_energy(j); candidate_energy(j) = real_temp
        real_temp = candidate_spread(i); candidate_spread(i) = candidate_spread(j); candidate_spread(j) = real_temp
        real_temp = candidate_cb(i); candidate_cb(i) = candidate_cb(j); candidate_cb(j) = real_temp
        real_temp = candidate_vb(i); candidate_vb(i) = candidate_vb(j); candidate_vb(j) = real_temp
      end do
    end do
  end subroutine sort_candidates

  subroutine state_character(state, cb_weight, vb_weight)
    complex(kind=dp), intent(in), contiguous :: state(:)
    real(kind=dp), intent(out) :: cb_weight, vb_weight

    integer :: ngrid, band
    real(kind=dp) :: norm

    ngrid = size(state) / 8
    norm = sum(abs(state)**2)
    cb_weight = 0.0_dp
    vb_weight = 0.0_dp
    do band = 1, 6
      vb_weight = vb_weight + sum(abs(state((band-1)*ngrid+1:band*ngrid))**2)
    end do
    cb_weight = sum(abs(state(6*ngrid+1:8*ngrid))**2)
    if (norm > tiny(1.0_dp)) then
      cb_weight = cb_weight / norm
      vb_weight = vb_weight / norm
    end if
  end subroutine state_character

  subroutine validate_target_metadata(target, energies, eigenvectors, ok, diagnostic, time_reversal_phase)
    type(gfactor_target), intent(in) :: target
    real(kind=dp), intent(in), contiguous :: energies(:)
    complex(kind=dp), intent(in), contiguous :: eigenvectors(:,:)
    logical, intent(out) :: ok
    character(len=*), intent(out) :: diagnostic
    complex(kind=dp), intent(in), contiguous :: time_reversal_phase(:)

    real(kind=dp) :: cb_weight(2), vb_weight(2), closure_residual, overlap
    integer :: i
    type(gfactor_target) :: canonical_target
    character(len=512) :: selection_diagnostic
    logical :: selection_ok

    ok = .false.
    diagnostic = ''
    if (target%which_band /= GF_CB .and. target%which_band /= GF_VB) then
      diagnostic = 'certified target has an invalid which_band value'
      return
    end if
    if (target%band_idx < 1) then
      diagnostic = 'certified target has an invalid one-based band_idx'
      return
    end if
    if (any(target%state_indices < 1) .or. any(target%state_indices > size(energies)) .or. &
        target%state_indices(1) == target%state_indices(2)) then
      if (.not. allocated(target%pair_vectors)) then
        diagnostic = 'certified target has invalid or duplicate state indices'
        return
      end if
    end if
    if (allocated(target%pair_vectors)) then
      ! Wire degenerate-manifold fallback: state_indices is a sentinel and
      ! the consumer reads the constructed pair.  Validate the constructed
      ! pair directly instead of using the strict shared selector.
      if (size(target%pair_vectors, 1) /= size(eigenvectors, 1) .or. &
          size(target%pair_vectors, 2) /= 2) then
        diagnostic = 'certified target pair_vectors have incompatible dimensions'
        return
      end if
      do i = 1, 2
        call state_character(target%pair_vectors(:,i), cb_weight(i), vb_weight(i))
      end do
      if (.not. strict_identity(target%which_band, cb_weight, vb_weight, target%dominance_tolerance)) then
        diagnostic = 'certified target constructed pair violates strict CB/VB character dominance'
        return
      end if
      overlap = abs(dot_product(target%pair_vectors(:,1), target%pair_vectors(:,2)))
      if (overlap > 1.0e-10_dp) then
        diagnostic = 'certified target constructed pair is not orthonormal'
        return
      end if
      call pair_time_reversal_residual(target%pair_vectors, closure_residual, time_reversal_phase)
      if (closure_residual > target%closure_tolerance) then
        diagnostic = 'certified target constructed pair is not closed under the fixed time-reversal map'
        return
      end if
      ok = .true.
      return
    end if
    call select_certified_gfactor_target(energies, eigenvectors, target%which_band, target%band_idx, &
      canonical_target, selection_ok, selection_diagnostic, &
      pair_energy_tolerance=target%energy_tolerance, closure_tolerance=target%closure_tolerance, &
      dominance_tolerance=target%dominance_tolerance, time_reversal_phase=time_reversal_phase)
    if (.not. selection_ok) then
      diagnostic = 'certified target ordinal cannot be reconstructed: ' // trim(selection_diagnostic)
      return
    end if
    if (any(canonical_target%state_indices /= target%state_indices)) then
      diagnostic = 'certified target state indices do not match the requested physical ordinal'
      return
    end if
    if (maxval(abs(canonical_target%state_energies - target%state_energies)) > &
        target%energy_tolerance .or. abs(canonical_target%pair_spread - target%pair_spread) > &
        target%energy_tolerance) then
      diagnostic = 'certified target energy or pair-spread metadata is inconsistent'
      return
    end if
    if (maxval(abs(canonical_target%cb_weights - target%cb_weights)) > target%dominance_tolerance .or. &
        maxval(abs(canonical_target%vb_weights - target%vb_weights)) > target%dominance_tolerance .or. &
        abs(canonical_target%cb_pair_weight - target%cb_pair_weight) > target%dominance_tolerance .or. &
        abs(canonical_target%vb_pair_weight - target%vb_pair_weight) > target%dominance_tolerance) then
      diagnostic = 'certified target CB/VB weight metadata is inconsistent'
      return
    end if
    if (abs(canonical_target%time_reversal_residual - target%time_reversal_residual) > &
        target%closure_tolerance .or. trim(canonical_target%identity) /= trim(target%identity)) then
      diagnostic = 'certified target Kramers or identity metadata is inconsistent'
      return
    end if
    do i = 1, 2
      call state_character(eigenvectors(:,target%state_indices(i)), cb_weight(i), vb_weight(i))
    end do
    if (.not. strict_identity(target%which_band, cb_weight, vb_weight, target%dominance_tolerance)) then
      diagnostic = 'certified target no longer satisfies strict CB/VB character dominance'
      return
    end if
    overlap = abs(dot_product(eigenvectors(:,target%state_indices(1)), &
      eigenvectors(:,target%state_indices(2))))
    if (overlap > 1.0e-10_dp) then
      diagnostic = 'certified target vectors are not an orthonormal pair'
      return
    end if
    call pair_time_reversal_residual(eigenvectors(:,target%state_indices), closure_residual, time_reversal_phase)
    if (closure_residual > target%closure_tolerance) then
      diagnostic = 'certified target is not closed under the fixed time-reversal map'
      return
    end if
    ok = .true.
  end subroutine validate_target_metadata

  real(kind=dp) function state_cb_weight(state)
    complex(kind=dp), intent(in), contiguous :: state(:)
    real(kind=dp) :: vb_weight
    call state_character(state, state_cb_weight, vb_weight)
  end function state_cb_weight

  real(kind=dp) function state_vb_weight(state)
    complex(kind=dp), intent(in), contiguous :: state(:)
    real(kind=dp) :: cb_weight
    call state_character(state, cb_weight, state_vb_weight)
  end function state_vb_weight

  ! ----------------------------------------------------------------------
  ! G-factor-only complement gate.  Generic ENERGY consumers may accept a
  ! partial, exact-count window; Lowdin partitioning may not.  Keep this
  ! predicate here so the stricter full-complement contract cannot leak into
  ! the shared eigensolver policy.
  ! ----------------------------------------------------------------------
  logical function complete_complement_provenance(solver_result, diagnostic)
    type(eigensolver_result), intent(in) :: solver_result
    character(len=*), intent(out) :: diagnostic

    integer :: i, dimension

    complete_complement_provenance = .false.
    diagnostic = ''
    dimension = solver_result%matrix_dimension
    if (dimension <= 0) then
      diagnostic = 'complete complement gate failed: matrix dimension is missing or non-positive'
      return
    end if
    if (solver_result%nev_found /= dimension .or. solver_result%returned_count /= dimension) then
      write(diagnostic, '(A,I0,A,I0,A,I0)') 'complete complement gate failed: returned count=', &
        solver_result%returned_count, ', nev_found=', solver_result%nev_found, &
        ', matrix dimension=', dimension
      return
    end if
    if (.not. allocated(solver_result%eigenvalues) .or. &
        .not. allocated(solver_result%eigenvectors) .or. &
        .not. allocated(solver_result%global_indices)) then
      diagnostic = 'complete complement gate failed: eigenpair or global-index storage is missing'
      return
    end if
    if (size(solver_result%eigenvalues) /= dimension .or. &
        size(solver_result%eigenvectors, 1) /= dimension .or. &
        size(solver_result%eigenvectors, 2) /= dimension .or. &
        size(solver_result%global_indices) /= dimension) then
      write(diagnostic, '(A,I0)') 'complete complement gate failed: eigenpair storage is not ', dimension
      diagnostic = trim(diagnostic) // ' x ' // trim(integer_text(dimension)) // &
        ' and global-index storage does not match the matrix dimension'
      return
    end if
    if (.not. all(ieee_is_finite(solver_result%eigenvalues)) .or. &
        .not. matrix_is_finite(solver_result%eigenvectors)) then
      diagnostic = 'complete complement gate failed: eigenvalues or eigenvectors contain a non-finite value'
      return
    end if
    if (solver_result%returned_il /= 1 .or. solver_result%returned_iu /= dimension) then
      write(diagnostic, '(A,I0,A,I0,A,I0,A)') 'complete complement gate failed: returned global range=[', &
        solver_result%returned_il, ',', solver_result%returned_iu, &
        '] does not cover [1,', dimension, ']'
      return
    end if
    do i = 1, dimension
      if (solver_result%global_indices(i) /= i) then
        write(diagnostic, '(A,I0,A,I0)') 'complete complement gate failed: global-index coverage expected ', &
          i, ' at returned position ', i
        return
      end if
    end do
    if (.not. solver_result%converged) then
      diagnostic = 'complete complement gate failed: converged=false; status_quality=' // &
        trim(integer_text(solver_result%status_quality))
      return
    end if
    if (.not. solver_result%selection_complete) then
      diagnostic = 'complete complement gate failed: selection_complete=false; status_quality=' // &
        trim(integer_text(solver_result%status_quality))
      return
    end if
    if (.not. solver_result%numerically_certified) then
      diagnostic = 'complete complement gate failed: numerically_certified=false; status_quality=' // &
        trim(integer_text(solver_result%status_quality))
      return
    end if
    if (solver_result%status_quality /= EIGEN_STATUS_CONVERGED) then
      diagnostic = 'complete complement gate failed: status_quality=' // &
        trim(integer_text(solver_result%status_quality)) // '; expected=' // &
        trim(integer_text(EIGEN_STATUS_CONVERGED))
      return
    end if
    if (.not. ieee_is_finite(solver_result%max_scaled_residual) .or. &
        solver_result%max_scaled_residual > EIGEN_RESIDUAL_TOL) then
      write(diagnostic, '(A,ES12.5,A,ES12.5)') 'complete complement gate failed: residual metric=', &
        solver_result%max_scaled_residual, ', threshold=', EIGEN_RESIDUAL_TOL
      return
    end if
    if (.not. ieee_is_finite(solver_result%max_normalization_error) .or. &
        solver_result%max_normalization_error > EIGEN_NUMERICAL_TOL) then
      write(diagnostic, '(A,ES12.5,A,ES12.5)') 'complete complement gate failed: normalization metric=', &
        solver_result%max_normalization_error, ', threshold=', EIGEN_NUMERICAL_TOL
      return
    end if
    if (.not. ieee_is_finite(solver_result%max_orthogonality_error) .or. &
        solver_result%max_orthogonality_error > EIGEN_NUMERICAL_TOL) then
      write(diagnostic, '(A,ES12.5,A,ES12.5)') 'complete complement gate failed: orthogonality metric=', &
        solver_result%max_orthogonality_error, ', threshold=', EIGEN_NUMERICAL_TOL
      return
    end if

    select case (solver_result%requested_mode)
    case (EIGEN_MODE_FULL)
      if (solver_result%provenance /= EIGEN_PROVENANCE_FULL .or. &
          solver_result%requested_il /= 1 .or. solver_result%requested_iu /= dimension .or. &
          solver_result%requested_count /= dimension) then
        diagnostic = 'complete complement gate failed: FULL requested coverage is contradictory'
        return
      end if
    case (EIGEN_MODE_INDEX)
      if (solver_result%provenance /= EIGEN_PROVENANCE_INDEX .or. &
          solver_result%requested_il /= 1 .or. solver_result%requested_iu /= dimension .or. &
          solver_result%requested_count /= dimension) then
        diagnostic = 'complete complement gate failed: INDEX requested coverage is contradictory'
        return
      end if
    case (EIGEN_MODE_ENERGY)
      if (solver_result%provenance /= EIGEN_PROVENANCE_ENERGY .or. &
          solver_result%requested_count /= dimension) then
        diagnostic = 'complete complement gate failed: ENERGY requested count or provenance is contradictory'
        return
      end if
      if (.not. ieee_is_finite(solver_result%requested_emin) .or. &
          .not. ieee_is_finite(solver_result%requested_emax) .or. &
          solver_result%requested_emin >= solver_result%requested_emax) then
        diagnostic = 'complete complement gate failed: ENERGY requested window is missing or unordered'
        return
      end if
      do i = 1, dimension
        if (solver_result%eigenvalues(i) < solver_result%requested_emin .or. &
            solver_result%eigenvalues(i) > solver_result%requested_emax) then
          write(diagnostic, '(A,I0,A,ES12.5,A,ES12.5,A,ES12.5,A)') &
            'complete complement gate failed: ENERGY eigenvalue ', i, '=', solver_result%eigenvalues(i), &
            ' lies outside inclusive window [', solver_result%requested_emin, ',', &
            solver_result%requested_emax, ']'
          return
        end if
      end do
    case default
      diagnostic = 'complete complement gate failed: requested selection mode is missing or invalid'
      return
    end select

    complete_complement_provenance = .true.
  end function complete_complement_provenance

  character(len=8) function provenance_mode_label(mode)
    integer, intent(in) :: mode

    select case (mode)
    case (EIGEN_MODE_FULL)
      provenance_mode_label = 'FULL'
    case (EIGEN_MODE_INDEX)
      provenance_mode_label = 'INDEX'
    case (EIGEN_MODE_ENERGY)
      provenance_mode_label = 'ENERGY'
    case default
      provenance_mode_label = 'UNKNOWN'
    end select
  end function provenance_mode_label

  character(len=160) function complete_complement_certificate(solver_result, confinement)
    type(eigensolver_result), intent(in) :: solver_result
    character(len=*), intent(in) :: confinement

    write(complete_complement_certificate, '(A,A,A,A,A,I0,A,A)') 'full-spectrum; mode=', &
      trim(provenance_mode_label(solver_result%requested_mode)), '; backend=', &
      trim(solver_result%backend_name), '; matrix_dimension=', solver_result%matrix_dimension, &
      '; confinement=', trim(confinement)
  end function complete_complement_certificate

  complex(kind=dp) function matrix_element(left, operator, right)
    complex(kind=dp), intent(in), contiguous :: left(:), operator(:,:), right(:)
    matrix_element = dot_product(left, matmul(operator, right))
  end function matrix_element

  subroutine cyclic_axes(direction, left_axis, right_axis)
    integer, intent(in) :: direction
    integer, intent(out) :: left_axis, right_axis

    select case (direction)
    case (1)
      left_axis = 2; right_axis = 3
    case (2)
      left_axis = 3; right_axis = 1
    case (3)
      left_axis = 1; right_axis = 2
    case default
      error stop 'cyclic_axes: direction must be one of 1, 2, or 3'
    end select
  end subroutine cyclic_axes

  subroutine set_covariance_rotation(rotation_case, rotation)
    integer, intent(in) :: rotation_case
    complex(kind=dp), intent(out) :: rotation(2,2)
    real(kind=dp) :: half

    half = sqrt(0.5_dp)
    select case (rotation_case)
    case (1)
      rotation = reshape([cmplx(half, 0.0_dp, kind=dp), cmplx(half, 0.0_dp, kind=dp), &
        cmplx(half, 0.0_dp, kind=dp), cmplx(-half, 0.0_dp, kind=dp)], [2,2])
    case (2)
      rotation = reshape([cmplx(half, 0.0_dp, kind=dp), cmplx(0.0_dp, half, kind=dp), &
        cmplx(0.0_dp, half, kind=dp), cmplx(half, 0.0_dp, kind=dp)], [2,2])
    case (3)
      rotation = reshape([cmplx(1.0_dp, 0.0_dp, kind=dp), cmplx(0.0_dp, 0.0_dp, kind=dp), &
        cmplx(0.0_dp, 0.0_dp, kind=dp), cmplx(0.0_dp, 1.0_dp, kind=dp)], [2,2])
    case default
      error stop 'set_covariance_rotation: invalid rotation case'
    end select
  end subroutine set_covariance_rotation

  character(len=1) function axis_name(direction)
    integer, intent(in) :: direction
    select case (direction)
    case (1); axis_name = 'x'
    case (2); axis_name = 'y'
    case (3); axis_name = 'z'
    case default; axis_name = '?'
    end select
  end function axis_name

  subroutine build_operator_provenance(velocity, provenance)
    type(velocity_operator), intent(in) :: velocity(3)
    character(len=*), intent(out) :: provenance

    integer :: direction
    character(len=96) :: operator_detail

    provenance = ''
    do direction = 1, 3
      if (direction > 1) provenance = trim(provenance) // '; '
      write(operator_detail, '(A,I0,A,I0,A,ES10.3)') ',dim=', velocity(direction)%nrows, 'x', &
        velocity(direction)%ncols, ',res=', velocity(direction)%hermitian_residual
      provenance = trim(provenance) // axis_name(direction) // ':conf=' // &
        trim(velocity(direction)%confinement) // ',adapter=' // trim(velocity(direction)%source_adapter) // &
        ',units=' // trim(velocity(direction)%units) // ',format=' // &
        trim(operator_representation_name(velocity(direction))) // trim(operator_detail)
    end do
  end subroutine build_operator_provenance

  character(len=8) function operator_representation_name(operator)
    type(velocity_operator), intent(in) :: operator

    select case (operator%representation)
    case (VELOCITY_DENSE)
      operator_representation_name = 'dense'
    case (VELOCITY_CSR)
      operator_representation_name = 'CSR'
    case default
      operator_representation_name = 'invalid'
    end select
  end function operator_representation_name

  real(kind=dp) function hermitian_residual(matrix)
    complex(kind=dp), intent(in), contiguous :: matrix(:,:)
    real(kind=dp) :: scale
    integer :: i, j

    scale = max(1.0_dp, maxval(abs(matrix)))
    hermitian_residual = 0.0_dp
    do j = 1, size(matrix,2)
      do i = 1, size(matrix,1)
        hermitian_residual = max(hermitian_residual, &
          abs(matrix(i,j) - conjg(matrix(j,i))) / scale)
      end do
    end do
  end function hermitian_residual

  real(kind=dp) function normalized_matrix_residual(lhs, rhs)
    complex(kind=dp), intent(in), contiguous :: lhs(:,:), rhs(:,:)
    real(kind=dp) :: scale

    scale = max(1.0_dp, maxval(abs(lhs)), maxval(abs(rhs)))
    normalized_matrix_residual = maxval(abs(lhs-rhs)) / scale
  end function normalized_matrix_residual

  logical function normalized_columns(matrix, tolerance_value)
    complex(kind=dp), intent(in), contiguous :: matrix(:,:)
    real(kind=dp), intent(in) :: tolerance_value
    integer :: column
    real(kind=dp) :: norm

    normalized_columns = .true.
    do column = 1, size(matrix,2)
      norm = sum(abs(matrix(:,column))**2)
      if (abs(norm - 1.0_dp) > tolerance_value) then
        normalized_columns = .false.
        return
      end if
    end do
  end function normalized_columns

  logical function orthonormal_columns(matrix, tolerance_value)
    complex(kind=dp), intent(in), contiguous :: matrix(:,:)
    real(kind=dp), intent(in) :: tolerance_value
    complex(kind=dp) :: overlap
    integer :: i, j

    orthonormal_columns = .true.
    do i = 1, size(matrix,2)
      do j = 1, size(matrix,2)
        overlap = dot_product(matrix(:,i), matrix(:,j))
        if (i == j) then
          if (abs(overlap - cmplx(1.0_dp, 0.0_dp, kind=dp)) > tolerance_value) then
            orthonormal_columns = .false.
            return
          end if
        elseif (abs(overlap) > tolerance_value) then
          orthonormal_columns = .false.
          return
        end if
      end do
    end do
  end function orthonormal_columns

  logical function array_is_finite(values)
    real(kind=dp), intent(in), contiguous :: values(:)
    array_is_finite = all(ieee_is_finite(values))
  end function array_is_finite

  logical function valid_tolerance(value)
    real(kind=dp), intent(in) :: value
    valid_tolerance = ieee_is_finite(value) .and. value > 0.0_dp
  end function valid_tolerance

  character(len=32) function integer_text(value)
    integer, intent(in) :: value
    write(integer_text, '(I0)') value
  end function integer_text

  character(len=32) function real_text(value)
    real(kind=dp), intent(in) :: value
    write(real_text, '(ES12.5)') value
  end function real_text

  character(len=64) function real_pair_text(first, second)
    real(kind=dp), intent(in) :: first, second
    write(real_pair_text, '(ES12.5,1X,ES12.5)') first, second
  end function real_pair_text

  logical function matrix_is_finite(values)
    complex(kind=dp), intent(in), contiguous :: values(:,:)
    matrix_is_finite = all(ieee_is_finite(real(values, kind=dp))) .and. &
      all(ieee_is_finite(aimag(values)))
  end function matrix_is_finite

  logical function tensor_is_finite(values)
    complex(kind=dp), intent(in), contiguous :: values(:,:,:)
    tensor_is_finite = all(ieee_is_finite(real(values, kind=dp))) .and. &
      all(ieee_is_finite(aimag(values)))
  end function tensor_is_finite

  subroutine target_failure(target, which_band, band_idx, detail, diagnostic)
    type(gfactor_target), intent(inout) :: target
    integer, intent(in) :: which_band, band_idx
    character(len=*), intent(in) :: detail
    character(len=*), intent(out) :: diagnostic
    character(len=128) :: threshold_summary

    target%certified = .false.
    target%which_band = which_band
    target%band_idx = band_idx
    write(threshold_summary, '(3(ES12.5,1X))') [target%energy_tolerance, &
      target%closure_tolerance, target%dominance_tolerance]
    target%diagnostic = 'target certification failed: context=' // trim(target%context) // &
      ', which_band=' // trim(integer_text(which_band)) // ', band_idx=' // trim(integer_text(band_idx)) // &
      ', gate=' // trim(detail) // ', thresholds=' // trim(threshold_summary)
    diagnostic = target%diagnostic
  end subroutine target_failure

  subroutine result_failure(result, target, detail, diagnostic)
    type(gfactor_result), intent(inout) :: result
    type(gfactor_target), intent(in) :: target
    character(len=*), intent(in) :: detail
    character(len=*), intent(out) :: diagnostic
    character(len=512) :: target_summary, certification_summary
    character(len=8) :: complete_flag
    logical :: solver_complete_before
    character(len=160) :: certificate_before

    solver_complete_before = result%solver_complete
    certificate_before = result%completeness_certificate
    result%certified = .false.
    result%complete_complement = .false.
    result%solver_complete = .false.
    result%complement_count = 0
    result%completeness_certificate = ''
    result%evidence_status = 'expected-rejection'
    result%diagnostic = 'g-factor certification failed: target=' // trim(target%identity) // &
      ', context=' // trim(result%context) // ', band_idx=' // trim(integer_text(target%band_idx)) // &
      ', complement=' // trim(integer_text(result%complement_count)) // ', gate=' // trim(detail) // &
      ', operators and units must satisfy the raw contract'
    write(target_summary, '(A,I0,A,I0,A,2(ES12.5,1X),A,ES12.5,A,2(ES12.5,1X),A,2(ES12.5,1X),A,ES12.5)') &
      'target_indices=', target%state_indices(1), ',', target%state_indices(2), &
      '; target_energies=', target%state_energies, ', pair_spread=', target%pair_spread, &
      ', cb_weights=', target%cb_weights, ', vb_weights=', target%vb_weights, &
      ', tr_residual=', target%time_reversal_residual
    if (solver_complete_before) then
      complete_flag = 'true'
    else
      complete_flag = 'false'
    end if
    write(certification_summary, '(A,A,A,A,A,4(ES12.5,1X))') &
      'solver_complete=', trim(complete_flag), '; certificate=', trim(certificate_before), &
      '; tolerances=', result%denominator_tolerance, result%hermitian_tolerance, &
      result%spin_norm_tolerance, result%covariance_tolerance
    result%diagnostic = trim(result%diagnostic) // '; ' // trim(target_summary) // &
      '; ' // trim(certification_summary) // '; provenance=' // trim(result%operator_provenance)
    diagnostic = result%diagnostic
  end subroutine result_failure

end module gfactor_certification
