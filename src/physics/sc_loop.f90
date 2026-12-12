module sc_loop
  ! Self-consistent Schrodinger-Poisson loop with DIIS acceleration.
  !
  ! The loop iterates:
  !   1. Build Hamiltonian with current profile (includes SC potential)
  !   2. Solve eigenproblem at each k_par
  !   3. Compute charge density from occupied states
  !   4. Solve Poisson equation for new potential
  !   5. Mix potential (linear + optional DIIS)
  !   6. Check convergence |Delta Phi|_inf < tolerance
  !   7. Update profile and repeat

  use definitions, only: IU, dp, doping_spec, e, grid_ngrid, &
    hbar2O2m0, mu_B, paramStruct, pi_dp, sc_config, simulation_config, &
    spatial_grid, tolerance, wavevector
  use hamiltonianConstructor
  use hamiltonian_wire, only: wire_coo_cache, wire_workspace, ZB8bandGeneralized
  use charge_density
  use poisson
  use eigensolver, only: eigensolver_config, eigensolver_result, &
    & eigensolver_base, make_eigensolver, eigensolver_result_free, &
    & EIGEN_MODE_INDEX, select_certified_dense_eigenpairs, &
    & EIGEN_MODE_ENERGY, EIGEN_PROVENANCE_ENERGY, EIGEN_STATUS_CONVERGED
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use sparse_matrices, only: csr_matrix, csr_clone_structure, csr_free
  use linalg, only: dgesv
  use utils, only: build_simpson_grid
  use omp_lib, only: omp_get_max_threads
  implicit none

  private
  public :: self_consistent_loop
  public :: linear_mix
  public :: diis_extrapolate
  public :: find_fermi_level
  public :: build_epsilon
  public :: build_doping_charge
  public :: build_epsilon_2d
  public :: build_doping_charge_2d
  public :: apply_potential_to_profile
  public :: apply_potential_to_profile_2d
  public :: self_consistent_loop_wire
  public :: find_fermi_level_wire
  public :: map_layer_to_grid
  public :: select_sc_wire_candidates

  ! The SC wire consumer deliberately stores a fixed, charge-density-ready
  ! twelve-state manifold.  Candidate cardinality is variable only in the
  ! local ENERGY solve below; these constants are not generic solver policy.
  integer, parameter, public :: SC_WIRE_SELECTED_CB = 4
  integer, parameter, public :: SC_WIRE_SELECTED_VB = 8
  integer, parameter, public :: SC_WIRE_SELECTED_STATES = &
    SC_WIRE_SELECTED_CB + SC_WIRE_SELECTED_VB
  real(kind=dp), parameter, public :: SC_WIRE_CANDIDATE_EMIN = -1.75_dp
  real(kind=dp), parameter, public :: SC_WIRE_CANDIDATE_EMAX = 5.5_dp
  real(kind=dp), parameter, public :: SC_WIRE_KPAR_MAX = 0.2_dp
  real(kind=dp), parameter, public :: SC_WIRE_POTENTIAL_MIN = -0.5_dp
  real(kind=dp), parameter, public :: SC_WIRE_POTENTIAL_MAX = 0.5_dp
  real(kind=dp), parameter :: SC_WIRE_WEIGHT_MIN = 0.5_dp
  real(kind=dp), parameter :: SC_WIRE_SEPARATION_MIN = 0.1_dp
  real(kind=dp), parameter :: SC_WIRE_DEGENERACY_TOL = 1.0e-8_dp
  integer, parameter :: SC_WIRE_MIN_CAPACITY = 32

  ! Unit conversion constants
  real(kind=dp), parameter :: ANGSTROM_TO_NM = 0.1_dp    ! 1 Angstrom = 0.1 nm
  real(kind=dp), parameter :: CM3_TO_PER_NM3 = 1.0e-21_dp  ! 1 cm^-3 -> 1/nm^3 (1 cm^3 = 10^21 nm^3)

  ! Fermi bisection parameters
  integer, parameter :: MAX_FERMI_BISECT = 60
  real(kind=dp), parameter :: FERMI_TOL = 1.0e-8_dp
  real(kind=dp), parameter :: FERMI_BOUND_PAD = 2.0_dp  ! eV padding for bisection bounds

contains

  ! ------------------------------------------------------------------
  ! Main self-consistent loop for QW simulations
  ! ------------------------------------------------------------------
  subroutine self_consistent_loop(profile, cfg, kpterms, HT, eig, eigv, &
      & smallk, N, il, iuu, n_electron_out, n_hole_out, fermi_level_out, &
      & converged_out, iterations_out, delta_phi_out, phi_out)

    real(kind=dp), allocatable, intent(inout) :: profile(:,:)
    type(simulation_config), intent(in) :: cfg
    real(kind=dp), intent(in) :: kpterms(:,:,:)
    complex(kind=dp), allocatable, intent(inout) :: HT(:,:)
    real(kind=dp), allocatable, intent(inout) :: eig(:,:)
    complex(kind=dp), allocatable, intent(inout) :: eigv(:,:,:)
    type(wavevector), allocatable, intent(in) :: smallk(:)
    integer, intent(in) :: N, il, iuu
    real(kind=dp), allocatable, intent(out), optional :: n_electron_out(:)
    real(kind=dp), allocatable, intent(out), optional :: n_hole_out(:)
    real(kind=dp), intent(out), optional :: fermi_level_out
    logical, intent(out), optional :: converged_out
    integer, intent(out), optional :: iterations_out
    real(kind=dp), intent(out), optional :: delta_phi_out
    real(kind=dp), allocatable, intent(out), optional :: phi_out(:)

    ! SC loop variables
    integer :: iter, niter, info
    integer :: num_subbands, nk_actual
    real(kind=dp) :: delta_phi, fermi_level

    ! Potential arrays
    real(kind=dp), allocatable :: phi_old(:), phi_new(:), phi_poisson(:)
    real(kind=dp), allocatable :: rho(:), epsilon(:)
    real(kind=dp), allocatable :: n_electron(:), n_hole(:)

    ! k_par grid
    real(kind=dp), allocatable :: kpar_grid(:), simpson_w(:)

    ! Eigensolver workspace
    real(kind=dp), allocatable :: eig_kpar(:,:)
    complex(kind=dp), allocatable :: eigv_kpar(:,:,:)
    integer :: k_idx
    type(eigensolver_config) :: sc_cfg
    class(eigensolver_base), allocatable :: sc_solver
    type(eigensolver_result) :: sc_result
    real(kind=dp), allocatable :: certified_values(:)
    complex(kind=dp), allocatable :: certified_vectors(:,:)
    character(len=512) :: certification_diagnostic
    character(len=128) :: point_context
    logical :: certification_ok

    ! DIIS history
    real(kind=dp), allocatable :: phi_history(:,:), res_history(:,:)

    ! Profile backup
    real(kind=dp), allocatable :: profile_base(:,:)

    ! Doping charge
    real(kind=dp), allocatable :: rho_doping(:)

    ! Pre-allocated work arrays for Fermi bisection
    real(kind=dp), allocatable :: fermi_ne(:), fermi_nh(:)

    ! BC type as integer
    integer :: bc_type_int

    ! Local variables
    real(kind=dp) :: dz_val, kpar_max_val
    integer :: iz, nz
    logical :: sc_converged
    type(wavevector) :: wv

    nz = cfg%grid%npoints()
    dz_val = cfg%dz
    num_subbands = iuu - il + 1
    niter = cfg%sc%max_iterations

    ! Auto-determine kpar_max if not set
    kpar_max_val = cfg%sc%kpar_max
    if (kpar_max_val < tolerance) then
      kpar_max_val = cfg%wave_vector%max
      if (kpar_max_val < tolerance) kpar_max_val = 0.5_dp
    end if

    call build_simpson_grid(cfg%sc%num_kpar, kpar_max_val, kpar_grid, simpson_w)
    nk_actual = size(kpar_grid)
    deallocate(simpson_w)

    ! Allocate working arrays
    allocate(phi_old(nz), phi_new(nz), phi_poisson(nz))
    allocate(rho(nz), epsilon(nz))
    allocate(n_electron(nz), n_hole(nz))
    allocate(profile_base(nz, 3))
    allocate(rho_doping(nz))
    allocate(phi_history(nz, cfg%sc%diis_history))
    allocate(res_history(nz, cfg%sc%diis_history))
    allocate(fermi_ne(nz), fermi_nh(nz))

    phi_history = 0.0_dp
    res_history = 0.0_dp

    ! Save initial profile as base
    profile_base = profile

    ! Build dielectric and doping arrays
    call build_epsilon(epsilon, cfg, nz)
    call build_doping_charge(rho_doping, cfg, nz)

    ! Convert BC string to integer constant once
    bc_type_int = bc_from_string(cfg%sc%bc_type)

    ! Initialize potential
    phi_old = 0.0_dp
    phi_new = 0.0_dp
    sc_converged = .false.

    ! Fermi level
    if (cfg%sc%fermi_mode == 1) then
      fermi_level = cfg%sc%fermi_level
    else
      fermi_level = 0.0_dp
    end if

    ! Eigensolver setup
    allocate(eig_kpar(num_subbands, nk_actual))
    allocate(eigv_kpar(N, num_subbands, nk_actual))

    eig_kpar = 0.0_dp
    eigv_kpar = cmplx(0.0_dp, 0.0_dp, kind=dp)

    ! Eigensolver: DENSE + INDEX
    sc_cfg%method = 'DENSE'
    sc_cfg%mode = EIGEN_MODE_INDEX
    sc_cfg%il = il
    sc_cfg%iu = iuu
    sc_cfg%nev = num_subbands
    sc_solver = make_eigensolver(sc_cfg)

    ! --- Main SC loop ---
    print *, '=== Self-Consistent Loop Start ==='
    print *, '  max_iterations:', niter
    print *, '  tolerance:', cfg%sc%tolerance
    print *, '  mixing_alpha:', cfg%sc%mixing_alpha
    print *, '  diis_history:', cfg%sc%diis_history
    print *, '  num_kpar:', nk_actual
    print *, '  kpar_max:', kpar_max_val
    print *, '  bc_type:', trim(cfg%sc%bc_type)
    print *, '  temperature:', cfg%sc%temperature
    print *, ''

    do iter = 1, niter

      ! Step 1: Apply current potential to profile
      call apply_potential_to_profile(profile, profile_base, phi_old, nz)

      ! Step 2: Solve eigenproblem at each k_par
      do k_idx = 1, nk_actual
        wv%kx = kpar_grid(k_idx)
        wv%ky = 0.0_dp
        wv%kz = 0.0_dp

        call ZB8bandQW(HT, wv, profile, kpterms, cfg=cfg)

        call sc_solver%solve_dense(HT, sc_cfg, sc_result)
        write(point_context, '(A,I0)') 'geometry=qw SC k-point=', k_idx
        call select_certified_dense_eigenpairs(HT, sc_result, il, iuu, &
          certified_values, certified_vectors, certification_ok, &
          certification_diagnostic, context=trim(point_context))
        if (.not. certification_ok) then
          print *, 'Error: ' // trim(certification_diagnostic)
          error stop 'QW eigensolver certification failed in SC loop'
        end if
        if (size(certified_values) /= num_subbands .or. &
            size(certified_vectors, 2) /= num_subbands) then
          error stop 'QW SC certified result did not contain the requested states'
        end if
        eig_kpar(:, k_idx) = certified_values
        eigv_kpar(:, :, k_idx) = certified_vectors
        deallocate(certified_values, certified_vectors)
        call eigensolver_result_free(sc_result)
      end do

      ! Step 3: Find Fermi level (if charge neutrality mode)
      if (cfg%sc%fermi_mode == 0) then
        fermi_level = find_fermi_level(eig_kpar, eigv_kpar, kpar_grid, &
          & cfg, N, num_subbands, nk_actual, nz, dz_val, rho_doping, &
          & fermi_ne, fermi_nh)
      end if

      ! Step 4: Compute charge density
      call compute_charge_density_qw(n_electron, n_hole, eigv_kpar, &
        & eig_kpar, kpar_grid, fermi_level, cfg%sc%temperature, &
        & nz, num_subbands, nk_actual, cfg%bands%num_cb)

      ! Step 5: Build total charge and solve Poisson
      ! Convert density from cm^-3 to C/nm^3: rho = e * n * 1e-21 (1 cm^3 = 10^21 nm^3)
      do iz = 1, nz
        rho(iz) = e * (n_hole(iz) - n_electron(iz) + rho_doping(iz)) * CM3_TO_PER_NM3
      end do

      ! dz_val in Angstrom; Poisson solver uses nm (rho in C/nm^3, e0 in C/(V*nm))
      ! 1 Angstrom = 0.1 nm
      call solve_poisson(phi_poisson, rho, epsilon, dz_val * ANGSTROM_TO_NM, nz, &
        & cfg%sc%bc_left, cfg%sc%bc_right, bc_type_int)

      ! Step 6: Mix potential
      if (iter <= cfg%sc%diis_history .or. cfg%sc%diis_history < 2) then
        call linear_mix(phi_new, phi_old, phi_poisson, nz, cfg%sc%mixing_alpha)
      else
        call diis_extrapolate(phi_new, phi_old, phi_poisson, nz, &
          & phi_history, res_history, cfg%sc%diis_history, &
          & cfg%sc%mixing_alpha, iter)
      end if

      ! Update DIIS history
      call update_diis_history(phi_history, res_history, &
        & phi_old, phi_poisson, nz, cfg%sc%diis_history, iter)

      ! Step 7: Check convergence (phi in Volts; tolerance in eV; V == eV for electron potential
      delta_phi = maxval(abs(phi_new - phi_old))

      print '(A, I4, A, ES12.4, A, F10.4, A, ES12.4)', &
        & '  iter:', iter, '  |dPhi|:', delta_phi, &
        & '  mu:', fermi_level, '  max|rho|:', maxval(abs(rho))

      if (delta_phi < cfg%sc%tolerance) then
        print *, '=== SC loop converged at iteration', iter, '==='
        ! Keep phi_old: eig_kpar and the charge profiles above were
        ! evaluated with this potential.  The update is below tolerance,
        ! so retaining it keeps the exported potential and charge at the
        ! same fixed-point state.
        sc_converged = .true.
        exit
      end if

      phi_old = phi_new

    end do

    if (.not. sc_converged) then
      print *, 'Warning: SC loop did not converge after', niter, 'iterations'
      print *, '  Final |dPhi|:', delta_phi
    end if

    ! Final update: apply converged potential to profile
    call apply_potential_to_profile(profile, profile_base, phi_old, nz)

    ! Copy final eigenvalues at k_par=0 back to eig
    eig(:, 1) = eig_kpar(:, 1)

    ! --- Copy charge densities to optional outputs before cleanup ---
    if (present(n_electron_out)) then
      if (allocated(n_electron)) then
        allocate(n_electron_out(nz))
        n_electron_out = n_electron
      end if
    end if
    if (present(n_hole_out)) then
      if (allocated(n_hole)) then
        allocate(n_hole_out(nz))
        n_hole_out = n_hole
      end if
    end if

    ! --- Copy SC diagnostics to optional outputs ---
    if (present(fermi_level_out)) fermi_level_out = fermi_level
    if (present(converged_out)) converged_out = sc_converged
    if (present(iterations_out)) iterations_out = min(iter, niter)
    if (present(delta_phi_out)) delta_phi_out = delta_phi
    if (present(phi_out)) then
      allocate(phi_out(nz))
      phi_out = phi_old
    end if

    ! --- Cleanup ---
    deallocate(kpar_grid, phi_old, phi_new, phi_poisson)
    deallocate(rho, epsilon, n_electron, n_hole)
    deallocate(profile_base, rho_doping)
    deallocate(phi_history, res_history)
    deallocate(fermi_ne, fermi_nh)
    if (allocated(sc_solver)) deallocate(sc_solver)
    deallocate(eig_kpar, eigv_kpar)

  end subroutine self_consistent_loop


  ! ------------------------------------------------------------------
  ! Linear mixing: phi_new = (1-alpha)*phi_old + alpha*phi_poisson
  ! ------------------------------------------------------------------
  subroutine linear_mix(phi_new, phi_old, phi_poisson, N, alpha)
    integer, intent(in) :: N
    real(kind=dp), intent(out) :: phi_new(N)
    real(kind=dp), intent(in) :: phi_old(N), phi_poisson(N), alpha

    phi_new = (1.0_dp - alpha) * phi_old + alpha * phi_poisson

  end subroutine linear_mix


  ! ------------------------------------------------------------------
  ! DIIS extrapolation with linear blend
  ! ------------------------------------------------------------------
  subroutine diis_extrapolate(phi_new, phi_old, phi_poisson, N, &
      & phi_history, res_history, diis_len, alpha, iter)

    integer, intent(in) :: N, diis_len, iter
    real(kind=dp), intent(out) :: phi_new(N)
    real(kind=dp), intent(in) :: phi_old(N), phi_poisson(N)
    real(kind=dp), intent(in) :: phi_history(N, diis_len)
    real(kind=dp), intent(in) :: res_history(N, diis_len)
    real(kind=dp), intent(in) :: alpha

    integer :: m, i, j, info
    real(kind=dp), allocatable :: B(:,:), rhs(:), coeffs(:)
    real(kind=dp), allocatable :: phi_extrap(:)
    integer, allocatable :: ipiv(:)

    m = min(iter - 1, diis_len)
    if (m < 2) then
      call linear_mix(phi_new, phi_old, phi_poisson, N, alpha)
      return
    end if

    allocate(B(m+1, m+1), rhs(m+1), coeffs(m+1), ipiv(m+1))
    B = 0.0_dp
    rhs = 0.0_dp

    do i = 1, m
      do j = 1, m
        B(i, j) = dot_product(res_history(:, i), res_history(:, j))
      end do
      B(i, m+1) = -1.0_dp
      B(m+1, i) = -1.0_dp
    end do
    B(m+1, m+1) = 0.0_dp
    rhs(m+1) = -1.0_dp

    call dgesv(m+1, 1, B, m+1, ipiv, rhs, m+1, info)

    if (info /= 0) then
      print *, '  DIIS: linear system solve failed (info=', info, '). Falling back to linear mix.'
      deallocate(B, rhs, coeffs, ipiv)
      call linear_mix(phi_new, phi_old, phi_poisson, N, alpha)
      return
    end if

    coeffs = rhs(1:m+1)

    allocate(phi_extrap(N))
    phi_extrap = 0.0_dp
    do j = 1, m
      phi_extrap = phi_extrap + coeffs(j) * phi_history(:, j)
    end do

    phi_new = (1.0_dp - alpha) * phi_old + alpha * phi_extrap

    deallocate(B, rhs, coeffs, ipiv, phi_extrap)

  end subroutine diis_extrapolate


  ! ------------------------------------------------------------------
  ! Update DIIS circular buffer, maintaining temporal order (oldest=1)
  ! ------------------------------------------------------------------
  subroutine update_diis_history(phi_history, res_history, &
      & phi_input, phi_poisson, N, diis_len, iter)

    integer, intent(in) :: N, diis_len, iter
    real(kind=dp), intent(inout) :: phi_history(N, diis_len)
    real(kind=dp), intent(inout) :: res_history(N, diis_len)
    real(kind=dp), intent(in) :: phi_input(N), phi_poisson(N)

    integer :: m, j

    if (diis_len <= 0) return

    m = min(iter, diis_len)

    if (iter <= diis_len) then
      ! Buffer not yet full: append at next slot
      phi_history(:, iter) = phi_input
      res_history(:, iter) = phi_poisson - phi_input
    else
      ! Buffer full: shift left (discard oldest), append at end
      do j = 1, diis_len - 1
        phi_history(:, j) = phi_history(:, j + 1)
        res_history(:, j) = res_history(:, j + 1)
      end do
      phi_history(:, diis_len) = phi_input
      res_history(:, diis_len) = phi_poisson - phi_input
    end if

  end subroutine update_diis_history


  ! ------------------------------------------------------------------
  ! Fermi level bisection for charge neutrality
  ! ------------------------------------------------------------------
  function find_fermi_level(eig_kpar, eigv_kpar, kpar_grid, &
      & cfg, N, num_subbands, nk_actual, nz, dz_val, rho_doping, &
      & work_ne, work_nh) result(mu)

    real(kind=dp) :: mu
    integer, intent(in) :: N, num_subbands, nk_actual, nz
    real(kind=dp), intent(in) :: eig_kpar(num_subbands, nk_actual)
    complex(kind=dp), intent(in) :: eigv_kpar(N, num_subbands, nk_actual)
    real(kind=dp), intent(in) :: kpar_grid(nk_actual)
    type(simulation_config), intent(in) :: cfg
    real(kind=dp), intent(in) :: dz_val, rho_doping(nz)
    real(kind=dp), intent(inout), optional :: work_ne(nz), work_nh(nz)

    real(kind=dp), allocatable :: n_elec(:), n_hole(:)

    if (present(work_ne) .and. present(work_nh)) then
      ! Use pre-allocated work arrays from caller
      call fermi_bisect(eig_kpar, eigv_kpar, kpar_grid, cfg, N, &
        & num_subbands, nk_actual, nz, dz_val, rho_doping, &
        & work_ne, work_nh, mu)
    else
      ! Allocate locally (backward compatible)
      allocate(n_elec(nz), n_hole(nz))
      call fermi_bisect(eig_kpar, eigv_kpar, kpar_grid, cfg, N, &
        & num_subbands, nk_actual, nz, dz_val, rho_doping, &
        & n_elec, n_hole, mu)
      deallocate(n_elec, n_hole)
    end if

  end function find_fermi_level


  ! ------------------------------------------------------------------
  ! Core Fermi level bisection (uses provided work arrays)
  ! ------------------------------------------------------------------
  subroutine fermi_bisect(eig_kpar, eigv_kpar, kpar_grid, &
      & cfg, N, num_subbands, nk_actual, nz, dz_val, rho_doping, &
      & n_elec, n_hole, mu)

    integer, intent(in) :: N, num_subbands, nk_actual, nz
    real(kind=dp), intent(in) :: eig_kpar(num_subbands, nk_actual)
    complex(kind=dp), intent(in) :: eigv_kpar(N, num_subbands, nk_actual)
    real(kind=dp), intent(in) :: kpar_grid(nk_actual)
    type(simulation_config), intent(in) :: cfg
    real(kind=dp), intent(in) :: dz_val, rho_doping(nz)
    real(kind=dp), intent(inout) :: n_elec(nz), n_hole(nz)
    real(kind=dp), intent(out) :: mu

    real(kind=dp) :: mu_lo, mu_hi, mu_mid
    real(kind=dp) :: charge_excess, target_charge
    integer :: ib, iz

    target_charge = 0.0_dp
    do iz = 1, nz
      target_charge = target_charge + rho_doping(iz) * dz_val
    end do

    mu_lo = minval(eig_kpar) - FERMI_BOUND_PAD
    mu_hi = maxval(eig_kpar) + FERMI_BOUND_PAD

    do ib = 1, MAX_FERMI_BISECT
      mu_mid = 0.5_dp * (mu_lo + mu_hi)

      call compute_charge_density_qw(n_elec, n_hole, eigv_kpar, &
        & eig_kpar, kpar_grid, mu_mid, cfg%sc%temperature, &
        & nz, num_subbands, nk_actual, cfg%bands%num_cb)

      charge_excess = 0.0_dp
      do iz = 1, nz
        charge_excess = charge_excess + (n_elec(iz) - n_hole(iz)) * dz_val
      end do
      charge_excess = charge_excess - target_charge

      if (charge_excess > 0.0_dp) then
        mu_hi = mu_mid
      else
        mu_lo = mu_mid
      end if

      if (abs(mu_hi - mu_lo) < FERMI_TOL) exit
    end do

    mu = 0.5_dp * (mu_lo + mu_hi)

  end subroutine fermi_bisect


  ! ------------------------------------------------------------------
  ! Apply electrostatic potential to all 3 profile columns
  ! ------------------------------------------------------------------
  subroutine apply_potential_to_profile(profile, profile_base, phi, nz)
    integer, intent(in)          :: nz
    real(kind=dp), intent(inout) :: profile(nz, 3)
    real(kind=dp), intent(in)    :: profile_base(nz, 3)
    real(kind=dp), intent(in)    :: phi(nz)
    integer :: iz
    do iz = 1, nz
      profile(iz, 1) = profile_base(iz, 1) - phi(iz)
      profile(iz, 2) = profile_base(iz, 2) - phi(iz)
      profile(iz, 3) = profile_base(iz, 3) - phi(iz)
    end do
  end subroutine apply_potential_to_profile


  ! ------------------------------------------------------------------
  ! Apply electrostatic potential to 2D band profile (all 3 columns)
  ! ------------------------------------------------------------------
  subroutine apply_potential_to_profile_2d(profile_2d, profile_2d_base, phi, nx, ny)
    real(kind=dp), intent(inout), contiguous :: profile_2d(:,:)
    real(kind=dp), intent(in), contiguous    :: profile_2d_base(:,:)
    real(kind=dp), intent(in), contiguous    :: phi(:,:)
    integer, intent(in)          :: nx, ny
    integer :: ix, iy, ij

    do iy = 1, ny
      do ix = 1, nx
        ij = (iy - 1) * nx + ix
        profile_2d(ij, 1) = profile_2d_base(ij, 1) - phi(ix, iy)
        profile_2d(ij, 2) = profile_2d_base(ij, 2) - phi(ix, iy)
        profile_2d(ij, 3) = profile_2d_base(ij, 3) - phi(ix, iy)
      end do
    end do
  end subroutine apply_potential_to_profile_2d


  ! ------------------------------------------------------------------
  ! SC-local wire candidate classification and selection.
  !
  ! This is intentionally separate from select_certified_wire_eigenpairs:
  ! generic wire consumers require an exact ENERGY count, while this one
  ! consumes a certified variable-cardinality ENERGY result (nev=0).  The
  ! returned storage is always exactly four CB plus eight VB states.
  ! ------------------------------------------------------------------
  subroutine select_sc_wire_candidates(eigenvalues, eigenvectors, selected_values, &
      & selected_vectors, ok, diagnostic, context, num_cb_out, num_vb_out)
    real(kind=dp), intent(in) :: eigenvalues(:)
    complex(kind=dp), intent(in) :: eigenvectors(:,:)
    real(kind=dp), intent(out) :: selected_values(:)
    complex(kind=dp), intent(out) :: selected_vectors(:,:)
    logical, intent(out) :: ok
    character(len=*), intent(out) :: diagnostic
    character(len=*), intent(in), optional :: context
    integer, intent(out), optional :: num_cb_out, num_vb_out

    integer :: n, m, ngrid, i, j, k, pos, num_cb, num_vb
    integer, allocatable :: order(:), cb_order(:), vb_order(:), selected(:)
    integer, allocatable :: manifold(:)
    logical, allocatable :: selected_mask(:)
    real(kind=dp), allocatable :: cb_weight(:), vb_weight(:), winning_weight(:)
    character(len=1024) :: message
    logical :: cluster_ok

    ok = .false.
    diagnostic = ''
    if (present(num_cb_out)) num_cb_out = 0
    if (present(num_vb_out)) num_vb_out = 0
    num_cb = 0
    num_vb = 0
    selected_values = 0.0_dp
    selected_vectors = cmplx(0.0_dp, 0.0_dp, kind=dp)

    n = size(eigenvectors, 1)
    m = size(eigenvalues)
    if (size(selected_values) /= SC_WIRE_SELECTED_STATES .or. &
        size(selected_vectors, 1) /= n .or. &
        size(selected_vectors, 2) /= SC_WIRE_SELECTED_STATES) then
      call sc_candidate_failure(diagnostic, &
        'selected SC wire storage must be (4 CB + 8 VB) states', context, m, num_cb, num_vb)
      return
    end if
    if (n <= 0 .or. m <= 0 .or. size(eigenvectors, 2) /= m .or. mod(n, 8) /= 0) then
      call sc_candidate_failure(diagnostic, &
        'SC wire ENERGY candidates have incompatible dimensions', context, m, num_cb, num_vb)
      return
    end if
    ngrid = n / 8

    allocate(order(m), cb_order(m), vb_order(m), selected(SC_WIRE_SELECTED_STATES))
    allocate(manifold(m), selected_mask(m))
    allocate(cb_weight(m), vb_weight(m), winning_weight(m))
    selected_mask = .false.

    do i = 1, m
      if (.not. ieee_is_finite(eigenvalues(i)) .or. &
          eigenvalues(i) < SC_WIRE_CANDIDATE_EMIN .or. &
          eigenvalues(i) > SC_WIRE_CANDIDATE_EMAX .or. &
          .not. all(ieee_is_finite(real(eigenvectors(:, i), kind=dp))) .or. &
          .not. all(ieee_is_finite(aimag(eigenvectors(:, i))))) then
        write(message, '(A,I0,A)') 'non-finite or out-of-window SC candidate ordinal=', i, &
          ' (window=[-1.75,5.5] eV)'
        call sc_candidate_failure(diagnostic, trim(message), context, m, num_cb, num_vb)
        return
      end if
      if (abs(sum(abs(eigenvectors(:, i))**2) - 1.0_dp) > 2.0e-8_dp) then
        write(message, '(A,I0,A,ES12.4)') 'SC candidate ordinal=', i, &
          ' is not normalized; norm error=', sum(abs(eigenvectors(:, i))**2) - 1.0_dp
        call sc_candidate_failure(diagnostic, trim(message), context, m, num_cb, num_vb)
        return
      end if

      cb_weight(i) = sum(abs(eigenvectors(6*ngrid+1:8*ngrid, i))**2)
      vb_weight(i) = sum(abs(eigenvectors(1:6*ngrid, i))**2)
      if (cb_weight(i) >= SC_WIRE_WEIGHT_MIN .and. &
          cb_weight(i) - vb_weight(i) >= SC_WIRE_SEPARATION_MIN) then
        manifold(i) = 1
        winning_weight(i) = cb_weight(i)
      else if (vb_weight(i) >= SC_WIRE_WEIGHT_MIN .and. &
          vb_weight(i) - cb_weight(i) >= SC_WIRE_SEPARATION_MIN) then
        manifold(i) = 2
        winning_weight(i) = vb_weight(i)
      else
        write(message, '(A,I0,A,F10.6,A,F10.6,A)') &
          'ambiguous SC wire candidate ordinal=', i, ': cb_weight=', cb_weight(i), &
          ', vb_weight=', vb_weight(i), ' (need winning>=0.5 and separation>=0.1)'
        call sc_candidate_failure(diagnostic, trim(message), context, m, num_cb, num_vb)
        return
      end if
      order(i) = i
    end do

    ! Stable insertion sort: energy, descending winning weight, ordinal.
    do i = 2, m
      pos = i
      do j = i - 1, 1, -1
        if (.not. sc_candidate_precedes(order(pos), order(j), eigenvalues, winning_weight)) exit
        call swap_int(order(pos), order(j))
        pos = j
      end do
    end do

    num_cb = 0
    num_vb = 0
    do i = 1, m
      if (manifold(order(i)) == 1) then
        num_cb = num_cb + 1
        cb_order(num_cb) = order(i)
      else
        num_vb = num_vb + 1
        vb_order(num_vb) = order(i)
      end if
    end do
    if (num_cb < SC_WIRE_SELECTED_CB .or. num_vb < SC_WIRE_SELECTED_VB) then
      write(message, '(A,I0,A,I0,A)') 'missing SC wire manifold: conduction=', num_cb, &
        ', valence=', num_vb, ' (need 4 and 8)'
      call sc_candidate_failure(diagnostic, trim(message), context, m, num_cb, num_vb)
      return
    end if
    if (present(num_cb_out)) num_cb_out = num_cb
    if (present(num_vb_out)) num_vb_out = num_vb

    selected(1:SC_WIRE_SELECTED_CB) = cb_order(1:SC_WIRE_SELECTED_CB)
    ! Valence selection is a highest-energy selection.  Sort that manifold
    ! in descending energy (and still descending winning weight for ties) so
    ! a boundary tie cannot accidentally retain the lower-weight state.
    do i = 2, num_vb
      pos = i
      do j = i - 1, 1, -1
        if (.not. sc_candidate_valence_precedes(vb_order(pos), vb_order(j), &
            eigenvalues, winning_weight)) exit
        call swap_int(vb_order(pos), vb_order(j))
        pos = j
      end do
    end do
    selected(SC_WIRE_SELECTED_CB+1:SC_WIRE_SELECTED_STATES) = &
      vb_order(1:SC_WIRE_SELECTED_VB)
    do i = 1, SC_WIRE_SELECTED_STATES
      selected_mask(selected(i)) = .true.
    end do

    ! Near-degenerate candidates are validated as a subspace, not by the
    ! phase or identity of an individual vector.  A cluster cannot be cut at
    ! the selected-state boundary; aggregate |psi|^2 is therefore invariant.
    i = 1
    do while (i <= m)
      j = i
      do while (j < m .and. abs(eigenvalues(order(j+1)) - eigenvalues(order(i))) <= &
          SC_WIRE_DEGENERACY_TOL)
        j = j + 1
      end do
      if (j > i) then
        cluster_ok = .true.
        do pos = i + 1, j
          if (manifold(order(pos)) /= manifold(order(i))) cluster_ok = .false.
        end do
        if (.not. cluster_ok) then
          write(message, '(A,I0,A,I0,A)') &
            'near-degenerate SC wire candidate cluster crosses manifolds: ordinals ', &
            order(i), ' through ', order(j), ' (invariant subspace crosses manifolds)'
          call sc_candidate_failure(diagnostic, trim(message), context, m, num_cb, num_vb)
          return
        end if
        ! The projector P = V V^H is Hermitian/idempotent when the
        ! certified cluster vectors are an orthonormal invariant subspace.
        ! Check its small Gram matrix instead of materializing the N-by-N
        ! projector; aggregate |psi|^2 is consequently independent of basis
        ! phases or rotations inside this cluster.
        do pos = i, j - 1
          do k = pos + 1, j
            if (abs(dot_product(eigenvectors(:, order(pos)), &
                eigenvectors(:, order(k)))) > 2.0e-8_dp) then
              write(message, '(A,I0,A,I0,A)') &
                'near-degenerate SC wire candidate projector is invalid: ordinals ', &
                order(pos), ' and ', order(k), ' are not orthogonal'
              call sc_candidate_failure(diagnostic, trim(message), context, m, num_cb, num_vb)
              return
            end if
          end do
        end do
        do pos = i, j
          if (selected_mask(order(pos))) then
            if (.not. all(selected_mask(order(i:j)))) then
              write(message, '(A,I0,A,I0,A)') &
                'near-degenerate SC wire candidate cluster is cut at selection boundary: ordinals ', &
                order(i), ' through ', order(j), ' (compare aggregate charge)'
              call sc_candidate_failure(diagnostic, trim(message), context, m, num_cb, num_vb)
              return
            end if
            exit
          end if
        end do
      end if
      i = j + 1
    end do

    ! Put the selected states in the canonical ascending order for charge
    ! density.  The source ordinal remains the final tie breaker.
    do i = 2, SC_WIRE_SELECTED_STATES
      pos = i
      do j = i - 1, 1, -1
        if (.not. sc_candidate_precedes(selected(pos), selected(j), &
            eigenvalues, winning_weight)) exit
        call swap_int(selected(pos), selected(j))
        pos = j
      end do
    end do
    do i = 1, SC_WIRE_SELECTED_STATES
      selected_values(i) = eigenvalues(selected(i))
      selected_vectors(:, i) = eigenvectors(:, selected(i))
    end do
    ok = .true.
    call sc_candidate_diagnostic(diagnostic, &
      'SC wire candidates classified and reduced to exactly 4 conduction + 8 valence states', context)
    deallocate(order, cb_order, vb_order, selected, manifold, selected_mask, &
      cb_weight, vb_weight, winning_weight)
  end subroutine select_sc_wire_candidates


  pure logical function sc_candidate_precedes(left, right, energies, winning_weight)
    integer, intent(in) :: left, right
    real(kind=dp), intent(in) :: energies(:), winning_weight(:)

    if (energies(left) < energies(right)) then
      sc_candidate_precedes = .true.
    else if (energies(left) > energies(right)) then
      sc_candidate_precedes = .false.
    else if (winning_weight(left) > winning_weight(right)) then
      sc_candidate_precedes = .true.
    else if (winning_weight(left) < winning_weight(right)) then
      sc_candidate_precedes = .false.
    else
      sc_candidate_precedes = left < right
    end if
  end function sc_candidate_precedes


  pure logical function sc_candidate_valence_precedes(left, right, energies, winning_weight)
    integer, intent(in) :: left, right
    real(kind=dp), intent(in) :: energies(:), winning_weight(:)

    if (energies(left) > energies(right)) then
      sc_candidate_valence_precedes = .true.
    else if (energies(left) < energies(right)) then
      sc_candidate_valence_precedes = .false.
    else if (winning_weight(left) > winning_weight(right)) then
      sc_candidate_valence_precedes = .true.
    else if (winning_weight(left) < winning_weight(right)) then
      sc_candidate_valence_precedes = .false.
    else
      sc_candidate_valence_precedes = left < right
    end if
  end function sc_candidate_valence_precedes


  pure subroutine swap_int(left, right)
    integer, intent(inout) :: left, right
    integer :: tmp
    tmp = left
    left = right
    right = tmp
  end subroutine swap_int


  subroutine sc_candidate_diagnostic(diagnostic, message, context)
    character(len=*), intent(out) :: diagnostic
    character(len=*), intent(in) :: message
    character(len=*), intent(in), optional :: context

    diagnostic = ''
    if (present(context)) then
      diagnostic = trim(context) // ': ' // trim(message)
    else
      diagnostic = trim(message)
    end if
  end subroutine sc_candidate_diagnostic


  subroutine sc_candidate_failure(diagnostic, message, context, candidate_count, cb_count, vb_count)
    character(len=*), intent(out) :: diagnostic
    character(len=*), intent(in) :: message
    character(len=*), intent(in), optional :: context
    integer, intent(in) :: candidate_count, cb_count, vb_count
    character(len=1024) :: decorated

    write(decorated, '(A,A,I0,A,I0,A,I0,A)') trim(message), &
      ' (candidate_count=', candidate_count, ', classified_cb=', cb_count, &
      ', classified_vb=', vb_count, ')'
    call sc_candidate_diagnostic(diagnostic, trim(decorated), context)
  end subroutine sc_candidate_failure


  subroutine make_sc_wire_context(context, backend, grid_size, iteration, k_idx, kpar, &
      & potential_min, potential_max, window_min, window_max, returned_count, capacity, status)
    character(len=*), intent(out) :: context
    character(len=*), intent(in) :: backend, status
    integer, intent(in) :: grid_size, iteration, k_idx, returned_count, capacity
    real(kind=dp), intent(in) :: kpar, potential_min, potential_max, window_min, window_max

    write(context, '(A,A,A,I0,A,I0,A,I0,A,ES12.4,A,ES12.4,A,ES12.4,A,ES12.4,A,ES12.4,A,I0,A,I0,A,A)') &
      'backend=', trim(backend), ', grid=', grid_size, ', iteration=', iteration, &
      ', k_index=', k_idx, ', kpar=', kpar, ', potential=[', potential_min, ',', potential_max, &
      '], window=[', window_min, ',', window_max, '], returned_count=', returned_count, &
      ', capacity=', capacity, ', status=', trim(status)
  end subroutine make_sc_wire_context


  subroutine validate_sc_wire_potential(phi, grid_size, iteration, k_idx, kpar, context)
    real(kind=dp), intent(in) :: phi(:,:)
    integer, intent(in) :: grid_size, iteration, k_idx
    real(kind=dp), intent(in) :: kpar
    character(len=*), intent(in) :: context

    real(kind=dp) :: minimum, maximum
    character(len=1024) :: message

    if (.not. all(ieee_is_finite(phi))) then
      error stop trim(context) // ': non-finite SC wire potential'
    end if
    minimum = minval(phi)
    maximum = maxval(phi)
    if (minimum < SC_WIRE_POTENTIAL_MIN .or. maximum > SC_WIRE_POTENTIAL_MAX) then
      write(message, '(A,A,A,I0,A,I0,A,ES12.4,A,A,ES12.4,A,ES12.4,A)') trim(context), &
        ': SC wire potential bound failure: grid=', grid_size, ', iteration=', iteration, &
        ', k_index=', k_idx, ', kpar=', kpar, ' A^-1, range=[', minimum, ',', maximum, &
        '] eV; allowed=[-0.5,0.5] eV'
      error stop trim(message)
    end if
  end subroutine validate_sc_wire_potential


  ! ------------------------------------------------------------------
  ! Self-consistent loop for quantum wire (2D confinement)
  ! ------------------------------------------------------------------
  subroutine self_consistent_loop_wire(profile_2d, cfg, kpterms_2d, grid, &
      & coo_cache, eigen_cfg, eig_wire, eigv_wire, phi_out, n_electron_out, &
      & n_hole_out, converged_out, fermi_level_out, iterations_out, delta_phi_out, &
      & candidate_count_max_out)

    real(kind=dp), allocatable, intent(inout) :: profile_2d(:,:)
    type(simulation_config), intent(in) :: cfg
    type(csr_matrix), intent(in)        :: kpterms_2d(:)
    type(spatial_grid), intent(in)      :: grid
    type(wire_coo_cache), intent(inout) :: coo_cache
    type(eigensolver_config), intent(in) :: eigen_cfg
    real(kind=dp), allocatable, intent(inout) :: eig_wire(:,:)
    complex(kind=dp), allocatable, intent(inout) :: eigv_wire(:,:,:)
    real(kind=dp), allocatable, intent(out), optional :: phi_out(:,:)
    real(kind=dp), allocatable, intent(out), optional :: n_electron_out(:,:)
    real(kind=dp), allocatable, intent(out), optional :: n_hole_out(:,:)
    logical, intent(out), optional :: converged_out
    real(kind=dp), intent(out), optional :: fermi_level_out
    integer, intent(out), optional :: iterations_out
    real(kind=dp), intent(out), optional :: delta_phi_out
    integer, intent(out), optional :: candidate_count_max_out

    ! SC loop variables
    integer :: iter, niter, k_idx
    integer :: num_subbands, nk_actual
    integer :: ix, iy
    real(kind=dp) :: delta_phi, fermi_level

    ! Potential arrays
    real(kind=dp), allocatable :: phi_old(:,:), phi_new(:,:), phi_poisson(:,:)
    real(kind=dp), allocatable :: phi_old_flat(:), phi_new_flat(:), phi_poisson_flat(:)
    real(kind=dp), allocatable :: rho_2d(:,:), rho_2d_flat(:)
    real(kind=dp), allocatable :: epsilon_2d(:,:)
    real(kind=dp), allocatable :: n_electron(:), n_hole(:)

    ! kx grid for SC charge integration
    real(kind=dp), allocatable :: kx_grid(:), simpson_w(:)

    ! Eigensolver temporaries
    type(csr_matrix)          :: HT_csr_sc
    class(eigensolver_base), allocatable :: eigen_solver_sc
    type(eigensolver_result)  :: eigen_res_sc
    character(len=512) :: certification_diagnostic
    character(len=512) :: point_context
    logical :: candidate_ok
    integer :: Ngrid, Ntot, nev_sc, i, sc_capacity, returned_count, candidate_count_max
    real(kind=dp) :: selected_values_sc(SC_WIRE_SELECTED_STATES)
    complex(kind=dp), allocatable :: selected_vectors_sc(:,:)
    type(eigensolver_config) :: sc_cfg

    ! DIIS history (flat arrays)
    real(kind=dp), allocatable :: phi_history(:,:), res_history(:,:)

    ! Profile backup
    real(kind=dp), allocatable :: profile_2d_base(:,:)

    ! Doping charge
    real(kind=dp), allocatable :: rho_doping_2d(:,:)

    ! Work arrays for Fermi bisection
    real(kind=dp), allocatable :: fermi_ne(:), fermi_nh(:)

    ! Grid dimensions
    integer :: nx, ny
    real(kind=dp) :: dy_val, dx_val, kpar_max_val, potential_min, potential_max

    logical :: sc_converged, parallel_dense_k_sweep

    nx = grid%nx
    ny = grid%ny
    Ngrid = nx * ny
    Ntot = 8 * Ngrid
    dy_val = grid%dy   ! AA
    dx_val = grid%dx   ! AA — x-spacing of confinement plane
    if (cfg%bands%num_cb /= SC_WIRE_SELECTED_CB .or. &
        cfg%bands%num_vb /= SC_WIRE_SELECTED_VB) then
      error stop 'wire SC candidate contract requires bands%num_cb=4 and bands%num_vb=8'
    end if
    if (size(eig_wire, 1) /= SC_WIRE_SELECTED_STATES .or. &
        size(eigv_wire, 2) /= SC_WIRE_SELECTED_STATES .or. &
        size(eigv_wire, 1) /= Ntot) then
      error stop 'wire SC candidate storage must have exactly 12 states per k-point'
    end if
    num_subbands = SC_WIRE_SELECTED_STATES
    niter = cfg%sc%max_iterations

    ! Auto-determine kpar_max if not set
    kpar_max_val = cfg%sc%kpar_max
    if (kpar_max_val == 0.0_dp) then
      kpar_max_val = cfg%wave_vector%max
      if (kpar_max_val == 0.0_dp) kpar_max_val = 0.5_dp
    end if
    if (.not. ieee_is_finite(kpar_max_val) .or. kpar_max_val < 0.0_dp .or. &
        kpar_max_val > SC_WIRE_KPAR_MAX) then
      error stop 'wire SC candidate contract requires 0 <= k_parallel <= 0.2 A^-1'
    end if

    call build_simpson_grid(cfg%sc%num_kpar, kpar_max_val, kx_grid, simpson_w)
    nk_actual = size(kx_grid)
    deallocate(simpson_w)
    if (nk_actual <= 0 .or. .not. all(ieee_is_finite(kx_grid)) .or. &
        minval(kx_grid) < 0.0_dp .or. maxval(kx_grid) > SC_WIRE_KPAR_MAX) then
      error stop 'wire SC candidate contract produced k_parallel values outside [0,0.2] A^-1'
    end if

    ! Allocate working arrays
    allocate(phi_old(nx, ny), phi_new(nx, ny), phi_poisson(nx, ny))
    allocate(phi_old_flat(Ngrid), phi_new_flat(Ngrid), phi_poisson_flat(Ngrid))
    allocate(rho_2d(nx, ny), rho_2d_flat(Ngrid))
    allocate(epsilon_2d(nx, ny))
    allocate(n_electron(Ngrid), n_hole(Ngrid))
    allocate(profile_2d_base(Ngrid, 3))
    allocate(phi_history(Ngrid, cfg%sc%diis_history))
    allocate(res_history(Ngrid, cfg%sc%diis_history))
    allocate(fermi_ne(Ngrid), fermi_nh(Ngrid))

    ! Allocate eigensolver arrays for SC kx sweep
    nev_sc = num_subbands
    ! Reusable eigv array for charge density: (Ntot, nev_sc, nk_actual)
    ! These are allocated externally (eigv_wire) and used for output

    phi_history = 0.0_dp
    res_history = 0.0_dp

    ! Save initial profile as base
    profile_2d_base = profile_2d

    ! Build dielectric and doping arrays
    call build_epsilon_2d(epsilon_2d, grid, cfg%params)

    ! Build doping charge (returns allocated array)
    if (allocated(cfg%doping)) then
      call build_doping_charge_2d(rho_doping_2d, grid, cfg%doping)
    else
      allocate(rho_doping_2d(nx, ny))
      rho_doping_2d = 0.0_dp
    end if

    ! Initialize potential
    phi_old = 0.0_dp
    phi_new = 0.0_dp
    sc_converged = .false.
    candidate_count_max = 0

    ! Fermi level
    if (cfg%sc%fermi_mode == 1) then
      fermi_level = cfg%sc%fermi_level
    else
      fermi_level = 0.0_dp
    end if

    ! --- Main SC loop ---
    ! Generic wire consumers retain their exact-cardinality selector.  The
    ! SC consumer alone requests a broad variable-cardinality ENERGY result.
    sc_cfg = eigen_cfg
    sc_cfg%mode = EIGEN_MODE_ENERGY
    sc_cfg%nev = 0
    sc_cfg%emin = SC_WIRE_CANDIDATE_EMIN
    sc_cfg%emax = SC_WIRE_CANDIDATE_EMAX
    sc_capacity = sc_cfg%m0
    if (sc_capacity <= 0) then
      ! DENSE computes the complete matrix spectrum and an omitted m0 has
      ! no checked-in subspace value, so use the fixed matrix dimension.
      sc_capacity = Ntot
    end if
    sc_capacity = max(SC_WIRE_MIN_CAPACITY, sc_capacity)
    sc_cfg%m0 = sc_capacity
    allocate(selected_vectors_sc(Ntot, SC_WIRE_SELECTED_STATES))
    eigen_solver_sc = make_eigensolver(sc_cfg)
    parallel_dense_k_sweep = trim(eigen_solver_sc%backend_name()) == 'dense LAPACK' .and. nk_actual > 1
    print *, '=== Wire Self-Consistent Loop Start ==='
    print *, '  max_iterations:', niter
    print *, '  tolerance:', cfg%sc%tolerance
    print *, '  mixing_alpha:', cfg%sc%mixing_alpha
    print *, '  diis_history:', cfg%sc%diis_history
    print *, '  num_kx:', nk_actual
    print *, '  kx_max:', kpar_max_val
    print *, '  temperature:', cfg%sc%temperature
    print *, '  grid: nx=', nx, ' ny=', ny, ' Ngrid=', Ngrid
    if (parallel_dense_k_sweep) then
      print '(A,I0,A)', '  DENSE SC kx sweep: OpenMP parallel with ', &
        omp_get_max_threads(), ' thread-local CSR/eigensolver workspaces'
    end if
    print *, ''

    do iter = 1, niter

      ! Step 1: Apply current potential to profile
      potential_min = minval(phi_old)
      potential_max = maxval(phi_old)
      call make_sc_wire_context(point_context, eigen_solver_sc%backend_name(), nx, iter, 0, 0.0_dp, &
        potential_min, potential_max, sc_cfg%emin, sc_cfg%emax, 0, sc_capacity, 'pre-iteration')
      call validate_sc_wire_potential(phi_old, nx, iter, 0, 0.0_dp, &
        trim(point_context))
      call apply_potential_to_profile_2d(profile_2d, profile_2d_base, phi_old, nx, ny)

      ! Step 2: Solve eigenproblem at each kx.  DENSE solves are independent
      ! across kx, but the CSR builder and LAPACK solver own mutable scratch.
      ! Give each OpenMP worker its own CSR/workspace/solver and keep FEAST on
      ! the established serial path (its shared contour workspace is not a
      ! safe parallel object).
      if (parallel_dense_k_sweep) then
        block
          type(csr_matrix) :: ht_csr_local
          type(wire_workspace) :: wire_ws_local
          class(eigensolver_base), allocatable :: solver_local
          type(eigensolver_result) :: result_local
          real(kind=dp) :: selected_values_local(SC_WIRE_SELECTED_STATES)
          complex(kind=dp), allocatable :: selected_vectors_local(:,:)
          character(len=512) :: local_diagnostic
          character(len=512) :: local_context
          logical :: local_candidate_ok
          integer :: local_count

          !$omp parallel private(k_idx, ht_csr_local, wire_ws_local, solver_local, result_local, &
          !$omp& selected_values_local, selected_vectors_local, local_diagnostic, local_context, &
          !$omp& local_candidate_ok, local_count) reduction(max:candidate_count_max)
          ! OpenMP PRIVATE does not reliably apply default initialization to
          ! derived types with allocatable components on every compiler.
          ! Explicit constructors prevent a worker from mistaking garbage
          ! workspace state for an initialized fast path.
          ht_csr_local = csr_matrix()
          wire_ws_local = wire_workspace()
          solver_local = make_eigensolver(sc_cfg)
          allocate(selected_vectors_local(Ntot, SC_WIRE_SELECTED_STATES))

          !$omp do schedule(static)
          do k_idx = 1, nk_actual
            call ZB8bandGeneralized(ht_csr_local, kx_grid(k_idx), profile_2d, &
              & kpterms_2d, cfg, ws=wire_ws_local)

            call make_sc_wire_context(local_context, solver_local%backend_name(), nx, iter, k_idx, &
              kx_grid(k_idx), potential_min, potential_max, sc_cfg%emin, sc_cfg%emax, 0, sc_capacity, &
              'pre-solve')
            call validate_sc_wire_potential(phi_old, nx, iter, k_idx, kx_grid(k_idx), &
              trim(local_context))
            call solver_local%solve_sparse(ht_csr_local, sc_cfg, result_local)

            local_count = result_local%nev_found
            candidate_count_max = max(candidate_count_max, local_count)
            call make_sc_wire_context(local_context, solver_local%backend_name(), nx, iter, k_idx, &
              kx_grid(k_idx), potential_min, potential_max, sc_cfg%emin, sc_cfg%emax, local_count, &
              sc_capacity, 'solver-result')
            if (result_local%requested_mode /= EIGEN_MODE_ENERGY .or. &
                result_local%requested_count /= 0 .or. &
                result_local%returned_count /= local_count .or. &
                result_local%provenance /= EIGEN_PROVENANCE_ENERGY .or. &
                .not. result_local%converged .or. &
                result_local%status_quality /= EIGEN_STATUS_CONVERGED .or. &
                .not. result_local%selection_complete .or. &
                .not. result_local%numerically_certified) then
              write(local_diagnostic, '(A,A,I0,A,I0,A,A)') trim(local_context), &
                ': SC-local ENERGY result is not certified; returned count=', local_count, &
                ', capacity=', sc_capacity, '; solver=', trim(result_local%diagnostic)
              error stop trim(local_diagnostic)
            end if
            if (local_count <= 0 .or. local_count >= sc_capacity) then
              write(local_diagnostic, '(A,A,I0,A,I0,A,ES12.4,A,ES12.4,A)') &
                trim(local_context), ': returned candidate count=', local_count, &
                ', capacity=', sc_capacity, ', window=[', sc_cfg%emin, ',', sc_cfg%emax, &
                '] eV; SC capacity is saturated or empty'
              error stop trim(local_diagnostic)
            end if

            call select_sc_wire_candidates(result_local%eigenvalues, result_local%eigenvectors, &
              selected_values_local, selected_vectors_local, local_candidate_ok, local_diagnostic, &
              context=trim(local_context))
            if (.not. local_candidate_ok) error stop trim(local_diagnostic)

            eig_wire(:, k_idx) = selected_values_local
            eigv_wire(:, :, k_idx) = selected_vectors_local
            call eigensolver_result_free(result_local)
          end do
          !$omp end do

          deallocate(selected_vectors_local)
          if (allocated(solver_local)) deallocate(solver_local)
          if (allocated(ht_csr_local%values)) call csr_free(ht_csr_local)
          !$omp end parallel
        end block
      else
        ! FEAST: keep the established single mutable workspace and contour
        ! solver.  This branch is intentionally unchanged numerically.
        call ZB8bandGeneralized(HT_csr_sc, kx_grid(1), profile_2d, &
          & kpterms_2d, cfg, coo_cache)

        do k_idx = 1, nk_actual
          if (k_idx > 1) then
            call ZB8bandGeneralized(HT_csr_sc, kx_grid(k_idx), profile_2d, &
              & kpterms_2d, cfg, coo_cache)
          end if

          call make_sc_wire_context(point_context, eigen_solver_sc%backend_name(), nx, iter, k_idx, &
            kx_grid(k_idx), potential_min, potential_max, sc_cfg%emin, sc_cfg%emax, 0, sc_capacity, &
            'pre-solve')
          call validate_sc_wire_potential(phi_old, nx, iter, k_idx, kx_grid(k_idx), &
            trim(point_context))
          call eigen_solver_sc%solve_sparse(HT_csr_sc, sc_cfg, eigen_res_sc)

          returned_count = eigen_res_sc%nev_found
          candidate_count_max = max(candidate_count_max, returned_count)
          potential_min = minval(phi_old)
          potential_max = maxval(phi_old)
          call make_sc_wire_context(point_context, eigen_solver_sc%backend_name(), nx, iter, k_idx, &
            kx_grid(k_idx), potential_min, potential_max, sc_cfg%emin, sc_cfg%emax, returned_count, &
            sc_capacity, 'solver-result')
          if (eigen_res_sc%requested_mode /= EIGEN_MODE_ENERGY .or. &
              eigen_res_sc%requested_count /= 0 .or. &
              eigen_res_sc%returned_count /= returned_count .or. &
              eigen_res_sc%provenance /= EIGEN_PROVENANCE_ENERGY .or. &
              .not. eigen_res_sc%converged .or. &
              eigen_res_sc%status_quality /= EIGEN_STATUS_CONVERGED .or. &
              .not. eigen_res_sc%selection_complete .or. &
              .not. eigen_res_sc%numerically_certified) then
            write(certification_diagnostic, '(A,A,I0,A,I0,A,A)') trim(point_context), &
              ': SC-local ENERGY result is not certified; returned count=', returned_count, &
              ', capacity=', sc_capacity, '; solver=', trim(eigen_res_sc%diagnostic)
            print '(A)', 'ERROR: ' // trim(certification_diagnostic)
            call eigensolver_result_free(eigen_res_sc)
            if (allocated(HT_csr_sc%values)) call csr_free(HT_csr_sc)
            if (allocated(eigen_solver_sc)) deallocate(eigen_solver_sc)
            error stop trim(certification_diagnostic)
          end if
          if (returned_count <= 0 .or. returned_count >= sc_capacity) then
            write(certification_diagnostic, '(A,A,I0,A,I0,A,ES12.4,A,ES12.4,A)') &
              trim(point_context), ': returned candidate count=', returned_count, &
              ', capacity=', sc_capacity, ', window=[', sc_cfg%emin, ',', sc_cfg%emax, &
              '] eV; SC capacity is saturated or empty'
            call eigensolver_result_free(eigen_res_sc)
            if (allocated(HT_csr_sc%values)) call csr_free(HT_csr_sc)
            if (allocated(eigen_solver_sc)) deallocate(eigen_solver_sc)
            error stop trim(certification_diagnostic)
          end if
          if (trim(eigen_solver_sc%backend_name()) == 'FEAST' .and. &
              eigen_res_sc%m0_used /= sc_capacity) then
            write(certification_diagnostic, '(A,A,I0,A,I0,A)') trim(point_context), &
              ': FEAST m0_used=', eigen_res_sc%m0_used, &
              ' differs from certified SC capacity=', sc_capacity, '; retry widening is forbidden'
            call eigensolver_result_free(eigen_res_sc)
            if (allocated(HT_csr_sc%values)) call csr_free(HT_csr_sc)
            if (allocated(eigen_solver_sc)) deallocate(eigen_solver_sc)
            error stop trim(certification_diagnostic)
          end if

          call select_sc_wire_candidates(eigen_res_sc%eigenvalues, eigen_res_sc%eigenvectors, &
            selected_values_sc, selected_vectors_sc, candidate_ok, certification_diagnostic, &
            context=trim(point_context))
          if (.not. candidate_ok) then
            print '(A)', 'ERROR: ' // trim(certification_diagnostic)
            call eigensolver_result_free(eigen_res_sc)
            if (allocated(HT_csr_sc%values)) call csr_free(HT_csr_sc)
            if (allocated(eigen_solver_sc)) deallocate(eigen_solver_sc)
            error stop trim(certification_diagnostic)
          end if

          eig_wire(:, k_idx) = selected_values_sc
          eigv_wire(:, :, k_idx) = selected_vectors_sc

          call eigensolver_result_free(eigen_res_sc)
        end do
      end if

      ! Note: HT_csr_sc is kept alive across SC iterations so the COO cache
      ! can update values in-place.  It is freed after the SC loop completes.

      ! Step 3: Find Fermi level (if charge neutrality mode)
      if (cfg%sc%fermi_mode == 0) then
        fermi_level = find_fermi_level_wire(eig_wire, eigv_wire, kx_grid, &
          & cfg, Ntot, nev_sc, nk_actual, Ngrid, dy_val * dx_val, &
          & rho_doping_2d, fermi_ne, fermi_nh, nx, ny)
      end if

      ! Step 4: Compute charge density
      call compute_charge_density_wire(n_electron, n_hole, eigv_wire, &
        & eig_wire, kx_grid, fermi_level, cfg%sc%temperature, &
        & ny, nx, nev_sc, nk_actual, SC_WIRE_SELECTED_CB)
      ! Note: compute_charge_density_wire takes (Ny, Nz) but for our wire
      ! grid it's (ny, nx). The flattened array is the same size.

      ! Step 5: Build total charge and solve Poisson
      ! Convert from cm^-3 to C/nm^3: rho = e * (n_h - n_e + rho_doping) * CM3_TO_PER_NM3
      do i = 1, Ngrid
        rho_2d_flat(i) = e * (n_hole(i) - n_electron(i) &
          & + rho_doping_2d(1 + mod(i-1, nx), 1 + (i-1)/nx)) * CM3_TO_PER_NM3
      end do

      ! Reshape flat rho to 2D for solve_poisson_2d
      do i = 1, Ngrid
        rho_2d(1 + mod(i-1, nx), 1 + (i-1)/nx) = rho_2d_flat(i)
      end do

      ! solve_poisson_2d uses e0 in C/(V*nm), rho in C/nm^3.
      ! dy, dz in AA are converted to nm for consistent Poisson units.
      call solve_poisson_2d(phi_poisson, rho_2d, epsilon_2d, &
        & dy_val * ANGSTROM_TO_NM, dx_val * ANGSTROM_TO_NM, &
        & nx, ny, cfg%sc%bc_left)
      potential_min = minval(phi_poisson)
      potential_max = maxval(phi_poisson)
      call make_sc_wire_context(point_context, eigen_solver_sc%backend_name(), nx, iter, -1, -1.0_dp, &
        potential_min, potential_max, sc_cfg%emin, sc_cfg%emax, returned_count, sc_capacity, &
        'poisson-solved-all-k')
      call validate_sc_wire_potential(phi_poisson, nx, iter, -1, -1.0_dp, trim(point_context))

      ! Step 6: Flatten phi for mixing
      do i = 1, Ngrid
        phi_old_flat(i) = phi_old(1 + mod(i-1, nx), 1 + (i-1)/nx)
        phi_poisson_flat(i) = phi_poisson(1 + mod(i-1, nx), 1 + (i-1)/nx)
      end do

      ! Mix potential
      if (iter <= cfg%sc%diis_history .or. cfg%sc%diis_history < 2) then
        call linear_mix(phi_new_flat, phi_old_flat, phi_poisson_flat, &
          & Ngrid, cfg%sc%mixing_alpha)
      else
        call diis_extrapolate(phi_new_flat, phi_old_flat, phi_poisson_flat, &
          & Ngrid, phi_history, res_history, cfg%sc%diis_history, &
          & cfg%sc%mixing_alpha, iter)
      end if

      ! Update DIIS history
      call update_diis_history(phi_history, res_history, &
        & phi_old_flat, phi_poisson_flat, Ngrid, cfg%sc%diis_history, iter)

      ! Step 7: Check convergence
      delta_phi = maxval(abs(phi_new_flat - phi_old_flat))
      do i = 1, Ngrid
        phi_new(1 + mod(i-1, nx), 1 + (i-1)/nx) = phi_new_flat(i)
      end do
      potential_min = minval(phi_new)
      potential_max = maxval(phi_new)
      call make_sc_wire_context(point_context, eigen_solver_sc%backend_name(), nx, iter, 0, 0.0_dp, &
        potential_min, potential_max, sc_cfg%emin, sc_cfg%emax, returned_count, sc_capacity, &
        'mixed-potential')
      call validate_sc_wire_potential(phi_new, nx, iter, 0, 0.0_dp, &
        trim(point_context))

      print '(A, I4, A, ES12.4, A, F10.4, A, ES12.4)', &
        & '  iter:', iter, '  |dPhi|:', delta_phi, &
        & '  mu:', fermi_level, '  max|rho|:', maxval(abs(rho_2d_flat))

      if (delta_phi < cfg%sc%tolerance) then
        print *, '=== Wire SC loop converged at iteration', iter, '==='
        phi_old_flat = phi_new_flat
        sc_converged = .true.
        exit
      end if

      phi_old_flat = phi_new_flat

      ! Reshape back to 2D for next iteration
      do i = 1, Ngrid
        phi_old(1 + mod(i-1, nx), 1 + (i-1)/nx) = phi_old_flat(i)
      end do

    end do

    if (.not. sc_converged) then
      print *, 'Warning: Wire SC loop did not converge after', niter, 'iterations'
      print *, '  Final |dPhi|:', delta_phi
    end if
    print *, 'Wire SC maximum returned candidate count:', candidate_count_max

    ! Final update: apply converged potential to profile
    do i = 1, Ngrid
      phi_old(1 + mod(i-1, nx), 1 + (i-1)/nx) = phi_old_flat(i)
    end do
    call apply_potential_to_profile_2d(profile_2d, profile_2d_base, phi_old, nx, ny)

    ! --- Copy converged diagnostics to optional output arrays ---
    if (present(phi_out)) then
      allocate(phi_out(nx, ny))
      phi_out = phi_old
    end if
    if (present(n_electron_out)) then
      allocate(n_electron_out(nx, ny))
      do iy = 1, ny
        do ix = 1, nx
          n_electron_out(ix, iy) = n_electron((iy - 1) * nx + ix)
        end do
      end do
    end if
    if (present(n_hole_out)) then
      allocate(n_hole_out(nx, ny))
      do iy = 1, ny
        do ix = 1, nx
          n_hole_out(ix, iy) = n_hole((iy - 1) * nx + ix)
        end do
      end do
    end if

    if (present(converged_out)) converged_out = sc_converged
    if (present(fermi_level_out)) fermi_level_out = fermi_level
    if (present(iterations_out)) iterations_out = min(iter, niter)
    if (present(delta_phi_out)) delta_phi_out = delta_phi
    if (present(candidate_count_max_out)) candidate_count_max_out = candidate_count_max

    ! --- Cleanup ---
    if (allocated(HT_csr_sc%values)) call csr_free(HT_csr_sc)
    if (allocated(eigen_solver_sc)) deallocate(eigen_solver_sc)
    if (allocated(selected_vectors_sc)) deallocate(selected_vectors_sc)
    deallocate(kx_grid, phi_old, phi_new, phi_poisson)
    deallocate(phi_old_flat, phi_new_flat, phi_poisson_flat)
    deallocate(rho_2d, rho_2d_flat, epsilon_2d)
    deallocate(n_electron, n_hole)
    deallocate(profile_2d_base, rho_doping_2d)
    deallocate(phi_history, res_history)
    deallocate(fermi_ne, fermi_nh)

  end subroutine self_consistent_loop_wire


  ! ------------------------------------------------------------------
  ! Fermi level bisection for wire (2D confinement)
  ! ------------------------------------------------------------------
  function find_fermi_level_wire(eig_kx, eigv_kx, kx_grid, &
      & cfg, N, num_subbands, nk_actual, Ngrid, dA, rho_doping_2d, &
      & work_ne, work_nh, nx, ny) result(mu)

    real(kind=dp) :: mu
    integer, intent(in) :: N, num_subbands, nk_actual, Ngrid, nx, ny
    real(kind=dp), intent(in) :: eig_kx(num_subbands, nk_actual)
    complex(kind=dp), intent(in) :: eigv_kx(N, num_subbands, nk_actual)
    real(kind=dp), intent(in) :: kx_grid(nk_actual)
    type(simulation_config), intent(in) :: cfg
    real(kind=dp), intent(in) :: dA
    real(kind=dp), intent(in) :: rho_doping_2d(nx, ny)
    real(kind=dp), intent(inout) :: work_ne(Ngrid), work_nh(Ngrid)

    real(kind=dp) :: mu_lo, mu_hi, mu_mid
    real(kind=dp) :: charge_excess, target_charge
    integer :: ib, p, ix, iy, ij

    ! Target charge from doping (integrated over area, converted to linear density)
    target_charge = 0.0_dp
    do iy = 1, ny
      do ix = 1, nx
        target_charge = target_charge + rho_doping_2d(ix, iy) * dA
      end do
    end do

    mu_lo = minval(eig_kx) - FERMI_BOUND_PAD
    mu_hi = maxval(eig_kx) + FERMI_BOUND_PAD

    do ib = 1, MAX_FERMI_BISECT
      mu_mid = 0.5_dp * (mu_lo + mu_hi)

      call compute_charge_density_wire(work_ne, work_nh, eigv_kx, &
        & eig_kx, kx_grid, mu_mid, cfg%sc%temperature, &
        & ny, nx, num_subbands, nk_actual, cfg%bands%num_cb)

      charge_excess = 0.0_dp
      do p = 1, Ngrid
        charge_excess = charge_excess + (work_ne(p) - work_nh(p)) * dA
      end do
      charge_excess = charge_excess - target_charge

      if (charge_excess > 0.0_dp) then
        mu_hi = mu_mid
      else
        mu_lo = mu_mid
      end if

      if (abs(mu_hi - mu_lo) < FERMI_TOL) exit
    end do

    mu = 0.5_dp * (mu_lo + mu_hi)

  end function find_fermi_level_wire


  ! ------------------------------------------------------------------
  ! Build dielectric constant array from material parameters
  ! ------------------------------------------------------------------
  subroutine build_epsilon(epsilon, cfg, nz)
    integer, intent(in) :: nz
    real(kind=dp), intent(out) :: epsilon(nz)
    type(simulation_config), intent(in) :: cfg
    integer :: iz, ilayer
    integer, allocatable :: layer_index(:)
    call map_layer_to_grid(layer_index, cfg, nz)
    epsilon = 12.90_dp
    do iz = 1, nz
      ilayer = layer_index(iz)
      if (ilayer > 0) then
        if (cfg%params(ilayer)%eps0 > 0.0_dp) then
          epsilon(iz) = cfg%params(ilayer)%eps0
        end if
      end if
    end do
    deallocate(layer_index)
  end subroutine build_epsilon


  ! ------------------------------------------------------------------
  ! Build doping charge density array (ND - NA) in cm^-3
  ! ------------------------------------------------------------------
  subroutine build_doping_charge(rho_doping, cfg, nz)
    integer, intent(in) :: nz
    real(kind=dp), intent(out) :: rho_doping(nz)
    type(simulation_config), intent(in) :: cfg
    integer :: iz, ilayer
    integer, allocatable :: layer_index(:)
    real(kind=dp) :: sigma, amplitude

    rho_doping = 0.0_dp
    if (.not. allocated(cfg%doping)) return
    call map_layer_to_grid(layer_index, cfg, nz)
    do iz = 1, nz
      ilayer = layer_index(iz)
      if (ilayer > 0) then
        if (cfg%doping(ilayer)%dtype == 'delta') then
          ! Gaussian delta-doping profile
          sigma = cfg%doping(ilayer)%delta_fwhm / (2.0_dp * sqrt(2.0_dp * log(2.0_dp)))
          amplitude = cfg%doping(ilayer)%NS * 1.0e11_dp / &
            & (sigma * 1.0e-8_dp * sqrt(2.0_dp * pi_dp))
          rho_doping(iz) = amplitude * exp(-0.5_dp * &
            & ((cfg%z(iz) - cfg%doping(ilayer)%delta_pos) / sigma)**2)
        else
          ! Uniform doping (existing behavior)
          rho_doping(iz) = cfg%doping(ilayer)%ND - cfg%doping(ilayer)%NA
        end if
      end if
    end do
    deallocate(layer_index)
  end subroutine build_doping_charge


  ! ------------------------------------------------------------------
  ! Map each grid point to its layer index (1-based, 0 = unmapped)
  ! ------------------------------------------------------------------
  subroutine map_layer_to_grid(layer_index, cfg, nz)
    integer, allocatable, intent(out) :: layer_index(:)
    type(simulation_config), intent(in) :: cfg
    integer, intent(in) :: nz
    integer :: iz, ilayer
    allocate(layer_index(nz))
    layer_index = 0
    do ilayer = 1, cfg%num_layers
      do iz = cfg%int_start_pos(ilayer), cfg%int_end_pos(ilayer)
        if (iz >= 1 .and. iz <= nz) then
          layer_index(iz) = ilayer
        end if
      end do
    end do
  end subroutine map_layer_to_grid


  ! ------------------------------------------------------------------
  ! Build 2D dielectric constant array from wire grid material_id
  ! Returns epsilon(nx, ny) reshaped from flat grid%material_id(:).
  ! ------------------------------------------------------------------
  subroutine build_epsilon_2d(epsilon, grid, params)
    real(kind=dp), allocatable, intent(out) :: epsilon(:,:)
    type(spatial_grid), intent(in) :: grid
    type(paramStruct), intent(in)  :: params(:)

    integer :: nx, ny, ix, iy, ij, mid
    real(kind=dp) :: eps_val

    nx = grid%nx
    ny = grid%ny
    allocate(epsilon(nx, ny))

    do iy = 1, ny
      do ix = 1, nx
        ij = (iy - 1) * nx + ix
        mid = grid%material_id(ij)
        if (mid > 0 .and. mid <= size(params)) then
          eps_val = params(mid)%eps0
          if (eps_val > 0.0_dp) then
            epsilon(ix, iy) = eps_val
          else
            epsilon(ix, iy) = 12.90_dp
          end if
        else
          epsilon(ix, iy) = 12.90_dp
        end if
      end do
    end do
  end subroutine build_epsilon_2d


  ! ------------------------------------------------------------------
  ! Build 2D doping charge density (ND - NA) in cm^-3 from wire grid.
  ! Returns rho_doping(nx, ny) reshaped from flat grid%material_id(:).
  ! ------------------------------------------------------------------
  subroutine build_doping_charge_2d(rho_doping, grid, doping)
    real(kind=dp), allocatable, intent(out) :: rho_doping(:,:)
    type(spatial_grid), intent(in) :: grid
    type(doping_spec), intent(in)  :: doping(:)

    integer :: nx, ny, ix, iy, ij, mid
    logical :: warned

    nx = grid%nx
    ny = grid%ny
    allocate(rho_doping(nx, ny))
    rho_doping = 0.0_dp
    warned = .false.

    do iy = 1, ny
      do ix = 1, nx
        ij = (iy - 1) * nx + ix
        mid = grid%material_id(ij)
        if (mid > 0 .and. mid <= size(doping)) then
          if (doping(mid)%dtype == 'delta' .and. .not. warned) then
            print *, 'Warning: delta-doping ignored in 2D wire cross-section.'
            print *, '  Delta-doping is a z-profile; wire SC uses cross-section doping only.'
            warned = .true.
          end if
          rho_doping(ix, iy) = doping(mid)%ND - doping(mid)%NA
        end if
      end do
    end do
  end subroutine build_doping_charge_2d

end module sc_loop
