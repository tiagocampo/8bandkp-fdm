module simulation_setup_mod

  use definitions, only: NUM_VB_STATES, conf_direction, dp, &
    grid_ngrid, simulation_config, spatial_grid, wavevector, resolve_solver_defaults
  use hamiltonianConstructor
  use confinement_init, only: confinementInitialization, confinementInitialization_2d, &
    & confinementInitialization_landau
  use hamiltonian_wire, only: wire_workspace, wire_workspace_free, &
    & wire_coo_cache, wire_coo_cache_free, ZB8bandGeneralized, &
    & build_velocity_matrices
  use hamiltonian_qw, only: qw_workspace, qw_workspace_free, ZB8bandQW_csr
  use strain_solver, only: compute_strain, compute_bir_pikus_blocks, &
    & strain_result, strain_result_free
  use sc_loop, only: self_consistent_loop, self_consistent_loop_wire
  use eigensolver, only: eigensolver_base, make_eigensolver, eigensolver_config, &
    & dense_lapack_solver_t, &
    & eigensolver_result, eigensolver_result_free, apply_solver_window, &
    & EIGEN_MODE_FULL, EIGEN_MODE_INDEX, EIGEN_MODE_ENERGY, eigensolver_config_validate, &
    & select_certified_dense_eigenpairs, select_certified_sparse_eigenpairs
  use utils
  use sparse_matrices
  use velocity_observables, only: velocity_operator, velocity_operator_free, &
    velocity_operator_from_csr, velocity_adapter_name, require_valid_velocity_operator
  use geometry, only: init_wire_from_config

  implicit none

  private
  public :: simulation_setup
  public :: simulation_setup_init, simulation_setup_free
  public :: setup_build_H, setup_solve_gamma_point
  public :: setup_build_velocity_matrices, setup_build_optical_velocity_matrices_at_k
  public :: thread_workspace
  public :: eigen_mode_from_string
  public :: derive_eigensolver

  type :: simulation_setup
    character(len=8) :: confinement = 'none'
    logical :: has_strain = .false.
    logical :: sc_was_run = .false.
    real(kind=dp) :: fermi_level = 0.0_dp
    real(kind=dp), allocatable :: profile(:,:)
    real(kind=dp), allocatable :: kpterms(:,:,:)
    integer :: N = 0
    integer :: il = 0
    integer :: iuu = 0
    complex(kind=dp), allocatable :: HT(:,:)
    complex(kind=dp), allocatable :: work(:)
    real(kind=dp), allocatable :: rwork(:)
    integer, allocatable :: iwork(:)
    integer :: lwork = 0
    type(csr_matrix) :: vel(3)
    ! The QW optical sweep retains the minus-side finite-difference buffer.
    complex(kind=dp), allocatable :: optical_h_minus(:,:)
    logical :: vel_built = .false.
    type(velocity_operator), allocatable :: velocity(:)
    logical :: velocity_observables_built = .false.
    real(kind=dp), allocatable    :: profile_2d(:,:)
    type(csr_matrix), allocatable :: kpterms_2d(:)
    type(csr_matrix), allocatable :: HT_csr_ptr
    type(wire_coo_cache), allocatable :: coo_cache_ptr
    type(wire_workspace), allocatable :: wire_ws_ptr
    type(qw_workspace), allocatable  :: qw_ws_ptr
    type(eigensolver_config)      :: eigen_cfg
    class(eigensolver_base), allocatable :: eigen_solver
    integer :: Ngrid = 0, Ntot = 0, nev_wire = 0
    logical :: was_freed = .false.
    logical :: qw_sparse = .false.
  contains
    final :: simulation_setup_finalize
  end type simulation_setup

  type :: thread_workspace
    type(csr_matrix) :: HT_step
    type(eigensolver_config) :: cfg
    class(eigensolver_base), allocatable :: solver
  contains
    final :: thread_workspace_finalize
  end type thread_workspace

contains

  ! ------------------------------------------------------------------
  ! Map a resolved UPPERCASE mode string ('FULL'/'INDEX'/'ENERGY') from
  ! resolve_solver_defaults to its EIGEN_MODE_* integer constant. Single
  ! mapping point shared by every dispatch block (bulk/qw/wire/landau) and
  ! by main.f90's band-structure sweep, so the (method,mode) resolution is
  ! defined in exactly one place (defs.f90) and the string->int mapping in
  ! exactly one place (here). Returns EIGEN_MODE_FULL on any unrecognized
  ! string (the safe all-eigenvalues default).
  ! ------------------------------------------------------------------
  pure function eigen_mode_from_string(s) result(mode_int)
    character(len=*), intent(in) :: s
    integer :: mode_int

    select case (trim(adjustl(s)))
    case ('INDEX')
      mode_int = EIGEN_MODE_INDEX
    case ('ENERGY')
      mode_int = EIGEN_MODE_ENERGY
    case default
      mode_int = EIGEN_MODE_FULL
    end select
  end function eigen_mode_from_string

  ! ------------------------------------------------------------------
  ! derive_eigensolver: the SINGLE entry point that turns a parsed
  ! [solver] config + a geometry-shaped band window into a built,
  ! validated eigensolver_config and the constructed solver object.
  !
  ! This is the derivation seam for issue #02 (architecture-deepening).
  ! It owns the config ASSEMBLY: calling the method-aware AUTO resolver
  ! (resolve_solver_defaults, defs.f90, ADR 0004) for method/mode, mapping
  ! the mode string to its integer constant, nev/il/iu bookkeeping, the
  ! [solver] window/subspace propagation, validation, and construction.
  !
  ! Two layers, not two functions racing to own AUTO:
  !   - resolve_solver_defaults (defs.f90) owns the (method,mode) contract
  !     and the no-invalid-combo invariant. This routine CALLS it; it does
  !     not reimplement or move it.
  !   - derive_eigensolver owns everything else (nev/il/iu, emin/emax/m0
  !     propagation, validate, construct).
  !
  ! All four confinement dispatch blocks (bulk/QW/wire/Landau) and the
  ! band-structure sweep cross this seam, so they cannot drift apart.
  !
  ! Bit-identical to the prior per-block assembly on every shipped
  ! configuration: DENSE backends ignore emin/emax/m0, so propagating
  ! them uniformly is harmless; the conditional emin/emax propagation
  ! preserves the eigensolver_config type default [-1,+1] eV when the
  ! user left the window at the parser's [0,0] auto-sentinel. Geometry-
  ! specific Hamiltonian construction (e.g. the wire's preliminary CSR
  ! build to estimate the FEAST energy window) stays in each dispatch
  ! block — it is not config derivation.
  !
  ! Inputs:
  !   cfg       — parsed simulation_config (only confinement + solver
  !               sub-config are read).
  !   N, il, iu — geometry-shaped matrix dimension and requested band
  !               window (computed by each caller from cfg%grid / cfg%bands).
  !   nev       — number of eigenvalues to compute in the window.
  ! Outputs:
  !   eigen_cfg — built, validated eigensolver_config.
  !   solver    — optional constructed polymorphic solver (backend fixed).
  ! ------------------------------------------------------------------
  subroutine derive_eigensolver(cfg, N, il, iu, nev, eigen_cfg, solver)
    type(simulation_config), intent(in) :: cfg
    integer, intent(in) :: N, il, iu, nev
    type(eigensolver_config), intent(out) :: eigen_cfg
    class(eigensolver_base), allocatable, intent(out), optional :: solver

    character(len=10) :: res_method, res_mode

    ! --- Method/mode via the method-aware AUTO resolver (ADR 0004) ---
    call resolve_solver_defaults(cfg%confinement, cfg%solver%method, cfg%solver%mode, &
                                 res_method, res_mode)
    eigen_cfg%method = res_method
    eigen_cfg%mode   = eigen_mode_from_string(res_mode)

    ! --- Geometry-shaped band window (caller-computed) ---
    ! N is the total matrix dimension (defensive clamp on nev; a no-op for
    ! every current caller, which already passes nev <= N).
    eigen_cfg%nev = min(nev, N)
    eigen_cfg%il  = il
    eigen_cfg%iu  = iu

    ! --- [solver] window/subspace propagation ---
    ! m0 is FEAST-only (DENSE ignores it); propagate unconditionally.
    eigen_cfg%m0 = cfg%solver%m0
    ! emin/emax: propagate only when the user set a window, so the
    ! eigensolver_config type default [-1,+1] eV is kept when the parser
    ! left the window at its [0,0] auto-sentinel.
    if (cfg%solver%emin /= 0.0_dp .or. cfg%solver%emax /= 0.0_dp) then
      eigen_cfg%emin = cfg%solver%emin
      eigen_cfg%emax = cfg%solver%emax
    end if

    ! --- Validate + construct ---
    call eigensolver_config_validate(eigen_cfg)
    if (present(solver)) solver = make_eigensolver(eigen_cfg)
  end subroutine derive_eigensolver

  subroutine simulation_setup_init(cfg, setup, strain_out, sc_phi_out, sc_ne_out, sc_nh_out, skip_sc, &
      fermi_level_out, converged_out, iterations_out, delta_phi_out, candidate_count_max_out)
    type(simulation_config), intent(inout) :: cfg
    type(simulation_setup), intent(inout) :: setup
    type(strain_result), intent(out), optional, allocatable :: strain_out
    real(kind=dp), allocatable, intent(out), optional :: sc_phi_out(:,:), sc_ne_out(:,:), sc_nh_out(:,:)
    logical, intent(in), optional :: skip_sc
    real(kind=dp), intent(out), optional :: fermi_level_out
    logical, intent(out), optional :: converged_out
    integer, intent(out), optional :: iterations_out
    real(kind=dp), intent(out), optional :: delta_phi_out
    integer, intent(out), optional :: candidate_count_max_out

    integer :: Ngrid_local, Ntot_local, nev, wire_iu
    character(len=10) :: wire_method, wire_mode
    real(kind=dp), allocatable :: eig_tmp(:,:)
    logical :: do_skip_sc

    do_skip_sc = .false.
    if (present(skip_sc)) do_skip_sc = skip_sc

    setup%confinement = cfg%confinement
    setup%has_strain = .false.
    setup%sc_was_run = .false.
    setup%fermi_level = 0.0_dp
    setup%vel_built = .false.
    setup%velocity_observables_built = .false.
    setup%was_freed = .false.
    if (present(fermi_level_out)) fermi_level_out = 0.0_dp
    if (present(converged_out)) converged_out = .false.
    if (present(iterations_out)) iterations_out = 0
    if (present(delta_phi_out)) delta_phi_out = 0.0_dp
    if (present(candidate_count_max_out)) candidate_count_max_out = 0

    select case(trim(cfg%confinement))
    case('bulk')
      setup%N = 8
      setup%il = 1
      setup%iuu = 8
      setup%lwork = 0
      ! --- Build solver via the single derivation seam (issue #02). ---
      call derive_eigensolver(cfg, N=8, il=1, iu=8, nev=8, &
                              eigen_cfg=setup%eigen_cfg, solver=setup%eigen_solver)

    case('qw')
      setup%N = cfg%grid%npoints() * 8
      setup%il = cfg%bands%num_vb + 1
      setup%iuu = setup%N
      allocate(setup%kpterms(grid_ngrid(cfg%grid), grid_ngrid(cfg%grid), 10))
      setup%kpterms = 0.0_dp
      call confinementInitialization(cfg, setup%profile, setup%kpterms)
      if (cfg%external_field%enabled .and. cfg%external_field%type == "EF") then
        call externalFieldSetup_electricField(setup%profile, cfg%external_field%value, &
          cfg%totalSize, cfg%z)
      end if
      if (cfg%strain%enabled) then
        block
          type(strain_result), allocatable :: strain_local
          real(kind=dp) :: a0_ref
          allocate(strain_local)
          a0_ref = cfg%params(1)%a0
          call compute_strain(cfg%grid, cfg%params, cfg%grid%material_id, &
            cfg%strain, a0_ref, strain_local)
          call compute_bir_pikus_blocks(strain_local, cfg%params, &
            cfg%grid%material_id, cfg%grid, cfg%strain_blocks)
          if (present(strain_out)) then
            call move_alloc(strain_local, strain_out)
          else
            call strain_result_free(strain_local)
          end if
          setup%has_strain = .true.
        end block
      end if
      if (cfg%sc%enabled == 1 .and. .not. do_skip_sc) then
        block
          complex(kind=dp), allocatable :: eigv_sc(:,:,:)
          real(kind=dp), allocatable :: sc_ne_local(:), sc_nh_local(:)
          type(wavevector), allocatable :: smallk_arr(:)
          allocate(smallk_arr(1))
          smallk_arr(1)%kx = 0.0_dp
          smallk_arr(1)%ky = 0.0_dp
          smallk_arr(1)%kz = 0.0_dp
          allocate(eigv_sc(1, 1, 1))
          allocate(setup%HT(setup%N, setup%N))
          allocate(eig_tmp(setup%N, 1))
          call self_consistent_loop(setup%profile, cfg, setup%kpterms, &
            setup%HT, eig_tmp, eigv_sc, &
            smallk_arr, setup%N, 1, setup%N, &
            n_electron_out=sc_ne_local, n_hole_out=sc_nh_local, &
            fermi_level_out=setup%fermi_level)
          setup%sc_was_run = .true.
          if (allocated(eigv_sc)) deallocate(eigv_sc)
          if (allocated(sc_ne_local)) deallocate(sc_ne_local)
          if (allocated(sc_nh_local)) deallocate(sc_nh_local)
          if (allocated(eig_tmp)) deallocate(eig_tmp)
          if (allocated(smallk_arr)) deallocate(smallk_arr)
        end block
      end if
      ! --- Build solver via the single derivation seam (issue #02). ---
      ! QW: nev is the window count (clamped to N); il/iu the band window.
      call derive_eigensolver(cfg, N=setup%N, il=setup%il, iu=setup%iuu, &
                              nev=min(setup%iuu - setup%il + 1, setup%N), &
                              eigen_cfg=setup%eigen_cfg, solver=setup%eigen_solver)

      ! --- QW sparse path: if FEAST requested, set up CSR builder ---
      if (trim(setup%eigen_cfg%method) == 'FEAST') then
        setup%qw_sparse = .true.
        allocate(setup%qw_ws_ptr)
        allocate(setup%HT_csr_ptr)
        ! Build preliminary CSR Hamiltonian at k=0 to estimate FEAST window.
        ! This is geometry-specific Hamiltonian construction (not config
        ! derivation), so it stays here rather than in derive_eigensolver.
        block
          type(csr_matrix) :: HT_csr_tmp
          call ZB8bandQW_csr(HT_csr_tmp, wavevector(0.0_dp, 0.0_dp, 0.0_dp), &
            setup%profile, setup%kpterms, cfg, ws=setup%qw_ws_ptr)
          call apply_solver_window(HT_csr_tmp, &
            user_emin=cfg%solver%emin, user_emax=cfg%solver%emax, &
            emin_out=setup%eigen_cfg%emin, emax_out=setup%eigen_cfg%emax)
          if (cfg%solver%emin == 0.0_dp .and. cfg%solver%emax == 0.0_dp) then
            print *, '  Auto FEAST window (QW): [', setup%eigen_cfg%emin, ',', setup%eigen_cfg%emax, ']'
          end if
          call csr_free(HT_csr_tmp)
        end block
        call eigensolver_config_validate(setup%eigen_cfg)
        setup%eigen_solver = make_eigensolver(setup%eigen_cfg)
      else if (.not. allocated(setup%HT)) then
        allocate(setup%HT(setup%N, setup%N))
      end if
      if (allocated(setup%HT)) setup%HT = 0.0_dp

    case('wire')
      if (.not. allocated(cfg%grid%x)) call init_wire_from_config(cfg)
      call confinementInitialization_2d(cfg%grid, cfg%params, cfg%wire%regions, &
        setup%profile_2d, setup%kpterms_2d, cfg%FDorder)
      if (cfg%strain%enabled) then
        block
          type(strain_result), allocatable :: strain_local
          real(kind=dp) :: a0_ref
          allocate(strain_local)
          a0_ref = cfg%params(1)%a0
          call compute_strain(cfg%grid, cfg%params, cfg%grid%material_id, &
            cfg%strain, a0_ref, strain_local)
          call compute_bir_pikus_blocks(strain_local, cfg%params, &
            cfg%grid%material_id, cfg%grid, cfg%strain_blocks)
          if (present(strain_out)) then
            call move_alloc(strain_local, strain_out)
          else
            call strain_result_free(strain_local)
          end if
          setup%has_strain = .true.
        end block
      end if
      Ngrid_local = grid_ngrid(cfg%grid)
      Ntot_local = 8 * Ngrid_local
      setup%Ngrid = Ngrid_local
      setup%Ntot = Ntot_local
      setup%N = Ntot_local
      setup%il = 1
      setup%iuu = Ntot_local
      nev = cfg%bands%num_cb + cfg%bands%num_vb
      if (nev > Ntot_local) nev = Ntot_local
      setup%nev_wire = nev
      ! --- Build solver via the single derivation seam (issue #02). ---
      ! Wire: FEAST native, AUTO mode -> ENERGY. DENSE INDEX retains an
      ! explicit [1:nev] contract while FULL/ENERGY use their native shape.
      wire_iu = Ntot_local
      call resolve_solver_defaults(cfg%confinement, cfg%solver%method, cfg%solver%mode, &
        wire_method, wire_mode)
      if (trim(wire_mode) == 'INDEX') then
        wire_iu = nev
        setup%iuu = wire_iu
      end if
      call derive_eigensolver(cfg, N=Ntot_local, il=1, iu=wire_iu, nev=nev, &
                              eigen_cfg=setup%eigen_cfg, solver=setup%eigen_solver)
      allocate(setup%HT_csr_ptr)
      allocate(setup%coo_cache_ptr)
      allocate(setup%wire_ws_ptr)
      ! Build preliminary Hamiltonian at kz=0 to estimate FEAST energy window.
      ! This is geometry-specific Hamiltonian construction (not config
      ! derivation), so it stays here rather than in derive_eigensolver.
      call ZB8bandGeneralized(setup%HT_csr_ptr, 0.0_dp, setup%profile_2d, &
        setup%kpterms_2d, cfg, ws=setup%wire_ws_ptr)
      call apply_solver_window(setup%HT_csr_ptr, &
        user_emin=cfg%solver%emin, user_emax=cfg%solver%emax, &
        emin_out=setup%eigen_cfg%emin, emax_out=setup%eigen_cfg%emax)
      if (cfg%solver%emin == 0.0_dp .and. cfg%solver%emax == 0.0_dp) then
        print *, '  Auto FEAST window: [', setup%eigen_cfg%emin, ',', setup%eigen_cfg%emax, ']'
        if (trim(setup%eigen_cfg%method) == 'FEAST' .and. cfg%solver%m0 == 0) then
          ! The auto window is the Gershgorin envelope of the complete
          ! spectrum.  A strict consumer can accept it only when FEAST's
          ! subspace is large enough to establish full global coverage;
          ! the default 2*nev subspace is not such a proof for a broad
          ! wire spectrum.
          setup%eigen_cfg%m0 = Ntot_local
        end if
      end if
      ! Free CSR data but preserve COO cache for fast rebuild by apps
      call csr_free(setup%HT_csr_ptr)
      call eigensolver_config_validate(setup%eigen_cfg)
      setup%eigen_solver = make_eigensolver(setup%eigen_cfg)
      if (cfg%sc%enabled == 1 .and. .not. do_skip_sc) then
        block
          integer :: nk_sc, nev_sc
          real(kind=dp), allocatable :: eig_sc(:,:)
          complex(kind=dp), allocatable :: eigv_sc(:,:,:)
          real(kind=dp), allocatable :: sc_phi(:,:), sc_ne(:,:), sc_nh(:,:)
          real(kind=dp) :: sc_fermi, sc_delta_phi
          integer :: sc_iterations
          integer :: sc_candidate_count_max
          logical :: sc_converged
          nk_sc = cfg%sc%num_kpar
          if (mod(nk_sc, 2) == 0) nk_sc = nk_sc - 1
          nev_sc = nev
          allocate(eig_sc(nev_sc, nk_sc))
          allocate(eigv_sc(Ntot_local, nev_sc, nk_sc))
          eig_sc = 0.0_dp
          eigv_sc = cmplx(0.0_dp, 0.0_dp, kind=dp)
          call self_consistent_loop_wire(setup%profile_2d, cfg, &
            setup%kpterms_2d, cfg%grid, &
            setup%coo_cache_ptr, setup%eigen_cfg, eig_sc, eigv_sc, &
            phi_out=sc_phi, n_electron_out=sc_ne, n_hole_out=sc_nh, &
            fermi_level_out=sc_fermi, converged_out=sc_converged, &
            iterations_out=sc_iterations, delta_phi_out=sc_delta_phi, &
            candidate_count_max_out=sc_candidate_count_max)
          setup%fermi_level = sc_fermi
          if (present(fermi_level_out)) fermi_level_out = sc_fermi
          if (present(converged_out)) converged_out = sc_converged
          if (present(iterations_out)) iterations_out = sc_iterations
          if (present(delta_phi_out)) delta_phi_out = sc_delta_phi
          if (present(candidate_count_max_out)) candidate_count_max_out = sc_candidate_count_max
          setup%sc_was_run = .true.
          deallocate(eig_sc, eigv_sc)
          if (present(sc_phi_out)) then
            call move_alloc(sc_phi, sc_phi_out)
          else
            if (allocated(sc_phi)) deallocate(sc_phi)
          end if
          if (present(sc_ne_out)) then
            call move_alloc(sc_ne, sc_ne_out)
          else
            if (allocated(sc_ne)) deallocate(sc_ne)
          end if
          if (present(sc_nh_out)) then
            call move_alloc(sc_nh, sc_nh_out)
          else
            if (allocated(sc_nh)) deallocate(sc_nh)
          end if
          call wire_coo_cache_free(setup%coo_cache_ptr)
          call wire_workspace_free(setup%wire_ws_ptr)
        end block
      end if

    case('landau')
      setup%N = cfg%landau%nx * 8
      setup%il = NUM_VB_STATES * cfg%landau%nx - cfg%bands%num_vb + 1
      setup%iuu = NUM_VB_STATES * cfg%landau%nx + cfg%bands%num_cb
      allocate(setup%kpterms(cfg%landau%nx, cfg%landau%nx, 10))
      setup%kpterms = 0.0_dp
      call confinementInitialization_landau(cfg%grid%x, cfg%material_names(1:1), &
        cfg%params(1:1), setup%profile, setup%kpterms, cfg%FDorder)
      allocate(setup%HT(setup%N, setup%N))
      setup%HT = 0.0_dp
      ! --- Build solver via the single derivation seam (issue #02). ---
      ! Landau: DENSE native; AUTO mode -> INDEX (explicit mode honored).
      call derive_eigensolver(cfg, N=setup%N, il=setup%il, iu=setup%iuu, &
                              nev=setup%iuu - setup%il + 1, &
                              eigen_cfg=setup%eigen_cfg, solver=setup%eigen_solver)

    case default
      print *, 'Error: simulation_setup_init unsupported confinement=', cfg%confinement
      error stop 'simulation_setup_init: unsupported confinement'
    end select
  end subroutine simulation_setup_init

  subroutine setup_build_H(setup, cfg, kvec, HT_out)
    type(simulation_setup), intent(inout) :: setup
    type(simulation_config), intent(in) :: cfg
    type(wavevector), intent(in) :: kvec
    complex(kind=dp), intent(inout), contiguous, optional :: HT_out(:,:)

    select case(setup%confinement)
    case('bulk')
      if (.not. present(HT_out)) then
        print *, 'Error: setup_build_H bulk requires HT_out'
        error stop 'setup_build_H: bulk requires HT_out'
      end if
      call ZB8bandBulk(HT_out, kvec, cfg%params(1), cfg=cfg)
    case('qw')
      if (setup%qw_sparse) then
        call ZB8bandQW_csr(setup%HT_csr_ptr, kvec, setup%profile, &
          setup%kpterms, cfg, ws=setup%qw_ws_ptr)
      else
        if (.not. present(HT_out)) then
          print *, 'Error: setup_build_H QW requires HT_out'
          error stop 'setup_build_H: QW requires HT_out'
        end if
        call ZB8bandQW(HT_out, kvec, setup%profile, setup%kpterms, cfg=cfg)
      end if
    case('wire')
      call ZB8bandGeneralized(setup%HT_csr_ptr, kvec%kz, &
        setup%profile_2d, setup%kpterms_2d, cfg, ws=setup%wire_ws_ptr)
    case('landau')
      if (.not. present(HT_out)) then
        print *, 'Error: setup_build_H landau requires HT_out'
        error stop 'setup_build_H: landau requires HT_out'
      end if
      call ZB8bandLandau(HT_out, kvec, setup%profile, setup%kpterms, &
        cfg%grid%x, cfg=cfg)
    case default
      print *, 'Error: setup_build_H unsupported confinement=', setup%confinement
      error stop 'setup_build_H: unsupported confinement'
    end select
  end subroutine setup_build_H

  subroutine setup_solve_gamma_point(setup, cfg, kvec, evals, evecs, solver_result)
    type(simulation_setup), intent(inout) :: setup
    type(simulation_config), intent(in) :: cfg
    type(wavevector), intent(in) :: kvec
    real(kind=dp), intent(out), contiguous :: evals(:)
    complex(kind=dp), intent(out), contiguous :: evecs(:,:)
    type(eigensolver_result), intent(out), optional :: solver_result

    type(eigensolver_result) :: result
    type(eigensolver_config) :: full_cfg
    real(kind=dp), allocatable :: certified_values(:)
    complex(kind=dp), allocatable :: certified_vectors(:,:)
    character(len=512) :: certification_diagnostic
    integer :: nev_out
    logical :: is_feast, certification_ok

    ! This subroutine returns ALL eigenvalues/eigenvectors — the COMPLETE
    ! spectrum. It is the g-factor Gamma-point solver: its only caller is
    ! the g-factor app (main_gfactor.f90), which feeds the full spectrum
    ! to Lowdin (quasi-degenerate) partitioning regardless of the stored
    ! eigen_cfg that may use INDEX mode for k-sweep filtering. The name
    ! reflects that role (issue #02).
    !
    ! Mode selection is backend-aware (issue #08, ADR 0005):
    !   - DENSE backend: FULL mode (LAPACK zheev returns every eigenvalue).
    !   - FEAST backend: ENERGY mode with a window set by the dispersion-
    !     aware window authority (apply_solver_window / asw_single) to the
    !     Gershgorin-envelope bound of the Hamiltonian at this k-point.
    !     That bound brackets the ENTIRE spectrum, so FEAST — a partial-
    !     spectrum contour solver — returns all 8N eigenvalues and Lowdin
    !     sees the full subspace. FEAST+INDEX is rejected up front at
    !     validate() (I15) and never reaches here.
    full_cfg = setup%eigen_cfg
    full_cfg%nev = setup%N
    full_cfg%il = 1
    full_cfg%iu = setup%N
    is_feast = (index(setup%eigen_solver%backend_name(), 'FEAST') /= 0)
    if (is_feast) then
      full_cfg%mode = EIGEN_MODE_ENERGY
    else
      full_cfg%mode = EIGEN_MODE_FULL
    end if

    select case(setup%confinement)
    case('bulk')
      if (.not. allocated(setup%HT)) allocate(setup%HT(8, 8))
      setup%HT = 0.0_dp
      call ZB8bandBulk(setup%HT, kvec, cfg%params(1), cfg=cfg)
      call setup%eigen_solver%solve_dense(setup%HT, full_cfg, result)
      call select_certified_dense_eigenpairs(setup%HT, result, 1, setup%N, &
        certified_values, certified_vectors, certification_ok, certification_diagnostic, &
        context='geometry=bulk point=Gamma')
      if (.not. certification_ok) then
        print *, 'Error: ' // trim(certification_diagnostic)
        error stop 'setup_solve_gamma_point: bulk dense eigenpair certification failed'
      end if
      nev_out = size(certified_values)
      evals(1:nev_out) = certified_values
      evecs(:, 1:nev_out) = certified_vectors
      deallocate(certified_values, certified_vectors)
      if (present(solver_result)) solver_result = result
      call eigensolver_result_free(result)

    case('qw')
      if (setup%qw_sparse) then
        call ZB8bandQW_csr(setup%HT_csr_ptr, kvec, setup%profile, &
          setup%kpterms, cfg, ws=setup%qw_ws_ptr)
        if (is_feast) then
          ! Full-spectrum window via the window authority so FEAST returns
          ! all 8N eigenvalues. asw_single honors a user-set window
          ! (nonzero emin/emax); otherwise derives the Gershgorin-envelope
          ! bound from this single-k CSR. nev = N and m0 = N let the
          ! FEAST subspace hold the entire spectrum (the info=3 retry
          ! loop in solve_feast also grows M0 up to N).
          full_cfg%nev = setup%N
          full_cfg%m0  = setup%N
          call apply_solver_window(setup%HT_csr_ptr, &
            user_emin=cfg%solver%emin, user_emax=cfg%solver%emax, &
            emin_out=full_cfg%emin, emax_out=full_cfg%emax)
          call eigensolver_config_validate(full_cfg)
        end if
        call setup%eigen_solver%solve_sparse(setup%HT_csr_ptr, full_cfg, result)
        call select_certified_sparse_eigenpairs(setup%HT_csr_ptr, result, 1, setup%N, &
          certified_values, certified_vectors, certification_ok, certification_diagnostic, &
          context='geometry=QW point=Gamma')
        if (.not. certification_ok) then
          print *, 'Error: ' // trim(certification_diagnostic)
          error stop 'setup_solve_gamma_point: QW sparse eigenpair certification failed'
        end if
        nev_out = size(certified_values)
        evals(1:nev_out) = certified_values
        evecs(:, 1:nev_out) = certified_vectors
        deallocate(certified_values, certified_vectors)
        if (present(solver_result)) solver_result = result
        call eigensolver_result_free(result)
      else
        setup%HT = 0.0_dp
        call ZB8bandQW(setup%HT, kvec, setup%profile, setup%kpterms, cfg=cfg)
        block
          type(dense_lapack_solver_t) :: gamma_solver
          ! The one-point solve leaves the complete result in caller-owned arrays.
          call gamma_solver%solve_dense(setup%HT, full_cfg, result)
        end block
        call select_certified_dense_eigenpairs(setup%HT, result, 1, setup%N, &
          certified_values, certified_vectors, certification_ok, certification_diagnostic, &
          context='geometry=QW point=Gamma')
        if (.not. certification_ok) then
          print *, 'Error: ' // trim(certification_diagnostic)
          error stop 'setup_solve_gamma_point: QW dense eigenpair certification failed'
        end if
        nev_out = size(certified_values)
        evals(1:nev_out) = certified_values
        evecs(:, 1:nev_out) = certified_vectors
        deallocate(certified_values, certified_vectors)
        if (present(solver_result)) solver_result = result
        call eigensolver_result_free(result)
      end if

    case default
      error stop 'setup_solve_gamma_point: unsupported confinement'
    end select
  end subroutine setup_solve_gamma_point

  subroutine setup_build_velocity_matrices(setup, cfg, optical_route)
    type(simulation_setup), intent(inout) :: setup
    type(simulation_config), intent(in) :: cfg
    logical, intent(in), optional :: optical_route
    complex(kind=dp), allocatable :: vel_dense(:,:)
    type(csr_matrix) :: H_csr_tmp
    type(csr_matrix) :: comm_vel(3)
    type(wavevector) :: kv_g
    character(len=1) :: axis
    character(len=24) :: adapter
    integer :: i
    logical :: use_optical_route

    use_optical_route = .false.
    if (present(optical_route)) use_optical_route = optical_route

    if (setup%confinement == 'wire') then
      if (.not. allocated(setup%HT_csr_ptr%rowptr)) then
        print *, 'Error: call setup_build_H before setup_build_velocity_matrices for wire'
        error stop 'setup_build_velocity_matrices: call setup_build_H first for wire'
      end if
    end if

    select case(setup%confinement)
    case('bulk')
      allocate(vel_dense(8, 8))
      vel_dense = 0.0_dp; kv_g%kx = 1.0_dp; kv_g%ky = 0.0_dp; kv_g%kz = 0.0_dp
      call ZB8bandBulk(vel_dense, kv_g, cfg%params(1), cfg=cfg, g='g')
      call dense_to_csr(setup%vel(1), vel_dense)
      vel_dense = 0.0_dp; kv_g%kx = 0.0_dp; kv_g%ky = 1.0_dp; kv_g%kz = 0.0_dp
      call ZB8bandBulk(vel_dense, kv_g, cfg%params(1), cfg=cfg, g='g')
      call dense_to_csr(setup%vel(2), vel_dense)
      vel_dense = 0.0_dp; kv_g%kx = 0.0_dp; kv_g%ky = 0.0_dp; kv_g%kz = 1.0_dp
      call ZB8bandBulk(vel_dense, kv_g, cfg%params(1), cfg=cfg, g='g')
      call dense_to_csr(setup%vel(3), vel_dense)
      deallocate(vel_dense)
    case('qw')
      ! All QW components are k-derivatives of the Kane Hamiltonian.  In
      ! particular, v_z must come from dH/dkz: a finite-difference
      ! commutator -i[z,H] does not reproduce the canonical derivative on a
      ! discrete grid because [z,D_fd] is not the identity matrix.
      allocate(vel_dense(setup%N, setup%N))
      ! vel(1): dH/dkx
      vel_dense = 0.0_dp
      kv_g%kx = 1.0_dp; kv_g%ky = 0.0_dp; kv_g%kz = 0.0_dp
      call ZB8bandQW(vel_dense, kv_g, setup%profile, setup%kpterms, cfg=cfg, g='g')
      call csr_free(setup%vel(1))
      call dense_to_csr(setup%vel(1), vel_dense)
      ! vel(2): dH/dky
      vel_dense = 0.0_dp
      kv_g%kx = 0.0_dp; kv_g%ky = 1.0_dp; kv_g%kz = 0.0_dp
      call ZB8bandQW(vel_dense, kv_g, setup%profile, setup%kpterms, cfg=cfg, g='g')
      call csr_free(setup%vel(2))
      call dense_to_csr(setup%vel(2), vel_dense)
      if (use_optical_route) then
        ! ISBT spectra need the length-gauge-equivalent commutator
        ! -i[z,H].  Keep this optical observable separate from the
        ! canonical dH/dkz operator required by the QW g-factor route.
        vel_dense = 0.0_dp
        kv_g%kx = 0.0_dp; kv_g%ky = 0.0_dp; kv_g%kz = 0.0_dp
        call ZB8bandQW(vel_dense, kv_g, setup%profile, setup%kpterms, cfg=cfg)
        call dense_to_csr(H_csr_tmp, vel_dense)
        call build_velocity_matrices(H_csr_tmp, cfg%grid, comm_vel)
        call csr_free(setup%vel(3))
        call csr_clone_structure(comm_vel(3), setup%vel(3))
        setup%vel(3)%values = comm_vel(3)%values
        call csr_free(comm_vel(1))
        call csr_free(comm_vel(2))
        call csr_free(comm_vel(3))
        call csr_free(H_csr_tmp)
      else
        ! vel(3): dH/dkz (the confined canonical momentum operator)
        vel_dense = 0.0_dp
        kv_g%kx = 0.0_dp; kv_g%ky = 0.0_dp; kv_g%kz = 1.0_dp
        call ZB8bandQW(vel_dense, kv_g, setup%profile, setup%kpterms, cfg=cfg, g='g')
        call csr_free(setup%vel(3))
        call dense_to_csr(setup%vel(3), vel_dense)
      end if
      deallocate(vel_dense)
    case('wire')
      call build_velocity_matrices(setup%HT_csr_ptr, cfg%grid, setup%vel(1), setup%vel(2))
      call ZB8bandGeneralized(setup%vel(3), 1.0_dp, setup%profile_2d, &
        setup%kpterms_2d, cfg, g='g3')
    case default
      print *, 'Error: setup_build_velocity_matrices unsupported confinement=', setup%confinement
      error stop 'setup_build_velocity_matrices: unsupported confinement'
    end select

    call setup_refresh_velocity_observables(setup, use_optical_route, &
      'setup_build_velocity_matrices')
  end subroutine setup_build_velocity_matrices

  ! Build optical velocity operators from the Hamiltonian at kvec.  Free
  ! directions use centered differences of the full builders, while confined
  ! directions use the commutator with that same current Hamiltonian.
  subroutine setup_build_optical_velocity_matrices_at_k(setup, cfg, kvec)
    type(simulation_setup), intent(inout) :: setup
    type(simulation_config), intent(in) :: cfg
    type(wavevector), intent(in) :: kvec

    complex(kind=dp), allocatable :: velocity_dense(:,:)
    type(csr_matrix) :: H_plus, H_minus
    integer :: axis
    real(kind=dp), parameter :: h = 1.0e-6_dp

    select case (setup%confinement)
    case ('bulk')
      if (.not. allocated(setup%HT)) allocate(setup%HT(setup%N, setup%N))
      call ZB8bandBulk(setup%HT, kvec, cfg%params(1), cfg=cfg)
      allocate(velocity_dense(setup%N, setup%N))
      do axis = 1, 3
        call build_dense_velocity_difference(setup%confinement, cfg, kvec, axis, h, &
          velocity_dense, setup%profile, setup%kpterms)
        call csr_free(setup%vel(axis))
        call dense_to_csr(setup%vel(axis), velocity_dense)
      end do
      deallocate(velocity_dense)

    case ('qw')
      if (.not. allocated(setup%HT)) allocate(setup%HT(setup%N, setup%N))
      if (.not. allocated(setup%optical_h_minus)) allocate(setup%optical_h_minus(setup%N, setup%N))
      ! The commutator and the TRK consumer need H(k) only after x/y.
      ! Use the shared matrix for H(k+h) and the resulting derivative.
      do axis = 1, 2
        call build_dense_velocity_difference(setup%confinement, cfg, kvec, axis, h, &
          setup%HT, setup%profile, setup%kpterms, setup%optical_h_minus)
        call csr_free(setup%vel(axis))
        call dense_to_csr(setup%vel(axis), setup%HT)
      end do
      call ZB8bandQW(setup%HT, kvec, setup%profile, setup%kpterms, cfg=cfg)
      call dense_to_csr(H_plus, setup%HT)
      call csr_free(setup%vel(3))
      call build_qw_z_commutator(H_plus, cfg%grid, setup%vel(3))
      call csr_free(H_plus)

    case ('wire')
      call setup_build_H(setup, cfg, kvec)
      call ZB8bandGeneralized(H_plus, kvec%kz + h, setup%profile_2d, &
        setup%kpterms_2d, cfg, ws=setup%wire_ws_ptr)
      call ZB8bandGeneralized(H_minus, kvec%kz - h, setup%profile_2d, &
        setup%kpterms_2d, cfg, ws=setup%wire_ws_ptr)
      call csr_free(setup%vel(3))
      call csr_add(H_plus, H_minus, setup%vel(3), &
        alpha=cmplx(1.0_dp / (2.0_dp*h), 0.0_dp, kind=dp), &
        beta=cmplx(-1.0_dp / (2.0_dp*h), 0.0_dp, kind=dp))
      call csr_free(H_plus)
      call csr_free(H_minus)
      call setup_build_H(setup, cfg, kvec)
      call build_velocity_matrices(setup%HT_csr_ptr, cfg%grid, setup%vel(1), setup%vel(2))

    case default
      error stop 'setup_build_optical_velocity_matrices_at_k: unsupported confinement'
    end select

    call setup_refresh_velocity_observables(setup, .true., &
      'setup_build_optical_velocity_matrices_at_k')
  end subroutine setup_build_optical_velocity_matrices_at_k

  subroutine build_dense_velocity_difference(confinement, cfg, kvec, axis, h, &
      velocity_dense, profile, kpterms, h_minus_work)
    character(len=*), intent(in) :: confinement
    type(simulation_config), intent(in) :: cfg
    type(wavevector), intent(in) :: kvec
    integer, intent(in) :: axis
    real(kind=dp), intent(in) :: h
    complex(kind=dp), intent(out), contiguous :: velocity_dense(:,:)
    real(kind=dp), allocatable, intent(in) :: profile(:,:), kpterms(:,:,:)
    complex(kind=dp), target, intent(inout), contiguous, optional :: h_minus_work(:,:)

    type(wavevector) :: kplus, kminus
    complex(kind=dp), target, allocatable :: local_minus(:,:)
    complex(kind=dp), contiguous, pointer :: H_minus(:,:)
    integer :: column, n

    n = size(velocity_dense, 1)
    kplus = kvec
    kminus = kvec
    select case (axis)
    case (1)
      kplus%kx = kplus%kx + h
      kminus%kx = kminus%kx - h
    case (2)
      kplus%ky = kplus%ky + h
      kminus%ky = kminus%ky - h
    case (3)
      kplus%kz = kplus%kz + h
      kminus%kz = kminus%kz - h
    case default
      error stop 'build_dense_velocity_difference: invalid axis'
    end select

    if (present(h_minus_work)) then
      if (any(shape(h_minus_work) /= [n, n])) &
        error stop 'build_dense_velocity_difference: work-array dimensions mismatch'
      H_minus => h_minus_work
    else
      allocate(local_minus(n, n))
      H_minus => local_minus
    end if

    select case (confinement)
    case ('bulk')
      call ZB8bandBulk(velocity_dense, kplus, cfg%params(1), cfg=cfg)
      call ZB8bandBulk(H_minus, kminus, cfg%params(1), cfg=cfg)
    case ('qw')
      call ZB8bandQW(velocity_dense, kplus, profile, kpterms, cfg=cfg)
      call ZB8bandQW(H_minus, kminus, profile, kpterms, cfg=cfg)
    case default
      error stop 'build_dense_velocity_difference: unsupported confinement'
    end select

    do column = 1, n
      velocity_dense(:,column) = (velocity_dense(:,column) - H_minus(:,column)) / (2.0_dp * h)
    end do
  end subroutine build_dense_velocity_difference


  ! Build only the confined QW component of the optical commutator.  The
  ! generic build_velocity_matrices interface also constructs two identically
  ! zero x/y CSR matrices; the optical route never consumes those matrices.
  subroutine build_qw_z_commutator(hamiltonian, grid, velocity_z)
    type(csr_matrix), intent(in) :: hamiltonian
    type(spatial_grid), intent(in) :: grid
    type(csr_matrix), intent(out) :: velocity_z

    integer :: row, entry, col, ngrid
    real(kind=dp) :: z_difference

    ngrid = grid%ny
    call csr_clone_structure(hamiltonian, velocity_z)
    do row = 1, hamiltonian%nrows
      do entry = hamiltonian%rowptr(row), hamiltonian%rowptr(row + 1) - 1
        col = hamiltonian%colind(entry)
        z_difference = grid%z(mod(row - 1, ngrid) + 1) - &
          grid%z(mod(col - 1, ngrid) + 1)
        velocity_z%values(entry) = cmplx(0.0_dp, -z_difference, kind=dp) * &
          hamiltonian%values(entry)
      end do
    end do
  end subroutine build_qw_z_commutator

  subroutine setup_refresh_velocity_observables(setup, optical_route, context)
    type(simulation_setup), intent(inout) :: setup
    logical, intent(in) :: optical_route
    character(len=*), intent(in) :: context

    character(len=1) :: axis
    character(len=24) :: adapter
    integer :: i

    if (.not. allocated(setup%velocity)) allocate(setup%velocity(3))
    do i = 1, 3
      select case (i)
      case (1)
        axis = 'x'
      case (2)
        axis = 'y'
      case (3)
        axis = 'z'
      end select
      adapter = velocity_adapter_name(setup%confinement, axis)
      if (optical_route .and. setup%confinement == 'qw' .and. axis == 'z') then
        adapter = 'commutator'
      end if
      if (len_trim(adapter) == 0) then
        error stop 'setup_refresh_velocity_observables: no velocity adapter for confinement/axis'
      end if
      call velocity_operator_from_csr(setup%velocity(i), setup%vel(i), axis, &
        adapter, setup%confinement)
      call require_valid_velocity_operator(setup%velocity(i), context)
    end do
    setup%velocity_observables_built = .true.
    setup%vel_built = .true.
  end subroutine setup_refresh_velocity_observables

  subroutine simulation_setup_free(setup)
    type(simulation_setup), intent(inout) :: setup
    integer :: i
    if (setup%was_freed) return
    setup%was_freed = .true.
    if (allocated(setup%profile)) deallocate(setup%profile)
    if (allocated(setup%kpterms)) deallocate(setup%kpterms)
    if (allocated(setup%HT)) deallocate(setup%HT)
    if (allocated(setup%optical_h_minus)) deallocate(setup%optical_h_minus)
    if (allocated(setup%work)) deallocate(setup%work)
    if (allocated(setup%rwork)) deallocate(setup%rwork)
    if (allocated(setup%iwork)) deallocate(setup%iwork)
    if (allocated(setup%profile_2d)) deallocate(setup%profile_2d)
    if (allocated(setup%kpterms_2d)) then
      do i = 1, size(setup%kpterms_2d)
        call csr_free(setup%kpterms_2d(i))
      end do
      deallocate(setup%kpterms_2d)
    end if
    if (allocated(setup%HT_csr_ptr)) then
      call csr_free(setup%HT_csr_ptr)
      deallocate(setup%HT_csr_ptr)
    end if
    if (allocated(setup%coo_cache_ptr)) then
      call wire_coo_cache_free(setup%coo_cache_ptr)
      deallocate(setup%coo_cache_ptr)
    end if
    if (allocated(setup%wire_ws_ptr)) then
      call wire_workspace_free(setup%wire_ws_ptr)
      deallocate(setup%wire_ws_ptr)
    end if
    if (allocated(setup%qw_ws_ptr)) then
      call qw_workspace_free(setup%qw_ws_ptr)
      deallocate(setup%qw_ws_ptr)
    end if
    if (allocated(setup%eigen_solver)) deallocate(setup%eigen_solver)
    if (allocated(setup%velocity)) then
      do i = 1, size(setup%velocity)
        call velocity_operator_free(setup%velocity(i))
      end do
      deallocate(setup%velocity)
    end if
    if (setup%vel_built) then
      do i = 1, 3
        call csr_free(setup%vel(i))
      end do
    end if
    setup%N = 0
    setup%confinement = 'none'
    setup%lwork = 0
    setup%il = 0
    setup%iuu = 0
    setup%has_strain = .false.
    setup%sc_was_run = .false.
    setup%vel_built = .false.
    setup%velocity_observables_built = .false.
    setup%fermi_level = 0.0_dp
    setup%Ngrid = 0
    setup%Ntot = 0
    setup%nev_wire = 0
    setup%qw_sparse = .false.
  end subroutine simulation_setup_free



  subroutine simulation_setup_finalize(setup)
    type(simulation_setup), intent(inout) :: setup
    call simulation_setup_free(setup)
  end subroutine simulation_setup_finalize


  subroutine thread_workspace_finalize(tw)
    type(thread_workspace), intent(inout) :: tw
    call csr_free(tw%HT_step)
    if (allocated(tw%solver)) deallocate(tw%solver)
  end subroutine thread_workspace_finalize
end module simulation_setup_mod
