program opticalProperties

  use definitions, only: NUM_VB_STATES, dp, pi_dp, simulation_config, &
    validate_semantic, wavevector, e, e0, c, hbar, kB_eV
  use parameters
  use hamiltonianConstructor
  use input_parser, only: read_config
  use simulation_setup_mod, only: simulation_setup, simulation_setup_init, &
    & simulation_setup_free, setup_build_H, &
    & setup_build_optical_velocity_matrices_at_k, derive_eigensolver
  use optical_spectra
  use optical_certificate, only: optical_certificate_data, optical_certificate_init, &
    & optical_certificate_accumulate, optical_certificate_write, compute_qw_trk_residual, &
    & canonicalize_optical_eigenpairs, derive_gamma_metadata, select_optical_feast_candidates, &
    & OPTICAL_CERTIFICATE_ENERGY_TOL
  use exciton_solver, only: compute_exciton_binding, apply_excitonic_corrections
  use sparse_matrices
  use eigensolver, only: eigensolver_result, eigensolver_result_free, &
    & eigensolver_config, eigensolver_base, make_eigensolver, &
    & eigensolver_config_validate, apply_solver_window, EIGEN_MODE_INDEX, EIGEN_MODE_FULL, &
    & EIGEN_MODE_ENERGY, solve_dense_index_inplace, &
    & select_certified_dense_eigenpairs, select_certified_sparse_eigenpairs, &
    & select_certified_wire_eigenpairs, certify_dense_eigenpairs, certify_sparse_eigenpairs
  use hamiltonian_qw, only: qw_workspace, qw_workspace_free, ZB8bandQW_csr
  use hamiltonian_blocks, only: init_kp_block_cache
  use strain_solver, only: init_strain_cache
  use magnetic_field, only: init_zeeman_cache
  use linalg, only: mkl_set_num_threads_local
  use utils, only: build_simpson_grid, ensure_output_dir, get_unit
  use outputFunctions, only: write_profile_1d
  use spin_projection, only: compute_band_parts

  implicit none

  ! Shared configuration from input_parser
  type(simulation_config) :: cfg
  type(simulation_setup)  :: setup
  type(optics_engine)     :: oe, wire_signed_oe
  type(optical_certificate_data) :: optical_cert

  ! Iteration
  integer :: i, k

  ! Hamiltonian and eigensolver
  integer :: N, il, iuu
  real(kind=dp) :: vl, vu
  real(kind=dp), allocatable :: eig(:,:)
  complex(kind=dp), allocatable, dimension(:,:,:) :: eigv

  ! k_par sweep
  type(wavevector), allocatable, dimension(:) :: smallk
  integer :: npts, signed_response_unit, signed_isbt_unit
  real(dp),allocatable :: wire_signed_k(:),wire_signed_w(:)
  real(kind=dp), allocatable :: k_grid(:)

  ! Simpson integration weights
  real(kind=dp), allocatable :: simpson_w(:)
  real(kind=dp), allocatable :: certificate_w(:)
  real(kind=dp) :: gamma_trk_residual, gamma_tm_te_ratio
  logical :: certificate_enabled, gamma_metadata_ok, gamma_kramers
  character(len=32) :: gamma_selection
  character(len=512) :: gamma_metadata_diagnostic

  ! The certificate-only FEAST route needs only the near-gap manifolds.  Keep
  ! this bounded contract local to opticalProperties; generic FEAST consumers
  ! retain their complete-spectrum/window provenance contracts.
  integer, parameter :: OPTICS_FEAST_CANDIDATE_CAPACITY = 64
  real(kind=dp), parameter :: OPTICS_FEAST_CANDIDATE_EMIN = -0.95_dp
  real(kind=dp), parameter :: OPTICS_FEAST_CANDIDATE_EMAX = 1.85_dp

  ! Wire-specific variables (confinement='wire')
  type(eigensolver_result) :: eigen_res
  integer                  :: Ngrid, Ntot, nev_wire
  real(kind=dp), allocatable :: certified_values(:)
  complex(kind=dp), allocatable :: certified_vectors(:,:)
  character(len=512) :: certification_diagnostic
  character(len=64) :: point_context
  logical :: certification_ok

  ! File handling
  integer(kind=4) :: iounit

  ! ================================================================
  ! Parse input, initialize materials, external fields
  ! ================================================================
  call read_config(cfg)

  ! Semantic validation (optics block must be enabled)
  call validate_semantic(cfg, 'opticalProperties')

  ! ================================================================
  ! Branch by confinement type
  ! ================================================================
  select case (trim(cfg%confinement))

  ! ==================================================================
  ! BULK (confinement='bulk')
  ! ==================================================================
  case ('bulk')
    call simulation_setup_init(cfg, setup)
    N = setup%N   ! 8 for bulk
    il = setup%il
    iuu = setup%iuu
    if (setup%sc_was_run) cfg%sc%fermi_level = setup%fermi_level
    print '(a)', ' Bulk optics: 8x8 Hamiltonian, all 8 states'

    print '(a)', ' Bulk velocity matrices will be built at each k-point'

    vl = 0.0_dp
    vu = 0.0_dp

    call build_simpson_grid(cfg%wave_vector%nsteps, cfg%wave_vector%max, &
      & k_grid, simpson_w)
    npts = size(k_grid)
    ! Allocate eigenvalue storage
    allocate(eig(iuu - il + 1, npts))
    allocate(eigv(N, iuu - il + 1, npts))
    eig(:,:) = 0.0_dp
    eigv(:,:,:) = (0.0_dp, 0.0_dp)

    ! Build k-sweep array: 1D sweep from 0 to waveVectorMax
    allocate(smallk(npts))
    smallk%kx = 0.0_dp
    smallk%ky = 0.0_dp
    smallk%kz = 0.0_dp
    do k = 1, npts
      smallk(k)%kz = k_grid(k)
    end do

    ! ================================================================
    ! Initialize optics accumulation
    ! ================================================================
    cfg%optics%confinement = cfg%confinement
    call optics_init(oe, cfg%optics)

    ! ================================================================
    ! Simpson integration weights for 3D spherical k-space integration
    !
    ! For bulk, the absorption involves a 3D BZ integral.
    ! Using spherical symmetry along the z-sweep direction:
    !   int d^3k = 4*pi * int k^2 dk
    ! with additional (2*pi)^3 normalization.
    !
    ! weight = Simpson * 4*pi*k^2 / (2*pi)^3
    ! ================================================================
    ! Multiply by 4*pi*k^2 / (2*pi)^3 for 3D spherical BZ integration
    do i = 1, npts
      simpson_w(i) = simpson_w(i) * 4.0_dp * pi_dp &
        & * k_grid(i)**2 / (2.0_dp * pi_dp)**3
    end do

    ! ================================================================
    ! k-sweep: diagonalize and accumulate spectra
    ! ================================================================
    call init_kp_block_cache()
    call init_strain_cache()
    call init_zeeman_cache()
    print '(a,i0,a)', ' Bulk optics k-sweep: ', npts, ' k-points'

    block
      type(eigensolver_config) :: bulk_cfg
      class(eigensolver_base), allocatable :: bulk_solver
      type(eigensolver_result) :: bulk_result
      complex(kind=dp), allocatable :: HT_loc(:,:)
      real(kind=dp), allocatable :: selected_values(:)
      complex(kind=dp), allocatable :: selected_vectors(:,:)
      character(len=512) :: certification_diagnostic
      character(len=64) :: point_context
      logical :: certification_ok
      integer :: mkl_status

      ! Preserve the validated SSOT mode/window; bulk FEAST is rejected by
      ! configuration policy. Optics requires all eight explicit states.
      bulk_cfg=setup%eigen_cfg
      if(bulk_cfg%mode==EIGEN_MODE_ENERGY)then
        block
          type(csr_matrix)::first_H,last_H
          complex(dp)::endpoint_H(N,N)
          call ZB8bandBulk(endpoint_H,smallk(1),cfg%params(1:1),cfg=cfg)
          call dense_to_csr(first_H,endpoint_H)
          call ZB8bandBulk(endpoint_H,smallk(npts),cfg%params(1:1),cfg=cfg)
          call dense_to_csr(last_H,endpoint_H)
          call apply_solver_window(first_H,last_H,cfg%solver%emin,cfg%solver%emax, &
            bulk_cfg%emin,bulk_cfg%emax)
          call csr_free(first_H)
          call csr_free(last_H)
        end block
      endif
      select case(bulk_cfg%mode)
      case(EIGEN_MODE_FULL)
        print '(a)', ' Bulk optics eigensolver: '//setup%eigen_solver%backend_name()//' mode=FULL'
      case(EIGEN_MODE_INDEX)
        print '(a)', ' Bulk optics eigensolver: '//setup%eigen_solver%backend_name()//' mode=INDEX'
      case(EIGEN_MODE_ENERGY)
        print '(a)', ' Bulk optics eigensolver: '//setup%eigen_solver%backend_name()//' mode=ENERGY'
        print '(a,es16.8,a,es16.8)', ' Bulk optics fixed energy window: ',bulk_cfg%emin,' ',bulk_cfg%emax
      end select

      !$omp parallel firstprivate(bulk_cfg) private(k, HT_loc, bulk_solver, bulk_result, &
      !$omp& selected_values, selected_vectors, certification_diagnostic, point_context, &
      !$omp& certification_ok, mkl_status)
      mkl_status = mkl_set_num_threads_local(1)
      allocate(HT_loc(N, N))
      HT_loc = (0.0_dp, 0.0_dp)
      bulk_solver = make_eigensolver(bulk_cfg)

      !$omp do schedule(static)
      do k = 1, npts
        ! Build 8x8 bulk Hamiltonian at this k
        call ZB8bandBulk(HT_loc, smallk(k), cfg%params(1:1), cfg=cfg)

        ! Diagonalize all 8 eigenvalues
        call bulk_solver%solve_dense(HT_loc, bulk_cfg, bulk_result)
        write(point_context, '(A,I0)') 'geometry=bulk optics point=', k
        call select_certified_dense_eigenpairs(HT_loc, bulk_result, il, iuu, &
          selected_values, selected_vectors, certification_ok, certification_diagnostic, &
          context=trim(point_context))
        if (.not. certification_ok) then
          !$omp critical
          print '(A)', 'ERROR: ' // trim(certification_diagnostic)
          !$omp end critical
          error stop 'bulk optics k-sweep eigenpair certification failed'
        end if

        eig(:, k) = selected_values
        eigv(:, :, k) = selected_vectors
        deallocate(selected_values, selected_vectors)
        call eigensolver_result_free(bulk_result)
      end do
      !$omp end do

      deallocate(HT_loc)
      !$omp end parallel
    end block

    ! Accumulate optical spectra (serial, uses setup%vel)
    print '(a)', ' Accumulating optical spectra...'
    do k = 1, npts
      call setup_build_optical_velocity_matrices_at_k(setup, cfg, smallk(k))
      call optics_accumulate(oe, &
        & eig(:, k), eigv(:, :, k), simpson_w(k), &
        & setup%vel, cfg%bands%num_cb, cfg%bands%num_vb, cfg%sc%fermi_level, k)

      if (cfg%optics%spontaneous_enabled) then
        call optics_accumulate_spontaneous(oe, &
          & eig(:, k), eigv(:, :, k), simpson_w(k), &
          & setup%vel, cfg%bands%num_cb, cfg%bands%num_vb, cfg%sc%fermi_level, k)
      end if

      if (cfg%optics%gain_enabled) then
        call compute_gain_qw(oe, &
          & eig(:, k), eigv(:, :, k), simpson_w(k), &
          & setup%vel, cfg%bands%num_cb, cfg%bands%num_vb, &
          & cfg%optics%gain_carrier_density, k)
      end if

      if (cfg%optics%isbt_enabled) then
        call compute_isbt_absorption(oe, &
          & eig(:, k), eigv(:, :, k), &
          & setup%vel, cfg%bands%num_cb, cfg%bands%num_vb, &
          & simpson_w(k), cfg%sc%fermi_level, k)
      end if
    end do

    ! ================================================================
    ! Finalize: apply prefactor, write output files
    ! ================================================================
    call optics_apply_prefactor(oe)
    call optics_write_output(oe)
    call optics_free(oe)

    deallocate(simpson_w)
    call simulation_setup_free(setup)
    print '(a)', ' Bulk optical spectra written to output/'

  ! ==================================================================
  ! QUANTUM WELL (confinement='qw')
  ! ==================================================================
  case ('qw')

    call simulation_setup_init(cfg, setup)
    N = setup%N
    if (setup%sc_was_run) cfg%sc%fermi_level = setup%fermi_level
    ! Compute eigenvalue range for optics: top numvb valence + bottom numcb conduction
    il = NUM_VB_STATES*cfg%grid%npoints() - cfg%bands%num_vb + 1
    iuu = NUM_VB_STATES*cfg%grid%npoints() + cfg%bands%num_cb
    print '(a,i0,a,i0)', ' Computing states from index ', il, ' to ', iuu

    print '(a)', ' QW velocity matrices will be built at each k-point'

    vl = 0.0_dp
    vu = 0.0_dp

    call build_simpson_grid(cfg%wave_vector%nsteps, cfg%wave_vector%max, &
      & k_grid, simpson_w)
    npts = size(k_grid)

    ! Allocate eigenvalue storage
    certificate_enabled = is_canonical_certificate_config(cfg)
    if (certificate_enabled) then
      call optical_certificate_init(optical_cert, npts)
      allocate(certificate_w(npts))
      certificate_w = simpson_w
    end if

    allocate(eig(iuu-il+1, npts))
    allocate(eigv(N, iuu-il+1, npts))
    eig(:,:) = 0.0_dp
    eigv(:,:,:) = (0.0_dp, 0.0_dp)

    ! Build k_par array: uniform sweep from 0 to waveVectorMax
    allocate(smallk(npts))
    smallk%kx = 0.0_dp
    smallk%ky = 0.0_dp
    smallk%kz = 0.0_dp
    do k = 1, npts
      smallk(k)%kx = k_grid(k)
    end do

    ! --- Write potential profile ---
    call write_profile_1d(cfg%z, setup%profile)

    ! ================================================================
    ! Initialize optics accumulation
    ! ================================================================
    cfg%optics%confinement = cfg%confinement
    call optics_init(oe, cfg%optics)

    ! ================================================================
    ! Simpson integration weights for 2D cylindrical k_par integration
    ! int d^2k = 2*pi * int k dk  =>  weight = Simpson * 2*pi*k
    ! ================================================================
    ! Multiply by 2*pi*k for 2D cylindrical integration
    do i = 1, npts
      simpson_w(i) = simpson_w(i) * 2.0_dp * pi_dp * k_grid(i)
    end do

    ! ================================================================
    ! k_par sweep: diagonalize and accumulate spectra
    ! ================================================================
    ! The k-sweep owns its per-worker matrices. The serial optical velocity
    ! builder allocates and rebuilds the shared Hamiltonian when needed.
    if (allocated(setup%HT)) deallocate(setup%HT)

    print '(a,i0,a)', ' QW optics k-sweep: ', npts, ' k-points'

    block
      type(eigensolver_config) :: qw_cfg
      type(eigensolver_result) :: qw_result
      complex(kind=dp), allocatable :: HT_loc(:,:)

      ! --- Build the k_par-sweep solver config via the single derivation
      ! seam (issue #02). This honors cfg%solver%method: AUTO resolves to
      ! DENSE+INDEX for QW (the golden default, preserved bit-identical),
      ! and an explicit method=FEAST resolves to FEAST+ENERGY. The
      ! per-thread solvers are built inside the OpenMP region below so each
      ! thread owns its own FEAST workspace.
      call derive_eigensolver(cfg, N=N, il=il, iu=iuu, nev=iuu-il+1, &
                              eigen_cfg=qw_cfg)

      ! Warm every immutable SAVE cache before either parallel k-sweep branch.
      call init_kp_block_cache()
      call init_strain_cache()
      call init_zeeman_cache()

      if (trim(qw_cfg%method) == 'FEAST') then
        if (certificate_enabled) then
          ! The certificate consumer has a private bounded ENERGY contract:
          ! it selects the two-state manifolds from a near-gap candidate set,
          ! rather than requesting a complete 8N-state spectrum at every k.
          qw_cfg%mode = EIGEN_MODE_ENERGY
          qw_cfg%nev = 0
          qw_cfg%m0 = OPTICS_FEAST_CANDIDATE_CAPACITY
          qw_cfg%emin = OPTICS_FEAST_CANDIDATE_EMIN
          qw_cfg%emax = OPTICS_FEAST_CANDIDATE_EMAX
          ! Resolve weak TM transitions near 1e-12 in the QW certificate.
          qw_cfg%tol = 1.0e-14_dp
        else
          ! Other FEAST QW consumers retain the complete-spectrum contract;
          ! the generic selector still extracts the requested [il:iu] range.
          qw_cfg%nev = N
          qw_cfg%m0 = N
        end if
      end if

      ! --- QW + FEAST: dispersion-aware sweep-envelope window (ADR 0005,
      ! issue #03). The optics k_par sweep is the same shape as the
      ! band-structure k-sweep: ONE stable window per sweep, derived by
      ! unioning the Gershgorin bounds at the two sweep endpoints
      ! (smallk(1) = k_par=0, smallk(npts) = k_par=max). DENSE ignores
      ! emin/emax, so this block is a no-op for the golden default. The
      ! authority honors a user-set [solver] window verbatim (no envelope),
      ! so the envelope is derived ONLY when the user left the window at
      ! the parser's [0,0] auto sentinel.
      if (trim(qw_cfg%method) == 'FEAST' .and. .not. certificate_enabled .and. &
          cfg%solver%emin == 0.0_dp .and. cfg%solver%emax == 0.0_dp) then
        block
          type(csr_matrix) :: HT_csr_a, HT_csr_b
          type(qw_workspace) :: qw_ws_env
          ! Endpoint k-points: smallk(1) = k_par=0, smallk(npts) = k_par=max.
          call ZB8bandQW_csr(HT_csr_a, smallk(1), setup%profile, &
            setup%kpterms, cfg, ws=qw_ws_env)
          call ZB8bandQW_csr(HT_csr_b, smallk(npts), setup%profile, &
            setup%kpterms, cfg, ws=qw_ws_env)
          call apply_solver_window(HT_csr_a, HT_csr_b, &
            user_emin=cfg%solver%emin, user_emax=cfg%solver%emax, &
            emin_out=qw_cfg%emin, emax_out=qw_cfg%emax)
          call csr_free(HT_csr_a)
          call csr_free(HT_csr_b)
          call qw_workspace_free(qw_ws_env)
          print '(A,ES12.4,A,ES12.4,A)', ' QW optics auto FEAST window '// &
            '(sweep envelope): [', qw_cfg%emin, ',', qw_cfg%emax, ']'
        end block
        ! Re-validate after window update; per-thread construction below
        ! picks up the updated window.
        call eigensolver_config_validate(qw_cfg)
      end if

      print '(a,a,a)', ' QW optics eigensolver: ', &
        trim(qw_cfg%method), ' backend'
      if (trim(qw_cfg%method) == 'FEAST' .and. certificate_enabled) then
        print '(A,ES12.4,A,ES12.4,A,I0,A)', &
          ' QW optics FEAST candidate contract: window=[', qw_cfg%emin, ',', &
          qw_cfg%emax, '] capacity=', qw_cfg%m0, ' provenance=ENERGY-near-gap'
      end if

      if (trim(qw_cfg%method) == 'FEAST') then
        block
          ! CSR-native FEAST path: each OpenMP worker owns its CSR, QW, and
          ! polymorphic FEAST workspace.  Results are written only to their
          ! k-indexed slices, so the merge remains deterministic.
          type(eigensolver_config) :: cfg_loc
          class(eigensolver_base), allocatable :: solver_loc
          type(csr_matrix), allocatable :: HT_csr_loc
          type(qw_workspace), allocatable :: qw_ws
          real(kind=dp), allocatable :: selected_values(:)
          complex(kind=dp), allocatable :: selected_vectors(:,:)
          character(len=512) :: certification_diagnostic
          character(len=128) :: point_context
          logical :: certification_ok
          integer :: canonical_cluster_count
          real(kind=dp) :: canonical_max_residual, canonical_max_normalization
          real(kind=dp) :: canonical_max_orthogonality
          integer :: mkl_status

          !$omp parallel private(k, cfg_loc, solver_loc, qw_result, HT_csr_loc, qw_ws, &
          !$omp& selected_values, selected_vectors, certification_diagnostic, point_context, &
          !$omp& certification_ok, canonical_cluster_count, canonical_max_residual, &
          !$omp& canonical_max_normalization, canonical_max_orthogonality, mkl_status)
          mkl_status = mkl_set_num_threads_local(1)
          ! Allocating inside the worker applies the derived-type default
          ! initialization to every private CSR/workspace object.
          allocate(HT_csr_loc, qw_ws)
          cfg_loc = qw_cfg
          solver_loc = make_eigensolver(cfg_loc)

          !$omp do schedule(static)
          do k = 1, npts
            ! Build sparse CSR Hamiltonian directly via ZB8bandQW_csr
            call ZB8bandQW_csr(HT_csr_loc, smallk(k), setup%profile, setup%kpterms, &
              cfg, ws=qw_ws)

            ! Direct sparse diagonalization; cfg_loc and solver_loc are
            ! private so FEAST workspaces never cross k-point workers.
            call solver_loc%solve_sparse(HT_csr_loc, cfg_loc, qw_result)
            write(point_context, '(A,I0)') 'geometry=QW optics point=', k
            if (certificate_enabled) then
              call select_optical_feast_candidates(qw_result, qw_cfg%emin, qw_cfg%emax, &
                qw_cfg%m0, selected_values, selected_vectors, certification_ok, &
                certification_diagnostic, context=trim(point_context))
            else
              call select_certified_sparse_eigenpairs(HT_csr_loc, qw_result, il, iuu, &
                selected_values, selected_vectors, certification_ok, certification_diagnostic, &
                context=trim(point_context))
            end if
            if (.not. certification_ok) then
              !$omp critical
              print '(A)', 'ERROR: ' // trim(certification_diagnostic)
              !$omp end critical
              error stop 'QW optics sparse k-sweep eigenpair certification failed'
            end if

            if (certificate_enabled) then
              call canonicalize_optical_eigenpairs(selected_values, selected_vectors, &
                numerical_manifold_tolerance=OPTICAL_CERTIFICATE_ENERGY_TOL, &
                cluster_count=canonical_cluster_count)
              call certify_sparse_eigenpairs(HT_csr_loc, selected_values, selected_vectors, &
                certification_ok, certification_diagnostic, canonical_max_residual, &
                canonical_max_normalization, canonical_max_orthogonality)
              if (.not. certification_ok) then
                !$omp critical
                print '(A)', 'ERROR: ' // trim(point_context) // ': ' // trim(certification_diagnostic)
                !$omp end critical
                error stop 'QW optics sparse canonical eigenpair certification failed'
              end if
              !$omp critical
              write(*, '(A,I0,A,I0,A,ES12.4,A,ES12.4,A,ES12.4)') &
                'A5 canonicalization backend=FEAST point=', k, ' clusters=', canonical_cluster_count, &
                ' residual=', canonical_max_residual, ' norm=', canonical_max_normalization, &
                ' orthogonality=', canonical_max_orthogonality
              !$omp end critical
            end if
            eig(:, k) = selected_values
            eigv(:, :, k) = selected_vectors
            deallocate(selected_values, selected_vectors)
            call eigensolver_result_free(qw_result)
          end do
          !$omp end do

          call csr_free(HT_csr_loc)
          call qw_workspace_free(qw_ws)
          deallocate(HT_csr_loc, qw_ws)
          !$omp end parallel
        end block
      else
        block
          ! Dense path: LAPACK with thread-local matrix allocation
          complex(kind=dp), allocatable :: HT_loc(:,:)
          type(eigensolver_config) :: cfg_loc
          class(eigensolver_base), allocatable :: solver_loc
          real(kind=dp), allocatable :: selected_values(:)
          complex(kind=dp), allocatable :: selected_vectors(:,:)
          character(len=512) :: certification_diagnostic
          character(len=128) :: point_context
          logical :: certification_ok
          integer :: canonical_cluster_count
          real(kind=dp) :: canonical_max_residual, canonical_max_normalization
          real(kind=dp) :: canonical_max_orthogonality
          integer :: mkl_status

          !$omp parallel private(k, HT_loc, cfg_loc, solver_loc, qw_result, &
          !$omp& selected_values, selected_vectors, certification_diagnostic, point_context, &
          !$omp& certification_ok, canonical_cluster_count, canonical_max_residual, &
          !$omp& canonical_max_normalization, canonical_max_orthogonality, mkl_status)
          mkl_status = mkl_set_num_threads_local(1)
          allocate(HT_loc(N, N))
          HT_loc = (0.0_dp, 0.0_dp)
          cfg_loc = qw_cfg
          solver_loc = make_eigensolver(cfg_loc)

          !$omp do schedule(static)
          do k = 1, npts
            ! Build Hamiltonian for this k_par
            call ZB8bandQW(HT_loc, smallk(k), setup%profile, setup%kpterms, cfg=cfg)

            ! Diagonalize. solve_dense dispatches to LAPACK
            if (cfg_loc%mode == EIGEN_MODE_INDEX) then
              call solve_dense_index_inplace(HT_loc, cfg_loc, qw_result)
              ! Restore the operator for the existing eigenpair certificate.
              if (qw_result%converged) then
                call ZB8bandQW(HT_loc, smallk(k), setup%profile, setup%kpterms, cfg=cfg)
              end if
            else
              call solver_loc%solve_dense(HT_loc, cfg_loc, qw_result)
            end if
            write(point_context, '(A,I0)') 'geometry=QW optics point=', k
            call select_certified_dense_eigenpairs(HT_loc, qw_result, il, iuu, &
              selected_values, selected_vectors, certification_ok, certification_diagnostic, &
              context=trim(point_context))
            if (.not. certification_ok) then
              !$omp critical
              print '(A)', 'ERROR: ' // trim(certification_diagnostic)
              !$omp end critical
              error stop 'QW optics k-sweep eigenpair certification failed'
            end if

            if (certificate_enabled) then
              call canonicalize_optical_eigenpairs(selected_values, selected_vectors, &
                numerical_manifold_tolerance=OPTICAL_CERTIFICATE_ENERGY_TOL, &
                cluster_count=canonical_cluster_count)
              call certify_dense_eigenpairs(HT_loc, selected_values, selected_vectors, &
                certification_ok, certification_diagnostic, canonical_max_residual, &
                canonical_max_normalization, canonical_max_orthogonality)
              if (.not. certification_ok) then
                !$omp critical
                print '(A)', 'ERROR: ' // trim(point_context) // ': ' // trim(certification_diagnostic)
                !$omp end critical
                error stop 'QW optics dense canonical eigenpair certification failed'
              end if
              !$omp critical
              write(*, '(A,I0,A,I0,A,ES12.4,A,ES12.4,A,ES12.4)') &
                'A5 canonicalization backend=DENSE point=', k, ' clusters=', canonical_cluster_count, &
                ' residual=', canonical_max_residual, ' norm=', canonical_max_normalization, &
                ' orthogonality=', canonical_max_orthogonality
              !$omp end critical
            end if
            eig(:, k) = selected_values
            eigv(:, :, k) = selected_vectors
            deallocate(selected_values, selected_vectors)
            call eigensolver_result_free(qw_result)
          end do
          !$omp end do

          deallocate(HT_loc)
          !$omp end parallel
        end block
      end if
    end block

    print '(A)', 'QW optics certification: certified eigenpairs accepted at every k-point'
    if (cfg%optics%gain_enabled) then
      ! Optical weights carry 2*pi*k; sheet state counting requires k/(2*pi).
      ! Explicit retained eigenstates already include Kramers partners.
      call optics_set_gain_populations_from_sweep(oe, eig, simpson_w/(2.0_dp*pi_dp)**2, &
        cfg%bands%num_cb, cfg%bands%num_vb)
      block
        integer :: population_unit, point
        call ensure_output_dir()
        call get_unit(population_unit)
        open(unit=population_unit,file='output/gain_population_sweep.dat',status='replace',action='write')
        write(population_unit,'(a)') '# scope = retained_radial_QW_sweep'
        write(population_unit,'(a)') '# continuum_density_certified = F'
        write(population_unit,'(a,es25.17e3)') '# temperature_K = ',cfg%optics%temperature
        write(population_unit,'(a,es25.17e3)') '# target_cm2 = ',cfg%optics%gain_carrier_density
        write(population_unit,'(a,es25.17e3)') '# mu_e_eV = ',oe%mu_e
        write(population_unit,'(a,es25.17e3)') '# mu_h_eV = ',oe%mu_h
        write(population_unit,'(a,i0)') '# num_vb = ',cfg%bands%num_vb
        write(population_unit,'(a,i0)') '# num_cb = ',cfg%bands%num_cb
        write(population_unit,'(a)') '# columns: k_ordinal kz_or_kx_Angstrom^-1 weight_Angstrom^-2 VB_energies_eV CB_energies_eV'
        do point=1,npts
          write(population_unit,'(i0,*(1x,es25.17e3))') point,k_grid(point), &
            simpson_w(point)/(2.0_dp*pi_dp)**2,eig(:,point)
        end do
        close(population_unit)
      end block
    end if

    ! Accumulate optical spectra (serial, uses setup%vel)
    print '(a)', ' Accumulating optical spectra...'
    do k = 1, npts
      call setup_build_optical_velocity_matrices_at_k(setup, cfg, smallk(k))
      if (certificate_enabled) then
        call optical_certificate_accumulate(optical_cert, k, k_grid(k), eig(:, k), &
          & eigv(:, :, k), setup%vel)
      end if
      call optics_accumulate(oe, &
        & eig(:, k), eigv(:, :, k), simpson_w(k), &
        & setup%vel, cfg%bands%num_cb, cfg%bands%num_vb, cfg%sc%fermi_level, k)

      if (cfg%optics%spontaneous_enabled) then
        call optics_accumulate_spontaneous(oe, &
          & eig(:, k), eigv(:, :, k), simpson_w(k), &
          & setup%vel, cfg%bands%num_cb, cfg%bands%num_vb, cfg%sc%fermi_level, k)
      end if

      if (cfg%optics%gain_enabled) then
        call compute_gain_qw(oe, &
          & eig(:, k), eigv(:, :, k), simpson_w(k), &
          & setup%vel, cfg%bands%num_cb, cfg%bands%num_vb, &
          & cfg%optics%gain_carrier_density, k)
      end if

      if (cfg%optics%isbt_enabled) then
        call compute_isbt_absorption(oe, &
          & eig(:, k), eigv(:, :, k), &
          & setup%vel, cfg%bands%num_cb, cfg%bands%num_vb, &
          & simpson_w(k), cfg%sc%fermi_level, k)
      end if
    end do

    if (certificate_enabled) then
      block
        type(eigensolver_config) :: trk_cfg
        class(eigensolver_base), allocatable :: trk_solver
        type(eigensolver_result) :: trk_result
        real(kind=dp), allocatable :: trk_values(:)
        complex(kind=dp), allocatable :: trk_vectors(:,:)
        character(len=512) :: trk_diagnostic
        logical :: trk_ok
        integer :: trk_n
        real(kind=dp) :: trk_lhs, trk_rhs

        ! The selected four-channel table is intentionally not used as a
        ! completeness claim. Re-solve Gamma with the complete DENSE
        ! spectrum for the independent TRK support gate.
        call setup_build_optical_velocity_matrices_at_k(setup, cfg, smallk(1))
        trk_n = setup%N
        ! No subsequent step needs a finite-difference velocity workspace.
        if (allocated(setup%optical_h_minus)) deallocate(setup%optical_h_minus)
        trk_cfg%method = 'DENSE'
        trk_cfg%mode = EIGEN_MODE_FULL
        trk_cfg%il = 1
        trk_cfg%iu = trk_n
        trk_cfg%nev = trk_n
        trk_solver = make_eigensolver(trk_cfg)
        call trk_solver%solve_dense(setup%HT, trk_cfg, trk_result)
        ! The result owns its arrays. Release the LAPACK cache before
        ! certification copies the selected complete spectrum.
        deallocate(trk_solver)
        call select_certified_dense_eigenpairs(setup%HT, trk_result, 1, trk_n, &
          trk_values, trk_vectors, trk_ok, trk_diagnostic, context='QW optics Gamma TRK')
        if (.not. trk_ok) then
          print '(A)', 'ERROR: ' // trim(trk_diagnostic)
          error stop 'QW optics complete Gamma TRK certification failed'
        end if
        call compute_qw_trk_residual(setup%HT, setup%vel(3), cfg%z, trk_values, &
          trk_vectors, 6 * cfg%grid%npoints() + 1, gamma_trk_residual, trk_lhs, trk_rhs)
        call derive_gamma_metadata(eig(:, 1), eigv(:, :, 1), cfg%grid%npoints(), &
          gamma_selection, gamma_kramers, gamma_metadata_ok, gamma_metadata_diagnostic)
        if (.not. gamma_metadata_ok) then
          print '(A)', 'ERROR: ' // trim(gamma_metadata_diagnostic)
          error stop 'QW optics Gamma metadata certification failed'
        end if
        gamma_tm_te_ratio = sum(optical_cert%rows(6, 1:4)) / &
          max(sum(optical_cert%rows(5, 1:4)), 1.0e-12_dp)
        call optical_certificate_write(optical_cert, certificate_w, gamma_trk_residual, &
          gamma_tm_te_ratio, gamma_selection, gamma_kramers)
        call eigensolver_result_free(trk_result)
        deallocate(trk_values, trk_vectors)
      end block
      deallocate(certificate_w)
    end if

    ! ISBT dipole transition table (zone-center only)
    if (cfg%optics%isbt_enabled) then
      call compute_intersubband_transitions(eig(:, 1), eigv(:, :, 1), &
        & cfg%z, cfg%dz, cfg%bands%num_cb, cfg%bands%num_vb, cfg%grid%npoints(), &
        & "output/isbt_transitions.dat")
    end if

    ! ================================================================
    ! Finalize: apply prefactor, optional exciton, write output files
    ! ================================================================
    call optics_apply_prefactor(oe)

    ! Exciton corrections (applied after prefactor, before write_output)
    if (cfg%exciton%enabled) then
      block
        real(kind=dp) :: E_binding_ex, lambda_opt_ex, E_gap_ex
        integer :: cb_st, vb_st
        cb_st = cfg%bands%num_vb + 1
        vb_st = cfg%bands%num_vb
        E_gap_ex = eig(cb_st, 1) - eig(vb_st, 1)
        call compute_exciton_binding(eig(:, 1), eigv(:, :, 1), &
          & cfg%z, cfg%dz, cfg%num_layers, cfg%params, &
          & cfg%bands%num_cb, cfg%bands%num_vb, cfg%grid%npoints(), E_binding_ex, lambda_opt_ex, &
          & cfg%grid%material_id)
        print '(a,f8.3,a)', ' Exciton binding energy: ', E_binding_ex, ' meV'
        call apply_excitonic_corrections(oe%E_grid, oe%alpha_te, oe%alpha_tm, &
          & E_gap_ex, E_binding_ex, cfg%optics)
        print '(a)', ' Excitonic corrections applied to absorption spectra'
      end block
    end if

    call optics_write_output(oe)
    call optics_free(oe)

    deallocate(simpson_w)
    call simulation_setup_free(setup)
    print '(a)', ' Optical spectra written to output/'

  ! ==================================================================
  ! WIRE (confinement='wire')
  ! ==================================================================
  case ('wire')

    ! ----------------------------------------------------------------
    ! Initialize via simulation_setup (2D confinement, strain, SC, eigensolver)
    ! ----------------------------------------------------------------
    call simulation_setup_init(cfg, setup)
    Ntot = setup%Ntot
    nev_wire = setup%nev_wire
    if (setup%sc_was_run) cfg%sc%fermi_level = setup%fermi_level

    Ngrid = setup%Ngrid

    print '(a)', ''
    print '(a)', '=== Wire optical properties (2D confinement) ==='
    print '(a,i0,a,i0,a,i0)', '  Grid: nx=', cfg%grid%nx, ' ny=', cfg%grid%ny, &
      & ' Ngrid=', Ngrid
    print '(a,i0,a,i0)', '  Matrix size: ', Ntot, 'x', Ntot
    print '(a,i0,a,i0)', '  numcb=', cfg%bands%num_cb, ' numvb=', cfg%bands%num_vb
    print '(a)', ''

    print '(a)', ' Wire velocity matrices will be built at each k-point'

    ! Initialize optics accumulation
    ! ----------------------------------------------------------------
    cfg%optics%confinement = cfg%confinement
    call optics_init(oe, cfg%optics)

    ! ----------------------------------------------------------------
    ! Simpson integration weights for 1D kz integration
    ! int dkz  =>  weight = Simpson * 1 / (2*pi)
    ! ----------------------------------------------------------------
    call build_simpson_grid(cfg%wave_vector%nsteps, cfg%wave_vector%max, &
      & k_grid, simpson_w)
    npts = size(k_grid)
    ! 1D BZ: base Simpson weight / (2*pi) normalization (constant Jacobian)
    simpson_w = simpson_w / (2.0_dp * pi_dp)

    ! ----------------------------------------------------------------
    ! kz sweep: build H(kz), diagonalize with FEAST, accumulate spectra
    ! ----------------------------------------------------------------
    print '(a,i0,a)', ' Wire optics kz-sweep: ', npts, ' k-points'
    call optics_init(wire_signed_oe,cfg%optics)
    call build_simpson_grid(2*npts-1,2.0_dp*cfg%wave_vector%max,wire_signed_k,wire_signed_w)
    wire_signed_k=wire_signed_k-cfg%wave_vector%max
    wire_signed_w=wire_signed_w/(2.0_dp*pi_dp)


    if (cfg%optics%gain_enabled) then
      block
        real(dp), allocatable :: signed_k(:),density_w(:),signed_values(:,:),values(:)
        complex(dp), allocatable :: vectors(:,:)
        integer :: point,population_unit
        ! Full signed domain: no unverified time-reversal folding or spin multiplier.
        call build_simpson_grid(2*npts-1,2.0_dp*cfg%wave_vector%max,signed_k,density_w)
        signed_k=signed_k-cfg%wave_vector%max
        density_w=density_w/(2.0_dp*pi_dp)
        allocate(signed_values(cfg%bands%num_vb+cfg%bands%num_cb,size(signed_k)))
        do point=1,size(signed_k)
          call solve_wire_optical_states(signed_k(point),point,values,vectors)
          signed_values(:,point)=values
          deallocate(values,vectors)
        end do
        call optics_set_wire_gain_populations_from_sweep(oe,signed_values,density_w, &
          cfg%bands%num_cb,cfg%bands%num_vb)
        wire_signed_oe%mu_e=oe%mu_e
        wire_signed_oe%mu_h=oe%mu_h
        wire_signed_oe%gain_fermi_computed=oe%gain_fermi_computed
        call ensure_output_dir()
        open(newunit=population_unit,file='output/gain_population_sweep.dat',status='replace',action='write')
        write(population_unit,'(a)') '# scope = retained_signed_wire_sweep'
        write(population_unit,'(a)') '# continuum_density_certified = F'
        write(population_unit,'(a,es25.17e3)') '# temperature_K = ',cfg%optics%temperature
        write(population_unit,'(a,es25.17e3)') '# target_cm1 = ',cfg%optics%gain_line_density
        write(population_unit,'(a,es25.17e3)') '# mu_e_eV = ',oe%mu_e
        write(population_unit,'(a,es25.17e3)') '# mu_h_eV = ',oe%mu_h
        write(population_unit,'(a,i0)') '# num_vb = ',cfg%bands%num_vb
        write(population_unit,'(a,i0)') '# num_cb = ',cfg%bands%num_cb
        write(population_unit,'(a)') '# point kz(AA^-1) weight(AA^-1) retained_VB_then_CB(eV)'
        do point=1,size(signed_k)
          write(population_unit,'(i0,*(1x,es25.17e3))') point,signed_k(point),density_w(point),signed_values(:,point)
        end do
        close(population_unit)
      end block
    end if

    call ensure_output_dir()
    open(newunit=signed_response_unit,file='output/represented_wire_sweep.dat',status='replace',action='write')
    write(signed_response_unit,'(a)') '# scope=retained-signed-wire-interband-grid'
    write(signed_response_unit,'(a)') '# continuum_optical_response_certified=false'
    write(signed_response_unit,'(a,i0)') '# num_vb=',cfg%bands%num_vb
    write(signed_response_unit,'(a,i0)') '# num_cb=',cfg%bands%num_cb
    write(signed_response_unit,'(a,es25.17e3)') '# temperature_K=',cfg%optics%temperature
    write(signed_response_unit,'(a,es25.17e3)') '# fermi_level_eV=',cfg%sc%fermi_level
    write(signed_response_unit,'(a,es25.17e3)') '# mu_e_eV=',wire_signed_oe%mu_e
    write(signed_response_unit,'(a,es25.17e3)') '# mu_h_eV=',wire_signed_oe%mu_h
    write(signed_response_unit,'(a,es25.17e3)') '# linewidth_lorentzian_FWHM_eV=',cfg%optics%linewidth_lorentzian
    write(signed_response_unit,'(a,es25.17e3)') '# linewidth_gaussian_FWHM_eV=',cfg%optics%linewidth_gaussian
    write(signed_response_unit,'(a,es25.17e3)') '# refractive_index=',cfg%optics%refractive_index
    write(signed_response_unit,'(a,es25.17e3)') '# charge_C=',e
    write(signed_response_unit,'(a,es25.17e3)') '# epsilon_C_per_V_AA=',e0/10.0_dp
    write(signed_response_unit,'(a,es25.17e3)') '# speed_AA_per_s=',c
    write(signed_response_unit,'(a,es25.17e3)') '# hbar_eV_s=',hbar
    write(signed_response_unit,'(a,es25.17e3)') '# boltzmann_eV_per_K=',kB_eV
    write(signed_response_unit,'(a)') '# gain_sign=positive-net-absorption-negative-amplification'
    write(signed_response_unit,'(a)') '# point kz(AA^-1) weight(AA^-1) VB_then_CB(eV) abs2(direction,VB,CB)((eV AA)^2)'

    if(cfg%optics%isbt_enabled)then
      open(newunit=signed_isbt_unit,file='output/represented_wire_isbt_sweep.dat',status='replace',action='write')
      write(signed_isbt_unit,'(a)') '# scope=retained-signed-wire-isbt-grid'
      write(signed_isbt_unit,'(a)') '# direction=z'
      write(signed_isbt_unit,'(a)') '# point kz(AA^-1) weight(AA^-1) VB_then_CB(eV) abs2(CB,CB)((eV AA)^2)'
    endif

    do k = 1, npts
      block
        real(dp), allocatable :: optical_values(:)
        complex(dp), allocatable :: optical_vectors(:,:)
        type(wavevector) :: kv_sweep
        call solve_wire_optical_states(k_grid(k),k,optical_values,optical_vectors)
        kv_sweep%kx=0.0_dp
        kv_sweep%ky=0.0_dp
        kv_sweep%kz=k_grid(k)
        call setup_build_optical_velocity_matrices_at_k(setup,cfg,kv_sweep)
        call optics_accumulate(oe,optical_values,optical_vectors,simpson_w(k),setup%vel, &
          cfg%bands%num_cb,cfg%bands%num_vb,cfg%sc%fermi_level,k)
        if (cfg%optics%spontaneous_enabled) &
          call optics_accumulate_spontaneous(oe,optical_values,optical_vectors,simpson_w(k),setup%vel, &
            cfg%bands%num_cb,cfg%bands%num_vb,cfg%sc%fermi_level,k)
        if (cfg%optics%gain_enabled) &
          call compute_gain_qw(oe,optical_values,optical_vectors,simpson_w(k),setup%vel, &
            cfg%bands%num_cb,cfg%bands%num_vb,cfg%optics%gain_line_density,k)
        if (cfg%optics%isbt_enabled) &
          call compute_isbt_absorption(oe,optical_values,optical_vectors,setup%vel, &
            cfg%bands%num_cb,cfg%bands%num_vb,simpson_w(k),cfg%sc%fermi_level,k)
        call optics_accumulate(wire_signed_oe,optical_values,optical_vectors,wire_signed_w(npts+k-1),setup%vel, &
          cfg%bands%num_cb,cfg%bands%num_vb,cfg%sc%fermi_level,k)
        if(cfg%optics%gain_enabled)call compute_gain_qw(wire_signed_oe,optical_values,optical_vectors, &
          wire_signed_w(npts+k-1),setup%vel,cfg%bands%num_cb,cfg%bands%num_vb,cfg%optics%gain_line_density,k)
        if(cfg%optics%spontaneous_enabled)call optics_accumulate_spontaneous(wire_signed_oe, &
          optical_values,optical_vectors,wire_signed_w(npts+k-1),setup%vel,cfg%bands%num_cb, &
          cfg%bands%num_vb,cfg%sc%fermi_level,k)
        if(cfg%optics%isbt_enabled)then
          call compute_isbt_absorption(wire_signed_oe,optical_values,optical_vectors,setup%vel, &
            cfg%bands%num_cb,cfg%bands%num_vb,wire_signed_w(npts+k-1),cfg%sc%fermi_level,k)
          call optics_write_transition_witness(wire_signed_oe,signed_isbt_unit,npts+k-1, &
            k_grid(k),wire_signed_w(npts+k-1),optical_values,isbt_only=.true.)
        endif
        call optics_write_transition_witness(wire_signed_oe,signed_response_unit,npts+k-1, &
          k_grid(k),wire_signed_w(npts+k-1),optical_values)
      end block
    end do
    ! Every negative point is built and certified independently; no TR folding.
    do k=1,npts-1
      block
        real(dp),allocatable :: values(:)
        complex(dp),allocatable :: vectors(:,:)
        type(wavevector) :: kv_signed
        call solve_wire_optical_states(wire_signed_k(k),npts+k,values,vectors)
        kv_signed%kx=0;kv_signed%ky=0;kv_signed%kz=wire_signed_k(k)
        call setup_build_optical_velocity_matrices_at_k(setup,cfg,kv_signed)
        call optics_accumulate(wire_signed_oe,values,vectors,wire_signed_w(k),setup%vel, &
          cfg%bands%num_cb,cfg%bands%num_vb,cfg%sc%fermi_level,npts+k)
        if(cfg%optics%gain_enabled)call compute_gain_qw(wire_signed_oe,values,vectors,wire_signed_w(k), &
          setup%vel,cfg%bands%num_cb,cfg%bands%num_vb,cfg%optics%gain_line_density,npts+k)
        if(cfg%optics%spontaneous_enabled)call optics_accumulate_spontaneous(wire_signed_oe, &
          values,vectors,wire_signed_w(k),setup%vel,cfg%bands%num_cb,cfg%bands%num_vb, &
          cfg%sc%fermi_level,npts+k)
        if(cfg%optics%isbt_enabled)then
          call compute_isbt_absorption(wire_signed_oe,values,vectors,setup%vel,cfg%bands%num_cb, &
            cfg%bands%num_vb,wire_signed_w(k),cfg%sc%fermi_level,npts+k)
          call optics_write_transition_witness(wire_signed_oe,signed_isbt_unit,k, &
            wire_signed_k(k),wire_signed_w(k),values,isbt_only=.true.)
        endif
        call optics_write_transition_witness(wire_signed_oe,signed_response_unit,k, &
          wire_signed_k(k),wire_signed_w(k),values)
      end block
    end do
    close(signed_response_unit)
    if(cfg%optics%isbt_enabled)close(signed_isbt_unit)
    print '(a,i0)', ' Wire represented response: full signed grid covered=',2*npts-1

    ! ----------------------------------------------------------------
    ! Finalize: apply prefactor, write output files
    ! ----------------------------------------------------------------
    call optics_apply_prefactor(oe)
    call optics_write_output(oe)
    call optics_apply_prefactor(wire_signed_oe)
    call optics_write_represented_output(wire_signed_oe,full_signed_wire=.true.)
    call optics_free(wire_signed_oe)
    call optics_free(oe)
    deallocate(wire_signed_k,wire_signed_w)

    deallocate(simpson_w)
    call simulation_setup_free(setup)
    print '(a)', ' Wire optical spectra written to output/'

  case default
    print '(a,a)', 'ERROR: unknown confinement mode ', trim(cfg%confinement)
    error stop 'unknown confinement mode'

  end select

  ! ================================================================
  ! Cleanup
  ! ================================================================
  if (allocated(smallk))  deallocate(smallk)
  if (allocated(k_grid)) deallocate(k_grid)
  if (allocated(eig))     deallocate(eig)
  if (allocated(eigv))    deallocate(eigv)

contains

  ! Same certified near-gap manifold for signed populations and observables.
  subroutine select_wire_optical_manifold(values,vectors,optical_values,optical_vectors)
    real(dp), intent(in) :: values(:)
    complex(dp), intent(in) :: vectors(:,:)
    real(dp), allocatable, intent(out) :: optical_values(:)
    complex(dp), allocatable, intent(out) :: optical_vectors(:,:)
    real(dp), parameter :: cb_threshold=0.3_dp
    real(dp), allocatable :: band_parts(:,:),cb_char(:)
    integer :: first_cb_idx,gap_idx,cb_start,vb_start,k_state,nstates
    nstates = size(values)
    allocate(band_parts(8, nstates), cb_char(nstates))
    do k_state = 1, nstates
      call compute_band_parts(vectors(:, k_state), band_parts(:, k_state))
      cb_char(k_state) = band_parts(7, k_state) + band_parts(8, k_state)
    end do

    first_cb_idx = 0
    do k_state = 1, nstates
      if (cb_char(k_state) >= cb_threshold) then
        first_cb_idx = k_state
        exit
      end if
    end do

    ! Do not guess a band edge from a large spectral gap when the
    ! conduction-band character is absent. The certified candidate set
    ! must contain the configured VB/CB manifold around a detected edge.
    if (first_cb_idx == 0) then
      print '(A)', 'ERROR: wire optics found no conduction-character state (threshold=0.3)'
      error stop 'wire optical band selection failed'
    end if
    gap_idx = first_cb_idx - 1
    cb_start = gap_idx + 1
    vb_start = gap_idx - cfg%bands%num_vb + 1
    if (vb_start < 1 .or. cb_start + cfg%bands%num_cb - 1 > nstates) then
      print '(A)', 'ERROR: certified wire spectrum lacks the configured near-gap VB/CB manifold'
      error stop 'wire optical band selection failed'
    end if

    print *, '  Wire optical band edge selected by band character between eigenvalues ', &
      gap_idx, ' and ', cb_start, ' (CB threshold=', cb_threshold, ')'
    print *, '  Selecting optical VB indices ', vb_start, ':', gap_idx, &
      ' and CB indices ', cb_start, ':', cb_start + cfg%bands%num_cb - 1

    allocate(optical_values(cfg%bands%num_vb + cfg%bands%num_cb))
    allocate(optical_vectors(Ntot, cfg%bands%num_vb + cfg%bands%num_cb))
    optical_values(1:cfg%bands%num_vb) = values(gap_idx:vb_start:-1)
    optical_values(cfg%bands%num_vb+1:) = &
      values(cb_start:cb_start+cfg%bands%num_cb-1)
    optical_vectors(:, 1:cfg%bands%num_vb) = vectors(:, gap_idx:vb_start:-1)
    optical_vectors(:, cfg%bands%num_vb+1:) = &
      vectors(:, cb_start:cb_start+cfg%bands%num_cb-1)

  end subroutine select_wire_optical_manifold

  subroutine solve_wire_optical_states(kz,point,values,vectors)
    real(dp), intent(in) :: kz
    integer, intent(in) :: point
    real(dp), allocatable, intent(out) :: values(:)
    complex(dp), allocatable, intent(out) :: vectors(:,:)
    type(wavevector) :: kv
    type(eigensolver_result) :: result
    real(dp), allocatable :: candidates(:)
    complex(dp), allocatable :: candidate_vectors(:,:)
    character(len=64) :: context
    character(len=512) :: diagnostic
    integer :: candidate_count
    logical :: ok
    kv%kx=0.0_dp
    kv%ky=0.0_dp
    kv%kz=kz
    call setup_build_H(setup,cfg,kv)
    call setup%eigen_solver%solve_sparse(setup%HT_csr_ptr,setup%eigen_cfg,result)
    write(context,'(a,i0)') 'geometry=wire optics point=',point
    candidate_count=nev_wire
    if (setup%eigen_cfg%mode == EIGEN_MODE_FULL) candidate_count=Ntot
    call select_certified_wire_eigenpairs(setup%HT_csr_ptr,result,candidate_count, &
      setup%eigen_cfg%emin,setup%eigen_cfg%emax,candidates,candidate_vectors,ok,diagnostic,context=trim(context))
    if (.not. ok) then
      print '(a)', 'ERROR: '//trim(diagnostic)
      error stop 'wire optical eigenpair certification failed'
    end if
    print '(a,a,a,i0)', ' Wire optical certified backend=',trim(result%backend_name), &
      ' returned=',result%returned_count
    call select_wire_optical_manifold(candidates,candidate_vectors,values,vectors)
    call eigensolver_result_free(result)
  end subroutine solve_wire_optical_states


  ! The four-channel certificate is an exact canonical-fixture route, not a
  ! consequence of a generic 2CB/2VB request.  In particular, preserve any
  ! user-selected FEAST window outside this scope.
  logical function is_canonical_certificate_config(cfg)
    type(simulation_config), intent(in) :: cfg
    real(kind=dp), parameter :: GRID_TOL = 1.0e-12_dp

    is_canonical_certificate_config = .false.
    if (trim(cfg%confinement) /= 'qw' .or. cfg%FDorder /= 4 .or. cfg%fd_step /= 201 .or. &
        trim(cfg%wave_vector%mode) /= 'kx' .or. cfg%wave_vector%nsteps /= 101 .or. &
        cfg%wave_vector%max /= 0.1_dp .or. cfg%wave_vector%step /= 0.01_dp .or. &
        cfg%bands%num_cb /= 2 .or. cfg%bands%num_vb /= 2) return
    if (.not. allocated(cfg%material_names) .or. .not. allocated(cfg%z_min) .or. &
        .not. allocated(cfg%z_max)) return
    if (size(cfg%material_names) /= 2 .or. &
        size(cfg%z_min) /= 2 .or. size(cfg%z_max) /= 2 .or. cfg%num_layers /= 2) return
    if (trim(cfg%material_names(1)) /= 'Al30Ga70As' .or. &
        trim(cfg%material_names(2)) /= 'GaAs' .or. &
        cfg%z_min(1) /= -200.0_dp .or. cfg%z_max(1) /= 200.0_dp .or. &
        cfg%z_min(2) /= -50.0_dp .or. cfg%z_max(2) /= 50.0_dp) return
    if (.not. allocated(cfg%z)) return
    if (size(cfg%z) /= 201) return
    if (abs(cfg%z(1) + 200.0_dp) > GRID_TOL .or. &
        abs(cfg%z(size(cfg%z)) - 200.0_dp) > GRID_TOL .or. &
        cfg%grid%ndim /= 1 .or. cfg%grid%ny /= 201) return

    ! No external field, strain, self-consistency, BdG, topology, or other
    ! optional optical correction is part of this certificate's meaning.
    if (cfg%external_field%enabled .or. cfg%strain%enabled .or. cfg%sc%enabled /= 0 .or. &
        cfg%bdg%enabled .or. cfg%topo%enabled .or. cfg%scattering%enabled .or. &
        cfg%exciton%enabled .or. allocated(cfg%doping) .or. &
        any(cfg%b_field%components /= 0.0_dp) .or. any(cfg%bdg%B_vec /= 0.0_dp)) return
    if (.not. cfg%optics%enabled .or. cfg%optics%gain_enabled .or. &
        cfg%optics%isbt_enabled .or. cfg%optics%spontaneous_enabled .or. &
        cfg%optics%spin_resolved .or. cfg%optics%linewidth_lorentzian /= 0.030_dp .or. &
        cfg%optics%linewidth_gaussian /= 0.005_dp .or. cfg%optics%refractive_index /= 3.3_dp .or. &
        cfg%optics%temperature /= 300.0_dp .or. cfg%optics%num_energy_points /= 300 .or. &
        cfg%optics%E_min /= 1.3_dp .or. cfg%optics%E_max /= 2.0_dp .or. &
        cfg%optics%carrier_density /= 0.0_dp .or. cfg%optics%gain_carrier_density /= 0.0_dp) return

    ! An explicit solver choice with auto window/mode is required.  This
    ! keeps a generic FEAST request with its own window out of the route.
    if ((trim(cfg%solver%method) /= 'DENSE' .and. trim(cfg%solver%method) /= 'FEAST') .or. &
        trim(cfg%solver%mode) /= 'AUTO' .or. cfg%solver%m0 /= 0 .or. &
        cfg%solver%emin /= 0.0_dp .or. cfg%solver%emax /= 0.0_dp) return

    is_canonical_certificate_config = .true.
  end function is_canonical_certificate_config

end program opticalProperties
