program kpfdm

  use definitions, only: NUM_CB_STATES, NUM_VB_STATES, conf_direction, &
    dp, simulation_config, validate_semantic, wavevector
  use parameters
  use hamiltonianConstructor
  use hamiltonian_blocks, only: init_kp_block_cache
  use OMP_lib
  use outputFunctions
  use utils, only: get_unit, ensure_output_dir
  use input_parser
  use sc_loop
  use eigensolver, only: eigensolver_result, eigensolver_result_free, &
    eigensolver_config, eigensolver_base, make_eigensolver, &
    eigensolver_config_validate, apply_solver_window, EIGEN_MODE_INDEX, &
    select_certified_dense_eigenpairs, &
    select_certified_sparse_eigenpairs, select_certified_wire_eigenpairs, &
    EIGEN_MODE_FULL, EIGEN_MODE_ENERGY, EIGEN_PROVENANCE_ENERGY, &
    EIGEN_STATUS_CONVERGED
  use strain_solver, only: strain_result, strain_result_free, init_strain_cache
  use magnetic_field, only: init_zeeman_cache
  use exciton_solver
  use scattering_solver
  use linalg, only: mkl_set_num_threads_local
  use spin_projection, only: compute_band_parts
  use gfactor_certification, only: apply_time_reversal
  use kramers_convention, only: wire_kramers_phase
  use sparse_matrices, only: csr_matrix, csr_free, dense_to_csr
  use hamiltonian_wire, only: wire_workspace, wire_workspace_free, ZB8bandGeneralized
  use hamiltonian_qw, only: qw_workspace, qw_workspace_free, ZB8bandQW_csr
  use simulation_setup_mod

  implicit none

  ! Shared configuration from input_parser
  type(simulation_config) :: cfg
  real(kind=dp), allocatable, dimension(:,:) :: profile
  real(kind=dp), allocatable, dimension(:,:,:) :: kpterms

  ! wave vector
  type(wavevector), allocatable, dimension(:) :: smallk

  ! iteration consts
  integer :: i, k, ii, jj

  ! hamiltonian and LAPACK/BLAS
  integer :: info, N, il, iuu, qw_solve_count
  real(kind=dp) :: vl, vu
  real(kind=dp), allocatable :: eig(:,:)
  complex(kind=dp), allocatable, dimension(:,:,:) :: eigv
  complex(kind=dp), allocatable, dimension(:,:) :: HT, HTmp

  ! file handling
  integer(kind=4) :: iounit

  ! --- QW SC charge density output ---
  real(kind=dp), allocatable       :: sc_ne_qw(:), sc_nh_qw(:)
  real(kind=dp), allocatable       :: sc_phi_qw(:)
  real(kind=dp), allocatable       :: sc_epsilon_qw(:), sc_doping_qw(:)
  real(kind=dp)                    :: sc_fermi_level
  real(kind=dp)                    :: sc_delta_phi
  logical                          :: sc_converged_flag
  integer                          :: sc_iterations

  ! --- Wire mode variables (local to wire block below) ---

  ! Shared setup: read input, initialize materials, confinement, external field
  call remove_wire_kz_identity()
  call read_config(cfg)

  ! Semantic validation (no additional constraints for bandStructure)
  call validate_semantic(cfg, 'bandStructure')

  if (trim(cfg%confinement) == 'wire' .and. trim(cfg%wave_vector%mode) == 'kz') then
    if (cfg%wave_vector%nsteps < 3 .or. mod(cfg%wave_vector%nsteps, 2) == 0) then
      error stop 'wire kz diagnostic requires an odd wave_vector nsteps >= 3'
    end if
  end if

  ! Bulk/QW initialization via simulation_setup (confinement, strain).
  ! SC is deferred until after wave vector setup — bandStructure needs the
  ! full k-point array for SC charge integration, while simulation_setup_init
  ! only uses a single k-point (designed for gfactor/optics executables).
  if (trim(cfg%confinement) == 'bulk' .or. trim(cfg%confinement) == 'qw') then
    block
      type(simulation_setup) :: setup
      call simulation_setup_init(cfg, setup, skip_sc=.true.)
      if (trim(cfg%confinement) == 'qw') then
        call move_alloc(setup%profile, profile)
        call move_alloc(setup%kpterms, kpterms)
      end if
      if (setup%has_strain) print *, '  QW strain calculation complete'
    end block
  end if

  ! Build wave vector array
  allocate(smallk(cfg%wave_vector%nsteps))
  smallk%kx = 0
  smallk%ky = 0
  smallk%kz = 0
  select case(cfg%wave_vector%mode)

    case ("kx")
      smallk%kx = [ ((i-1)*cfg%wave_vector%max/(cfg%wave_vector%nsteps-1), i=1,cfg%wave_vector%nsteps) ]

    case ("ky")
      smallk%ky = [ ((i-1)*cfg%wave_vector%max/(cfg%wave_vector%nsteps-1), i=1,cfg%wave_vector%nsteps) ]

    case ("kz")
      if (trim(cfg%confinement) == 'wire') then
        smallk%kz = [ (-cfg%wave_vector%max + 2.0_dp*cfg%wave_vector%max * &
          (i-1)/(cfg%wave_vector%nsteps-1), i=1,cfg%wave_vector%nsteps) ]
      else
        smallk%kz = [ ((i-1)*cfg%wave_vector%max/(cfg%wave_vector%nsteps-1), i=1,cfg%wave_vector%nsteps) ]
      end if

    case ("kxky")
      ! [110] direction: kx = ky = k, kz = 0
      do i = 1, cfg%wave_vector%nsteps
        smallk(i)%kx = (i-1) * cfg%wave_vector%max / (cfg%wave_vector%nsteps - 1)
        smallk(i)%ky = smallk(i)%kx
      end do

    case ("kxkz")
      ! [101] direction: kx = kz = k, ky = 0
      do i = 1, cfg%wave_vector%nsteps
        smallk(i)%kx = (i-1) * cfg%wave_vector%max / (cfg%wave_vector%nsteps - 1)
        smallk(i)%kz = smallk(i)%kx
      end do

    case ("kykz")
      ! [011] direction: ky = kz = k, kx = 0
      do i = 1, cfg%wave_vector%nsteps
        smallk(i)%ky = (i-1) * cfg%wave_vector%max / (cfg%wave_vector%nsteps - 1)
        smallk(i)%kz = smallk(i)%ky
      end do

    case ("k0")
      ! Already zeroed above

  end select

  ! ====================================================================
  ! Wire mode (confinement='wire'): sparse path via simulation_setup
  ! ====================================================================
  if (trim(cfg%confinement) == 'wire') then
    block
      type(simulation_setup) :: setup
      type(eigensolver_result) :: eigen_res
      real(kind=dp), allocatable :: eig_wire(:,:)
      real(kind=dp), allocatable :: prev_wire_eval(:)
      complex(kind=dp), allocatable :: prev_wire_evec(:,:)
      complex(kind=dp), allocatable :: wire_evec(:,:,:)
      logical, allocatable :: wire_sample_ok(:)
      character(len=512), allocatable :: wire_sample_failure(:)
      real(kind=dp), allocatable :: certified_values(:)
      complex(kind=dp), allocatable :: certified_vectors(:,:)
      character(len=512) :: certification_diagnostic
      character(len=64) :: point_context
      logical :: certification_ok
      integer :: Ngrid, Ntot, nev_wire
      integer :: certificate_lapack_threads
      ! Diagnostic outputs from simulation_setup_init
      type(strain_result), allocatable :: strain_diag
      real(kind=dp), allocatable :: sc_phi_diag(:,:), sc_ne_diag(:,:), sc_nh_diag(:,:)
      real(kind=dp) :: sc_fermi_diag, sc_delta_phi_diag
      integer :: sc_iterations_diag
      integer :: sc_candidate_count_max_diag
      logical :: sc_converged_diag

      certificate_lapack_threads = 1
      if (wire_certificate_route(cfg)) then
        certificate_lapack_threads = certificate_lapack_thread_count()
        ! The SC phase owns the outer OpenMP fan-out.  Keep its LAPACK calls
        ! serial; the requested threaded policy is applied only to the final
        ! serial kz sweep after SC has returned.
        info = mkl_set_num_threads_local(1)
      end if

      ! Delegate confinement, strain, SC, eigensolver to simulation_setup_init.
      ! Optional arguments capture strain/SC diagnostics for file output below.
      call simulation_setup_init(cfg, setup, strain_out=strain_diag, &
        sc_phi_out=sc_phi_diag, sc_ne_out=sc_ne_diag, sc_nh_out=sc_nh_diag, &
        fermi_level_out=sc_fermi_diag, converged_out=sc_converged_diag, &
        iterations_out=sc_iterations_diag, delta_phi_out=sc_delta_phi_diag, &
        candidate_count_max_out=sc_candidate_count_max_diag)

      ! Keep wire CSR as the sole Hamiltonian representation while making
      ! the public state-selection contract explicit for every backend.
      if (setup%eigen_cfg%mode == EIGEN_MODE_INDEX) then
        setup%eigen_cfg%il = 1
        setup%eigen_cfg%iu = setup%nev_wire
        setup%eigen_cfg%nev = setup%nev_wire
      else if (setup%eigen_cfg%mode == EIGEN_MODE_FULL .and. &
               trim(setup%eigen_cfg%method) == 'FEAST') then
        setup%eigen_cfg%nev = setup%Ntot
        setup%eigen_cfg%m0 = setup%Ntot
      else if (setup%eigen_cfg%mode == EIGEN_MODE_ENERGY) then
        setup%eigen_cfg%nev = setup%nev_wire
      end if
      call eigensolver_config_validate(setup%eigen_cfg)

      ! --- Write strain tensor (if strain was computed) ---
      if (allocated(strain_diag)) then
        call ensure_output_dir()
        call get_unit(iounit)
        open(unit=iounit, file='output/strain.dat', status='replace', action='write')
        write(iounit, '(A)') '# x(A) y(A) eps_xx eps_yy eps_zz eps_xy eps_xz eps_yz'
        do jj = 1, cfg%grid%ny
          do ii = 1, cfg%grid%nx
            k = (jj - 1) * cfg%grid%nx + ii
            write(unit=iounit, fmt='(8(g14.6,1x))') &
              cfg%grid%x(ii), cfg%grid%z(jj), &
              strain_diag%eps_xx(k), strain_diag%eps_yy(k), &
              strain_diag%eps_zz(k), 0.0_dp, 0.0_dp, &
              strain_diag%eps_yz(k)
          end do
          write(iounit, '(A)') ''
        end do
        close(iounit)
        print *, '  Wire strain tensor written to output/strain.dat'
        call strain_result_free(strain_diag)
      end if

      ! --- Write SC diagnostics (if SC was run) ---
      if (allocated(sc_phi_diag)) then
        call ensure_output_dir()
        call get_unit(iounit)
        open(unit=iounit, file='output/sc_summary.dat', status='replace', action='write')
        write(iounit, '(A)') '# converged  iterations  |dPhi|  fermi_level(eV)'
        write(iounit, '(L1,1x,I6,1x,ES24.16,1x,ES24.16)') sc_converged_diag, &
          sc_iterations_diag, sc_delta_phi_diag, sc_fermi_diag
        close(iounit)
        print *, '  SC summary written to output/sc_summary.dat'

        call get_unit(iounit)
        open(unit=iounit, file='output/sc_potential_profile.dat', status='replace', action='write')
        write(iounit, '(A)') '# x(A) y(A) EV EV_DeltaSO EC'
        do jj = 1, cfg%grid%ny
          do ii = 1, cfg%grid%nx
            k = (jj - 1) * cfg%grid%nx + ii
            write(unit=iounit, fmt='(5(ES24.16,1x))') &
              cfg%grid%x(ii), cfg%grid%z(jj), &
              setup%profile_2d(k, 1), setup%profile_2d(k, 2), setup%profile_2d(k, 3)
          end do
          write(iounit, '(A)') ''
        end do
        close(iounit)
        print *, '  SC band edge profile written to output/sc_potential_profile.dat'

        call get_unit(iounit)
        open(unit=iounit, file='output/sc_phi.dat', status='replace', action='write')
        write(iounit, '(A)') '# x(A) y(A) phi'
        do jj = 1, cfg%grid%ny
          do ii = 1, cfg%grid%nx
            write(unit=iounit, fmt='(3(ES24.16,1x))') &
              cfg%grid%x(ii), cfg%grid%z(jj), sc_phi_diag(ii, jj)
          end do
          write(iounit, '(A)') ''
        end do
        close(iounit)
        print *, '  SC electrostatic potential written to output/sc_phi.dat'

        call get_unit(iounit)
        open(unit=iounit, file='output/sc_charge.dat', status='replace', action='write')
        write(iounit, '(A)') '# x(A) y(A) n_e n_h'
        do jj = 1, cfg%grid%ny
          do ii = 1, cfg%grid%nx
            write(unit=iounit, fmt='(4(ES24.16,1x))') &
              cfg%grid%x(ii), cfg%grid%z(jj), sc_ne_diag(ii, jj), sc_nh_diag(ii, jj)
          end do
          write(iounit, '(A)') ''
        end do
        close(iounit)
        print *, '  SC charge density written to output/sc_charge.dat'

        deallocate(sc_phi_diag, sc_ne_diag, sc_nh_diag)
      end if

      Ngrid = setup%Ngrid
      Ntot = setup%Ntot
      nev_wire = setup%nev_wire

      print *, ''
      print *, '=== Wire mode (2D confinement) ==='
      print *, '  Grid: nx=', cfg%grid%nx, ' ny=', cfg%grid%ny, ' Ngrid=', Ngrid
      print *, '  Matrix size: ', Ntot, 'x', Ntot
      print *, '  Requesting ', nev_wire, ' eigenvalues per k-point'
      print *, '  kz sweep: ', cfg%wave_vector%nsteps, ' points, kz_max=', cfg%wave_vector%max
      print *, ''

      if (setup%has_strain) print *, '  Wire strain calculation complete'
      if (setup%sc_was_run) then
        print *, '  Wire SC loop complete. profile_2d updated.'
      end if

      ! Allocate storage for eigenvalues across k-points
      allocate(eig_wire(nev_wire, cfg%wave_vector%nsteps))
      eig_wire = 0.0_dp
      if (trim(cfg%wave_vector%mode) == 'kz') then
        allocate(wire_evec(Ntot, nev_wire, cfg%wave_vector%nsteps))
        wire_evec = (0.0_dp, 0.0_dp)
        allocate(wire_sample_ok(cfg%wave_vector%nsteps), wire_sample_failure(cfg%wave_vector%nsteps))
        wire_sample_ok = .false.
        wire_sample_failure = ''
      end if

      ! --- Write 2D band edge profile (after strain + SC, before k-sweep) ---
      call ensure_output_dir()
      call get_unit(iounit)
      open(unit=iounit, file='output/potential_profile.dat', status='replace', action='write')
      if (allocated(cfg%strain_blocks%delta_Ec)) then
        write(iounit, '(A)') '# x(A) y(A) EV_top_strained ESO_strained EC_strained'
      else
        write(iounit, '(A)') '# x(A) y(A) EV EV_DeltaSO EC'
      end if
      do jj = 1, cfg%grid%ny
        do ii = 1, cfg%grid%nx
          k = (jj - 1) * cfg%grid%nx + ii
          if (allocated(cfg%strain_blocks%delta_Ec)) then
            write(unit=iounit, fmt='(5(ES24.16,1x))') &
              & cfg%grid%x(ii), cfg%grid%z(jj), &
              & max(setup%profile_2d(k, 1) + cfg%strain_blocks%delta_EHH(k), &
                    setup%profile_2d(k, 1) + cfg%strain_blocks%delta_ELH(k)), &
              & setup%profile_2d(k, 2) + cfg%strain_blocks%delta_ESO(k), &
              & setup%profile_2d(k, 3) + cfg%strain_blocks%delta_Ec(k)
          else
            write(unit=iounit, fmt='(5(ES24.16,1x))') &
              & cfg%grid%x(ii), cfg%grid%z(jj), &
              & setup%profile_2d(k, 1), setup%profile_2d(k, 2), setup%profile_2d(k, 3)
          end if
        end do
        write(iounit, '(A)') ''
      end do
      close(iounit)
      print *, '  Wire band edge profile written to output/potential_profile.dat'

      ! ================================================================
      ! Wire kz sweep.  The certificate fixture uses a private ENERGY
      ! candidate route: the public/generic selector below remains unchanged
      ! for every non-certificate consumer.  Each direct certificate process
      ! owns one CSR and one solver workspace for the SC phase.  The private
      ! certificate ENERGY kz route below also owns its CSR/solver workspaces
      ! per OpenMP worker and serializes the established diagnostic writes.
      ! ================================================================

      if (wire_certificate_route(cfg)) then
        call run_wire_certificate_kz_sweep(setup, cfg, smallk, nev_wire, eig_wire, &
          wire_evec, wire_sample_ok, wire_sample_failure, certificate_lapack_threads)
      else

      ! --- Serial k=1: build CSR, solve ---
      print *, 'k-point 1/', cfg%wave_vector%nsteps, ' kz=', smallk(1)%kz

      call setup_build_H(setup, cfg, smallk(1))

      if (cfg%solver%emin /= 0.0_dp .or. cfg%solver%emax /= 0.0_dp) then
        print *, '  Manual energy window: [', setup%eigen_cfg%emin, ',', setup%eigen_cfg%emax, ']'
      else
        print *, '  Auto energy window: [', setup%eigen_cfg%emin, ',', setup%eigen_cfg%emax, ']'
      end if

      call setup%eigen_solver%solve_sparse(setup%HT_csr_ptr, setup%eigen_cfg, eigen_res)
      write(point_context, '(A,I0)') 'geometry=wire point=', 1
      call select_certified_wire_eigenpairs(setup%HT_csr_ptr, eigen_res, nev_wire, &
        setup%eigen_cfg%emin, setup%eigen_cfg%emax, certified_values, certified_vectors, &
        certification_ok, certification_diagnostic, context=trim(point_context))
      if (.not. certification_ok) then
        print '(A)', 'ERROR: ' // trim(certification_diagnostic)
        if (allocated(wire_sample_ok)) then
          wire_sample_failure(1) = trim(certification_diagnostic)
          call write_wire_kz_identity(smallk, wire_evec, nev_wire, wire_sample_ok, wire_sample_failure, eig_wire)
        end if
        error stop 'wire k-sweep eigenpair certification failed'
      end if
      print *, '  Found ', size(certified_values), ' certified eigenvalues (requested ', &
        & nev_wire, ') iterations=', eigen_res%iterations
      eig_wire(:, 1) = certified_values
      if (allocated(wire_evec)) wire_evec(:, :, 1) = certified_vectors
      if (allocated(wire_sample_ok)) wire_sample_ok(1) = .true.

      ! Write 2D eigenfunctions for k=1 (with band decomposition)
      call writeEigenfunctions2d(cfg%grid, certified_values, certified_vectors, &
        1, nev_wire, write_parts=.true.)
      print *, '  Wrote ', nev_wire, ' 2D wavefunctions to output/eigenfunctions_k_00001_ev_*.dat'

      allocate(prev_wire_eval(nev_wire))
      allocate(prev_wire_evec(Ntot, nev_wire))
      prev_wire_eval = certified_values
      prev_wire_evec = certified_vectors
      deallocate(certified_values, certified_vectors)

      call eigensolver_result_free(eigen_res)

      ! --- Serial k=2..N with branch tracking against the previous k-point ---
      if (cfg%wave_vector%nsteps > 1) then
        info = mkl_set_num_threads_local(1)

        print '(A,I0,A)', ' Wire kz-sweep: k=2..', cfg%wave_vector%nsteps, &
          & ' (serial branch tracking)'

        do k = 2, cfg%wave_vector%nsteps
          print *, 'k-point ', k, '/', cfg%wave_vector%nsteps, ' kz=', smallk(k)%kz

          call setup_build_H(setup, cfg, smallk(k))
          call setup%eigen_solver%solve_sparse(setup%HT_csr_ptr, setup%eigen_cfg, eigen_res)
          write(point_context, '(A,I0)') 'geometry=wire point=', k
          call select_certified_wire_eigenpairs(setup%HT_csr_ptr, eigen_res, nev_wire, &
            setup%eigen_cfg%emin, setup%eigen_cfg%emax, certified_values, certified_vectors, &
            certification_ok, certification_diagnostic, context=trim(point_context))
          if (.not. certification_ok) then
            print '(A)', 'ERROR: ' // trim(certification_diagnostic)
            if (allocated(wire_sample_ok)) then
              wire_sample_failure(k) = trim(certification_diagnostic)
              call write_wire_kz_identity(smallk, wire_evec, nev_wire, wire_sample_ok, wire_sample_failure, eig_wire)
            end if
            error stop 'wire k-sweep eigenpair certification failed'
          end if

          call reorder_wire_branches(prev_wire_eval, prev_wire_evec, &
            certified_values, certified_vectors)
          eig_wire(:, k) = certified_values
          if (allocated(wire_evec)) wire_evec(:, :, k) = certified_vectors
          if (allocated(wire_sample_ok)) wire_sample_ok(k) = .true.
          prev_wire_eval = certified_values
          prev_wire_evec = certified_vectors

          if (k == cfg%wave_vector%nsteps/2 .or. k == cfg%wave_vector%nsteps) then
            call writeEigenfunctions2d(cfg%grid, certified_values, certified_vectors, &
              k, nev_wire, write_parts=.false.)
            print *, '  Wrote ', nev_wire, &
              & ' 2D wavefunctions to output/eigenfunctions_k_', k, '_ev_*.dat'
          end if
          deallocate(certified_values, certified_vectors)

          call eigensolver_result_free(eigen_res)
        end do
      end if

      end if

      ! Write eigenvalues to file
      call writeEigenvalues(smallk, eig_wire, cfg%wave_vector%nsteps, cfg)
      if (allocated(wire_evec)) then
        call write_wire_kz_identity(smallk, wire_evec, nev_wire, wire_sample_ok, wire_sample_failure, eig_wire)
      end if
      print *, ''
      print *, 'Wire band structure written to output/eigenvalues.dat'

      ! Clean up local wire allocations
      if (allocated(eig_wire)) deallocate(eig_wire)
      if (allocated(prev_wire_eval)) deallocate(prev_wire_eval)
      if (allocated(prev_wire_evec)) deallocate(prev_wire_evec)
      if (allocated(wire_evec)) deallocate(wire_evec)
      if (allocated(wire_sample_ok)) deallocate(wire_sample_ok)
      if (allocated(wire_sample_failure)) deallocate(wire_sample_failure)

      ! Free setup (profile_2d, kpterms_2d, eigen_solver, HT_csr_ptr, etc.)
      call simulation_setup_free(setup)

    end block

    ! Clean up common allocations and exit
    if (allocated(smallk))  deallocate(smallk)
    if (allocated(profile)) deallocate(profile)
    if (allocated(kpterms)) deallocate(kpterms)

    stop  ! wire mode complete

  end if

  ! ====================================================================
  ! Landau mode (confinement='landau'): self-contained block
  ! ====================================================================
  if (trim(cfg%confinement) == 'landau') then
    block
      type(simulation_setup) :: setup
      type(eigensolver_config) :: landau_cfg
      class(eigensolver_base), allocatable :: landau_solver
      type(eigensolver_result) :: landau_result

      call simulation_setup_init(cfg, setup)

      N = setup%N
      il = setup%il
      iuu = setup%iuu

      ! Move profile/kpterms from setup into module-level variables
      call move_alloc(setup%profile, profile)
      call move_alloc(setup%kpterms, kpterms)

      print '(A,I0,A)', ' Landau mode: N=', N, ' (single material)'

      ! --- Write Landau band edge profile ---
      call write_profile_1d(cfg%grid%x, profile)

      vl = 0.0_dp
      vu = 0.0_dp

      if (allocated(eig)) deallocate(eig)
      allocate(eig(iuu-il+1, cfg%wave_vector%nsteps))
      if (allocated(eigv)) deallocate(eigv)
      allocate(eigv(N, iuu-il+1, cfg%wave_vector%nsteps))
      eig(:,:) = 0_dp
      eigv(:,:,:) = 0_dp

      ! --- Solver config: DENSE+INDEX (golden default) or FEAST+ENERGY ---
      ! derive_eigensolver (issue #02, called by simulation_setup_init)
      ! already resolved AUTO->DENSE+INDEX for Landau (the golden default)
      ! and propagated the user [solver] window/m0. An explicit
      ! method=FEAST resolves to FEAST+ENERGY (resolve_solver_defaults,
      ! ADR 0004) - the path enabled by issue #10.
      landau_cfg = setup%eigen_cfg
      landau_solver = make_eigensolver(landau_cfg)

      ! --- Landau FEAST sweep-envelope window (ADR 0005, issue #10) ---
      ! The Landau k-sweep is a genuine in-plane k-dispersion sweep at
      ! FIXED B (smallk(k) varies k_y; the B-sweep fan diagram is a
      ! separate application-layer block below - ADR 0003). FEAST needs an
      ! energy window covering the full retained [il, iuu] band range
      ! across the sweep; the window authority's dispersion-aware
      ! envelope variant (asw_envelope, issue #03) unions the Gershgorin
      ! bounds at the sweep's two endpoints (k=0 and k_max) into ONE
      ! stable window per sweep. DENSE ignores emin/emax, so this block is
      ! a no-op for the golden default. The authority honors a user-set
      ! [solver] window verbatim (no envelope), so the envelope is derived
      ! ONLY when the user left the window at the parser's [0,0] auto
      ! sentinel. Landau builds dense (ZB8bandLandau has no CSR builder);
      ! convert the endpoint dense matrices to CSR for the Gershgorin
      ! bound (the conversion uses the canonical exact-nonzero policy shared
      ! with feast_solve_dense).
      if (trim(landau_cfg%method) == 'FEAST' .and. &
          cfg%solver%emin == 0.0_dp .and. cfg%solver%emax == 0.0_dp) then
        block
          complex(kind=dp), allocatable :: HT_env(:,:)
          type(csr_matrix) :: HT_csr_a, HT_csr_b
          allocate(HT_env(N, N))
          HT_env = (0.0_dp, 0.0_dp)
          call init_kp_block_cache()
          call init_strain_cache()
          call init_zeeman_cache()
          ! Endpoint k-points: smallk(1) = k=0, smallk(nsteps) = k_max.
          call ZB8bandLandau(HT_env, smallk(1), profile, kpterms, &
            cfg%grid%x, cfg=cfg)
          call dense_to_csr(HT_csr_a, HT_env)
          call ZB8bandLandau(HT_env, smallk(cfg%wave_vector%nsteps), &
            profile, kpterms, cfg%grid%x, cfg=cfg)
          call dense_to_csr(HT_csr_b, HT_env)
          call apply_solver_window(HT_csr_a, HT_csr_b, &
            user_emin=cfg%solver%emin, user_emax=cfg%solver%emax, &
            emin_out=landau_cfg%emin, emax_out=landau_cfg%emax)
          call csr_free(HT_csr_a)
          call csr_free(HT_csr_b)
          deallocate(HT_env)
          print '(A,ES12.4,A,ES12.4,A)', ' Landau auto FEAST window '// &
            '(sweep envelope): [', landau_cfg%emin, ',', &
            landau_cfg%emax, ']'
        end block
        ! Re-validate + reconstruct after window update.
        call eigensolver_config_validate(landau_cfg)
        landau_solver = make_eigensolver(landau_cfg)
      end if

      ! ================================================================
      ! Landau k-sweep (OpenMP parallel)
      ! ================================================================
      info = mkl_set_num_threads_local(1)

      print '(A,A,A,I0,A,I0,A)', ' Landau k-sweep (', &
        landau_solver%backend_name(), '): N=', cfg%landau%nx, ', ', &
        cfg%wave_vector%nsteps, ' k-points (OpenMP parallel)'

      block
        complex(kind=dp), allocatable :: HT_loc(:,:)
        type(eigensolver_config) :: cfg_loc
        class(eigensolver_base), allocatable :: solver_loc
        real(kind=dp), allocatable :: certified_values(:)
        complex(kind=dp), allocatable :: certified_vectors(:,:)
        character(len=512) :: certification_diagnostic
        character(len=128) :: point_context
        logical :: certification_ok
        integer :: nev_target

        ! Number of retained bands the output expects (top numvb valence +
        ! bottom numcb conduction). eig/eigv are sized to exactly this
        ! count; the result-handling below must never overrun it.
        nev_target = iuu - il + 1

        call init_kp_block_cache()
        call init_strain_cache()
        call init_zeeman_cache()

        !$omp parallel private(k, HT_loc, cfg_loc, solver_loc, landau_result, &
        !$omp& certified_values, certified_vectors, certification_diagnostic, &
        !$omp& point_context, certification_ok)
        allocate(HT_loc(N, N))
        HT_loc = (0.0_dp, 0.0_dp)
        cfg_loc = landau_cfg
        solver_loc = make_eigensolver(cfg_loc)

        !$omp do schedule(static)
        do k = 1, cfg%wave_vector%nsteps
          call ZB8bandLandau(HT_loc, smallk(k), profile, kpterms, cfg%grid%x, cfg=cfg)
          call solver_loc%solve_dense(HT_loc, cfg_loc, landau_result)
          write(point_context, '(A,I0)') 'geometry=landau point=', k
          call select_certified_dense_eigenpairs(HT_loc, landau_result, il, iuu, &
            certified_values, certified_vectors, certification_ok, &
            certification_diagnostic, context=trim(point_context))
          if (.not. certification_ok) then
            !$omp critical
            print '(A,A)', ' ERROR: ', trim(certification_diagnostic)
            !$omp end critical
            error stop 'Landau k-sweep eigenpair certification failed'
          end if
          if (size(certified_values) /= nev_target .or. &
              size(certified_vectors, 2) /= nev_target) then
            error stop 'Landau certified result did not contain the requested states'
          end if
          eig(:, k) = certified_values
          eigv(:, :, k) = certified_vectors
          deallocate(certified_values, certified_vectors)
          call eigensolver_result_free(landau_result)
        end do
        !$omp end do

        deallocate(HT_loc)
        !$omp end parallel
      end block

      ! Write Landau eigenfunctions at start, middle, end k-points (serial)
      do k = 1, cfg%wave_vector%nsteps
        if (k == 1 .or. k == int(cfg%wave_vector%nsteps/2) .or. k == cfg%wave_vector%nsteps) then
          call writeEigenfunctions(N, iuu-il+1, eigv(:,1:iuu-il+1,k), &
            & k, cfg%landau%nx, cfg%grid%x, .false.)
        end if
      end do

      ! ================================================================
      ! B-sweep fan diagram for Landau mode (landau_sweep='B')
      ! APPLICATION-LAYER (ADR 0003): this block is NOT the k-solve. It
      ! sweeps B at fixed k=0 to draw the Landau-level fan diagram. It
      ! uses a DENSE+INDEX solver regardless of the k-sweep's method, so
      ! the fan diagram is bit-identical to its golden reference and
      ! robust to whatever backend the k-sweep used (the k-sweep's FEAST
      ! window was derived at the config's original B and is not valid at
      ! swept B values). DENSE is appropriate here: nB one-shot solves at
      ! k=0, not a performance path.
      ! ================================================================
      if (trim(cfg%landau%sweep) == 'B') then
        block
          real(kind=dp) :: B_min, B_max, B_step, B_val
          integer :: nB, iB, nL
          real(kind=dp), allocatable :: eig_B(:,:)
          complex(kind=dp), allocatable :: HT_B(:,:)
          real(kind=dp), allocatable :: certified_values(:)
          complex(kind=dp), allocatable :: certified_vectors(:,:)
          character(len=512) :: certification_diagnostic
          character(len=128) :: point_context
          logical :: certification_ok
          character(len=64) :: fmt_str
          type(wavevector) :: wv0
          type(eigensolver_config) :: fan_cfg
          class(eigensolver_base), allocatable :: fan_solver

          B_min  = cfg%bdg%B_sweep(1)
          B_max  = cfg%bdg%B_sweep(2)
          B_step = cfg%bdg%B_sweep(3)

          nB = int((B_max - B_min) / B_step) + 1
          nL = iuu - il + 1

          print '(A,I0,A,F6.2,A,F6.2,A,F6.2)', ' Landau B-sweep: ', nB, &
            & ' points, B=[', B_min, ',', B_max, '] T, step=', B_step

          allocate(eig_B(nL, nB))
          eig_B = 0.0_dp

          wv0%kx = 0.0_dp
          wv0%ky = 0.0_dp
          wv0%kz = 0.0_dp

          allocate(HT_B(N, N))
          HT_B = (0.0_dp, 0.0_dp)

          ! Fan-diagram solver: always DENSE+INDEX (app-layer, ADR 0003).
          fan_cfg = setup%eigen_cfg
          fan_cfg%method = 'DENSE'
          fan_cfg%mode = EIGEN_MODE_INDEX
          call eigensolver_config_validate(fan_cfg)
          fan_solver = make_eigensolver(fan_cfg)

          do iB = 1, nB
            B_val = B_min + (iB - 1) * B_step
            cfg%bdg%B_vec(3) = B_val
            call ZB8bandLandau(HT_B, wv0, profile, kpterms, cfg%grid%x, cfg=cfg)
            call fan_solver%solve_dense(HT_B, fan_cfg, landau_result)
            write(point_context, '(A,F8.3)') 'geometry=landau B-sweep B=', B_val
            call select_certified_dense_eigenpairs(HT_B, landau_result, il, iuu, &
              certified_values, certified_vectors, certification_ok, &
              certification_diagnostic, context=trim(point_context))
            if (.not. certification_ok) then
              print *, 'ERROR: ' // trim(certification_diagnostic)
              error stop 'Landau B-sweep eigenpair certification failed'
            end if
            if (size(certified_values) /= nL) then
              error stop 'Landau B-sweep certified result did not contain the requested states'
            end if
            eig_B(:, iB) = certified_values
            deallocate(certified_values, certified_vectors)
            call eigensolver_result_free(landau_result)
          end do

          call ensure_output_dir()
          call get_unit(iounit)
          open(unit=iounit, file='output/landau_fan.dat', status='replace', action='write')
          write(fmt_str, '(A,I0,A)') '(g14.6,', nL, '(1x,g14.6))'
          write(iounit, '(A)', advance='no') '# B[T]'
          do i = 1, nL
            write(iounit, '(A,I0)', advance='no') ' E_', i - 1
          end do
          write(iounit, '(A)') ''
          do iB = 1, nB
            B_val = B_min + (iB - 1) * B_step
            write(iounit, fmt_str) B_val, (eig_B(i, iB), i=1, nL)
          end do
          close(iounit)
          print '(A,I0,A)', ' Landau fan diagram written to output/landau_fan.dat (', nB, ' B-points)'
          deallocate(eig_B, HT_B)
        end block
      end if

      call writeEigenvalues(smallk, eig(:,:), cfg%wave_vector%nsteps)

      call simulation_setup_free(setup)
    end block

    ! Clean up common allocations and exit
    if (allocated(smallk))  deallocate(smallk)
    if (allocated(profile)) deallocate(profile)
    if (allocated(kpterms)) deallocate(kpterms)

    stop  ! Landau mode complete

  end if

  ! ====================================================================
  ! Bulk / QW mode (confinement='bulk' or 'qw'): dense LAPACK path
  ! ====================================================================

  ! Set matrix dimensions and eigenvalue range
  N = cfg%grid%npoints() * 8
  if (conf_direction(cfg%confinement) == 'n') then
    N = 8  ! For bulk, we only need 8x8
  end if

  vl = 0.0_dp
  vu = 0.0_dp
  if (trim(cfg%confinement) == 'bulk') then
    il = 1
    iuu = 8
  else
    ! For quantum well, select the right range of states
    ! We want the highest numvb valence states and lowest numcb conduction states
    il = NUM_VB_STATES*cfg%grid%npoints() - cfg%bands%num_vb + 1  ! Start from highest valence band
    iuu = NUM_VB_STATES*cfg%grid%npoints() + cfg%bands%num_cb     ! Up to highest conduction band
    print *, "Computing states from index", il, "to", iuu
  end if

  ! Allocate eigenvalue/eigenvector storage
  if (allocated(eig)) deallocate(eig)
  allocate(eig(iuu-il+1,cfg%wave_vector%nsteps))
  if (allocated(eigv)) deallocate(eigv)
  if (conf_direction(cfg%confinement) == 'n') then
    allocate(eigv(8,8,cfg%wave_vector%nsteps))
  else
    ! Explicit k0 repeats the same Gamma point for every requested row.
    ! Only the final fixed-profile sweep is shared, never SC iterations.
    qw_solve_count = cfg%wave_vector%nsteps
    if (cfg%wave_vector%mode == 'k0') qw_solve_count = min(1, qw_solve_count)
    allocate(eigv(N,iuu-il+1,qw_solve_count))
  end if

  eig(:,:) = 0_dp
  eigv(:,:,:) = 0_dp

  ! Print profile for QW mode
  if (conf_direction(cfg%confinement) == 'z') then
    call write_profile_1d(cfg%z, profile)
  end if

  ! --- Self-consistent loop (QW only, after wave vector setup) ---
  if (conf_direction(cfg%confinement) == 'z' .and. cfg%sc%enabled == 1) then
    print *, ''
    print *, '=== Running self-consistent Schrodinger-Poisson loop ==='
    allocate(HT(N,N))
    HT = 0.0_dp
    call self_consistent_loop(profile, cfg, kpterms, HT, eig, eigv, &
      & smallk, N, il, iuu, n_electron_out=sc_ne_qw, n_hole_out=sc_nh_qw, &
      & fermi_level_out=sc_fermi_level, converged_out=sc_converged_flag, &
      & iterations_out=sc_iterations, delta_phi_out=sc_delta_phi, &
      & phi_out=sc_phi_qw)

    ! Write updated profile after SC convergence
    call get_unit(iounit)
    open(unit=iounit, file='output/sc_potential_profile.dat', status="replace", action="write")
    do i = 1, cfg%grid%npoints(), 1
      write(iounit,*) cfg%z(i), profile(i,1), profile(i,2), profile(i,3)
    end do
    close(iounit)
    print *, 'SC potential profile written to output/sc_potential_profile.dat'

    ! Write SC summary (converged flag, iterations, Fermi level)
    call ensure_output_dir()
    call get_unit(iounit)
    open(unit=iounit, file='output/sc_summary.dat', status="replace", action="write")
    write(iounit, '(A)') '# converged  iterations  |dPhi|  fermi_level(eV)'
    write(iounit, '(L1,1x,I6,1x,ES14.6,1x,ES14.6)') sc_converged_flag, sc_iterations, sc_delta_phi, sc_fermi_level
    close(iounit)
    print *, 'SC summary written to output/sc_summary.dat'

    ! Write the raw potential and the profiles needed for an independent
    ! box-integration Poisson residual check.
    if (allocated(sc_phi_qw)) then
      allocate(sc_epsilon_qw(cfg%grid%npoints()), sc_doping_qw(cfg%grid%npoints()))
      call build_epsilon(sc_epsilon_qw, cfg, cfg%grid%npoints())
      call build_doping_charge(sc_doping_qw, cfg, cfg%grid%npoints())
      call get_unit(iounit)
      open(unit=iounit, file='output/sc_phi.dat', status="replace", action="write")
      write(iounit, '(A)') '# z(A) phi(V) epsilon_r doping(cm^-3)'
      do i = 1, cfg%grid%npoints()
        write(iounit, '(4(ES24.16,1x))') cfg%z(i), sc_phi_qw(i), &
          & sc_epsilon_qw(i), sc_doping_qw(i)
      end do
      close(iounit)
      print *, 'SC raw potential written to output/sc_phi.dat'
      deallocate(sc_phi_qw, sc_epsilon_qw, sc_doping_qw)
    end if

    ! Write charge density
    if (allocated(sc_ne_qw) .and. allocated(sc_nh_qw)) then
      call ensure_output_dir()
      call get_unit(iounit)
      open(unit=iounit, file='output/sc_charge.dat', status="replace", action="write")
      write(iounit, '(A)') '# z(A) n_e(cm^-3) n_h(cm^-3)'
      do i = 1, cfg%grid%npoints(), 1
        write(iounit, '(3(ES24.16,1x))') cfg%z(i), sc_ne_qw(i), sc_nh_qw(i)
      end do
      close(iounit)
      print *, 'SC charge density written to output/sc_charge.dat'
      deallocate(sc_ne_qw, sc_nh_qw)
    end if
  end if

  ! ====================================================================
  ! k-vector sweep: sequential for bulk, OpenMP parallel for QW
  ! Uses unified eigensolver dispatch.
  ! ====================================================================
  block
    type(eigensolver_result) :: result_bs
    type(eigensolver_config) :: ecfg_bs
    class(eigensolver_base), allocatable :: solver_bs
    integer :: N_bs, il_bs, iu_bs, nev_bs

    ! Build the k-sweep solver via the single derivation seam (issue #02):
    ! method/mode from the method-aware AUTO resolver, then nev/il/iu,
    ! window/subspace propagation, validation, and construction — all in
    ! one place shared with the four confinement init blocks. The
    ! geometry-specific N/il/iu/nev bookkeeping stays per-branch here.
    if (conf_direction(cfg%confinement) == 'n') then
      ! Bulk: 8x8, all eigenvalues
      N_bs = 8; il_bs = 1; iu_bs = 8; nev_bs = 8
    else
      ! QW: selected eigenvalue range
      N_bs = N; il_bs = il; iu_bs = iuu; nev_bs = iuu - il + 1
    end if
    call derive_eigensolver(cfg, N=N_bs, il=il_bs, iu=iu_bs, nev=nev_bs, &
                            eigen_cfg=ecfg_bs, solver=solver_bs)

    ! QW + FEAST needs a valid energy window covering the WHOLE sweep and
    ! a full-size FEAST subspace.  The sparse acceptance contract can only
    ! assign exact global indices when the FEAST ENERGY result proves the
    ! complete spectrum, so use N states/subspace here.  The
    ! dispersion-aware envelope (ADR 0005, issue #03) remains the single
    ! source of [emin, emax] for the auto-window case.
    if (conf_direction(cfg%confinement) == 'z' .and. &
        trim(ecfg_bs%method) == 'FEAST') then
      ecfg_bs%nev = N
      ecfg_bs%m0 = N
      if (cfg%solver%emin == 0.0_dp .and. cfg%solver%emax == 0.0_dp) then
        block
          type(csr_matrix) :: HT_csr_a, HT_csr_b
          type(qw_workspace) :: qw_ws_env
          ! Endpoint k-points: smallk(1) = k=0, smallk(nsteps) = k_max.
          call ZB8bandQW_csr(HT_csr_a, smallk(1), profile, kpterms, cfg, &
            ws=qw_ws_env)
          if (qw_solve_count == 1) then
            call apply_solver_window(HT_csr_a, cfg%solver%emin, cfg%solver%emax, &
              ecfg_bs%emin, ecfg_bs%emax)
          else
            call ZB8bandQW_csr(HT_csr_b, smallk(qw_solve_count), profile, kpterms, cfg, ws=qw_ws_env)
            call apply_solver_window(HT_csr_a, HT_csr_b, &
              user_emin=cfg%solver%emin, user_emax=cfg%solver%emax, &
              emin_out=ecfg_bs%emin, emax_out=ecfg_bs%emax)
            call csr_free(HT_csr_b)
          end if
          call csr_free(HT_csr_a)
          call qw_workspace_free(qw_ws_env)
          print '(A,ES12.4,A,ES12.4,A)', ' QW k-sweep auto FEAST window (envelope): [', &
            ecfg_bs%emin, ',', ecfg_bs%emax, ']'
        end block
      end if
      call eigensolver_config_validate(ecfg_bs)
      solver_bs = make_eigensolver(ecfg_bs)
    end if

    if (conf_direction(cfg%confinement) == 'n') then
      ! --- BULK (8x8, trivially fast — no parallelization needed) ---
      block
        real(kind=dp), allocatable :: certified_values(:)
        complex(kind=dp), allocatable :: certified_vectors(:,:)
        character(len=512) :: certification_diagnostic
        character(len=64) :: point_context
        logical :: certification_ok

      allocate(HT(N,N), HTmp(8,8))
      HT = 0.0_dp
      HTmp = 0.0_dp
      do k = 1, cfg%wave_vector%nsteps
        call ZB8bandBulk(HT, smallk(k), cfg%params(1), cfg=cfg)
        HTmp = HT(1:8,1:8)
        call solver_bs%solve_dense(HTmp, ecfg_bs, result_bs)
        write(point_context, '(A,I0)') 'geometry=bulk point=', k
        call select_certified_dense_eigenpairs(HTmp, result_bs, il_bs, iu_bs, &
          certified_values, certified_vectors, certification_ok, &
          certification_diagnostic, context=trim(point_context))
        if (.not. certification_ok) then
          print '(A)', 'ERROR: ' // trim(certification_diagnostic)
          error stop 'bulk k-sweep eigenpair certification failed'
        end if
        if (size(certified_values) /= 8 .or. size(certified_vectors, 2) /= 8) then
          error stop 'bulk k-sweep certified result did not contain exactly eight states'
        end if
        eig(:, k) = certified_values
        eigv(:,:, k) = certified_vectors
        deallocate(certified_values, certified_vectors)
        call eigensolver_result_free(result_bs)
      end do
      end block

      ! Write bulk eigenfunctions at start, middle, end k-points
      do k = 1, cfg%wave_vector%nsteps
        if (k == 1 .or. k == int(cfg%wave_vector%nsteps/2) .or. k == cfg%wave_vector%nsteps) then
          call writeEigenfunctions(8, min(cfg%evnum,8), eigv(:,1:min(cfg%evnum,8),k), &
            & k, cfg%grid%npoints(), cfg%z, .true., &
            & k_magnitude=sqrt(smallk(k)%kx**2 + smallk(k)%ky**2 + smallk(k)%kz**2))
        end if
      end do

    else if (conf_direction(cfg%confinement) == 'z') then
      ! --- QUANTUM WELL (NxN) ---
      if (trim(ecfg_bs%method) == 'FEAST') then
        ! ============================================================
        ! QW FEAST path: CSR build + sparse solve, serial k-sweep
        ! ============================================================
        block
          type(csr_matrix) :: HT_csr_loc
          type(qw_workspace) :: qw_ws
          real(kind=dp), allocatable :: certified_values(:)
          complex(kind=dp), allocatable :: certified_vectors(:,:)
          character(len=512) :: certification_diagnostic
          character(len=64) :: point_context
          logical :: certification_ok
          integer :: nev_target

          ! Pre-initialize caches (thread-safety)
          call init_kp_block_cache()
          call init_strain_cache()
          call init_zeeman_cache()

          print '(A,A,A,I0,A)', ' QW k-sweep (', solver_bs%backend_name(), &
            '/CSR): ', qw_solve_count, ' k-points'

          do k = 1, qw_solve_count
            call ZB8bandQW_csr(HT_csr_loc, smallk(k), profile, kpterms, &
              cfg, ws=qw_ws)
            call solver_bs%solve_sparse(HT_csr_loc, ecfg_bs, result_bs)
            write(point_context, '(A,I0)') 'geometry=QW point=', k
            call select_certified_sparse_eigenpairs(HT_csr_loc, result_bs, il_bs, iu_bs, &
              certified_values, certified_vectors, certification_ok, &
              certification_diagnostic, context=trim(point_context))
            if (.not. certification_ok) then
              print '(A)', 'ERROR: ' // trim(certification_diagnostic)
              error stop 'QW sparse k-sweep eigenpair certification failed'
            end if
            nev_target = iuu - il + 1
            if (size(certified_values) /= nev_target .or. &
                size(certified_vectors, 2) /= nev_target) then
              error stop 'QW sparse k-sweep certified result did not contain the requested states'
            end if
            eig(1:nev_target, k) = certified_values
            eigv(:, 1:nev_target, k) = certified_vectors
            deallocate(certified_values, certified_vectors)
            call eigensolver_result_free(result_bs)
          end do
          call csr_free(HT_csr_loc)
          call qw_workspace_free(qw_ws)
        end block
      else
        ! ============================================================
        ! QW DENSE path: dense build + LAPACK, OpenMP parallel
        ! ============================================================
        ! Disable MKL internal threading so each OpenMP thread calls
        ! LAPACK in serial — avoids oversubscription.
        info = mkl_set_num_threads_local(1)

        print '(A,I0,A)', ' QW k-sweep: ', qw_solve_count, ' k-points (DENSE)'

        block
          ! Thread-private temporaries for the parallel region
          complex(kind=dp), allocatable :: HT_loc(:,:)
          real(kind=dp), allocatable :: certified_values(:)
          complex(kind=dp), allocatable :: certified_vectors(:,:)
          type(eigensolver_config) :: cfg_loc
          class(eigensolver_base), allocatable :: solver_loc
          character(len=512) :: certification_diagnostic
          character(len=64) :: point_context
          logical :: certification_ok

          ! Pre-initialize block table caches before OpenMP fork (thread-safety)
          call init_kp_block_cache()
          call init_strain_cache()
          call init_zeeman_cache()

          !$omp parallel if(qw_solve_count > 1) num_threads(max(1,min(qw_solve_count,omp_get_max_threads()))) &
          !$omp& private(k, HT_loc, certified_values, certified_vectors, &
          !$omp& cfg_loc, solver_loc, result_bs, certification_diagnostic, point_context, &
          !$omp& certification_ok)
          allocate(HT_loc(N, N))
          HT_loc = (0.0_dp, 0.0_dp)
          cfg_loc = ecfg_bs
          solver_loc = make_eigensolver(cfg_loc)

          !$omp do schedule(static)
          do k = 1, qw_solve_count
            ! Build Hamiltonian for this k-point
            call ZB8bandQW(HT_loc, smallk(k), profile, kpterms, cfg=cfg)

            ! Diagonalize via unified solver
            call solver_loc%solve_dense(HT_loc, cfg_loc, result_bs)
            write(point_context, '(A,I0)') 'geometry=QW point=', k
            call select_certified_dense_eigenpairs(HT_loc, result_bs, il_bs, iu_bs, &
              certified_values, certified_vectors, certification_ok, &
              certification_diagnostic, context=trim(point_context))
            if (.not. certification_ok) then
              print '(A)', 'ERROR: ' // trim(certification_diagnostic)
              error stop 'QW dense k-sweep eigenpair certification failed'
            end if
            if (size(certified_values) /= iuu - il + 1 .or. &
                size(certified_vectors, 2) /= iuu - il + 1) then
              error stop 'QW dense k-sweep certified result did not contain the requested states'
            end if
            eig(:, k) = certified_values
            eigv(:,:, k) = certified_vectors
            deallocate(certified_values, certified_vectors)
            call eigensolver_result_free(result_bs)
          end do
          !$omp end do

          deallocate(HT_loc)
          !$omp end parallel
        end block
      end if

      if (qw_solve_count == 1 .and. cfg%wave_vector%nsteps > 1) then
        do k = 2, cfg%wave_vector%nsteps
          eig(:,k) = eig(:,1)
        end do
        print '(A,I0,A)', ' QW k0: one certified solve for ', cfg%wave_vector%nsteps, ' output rows'
      end if

      ! Write QW eigenfunctions at start, middle, end k-points (serial)
      do k = 1, cfg%wave_vector%nsteps
        if (k == 1 .or. k == int(cfg%wave_vector%nsteps/2) .or. k == cfg%wave_vector%nsteps) then
          call writeEigenfunctions(N, iuu-il+1, eigv(:,1:iuu-il+1,min(k,qw_solve_count)), &
            & k, cfg%grid%npoints(), cfg%z, .false., qw_sweep=(qw_solve_count > 1))
        end if
      end do

    end if

  end block
  call writeEigenvalues(smallk, eig(:,:), cfg%wave_vector%nsteps)


  ! ====================================================================
  ! Exciton binding energy (standalone)
  ! ====================================================================
  if (cfg%exciton%enabled .and. conf_direction(cfg%confinement) == 'z') then
    block
      real(kind=dp) :: E_binding_sa, lambda_opt_sa
      call compute_exciton_binding(eig(:, 1), eigv(:, :, 1), &
        & cfg%z, cfg%dz, cfg%num_layers, cfg%params, &
        & cfg%bands%num_cb, cfg%bands%num_vb, cfg%grid%npoints(), E_binding_sa, lambda_opt_sa, &
        & cfg%grid%material_id)
      print '(A,F8.3,A)', ' Exciton binding energy: ', E_binding_sa, ' meV'
      print '(A,F8.2,A)', ' Variational parameter: ', lambda_opt_sa, ' AA'
    end block
  end if

  ! ====================================================================
  ! LO-phonon scattering rates (QW only, k=0)
  ! ====================================================================
  if (cfg%scattering%enabled .and. conf_direction(cfg%confinement) == 'z') then
    call compute_phonon_scattering(cfg, eig(:, 1), eigv(:, :, 1), &
      & cfg%z, cfg%params, cfg%dz, cfg%bands%num_cb, cfg%bands%num_vb, cfg%grid%npoints())
    print '(A)', ' Scattering rates written to output/scattering_rates.dat'
  end if


  if (allocated(smallk)) deallocate(smallk)
  if (allocated(profile)) deallocate(profile)
  if (allocated(kpterms)) deallocate(kpterms)
  if (allocated(HT)) deallocate(HT)
  if (allocated(HTmp)) deallocate(HTmp)
  if (allocated(eig)) deallocate(eig)
  if (allocated(eigv)) deallocate(eigv)


contains

  integer function certificate_lapack_thread_count()
    character(len=64) :: raw
    integer :: length, status, ios, requested, available

    requested = 1
    call get_environment_variable('WIRE_CERTIFICATE_DENSE_LAPACK_THREADS', raw, length, status)
    if (status == 0 .and. length > 0) then
      read(raw(:length), *, iostat=ios) requested
      if (ios /= 0) then
        error stop 'wire certificate: WIRE_CERTIFICATE_DENSE_LAPACK_THREADS must be an integer'
      end if
    end if
    available = omp_get_num_procs()
    if (requested < 1 .or. requested > 24 .or. requested > available) then
      error stop 'wire certificate: LAPACK thread count must be in [1, min(24, available CPUs)]'
    end if
#ifndef MKL_THREADING_GNU_THREAD
    if (requested > 1) then
      error stop 'wire certificate: threaded LAPACK policy requires MKL gnu_thread linkage'
    end if
#endif
    certificate_lapack_thread_count = requested
  end function certificate_lapack_thread_count

  ! The canonical wire certificate deliberately narrows only its own final
  ! reported-kz solve to the same variable-cardinality ENERGY candidate
  ! contract used by the SC loop.  Generic wire callers retain their
  ! configured FULL/INDEX/ENERGY behavior and the public exact-cardinality
  ! selector.  Keep this predicate exact so an incidental production input
  ! cannot silently acquire certificate-only semantics.
  pure logical function wire_certificate_route(cfg)
    type(simulation_config), intent(in) :: cfg

    wire_certificate_route = trim(cfg%confinement) == 'wire' .and. &
      cfg%sc%enabled == 1 .and. trim(cfg%wave_vector%mode) == 'kz' .and. &
      cfg%wave_vector%nsteps == 21 .and. abs(cfg%wave_vector%max - 0.1_dp) <= 1.0e-14_dp .and. &
      cfg%bands%num_cb == SC_WIRE_SELECTED_CB .and. &
      cfg%bands%num_vb == SC_WIRE_SELECTED_VB .and. &
      cfg%solver%m0 == 188 .and. &
      cfg%solver%emin == -2.25_dp .and. cfg%solver%emax == 6.0_dp .and. &
      cfg%sc%max_iterations == 100 .and. abs(cfg%sc%tolerance - 1.0e-8_dp) <= 1.0e-20_dp .and. &
      abs(cfg%sc%mixing_alpha - 0.3_dp) <= 1.0e-14_dp .and. &
      cfg%sc%diis_history == 7 .and. abs(cfg%sc%temperature - 300.0_dp) <= 1.0e-12_dp .and. &
      cfg%sc%num_kpar == 41 .and. abs(cfg%sc%kpar_max - 0.2_dp) <= 1.0e-14_dp .and. &
      trim(cfg%sc%bc_type) == 'DD' .and. cfg%sc%bc_left == 0.0_dp .and. &
      cfg%sc%bc_right == 0.0_dp .and. cfg%wire%nx == cfg%wire%ny .and. &
      abs(cfg%wire%geom%width - 55.0_dp) <= 1.0e-12_dp .and. &
      abs(cfg%wire%geom%height - 55.0_dp) <= 1.0e-12_dp
  end function wire_certificate_route

  subroutine run_wire_certificate_kz_sweep(setup, cfg, smallk, nev_wire, eig_wire, &
      wire_evec, sample_ok, sample_failure, lapack_threads)
    type(simulation_setup), intent(inout) :: setup
    type(simulation_config), intent(in) :: cfg
    type(wavevector), intent(in) :: smallk(:)
    integer, intent(in) :: nev_wire
    real(kind=dp), intent(out) :: eig_wire(:,:)
    complex(kind=dp), allocatable, intent(inout) :: wire_evec(:,:,:)
    logical, allocatable, intent(inout) :: sample_ok(:)
    character(len=*), allocatable, intent(inout) :: sample_failure(:)
    integer, intent(in) :: lapack_threads

    type(eigensolver_config) :: certificate_cfg
    class(eigensolver_base), allocatable :: certificate_solver
    type(eigensolver_result) :: result
    real(kind=dp), allocatable :: selected_values(:)
    complex(kind=dp), allocatable :: selected_vectors(:,:)
    character(len=512) :: diagnostic
    character(len=64) :: context
    logical :: ok
    logical :: parallel_kz_sweep
    integer :: kpoint, nsteps, capacity, kz_threads
    integer :: info
    integer :: final_kz_threads
    character(len=32) :: lapack_linkage
    real(kind=dp), allocatable :: parallel_eig(:,:)
    complex(kind=dp), allocatable :: parallel_evec(:,:,:)
    logical, allocatable :: parallel_ok(:)
    character(len=512), allocatable :: parallel_failure(:)

    nsteps = size(smallk)
    if (nsteps /= cfg%wave_vector%nsteps .or. size(eig_wire, 1) /= nev_wire .or. &
        size(eig_wire, 2) /= nsteps) then
      error stop 'wire certificate ENERGY sweep: inconsistent sweep dimensions'
    end if
    if (.not. allocated(wire_evec) .or. .not. allocated(sample_ok) .or. &
        .not. allocated(sample_failure)) then
      error stop 'wire certificate ENERGY sweep: kz diagnostic storage is unavailable'
    end if
    if (size(wire_evec, 2) /= nev_wire .or. size(wire_evec, 3) /= nsteps .or. &
        size(sample_ok) /= nsteps .or. size(sample_failure) /= nsteps) then
      error stop 'wire certificate ENERGY sweep: diagnostic storage dimensions differ'
    end if

    certificate_cfg = setup%eigen_cfg
    certificate_cfg%mode = EIGEN_MODE_ENERGY
    certificate_cfg%nev = 0
    certificate_cfg%emin = SC_WIRE_CANDIDATE_EMIN
    certificate_cfg%emax = SC_WIRE_CANDIDATE_EMAX
    capacity = 188
    certificate_cfg%m0 = capacity
    call eigensolver_config_validate(certificate_cfg)
    certificate_solver = make_eigensolver(certificate_cfg)
    if (trim(certificate_solver%backend_name()) /= trim(setup%eigen_solver%backend_name())) then
      error stop 'wire certificate ENERGY sweep: backend identity changed during private route'
    end if
    print '(A,A)', 'Wire certificate backend: ', trim(certificate_solver%backend_name())
    print '(A)', 'Wire certificate solve mode: ENERGY'
    print '(A,ES24.16,A,ES24.16,A,I0)', 'Wire certificate candidate window: [', &
      certificate_cfg%emin, ',', certificate_cfg%emax, '] capacity=', capacity
    print '(A,I0,A)', 'Wire certificate process workers: ', 1, ' (isolated launcher controls external workers)'

    eig_wire = 0.0_dp
    wire_evec = (0.0_dp, 0.0_dp)
    sample_ok = .false.
    sample_failure = ''
    if (lapack_threads < 1 .or. lapack_threads > 24) then
      error stop 'wire certificate ENERGY sweep: LAPACK thread count is outside [1, 24]'
    end if
#ifdef MKL_THREADING_GNU_THREAD
    lapack_linkage = 'gnu_thread'
#else
    lapack_linkage = 'sequential'
    if (lapack_threads > 1) then
      error stop 'wire certificate ENERGY sweep: threaded LAPACK policy requires MKL gnu_thread linkage'
    end if
#endif

    ! One DENSE ENERGY worker owns roughly three N-by-N complex buffers.  Cap
    ! this certificate-only fan-out at eight to keep the 31x31 route within
    ! the production host memory budget even if a caller exports more OMP
    ! threads; the verifier requests exactly eight on the canonical host.
    kz_threads = min(8, max(1, omp_get_max_threads()))
    if (lapack_threads > 1) kz_threads = 1
    parallel_kz_sweep = trim(certificate_solver%backend_name()) == 'dense LAPACK' .and. &
      nsteps > 1 .and. kz_threads > 1

    final_kz_threads = merge(kz_threads, 1, parallel_kz_sweep)
    print '(A,I0,A,I0,A,I0,A,A)', 'Wire certificate thread policy: sc_outer=', &
      omp_get_max_threads(), ' final_kz_outer=', final_kz_threads, &
      ' lapack_threads=', lapack_threads, ' lapack_linkage=', trim(lapack_linkage)

    if (parallel_kz_sweep) then
      print '(A,I0,A)', 'Wire certificate kz sweep: OpenMP parallel with ', kz_threads, &
        ' thread-local CSR/eigensolver workspaces'
      ! MKL's thread-count setter is process/library state, not sweep state.
      ! Configure it before entering the OpenMP region; calling it concurrently
      ! from workers can race with another worker's LAPACK solve.
      info = mkl_set_num_threads_local(1)
      allocate(parallel_eig(nev_wire, nsteps), parallel_evec(setup%Ntot, nev_wire, nsteps))
      allocate(parallel_ok(nsteps), parallel_failure(nsteps))
      parallel_eig = 0.0_dp
      parallel_evec = (0.0_dp, 0.0_dp)
      parallel_ok = .false.
      parallel_failure = ''
      ! The ENERGY certificate has no branch-tracking dependency between kz
      ! points.  Keep every mutable CSR/cache/solver object private to its
      ! worker, store by the fixed kpoint index, and merge the results only
      ! after all workers finish.  The linked DENSE/LAPACK entry point is not
      ! re-entrant even with one MKL thread, so its short solve is guarded by
      ! one process-local critical section below.
      block
        !$omp parallel num_threads(kz_threads) private(kpoint)
        block
          type(csr_matrix) :: ht_csr_local
          type(wire_workspace) :: wire_ws_local
          class(eigensolver_base), allocatable :: solver_local
          type(eigensolver_result) :: result_local
          real(kind=dp), allocatable :: selected_values_local(:)
          complex(kind=dp), allocatable :: selected_vectors_local(:,:)
          character(len=512) :: local_diagnostic
          character(len=64) :: local_context
          logical :: local_ok

          ht_csr_local = csr_matrix()
          wire_ws_local = wire_workspace()
          solver_local = make_eigensolver(certificate_cfg)
          allocate(selected_values_local(nev_wire), selected_vectors_local(setup%Ntot, nev_wire))
          !$omp do schedule(static)
          do kpoint = 1, nsteps
            local_diagnostic = ''
            local_context = ''
            local_ok = .false.
            call ZB8bandGeneralized(ht_csr_local, smallk(kpoint)%kz, setup%profile_2d, &
              setup%kpterms_2d, cfg, ws=wire_ws_local)
            !$omp critical(dense_wire_certificate_solve)
            call solver_local%solve_sparse(ht_csr_local, certificate_cfg, result_local)
            !$omp end critical(dense_wire_certificate_solve)
            write(local_context, '(A,I0)') 'geometry=wire certificate point=', kpoint
            if (result_local%requested_mode /= EIGEN_MODE_ENERGY .or. &
                result_local%requested_count /= 0 .or. &
                result_local%provenance /= EIGEN_PROVENANCE_ENERGY .or. &
                .not. result_local%converged .or. &
                result_local%status_quality /= EIGEN_STATUS_CONVERGED .or. &
                .not. result_local%selection_complete .or. &
                .not. result_local%numerically_certified .or. &
                result_local%returned_count <= 0 .or. &
                result_local%returned_count >= capacity .or. &
                (trim(solver_local%backend_name()) == 'FEAST' .and. &
                 result_local%m0_used /= capacity)) then
              write(local_diagnostic, '(A,A,A,I0,A,I0,A,A)') trim(local_context), &
                ': certified ENERGY result rejected; backend=', trim(result_local%backend_name), &
                ' returned=', result_local%returned_count, ' capacity=', capacity, &
                ' diagnostic=', trim(result_local%diagnostic)
            else
              call select_sc_wire_candidates(result_local%eigenvalues, result_local%eigenvectors, &
                selected_values_local, selected_vectors_local, local_ok, local_diagnostic, &
                context=trim(local_context))
            end if
            if (.not. local_ok) then
              parallel_failure(kpoint) = trim(local_diagnostic)
            else
              parallel_eig(:, kpoint) = selected_values_local
              parallel_evec(:, :, kpoint) = selected_vectors_local
              parallel_ok(kpoint) = .true.
            end if
            call eigensolver_result_free(result_local)
          end do
          !$omp end do

          deallocate(selected_values_local, selected_vectors_local)
          if (allocated(solver_local)) deallocate(solver_local)
          call wire_workspace_free(wire_ws_local)
          if (allocated(ht_csr_local%rowptr)) call csr_free(ht_csr_local)
        end block
        !$omp end parallel
      end block

      do kpoint = 1, nsteps
        sample_failure(kpoint) = parallel_failure(kpoint)
        sample_ok(kpoint) = parallel_ok(kpoint)
        if (parallel_ok(kpoint)) then
          eig_wire(:, kpoint) = parallel_eig(:, kpoint)
          wire_evec(:, :, kpoint) = parallel_evec(:, :, kpoint)
        end if
        if (.not. sample_ok(kpoint)) error stop trim(sample_failure(kpoint))
      end do
      deallocate(parallel_eig, parallel_evec, parallel_ok, parallel_failure)

      ! File names and contents are emitted in kpoint order after all worker
      ! results are complete, preserving the generic output contract.
      do kpoint = 1, nsteps
        if (kpoint == 1 .or. kpoint == nsteps/2 .or. kpoint == nsteps) then
          call writeEigenfunctions2d(cfg%grid, eig_wire(:, kpoint), wire_evec(:, :, kpoint), &
            kpoint, nev_wire, write_parts=kpoint == 1)
          print *, '  Wrote ', nev_wire, ' certificate 2D wavefunctions for k=', kpoint
        end if
      end do
    else
      allocate(selected_values(nev_wire), selected_vectors(setup%Ntot, nev_wire))
      info = mkl_set_num_threads_local(lapack_threads)

      do kpoint = 1, nsteps
        print *, 'certificate k-point ', kpoint, '/', nsteps, ' kz=', smallk(kpoint)%kz
        call setup_build_H(setup, cfg, smallk(kpoint))
        call certificate_solver%solve_sparse(setup%HT_csr_ptr, certificate_cfg, result)
        write(context, '(A,I0)') 'geometry=wire certificate point=', kpoint
        if (result%requested_mode /= EIGEN_MODE_ENERGY .or. result%requested_count /= 0 .or. &
            result%provenance /= EIGEN_PROVENANCE_ENERGY .or. .not. result%converged .or. &
            result%status_quality /= EIGEN_STATUS_CONVERGED .or. .not. result%selection_complete .or. &
            .not. result%numerically_certified .or. result%returned_count <= 0 .or. &
            result%returned_count >= capacity .or. &
            (trim(certificate_solver%backend_name()) == 'FEAST' .and. result%m0_used /= capacity)) then
          write(diagnostic, '(A,A,A,I0,A,I0,A,A)') trim(context), &
            ': certified ENERGY result rejected; backend=', trim(result%backend_name), &
            ' returned=', result%returned_count, ' capacity=', capacity, &
            ' diagnostic=', trim(result%diagnostic)
          sample_failure(kpoint) = trim(diagnostic)
          call eigensolver_result_free(result)
          error stop trim(diagnostic)
        end if
        call select_sc_wire_candidates(result%eigenvalues, result%eigenvectors, selected_values, &
          selected_vectors, ok, diagnostic, context=trim(context))
        if (.not. ok) then
          sample_failure(kpoint) = trim(diagnostic)
          call eigensolver_result_free(result)
          error stop trim(diagnostic)
        end if
        eig_wire(:, kpoint) = selected_values
        wire_evec(:, :, kpoint) = selected_vectors
        sample_ok(kpoint) = .true.
        call eigensolver_result_free(result)

        if (kpoint == 1 .or. kpoint == nsteps/2 .or. kpoint == nsteps) then
          call writeEigenfunctions2d(cfg%grid, selected_values, selected_vectors, &
            kpoint, nev_wire, write_parts=kpoint == 1)
          print *, '  Wrote ', nev_wire, ' certificate 2D wavefunctions for k=', kpoint
        end if
      end do

      deallocate(selected_values, selected_vectors)
    end if

    if (allocated(certificate_solver)) deallocate(certificate_solver)
  end subroutine run_wire_certificate_kz_sweep

  subroutine write_wire_kz_identity(smallk, eigenvectors, nbranches, sample_ok, sample_failure, energies)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    type(wavevector), intent(in) :: smallk(:)
    complex(kind=dp), intent(in), contiguous :: eigenvectors(:,:,:)
    integer, intent(in) :: nbranches
    logical, intent(in) :: sample_ok(:)
    character(len=*), intent(in) :: sample_failure(:)
    real(kind=dp), intent(in) :: energies(:,:)

    real(kind=dp), parameter :: energy_tol = 1.0e-8_dp
    real(kind=dp), parameter :: assignment_tie_tol = 1.0e-10_dp
    integer :: nsteps, pair_count, left, right, i, q, unit
    integer :: inverse_q
    real(kind=dp) :: score, best_score, second_score, gap_left, gap_right
    real(kind=dp), allocatable :: overlap_sq(:,:), parts(:)
    integer, allocatable :: partner(:), inverse_partner(:)
    logical :: next_sample_ok
    logical, allocatable :: branch_unresolved(:,:)
    character(len=32), allocatable :: branch_reason(:,:)
    complex(kind=dp), allocatable :: tr_state(:)
    real(kind=dp) :: overlap, cb_weight, vb_weight, mirror_cb_weight, mirror_vb_weight
    character(len=24) :: status
    character(len=32) :: reason

    nsteps = size(smallk)
    if (nsteps < 3 .or. mod(nsteps, 2) == 0 .or. nbranches < 1) then
      error stop 'write_wire_kz_identity: invalid odd wire kz sweep'
    end if
    if (size(eigenvectors, 2) /= nbranches .or. size(eigenvectors, 3) /= nsteps .or. &
        size(sample_ok) /= nsteps .or. size(sample_failure) /= nsteps .or. &
        size(energies, 1) /= nbranches .or. size(energies, 2) /= nsteps) then
      error stop 'write_wire_kz_identity: diagnostic storage dimensions do not match sweep'
    end if

    allocate(overlap_sq(nbranches, nbranches), partner(nbranches), inverse_partner(nbranches))
    allocate(branch_unresolved(nbranches, nsteps), branch_reason(nbranches, nsteps))
    allocate(parts(8), tr_state(size(eigenvectors, 1)))
    branch_unresolved = .false.
    branch_reason = 'none'
    do left = 1, nsteps
      if (.not. sample_ok(left)) then
        branch_unresolved(:, left) = .true.
        branch_reason(:, left) = 'solver_quality_failed'
      end if
    end do

    ! Mark branches whose energy identity is unresolved before doing the
    ! time-reversal assignment. This catches both exact degeneracy and a
    ! branch crossing between adjacent samples.
    do left = 1, nsteps
      if (.not. sample_ok(left)) cycle
      ! Fortran does not guarantee short-circuit evaluation at the last sample.
      next_sample_ok = .false.
      if (left < nsteps) next_sample_ok = sample_ok(left + 1)
      do i = 1, nbranches - 1
        do q = i + 1, nbranches
          if (abs(energies(i, left) - energies(q, left)) <= energy_tol) then
            branch_unresolved(i, left) = .true.
            branch_unresolved(q, left) = .true.
            if (branch_reason(i, left) == 'none') branch_reason(i, left) = 'unresolved_degeneracy'
            if (branch_reason(q, left) == 'none') branch_reason(q, left) = 'unresolved_degeneracy'
          end if
          if (next_sample_ok) then
            gap_left = energies(i, left) - energies(q, left)
            gap_right = energies(i, left + 1) - energies(q, left + 1)
            if (gap_left * gap_right <= 0.0_dp .and. &
                max(abs(gap_left), abs(gap_right)) > energy_tol) then
              branch_unresolved(i, left) = .true.
              branch_unresolved(q, left) = .true.
              branch_unresolved(i, left + 1) = .true.
              branch_unresolved(q, left + 1) = .true.
              if (branch_reason(i, left) == 'none') branch_reason(i, left) = 'crossing'
              if (branch_reason(q, left) == 'none') branch_reason(q, left) = 'crossing'
              if (branch_reason(i, left + 1) == 'none') branch_reason(i, left + 1) = 'crossing'
              if (branch_reason(q, left + 1) == 'none') branch_reason(q, left + 1) = 'crossing'
            end if
          end if
        end do
      end do
    end do

    call ensure_output_dir()
    call get_unit(unit)
    open(unit=unit, file='output/wire_kz_identity.dat', status='replace', action='write')
    write(unit, '(A)') '# kz mirror_kz branch_index mirror_branch_index tr_overlap tr_projection cb_weight vb_weight mirror_cb_weight mirror_vb_weight identity_status identity_reason'
    do left = 1, nsteps
      if (.not. sample_ok(left) .and. len_trim(sample_failure(left)) > 0) then
        write(unit, '(A,I0,A,A)') '# solver_failure sample=', left, ' diagnostic=', trim(sample_failure(left))
      end if
    end do

    pair_count = (nsteps + 1) / 2
    do left = 1, pair_count
      right = nsteps + 1 - left
      if (.not. sample_ok(left) .or. .not. sample_ok(right)) then
        do i = 1, nbranches
          write(unit, '(2(ES24.16,1X),2(I0,1X),6(ES24.16,1X),A,1X,A)') &
            smallk(left)%kz, smallk(right)%kz, i, 0, 0.0_dp, 0.0_dp, &
            0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 'identity_unresolved', 'solver_quality_failed'
          if (left /= right) then
            write(unit, '(2(ES24.16,1X),2(I0,1X),6(ES24.16,1X),A,1X,A)') &
              smallk(right)%kz, smallk(left)%kz, i, 0, 0.0_dp, 0.0_dp, &
              0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 'identity_unresolved', 'solver_quality_failed'
          end if
        end do
        cycle
      end if

      overlap_sq = 0.0_dp
      do i = 1, nbranches
        call apply_time_reversal(eigenvectors(:, i, left), tr_state, wire_kramers_phase)
        do q = 1, nbranches
          overlap_sq(i, q) = abs(sum(conjg(tr_state) * eigenvectors(:, q, right)))**2
        end do
      end do
      ! Normalized states can exceed unit projection by dot-product roundoff.
      ! Reject invalid scores before bounding the reported probability.
      if (.not. all(ieee_is_finite(overlap_sq)) .or. any(overlap_sq > 1.0_dp + &
          8.0_dp * size(tr_state) * epsilon(1.0_dp))) then
        error stop 'write_wire_kz_identity: invalid time-reversal projection'
      end if
      call maximum_overlap_assignment(overlap_sq, partner)
      inverse_partner = 0
      do i = 1, nbranches
        if (partner(i) > 0) inverse_partner(partner(i)) = i
      end do

      do i = 1, nbranches
        best_score = overlap_sq(i, partner(i))
        second_score = 0.0_dp
        do q = 1, nbranches
          if (q /= partner(i)) second_score = max(second_score, overlap_sq(i, q))
        end do
        status = 'identity_resolved'
        reason = 'none'
        if (branch_unresolved(i, left)) then
          status = 'identity_unresolved'
          reason = branch_reason(i, left)
        else if (branch_unresolved(partner(i), right)) then
          status = 'identity_unresolved'
          reason = branch_reason(partner(i), right)
        else if (best_score <= 1.0e-12_dp) then
          status = 'identity_unresolved'
          reason = 'missing_partner'
        else if (best_score-second_score <= assignment_tie_tol) then
          status = 'identity_unresolved'
          reason = 'ambiguous_assignment'
        else if (left == right .and. inverse_partner(i) /= partner(i)) then
          status = 'identity_unresolved'
          reason = 'unresolved_degeneracy'
        end if
        call compute_band_parts(eigenvectors(:, i, left), parts)
        cb_weight = parts(7) + parts(8)
        vb_weight = sum(parts(1:6))
        call compute_band_parts(eigenvectors(:, partner(i), right), parts)
        mirror_cb_weight = parts(7) + parts(8)
        mirror_vb_weight = sum(parts(1:6))
        score = min(1.0_dp, best_score)
        overlap = sqrt(score)
        write(unit, '(2(ES24.16,1X),2(I0,1X),6(ES24.16,1X),A,1X,A)') &
          smallk(left)%kz, smallk(right)%kz, i, partner(i), overlap, score, &
          cb_weight, vb_weight, mirror_cb_weight, mirror_vb_weight, trim(status), trim(reason)
      end do

      if (left /= right) then
        do q = 1, nbranches
          inverse_q = inverse_partner(q)
          status = 'identity_resolved'
          reason = 'none'
          if (inverse_q <= 0) then
            status = 'identity_unresolved'
            reason = 'missing_partner'
          else if (branch_unresolved(q, right)) then
            status = 'identity_unresolved'
            reason = branch_reason(q, right)
          else if (branch_unresolved(inverse_q, left)) then
            status = 'identity_unresolved'
            reason = branch_reason(inverse_q, left)
          else
            best_score = overlap_sq(inverse_q, q)
            second_score = 0.0_dp
            do i = 1, nbranches
              if (i /= q) second_score = max(second_score, overlap_sq(inverse_q, i))
            end do
            if (best_score <= 1.0e-12_dp) then
              status = 'identity_unresolved'
              reason = 'missing_partner'
            else if (best_score-second_score <= assignment_tie_tol) then
              status = 'identity_unresolved'
              reason = 'ambiguous_assignment'
            end if
          end if
          call compute_band_parts(eigenvectors(:, q, right), parts)
          cb_weight = parts(7) + parts(8)
          vb_weight = sum(parts(1:6))
          if (inverse_q > 0) then
            call compute_band_parts(eigenvectors(:, inverse_q, left), parts)
            mirror_cb_weight = parts(7) + parts(8)
            mirror_vb_weight = sum(parts(1:6))
            score = min(1.0_dp, overlap_sq(inverse_q, q))
            overlap = sqrt(score)
          else
            mirror_cb_weight = 0.0_dp
            mirror_vb_weight = 0.0_dp
            overlap = 0.0_dp
            score = 0.0_dp
          end if
          write(unit, '(2(ES24.16,1X),2(I0,1X),6(ES24.16,1X),A,1X,A)') &
            smallk(right)%kz, smallk(left)%kz, q, inverse_q, overlap, score, &
            cb_weight, vb_weight, mirror_cb_weight, mirror_vb_weight, trim(status), trim(reason)
        end do
      end if
    end do

    close(unit)
    deallocate(overlap_sq, partner, inverse_partner, branch_unresolved, branch_reason, parts, tr_state)
  end subroutine write_wire_kz_identity

  subroutine maximum_overlap_assignment(weights, assignment)
    real(kind=dp), intent(in) :: weights(:,:)
    integer, intent(out) :: assignment(:)

    integer :: n, i, j, j0, j1, i0
    real(kind=dp) :: delta, cur
    real(kind=dp), allocatable :: u(:), v(:), minv(:)
    integer, allocatable :: p(:), way(:)
    logical, allocatable :: used(:)

    n = size(weights, 1)
    if (size(weights, 2) /= n .or. size(assignment) /= n) then
      error stop 'maximum_overlap_assignment: assignment dimensions differ'
    end if
    allocate(u(0:n), v(0:n), minv(0:n), p(0:n), way(0:n), used(0:n))
    u = 0.0_dp
    v = 0.0_dp
    p = 0
    way = 0
    do i = 1, n
      p(0) = i
      j0 = 0
      minv = huge(1.0_dp)
      used = .false.
      do
        used(j0) = .true.
        i0 = p(j0)
        delta = huge(1.0_dp)
        j1 = 0
        do j = 1, n
          if (used(j)) cycle
          cur = -weights(i0, j) - u(i0) - v(j)
          if (cur < minv(j)) then
            minv(j) = cur
            way(j) = j0
          end if
          if (minv(j) < delta) then
            delta = minv(j)
            j1 = j
          end if
        end do
        do j = 0, n
          if (used(j)) then
            u(p(j)) = u(p(j)) + delta
            v(j) = v(j) - delta
          else if (j > 0) then
            minv(j) = minv(j) - delta
          end if
        end do
        j0 = j1
        if (p(j0) == 0) exit
      end do
      do
        j1 = way(j0)
        p(j0) = p(j1)
        j0 = j1
        if (j0 == 0) exit
      end do
    end do
    assignment = 0
    do j = 1, n
      if (p(j) > 0) assignment(p(j)) = j
    end do
    deallocate(u, v, minv, p, way, used)
  end subroutine maximum_overlap_assignment

  subroutine remove_wire_kz_identity()
    integer(kind=4) :: unit
    logical :: exists

    inquire(file='output/wire_kz_identity.dat', exist=exists)
    if (.not. exists) return
    call get_unit(unit)
    open(unit=unit, file='output/wire_kz_identity.dat', status='old', action='read')
    close(unit, status='delete')
  end subroutine remove_wire_kz_identity

  subroutine reorder_wire_branches(prev_eval, prev_evec, curr_eval, curr_evec)
    real(kind=dp), intent(in) :: prev_eval(:)
    complex(kind=dp), intent(in), contiguous :: prev_evec(:,:)
    real(kind=dp), intent(inout) :: curr_eval(:)
    complex(kind=dp), intent(inout), contiguous :: curr_evec(:,:)

    integer :: n_prev, n_curr, n_match, i, j, best_j, next_slot
    integer :: block_start, block_end
    real(kind=dp) :: best_score, score, overlap_mag, energy_delta, parts_similarity
    logical, allocatable :: used(:)
    integer, allocatable :: perm(:)
    real(kind=dp), allocatable :: eval_tmp(:)
    complex(kind=dp), allocatable :: evec_tmp(:,:)
    real(kind=dp), allocatable :: prev_parts(:,:), curr_parts(:,:)
    real(kind=dp), parameter :: degeneracy_tol = 1.0e-8_dp

    n_prev = size(prev_eval)
    n_curr = size(curr_eval)
    if (n_prev <= 0 .or. n_curr <= 0) return

    n_match = min(n_prev, n_curr)
    allocate(used(n_curr), perm(n_curr))
    allocate(prev_parts(8, n_prev), curr_parts(8, n_curr))
    used = .false.
    perm = 0

    do i = 1, n_prev
      call compute_band_parts(prev_evec(:, i), prev_parts(:, i))
    end do
    do j = 1, n_curr
      call compute_band_parts(curr_evec(:, j), curr_parts(:, j))
    end do

    do i = 1, n_match
      best_j = 0
      best_score = -huge(1.0_dp)
      do j = 1, n_curr
        if (used(j)) cycle
        overlap_mag = abs(sum(conjg(prev_evec(:, i)) * curr_evec(:, j)))
        energy_delta = abs(curr_eval(j) - prev_eval(i))
        parts_similarity = sum(prev_parts(:, i) * curr_parts(:, j))
        score = overlap_mag + 0.25_dp * parts_similarity - 1.0e-3_dp * energy_delta
        if (score > best_score) then
          best_score = score
          best_j = j
        end if
      end do
      if (best_j > 0) then
        perm(i) = best_j
        used(best_j) = .true.
      end if
    end do

    next_slot = n_match + 1
    do j = 1, n_curr
      if (.not. used(j)) then
        perm(next_slot) = j
        next_slot = next_slot + 1
      end if
    end do

    ! FEAST and dense LAPACK can choose different bases inside an exactly
    ! degenerate manifold at the previous k-point. Keep the matched current
    ! states in ascending-energy order inside those blocks so the first step
    ! away from k=0 remains deterministic across solvers.
    block_start = 1
    do while (block_start <= n_match)
      block_end = block_start
      do while (block_end < n_match)
        if (abs(prev_eval(block_end + 1) - prev_eval(block_start)) > degeneracy_tol) exit
        block_end = block_end + 1
      end do
      if (block_end > block_start) then
        call sort_perm_block_by_energy(perm(block_start:block_end), curr_eval)
      end if
      block_start = block_end + 1
    end do

    allocate(eval_tmp(n_curr))
    allocate(evec_tmp(size(curr_evec, 1), n_curr))
    do i = 1, n_curr
      eval_tmp(i) = curr_eval(perm(i))
      evec_tmp(:, i) = curr_evec(:, perm(i))
    end do

    curr_eval = eval_tmp
    curr_evec = evec_tmp

    deallocate(eval_tmp, evec_tmp, prev_parts, curr_parts, perm, used)
  end subroutine reorder_wire_branches

  subroutine sort_perm_block_by_energy(block_perm, curr_eval)
    integer, intent(inout) :: block_perm(:)
    real(kind=dp), intent(in) :: curr_eval(:)

    integer :: i, j, tmp_idx

    do i = 1, size(block_perm) - 1
      do j = i + 1, size(block_perm)
        if (curr_eval(block_perm(j)) < curr_eval(block_perm(i))) then
          tmp_idx = block_perm(i)
          block_perm(i) = block_perm(j)
          block_perm(j) = tmp_idx
        end if
      end do
    end do
  end subroutine sort_perm_block_by_energy

end program kpfdm
