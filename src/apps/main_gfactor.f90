program gfactor

  use omp_lib, only: omp_get_max_threads
  use definitions, only: NUM_CB_STATES, NUM_VB_STATES, conf_direction, &
    dp, optical_transition, simulation_config, validate_semantic, &
    wavevector
  use parameters
  use hamiltonianConstructor
  use outputFunctions
  use gfactorFunctions
  use utils, only: get_unit, ensure_output_dir
  use input_parser
  use sparse_matrices
  use eigensolver, only: eigensolver_result, eigensolver_result_free, &
    & eigensolver_config, select_certified_wire_eigenpairs
  use linalg, only: mkl_set_num_threads_local
  use simulation_setup_mod
  use kramers_convention, only: qw_kramers_phase, wire_kramers_phase
  use gfactor_certification, only: gfactor_target, gfactor_result, &
    select_certified_gfactor_target, select_certified_wire_gfactor_target, &
    compute_certified_lowdin_gfactor, linear_response_splitting_g
  use eigensolver, only: EIGEN_MODE_FULL, EIGEN_MODE_ENERGY, apply_solver_window
  use spin_projection, only: compute_band_parts

  implicit NONE

  ! Shared configuration from input_parser
  type(simulation_config) :: cfg

  ! wave vector
  type(wavevector), allocatable, dimension(:) :: smallk

  ! iteration consts
  integer :: i, j, k

  ! hamiltonian and LAPACK/BLAS
  integer :: info, lwork, N, lrwork, liwork
  real(kind=dp), allocatable :: eig(:,:), rwork(:)
  complex(kind=dp), allocatable :: work(:)
  integer, allocatable :: iwork(:)
  complex(kind=dp), allocatable, dimension(:,:) :: HT

  ! gfactor
  complex(kind=dp), allocatable, dimension(:,:) :: cb_state, vb_state
  real(kind=dp), allocatable, dimension(:) :: cb_value, vb_value
  integer :: whichBand, bandIdx
  complex(kind=dp), allocatable, dimension(:,:,:) :: tensor
  real(kind=dp) :: g_eff(3)
  complex(kind=dp), allocatable :: spin_operators(:,:,:)
  type(gfactor_target) :: bulk_target
  type(gfactor_result) :: bulk_result
  type(gfactor_target) :: qw_target
  type(gfactor_result) :: qw_result
  logical :: bulk_certified

  ! file handling
  integer(kind=4) :: iounit

  ! --- Wire mode (confinement='wire') g-factor extraction variables ---
  type(eigensolver_result)         :: eigen_res
  real(kind=dp), allocatable       :: certified_values(:)
  complex(kind=dp), allocatable    :: certified_vectors(:,:)
  character(len=4096)              :: certification_diagnostic
  character(len=64)               :: point_context
  logical                          :: certification_ok
  type(gfactor_target)            :: wire_target
  type(gfactor_result)            :: wire_result

  ! The g-factor executable has no outer OpenMP region around the dense
  ! eigensolve, so a threaded-MKL build can use the requested OpenMP width
  ! without oversubscribing a caller-owned parallel loop.  A sequential-MKL
  ! build simply ignores this setting; CSR reductions remain OpenMP-safe.
  info = mkl_set_num_threads_local(omp_get_max_threads())

  ! Shared setup: read input, initialize materials
  call read_config(cfg)
  if (trim(cfg%confinement) /= 'bulk') then
    call remove_gfactor_certificate()
    call remove_gfactor_output()
  end if

  if (trim(cfg%confinement) == 'wire' .and. cfg%wave_vector%max /= 0.0_dp .and. &
      (trim(cfg%wave_vector%mode) == 'kz' .or. trim(cfg%wave_vector%mode) == 'kxkz' .or. &
       trim(cfg%wave_vector%mode) == 'kykz')) then
    call remove_gfactor_output()
    wire_result = gfactor_result()
    wire_result%which_band = cfg%which_band
    wire_result%band_idx = cfg%band_idx
    wire_result%context = 'geometry=wire; kpoint=finite-kz'
    wire_result%diagnostic = 'expected-rejection: finite-kz g-factor request has no field model for nondegenerate +/-kz response'
    call write_gfactor_certificate(wire_result)
    error stop 'finite-kz wire g-factor request rejected: missing field model'
  end if

  ! Semantic validation (gfactor requires k0 mode)
  call validate_semantic(cfg, 'gfactor')

  ! Initialize k for workspace query
  k = 1

  ! Allocate arrays for single k-point
  if (allocated(smallk)) deallocate(smallk)
  allocate(smallk(1))
  smallk(1)%kx = 0
  smallk(1)%ky = 0
  smallk(1)%kz = 0

  whichBand = cfg%which_band
  bandIdx = cfg%band_idx
  bulk_certified = .false.

  ! ====================================================================
  ! Branch: wire (confinement='wire') vs bulk/QW (confinement='bulk','qw')
  ! ====================================================================
  if (trim(cfg%confinement) == 'wire') then

    ! ----------------------------------------------------------------
    ! Wire mode: certified g-factor via the shared seam.
    !
    ! The certified route requires the full 8*nx*ny spectrum so the
    ! shared Lowdin core can identify the CB/VB complement.  Force
    ! FULL spectrum for DENSE method (CSR->dense dispatch); for FEAST
    ! users must supply a window covering the full envelope.
    ! ----------------------------------------------------------------

    ! For wire mode, numcb/numvb are used directly from input (not * fdStep)
    cfg%evnum = cfg%bands%num_cb + cfg%bands%num_vb

    block
      type(simulation_setup) :: setup
      type(eigensolver_config) :: full_cfg
      integer :: num_states

      ! Initialize: confinement, strain, SC, energy window, eigensolver
      call simulation_setup_init(cfg, setup)

      print *, ''
      print *, '=== Wire g-factor (2D confinement, certified) ==='
      print *, '  Grid: nx=', cfg%grid%nx, ' ny=', cfg%grid%ny, ' Ngrid=', setup%Ngrid
      print *, '  Matrix size: ', setup%Ntot, 'x', setup%Ntot
      print *, '  numcb=', cfg%bands%num_cb, ' numvb=', cfg%bands%num_vb
      print *, ''

      ! Build wire Hamiltonian at kz=0
      call setup_build_H(setup, cfg, smallk(1))

      ! Build commutator-based velocity matrices (x/y) and g3 derivative (z)
      call setup_build_velocity_matrices(setup, cfg)

      if (cfg%solver%emin /= 0.0_dp .or. cfg%solver%emax /= 0.0_dp) then
        num_states = cfg%bands%num_cb + cfg%bands%num_vb
      else
        num_states = setup%Ntot
      end if

      full_cfg = setup%eigen_cfg
      full_cfg%nev = num_states
      full_cfg%il = 1
      full_cfg%iu = num_states
      if (index(setup%eigen_solver%backend_name(), 'FEAST') /= 0) then
        ! FEAST needs an explicit energy window; honor user override.
        full_cfg%mode = EIGEN_MODE_ENERGY
        call apply_solver_window(setup%HT_csr_ptr, &
          cfg%solver%emin, cfg%solver%emax, &
          full_cfg%emin, full_cfg%emax)
        full_cfg%m0 = min(max(4 * num_states, 64), setup%Ntot)
      else
        if (cfg%solver%emin /= 0.0_dp .or. cfg%solver%emax /= 0.0_dp) then
          full_cfg%mode = EIGEN_MODE_ENERGY
          full_cfg%emin = cfg%solver%emin
          full_cfg%emax = cfg%solver%emax
        else
          full_cfg%mode = EIGEN_MODE_FULL
        end if
      end if

      call setup%eigen_solver%solve_sparse(setup%HT_csr_ptr, full_cfg, eigen_res)
      write(point_context, '(A)') 'geometry=wire g-factor'
      call select_certified_wire_eigenpairs(setup%HT_csr_ptr, eigen_res, num_states, &
        full_cfg%emin, full_cfg%emax, certified_values, certified_vectors, &
        certification_ok, certification_diagnostic, context=trim(point_context))
      if (.not. certification_ok) then
        print '(A)', 'ERROR: ' // trim(certification_diagnostic)
        wire_result = gfactor_result()
        wire_result%which_band = whichBand
        wire_result%band_idx = bandIdx
        wire_result%context = 'geometry=wire; kpoint=Gamma; backend=' // &
          trim(setup%eigen_solver%backend_name())
        wire_result%diagnostic = certification_diagnostic
        call write_gfactor_certificate(wire_result)
        call eigensolver_result_free(eigen_res)
        if (allocated(certified_values)) deallocate(certified_values)
        if (allocated(certified_vectors)) deallocate(certified_vectors)
        call simulation_setup_free(setup)
        error stop 'wire g-factor eigenpair certification failed'
      end if
      N = setup%Ntot

      ! Write wire eigenfunctions at kz=0
      call writeEigenfunctions2d(cfg%grid, certified_values, certified_vectors, &
        & 1, cfg%evnum, write_parts=.true.)

      ! Wire and QW share the band-major CSR layout, so the QW spin
      ! operator builder drops straight in at grid%npoints() = nx*ny.
      allocate(spin_operators(N, N, 3))
      call get_spin_operators_qw(spin_operators, cfg%grid%npoints())

      wire_result = gfactor_result()
      wire_result%which_band = whichBand
      wire_result%band_idx = bandIdx
      wire_result%context = 'geometry=wire; kpoint=Gamma; backend=' // &
        trim(setup%eigen_solver%backend_name())

      call select_certified_wire_gfactor_target(certified_values, certified_vectors, &
        whichBand, bandIdx, wire_target, certification_ok, certification_diagnostic, &
        context='geometry=wire; kpoint=Gamma; backend=' // trim(setup%eigen_solver%backend_name()), &
        time_reversal_phase=wire_kramers_phase)
      if (.not. certification_ok) then
        print '(A)', 'ERROR: ' // trim(certification_diagnostic)
        write(*,'(A)') 'FULL DIAGNOSTIC: ' // trim(certification_diagnostic)
        wire_result%diagnostic = certification_diagnostic
        call write_gfactor_certificate(wire_result)
        call eigensolver_result_free(eigen_res)
        deallocate(certified_values, certified_vectors, spin_operators)
        call simulation_setup_free(setup)
        error stop 'wire g-factor target certification failed'
      end if

      call compute_certified_lowdin_gfactor(wire_target, eigen_res, setup%velocity, spin_operators, 'wire', &
        wire_result, certification_ok, certification_diagnostic, &
        context='geometry=wire; kpoint=Gamma; backend=' // trim(setup%eigen_solver%backend_name()), &
        allow_symmetry_zero_components=.true., &
        time_reversal_phase=wire_kramers_phase)
      if (.not. certification_ok) then
        print '(A)', 'ERROR: ' // trim(certification_diagnostic)
        call write_gfactor_certificate(wire_result)
        call eigensolver_result_free(eigen_res)
        deallocate(certified_values, certified_vectors, spin_operators)
        call simulation_setup_free(setup)
        error stop 'wire g-factor Lowdin certification failed'
      end if
      call eigensolver_result_free(eigen_res)

      ! Persist certified g-factor certificate (machine-readable) before
      ! the legacy gfactor.dat-style summary below.
      call write_gfactor_certificate(wire_result)

      ! Extract CB/VB states for downstream optics.
      ! Prefer band character over positional index so that when an energy window is used,
      ! the actual conduction and valence states around the fundamental gap are selected.
      allocate(cb_value(cfg%bands%num_cb))
      allocate(vb_value(cfg%bands%num_vb))
      allocate(cb_state(N, cfg%bands%num_cb))
      allocate(vb_state(N, cfg%bands%num_vb))

      block
        real(kind=dp), parameter :: cb_threshold = 0.3_dp
        real(kind=dp), allocatable :: band_parts(:,:), cb_char(:), gaps(:)
        integer :: first_cb_idx, gap_idx, cb_start, vb_start, k_state
        logical :: used_character_gap

        allocate(band_parts(8, num_states))
        allocate(cb_char(num_states))
        do k_state = 1, num_states
          call compute_band_parts(certified_vectors(:, k_state), band_parts(:, k_state))
          cb_char(k_state) = band_parts(7, k_state) + band_parts(8, k_state)
        end do

        first_cb_idx = 0
        do k_state = 1, num_states
          if (cb_char(k_state) >= cb_threshold) then
            first_cb_idx = k_state
            exit
          end if
        end do

        used_character_gap = .false.
        if (first_cb_idx > 0) then
          gap_idx = first_cb_idx - 1
          used_character_gap = .true.
        else
          allocate(gaps(num_states - 1))
          gaps(:) = certified_values(2:num_states) - certified_values(1:num_states-1)
          gap_idx = 0
          do while (gap_idx == 0)
            gap_idx = maxloc(gaps, dim=1)
            if (gap_idx - cfg%bands%num_vb + 1 >= 1 .and. &
                gap_idx + cfg%bands%num_cb <= num_states) exit
            gaps(gap_idx) = -1.0_dp
            gap_idx = 0
          end do
          deallocate(gaps)
        end if

        cb_start = gap_idx + 1
        vb_start = gap_idx - cfg%bands%num_vb + 1

        if (vb_start >= 1 .and. cb_start + cfg%bands%num_cb - 1 <= num_states) then
          if (used_character_gap) then
            print *, '  Wire band edge selected by band character between eigenvalues ', &
              gap_idx, ' and ', gap_idx + 1
            print *, '  Edge characters: VB top CB-weight=', cb_char(gap_idx), &
              ' CB bottom CB-weight=', cb_char(cb_start)
          else
            print *, '  Wire band edge detected by largest spectral gap between eigenvalues ', &
              gap_idx, ' and ', gap_idx + 1
          end if
          print *, '  Selecting VB indices ', vb_start, ':', gap_idx, &
            & ' and CB indices ', cb_start, ':', cb_start + cfg%bands%num_cb - 1

          cb_value(:) = certified_values(cb_start:cb_start+cfg%bands%num_cb-1)
          vb_value(:) = certified_values(gap_idx:vb_start:-1)

          cb_state(:,:) = certified_vectors(:, cb_start:cb_start+cfg%bands%num_cb-1)
          vb_state(:,:) = certified_vectors(:, gap_idx:vb_start:-1)
        else
          print *, '  WARNING: automatic wire band-edge detection did not have enough states'
          cb_value(:) = certified_values(cfg%bands%num_vb+1:cfg%bands%num_vb+cfg%bands%num_cb)
          vb_value(:) = certified_values(cfg%bands%num_vb:1:-1)
          cb_state(:,:) = certified_vectors(:, cfg%bands%num_vb+1:cfg%bands%num_vb+cfg%bands%num_cb)
          vb_state(:,:) = certified_vectors(:, cfg%bands%num_vb:1:-1)
        end if

        deallocate(band_parts, cb_char)
      end block

      if (cfg%optics%enabled) then
        ! Compute optical transitions only for optics-enabled runs.
        block
          type(optical_transition), allocatable :: transitions(:)
          integer :: num_trans

          call compute_optical_matrix_wire(transitions, num_trans, &
            cb_state, vb_state, cb_value, vb_value, cfg%bands%num_cb, cfg%bands%num_vb, &
            setup%vel)

          ! Write to file
          call write_optical_transitions(transitions)

          deallocate(transitions)
        end block
      end if

      ! Populate legacy summary variables from the certified result so the
      ! downstream tensor/gfactor.dat printout sees consistent numbers.
      allocate(tensor(2,2,3))
      tensor = wire_result%response
      g_eff = wire_result%g_components

      ! Free certified state arrays and setup resources
      deallocate(certified_values, certified_vectors, spin_operators)
      call simulation_setup_free(setup)
    end block

  else

    ! ----------------------------------------------------------------
    ! Bulk / QW mode: dense Hamiltonian via simulation_setup
    ! ----------------------------------------------------------------

    print *, 'adjusting numcb and numvb to get all states'
    cfg%bands%num_cb = NUM_CB_STATES*cfg%grid%npoints()
    cfg%bands%num_vb = NUM_VB_STATES*cfg%grid%npoints()

    cfg%evnum = cfg%bands%num_cb + cfg%bands%num_vb

    N = cfg%grid%npoints()*8

    if (cfg%evnum /= N) error stop 'evnum not equal to total matrix size'

    ! Initialize simulation setup (confinement, profile, kpterms, workspace)
    block
      type(simulation_setup) :: setup

      call simulation_setup_init(cfg, setup)

      ! Print profile for QW mode
      if (conf_direction(cfg%confinement) == 'z') then
        call write_profile_1d(cfg%z, setup%profile)
      end if

      ! Solve at k=0
      allocate(eig(N,1))
      allocate(HT(N,N))
      HT = 0.0_dp
      eig = 0.0_dp

      call setup_solve_gamma_point(setup, cfg, smallk(1), eig(:,1), HT, eigen_res)

      if (trim(cfg%confinement) == 'bulk') then
        call setup_build_velocity_matrices(setup, cfg)
        allocate(spin_operators(8,8,3))
        call get_spin_operators(spin_operators)
        bulk_result = gfactor_result()
        bulk_result%which_band = whichBand
        bulk_result%band_idx = bandIdx
        bulk_result%context = 'geometry=bulk; kpoint=Gamma; backend=' // &
          trim(setup%eigen_solver%backend_name())
        call select_certified_gfactor_target(eig(:,1), HT, whichBand, bandIdx, bulk_target, &
          certification_ok, certification_diagnostic, &
          context='geometry=bulk; kpoint=Gamma; backend=' // trim(setup%eigen_solver%backend_name()))
        if (.not. certification_ok) then
          if (whichBand == 1 .and. cfg%params(1)%strainSubstrate <= 0.0_dp .and. &
              index(certification_diagnostic, 'unresolved') > 0) then
            certification_diagnostic = trim(certification_diagnostic) // &
              '; physical reason=unresolved HH/LH Gamma-point valence multiplet'
          end if
          print '(A)', 'ERROR: ' // trim(certification_diagnostic)
          bulk_result%diagnostic = certification_diagnostic
          call write_gfactor_certificate(bulk_result)
          call eigensolver_result_free(eigen_res)
          error stop 'bulk g-factor target certification failed'
        end if
        call compute_certified_lowdin_gfactor(bulk_target, eigen_res, setup%velocity, spin_operators, 'bulk', &
          bulk_result, certification_ok, certification_diagnostic, &
          context='geometry=bulk; kpoint=Gamma; backend=' // trim(setup%eigen_solver%backend_name()), &
          allow_symmetry_zero_components=.true.)
        if (.not. certification_ok) then
          print '(A)', 'ERROR: ' // trim(certification_diagnostic)
          call write_gfactor_certificate(bulk_result)
          call eigensolver_result_free(eigen_res)
          error stop 'bulk g-factor Lowdin certification failed'
        end if
        call eigensolver_result_free(eigen_res)
        allocate(tensor(2,2,3))
        tensor = bulk_result%response
        g_eff = bulk_result%g_components
        bulk_certified = .true.
      else
        call setup_build_velocity_matrices(setup, cfg)
        call get_spin_operators_qw(spin_operators, cfg%grid%npoints())
        qw_result = gfactor_result()
        qw_result%which_band = whichBand
        qw_result%band_idx = bandIdx
        qw_result%context = 'geometry=qw; kpoint=Gamma; backend=' // &
          trim(setup%eigen_solver%backend_name())
        call select_certified_gfactor_target(eig(:,1), HT, whichBand, bandIdx, qw_target, &
          certification_ok, certification_diagnostic, &
          context='geometry=qw; kpoint=Gamma; backend=' // trim(setup%eigen_solver%backend_name()), &
          time_reversal_phase=qw_kramers_phase)
        if (.not. certification_ok) then
          print '(A)', 'ERROR: ' // trim(certification_diagnostic)
          qw_result%diagnostic = certification_diagnostic
          call write_gfactor_certificate(qw_result)
          call eigensolver_result_free(eigen_res)
          error stop 'QW g-factor target certification failed'
        end if
        call compute_certified_lowdin_gfactor(qw_target, eigen_res, setup%velocity, spin_operators, 'qw', &
          qw_result, certification_ok, certification_diagnostic, &
          context='geometry=qw; kpoint=Gamma; backend=' // trim(setup%eigen_solver%backend_name()), &
          time_reversal_phase=qw_kramers_phase)
        if (.not. certification_ok) then
          print '(A)', 'ERROR: ' // trim(certification_diagnostic)
          call write_gfactor_certificate(qw_result)
          call eigensolver_result_free(eigen_res)
          error stop 'QW g-factor Lowdin certification failed'
        end if
        call eigensolver_result_free(eigen_res)

        ! Write eigenfunctions for multi-layer QW
        if (cfg%num_layers > 1) call writeEigenfunctions(N, N, HT, 1, cfg%grid%npoints(), cfg%z, cfg%num_layers==1)

        allocate(cb_state(N,cfg%bands%num_cb))
        allocate(vb_state(N,cfg%bands%num_vb))

        allocate(cb_value(cfg%bands%num_cb))
        allocate(vb_value(cfg%bands%num_vb))

        cb_state(:,:) = HT(:, cfg%bands%num_vb+1:cfg%bands%num_vb+cfg%bands%num_cb)
        vb_state(:,:) = HT(:, cfg%bands%num_vb:1:-1)

        cb_value(:) = eig(cfg%bands%num_vb+1:cfg%bands%num_vb+cfg%bands%num_cb,1)
        vb_value(:) = eig(cfg%bands%num_vb:1:-1,1)

        allocate(tensor(2,2,3))
        tensor = qw_result%response
        g_eff = qw_result%g_components
        call write_gfactor_certificate(qw_result)

        ! QW optical transitions (must be before setup_free so profile/kpterms are alive)
        if (cfg%optics%enabled .and. conf_direction(cfg%confinement) == 'z' .and. cfg%num_layers > 1) then
          block
            type(optical_transition), allocatable :: transitions(:)
            integer :: num_trans

            call compute_optical_matrix_qw(transitions, num_trans, &
              cb_state, vb_state, cb_value, vb_value, cfg%bands%num_cb, cfg%bands%num_vb, &
              cfg%num_layers, cfg%params, setup%profile, setup%kpterms, &
              cfg%z_min(1), cfg%z_max(1), cfg%dz)

            call write_optical_transitions(transitions)
            deallocate(transitions)
          end block
        end if
      end if

      call simulation_setup_free(setup)
    end block

  end if  ! confinement /= 2

  print *, 'tensor'
  do i = 1, 2
    write(*,'(2(f9.4,1x,f9.4))') (tensor(i,j,1), j=1,2)
  end do
  print *, ' '
  do i = 1, 2
    write(*,'(2(f9.4,1x,f9.4))') (tensor(i,j,2), j=1,2)
  end do
  print *, ' '
  do i = 1, 2
    write(*,'(2(f9.4,1x,f9.4))') (tensor(i,j,3), j=1,2)
  end do

  print *, 'gx'
  print *, 0.0_dp
  print *, g_eff(1)

  print *, 'gy'
  print *, 0.0_dp
  print *, g_eff(2)

  print *, 'gz'
  print *, 0.0_dp
  print *, g_eff(3)

  call get_unit(iounit)
  call ensure_output_dir()
  open(unit=iounit, file='output/gfactor.dat', status="replace", action="write")
  write(iounit,*) g_eff(1), g_eff(2), g_eff(3)
  close(iounit)
  if (bulk_certified) call write_gfactor_certificate(bulk_result)

  !----------------------------------------------------------------------------


  if (allocated(smallk)) deallocate(smallk)
  if (allocated(HT)) deallocate(HT)
  if (allocated(eig)) deallocate(eig)
  if (allocated(work)) deallocate(work)
  if (allocated(iwork)) deallocate(iwork)
  if (allocated(rwork)) deallocate(rwork)
  if (allocated(cb_state)) deallocate(cb_state)
  if (allocated(vb_state)) deallocate(vb_state)
  if (allocated(cb_value)) deallocate(cb_value)
  if (allocated(vb_value)) deallocate(vb_value)
  if (allocated(tensor)) deallocate(tensor)
  if (allocated(spin_operators)) deallocate(spin_operators)

contains

  subroutine remove_gfactor_certificate()
    integer(kind=4) :: unit
    logical :: exists

    inquire(file='output/gfactor_certificate.dat', exist=exists)
    if (.not. exists) return
    call get_unit(unit)
    open(unit=unit, file='output/gfactor_certificate.dat', status='old', action='read')
    close(unit, status='delete')
  end subroutine remove_gfactor_certificate

  subroutine remove_gfactor_output()
    integer(kind=4) :: unit
    logical :: exists

    inquire(file='output/gfactor.dat', exist=exists)
    if (.not. exists) return
    call get_unit(unit)
    open(unit=unit, file='output/gfactor.dat', status='old', action='read')
    close(unit, status='delete')
  end subroutine remove_gfactor_output

  subroutine write_gfactor_certificate(result)
    type(gfactor_result), intent(in) :: result
    integer(kind=4) :: unit
    integer :: direction
    character(len=1), parameter :: axes(3) = ['x', 'y', 'z']

    call ensure_output_dir()
    call get_unit(unit)
    open(unit=unit, file='output/gfactor_certificate.dat', status='replace', action='write')
    write(unit, '(A,A)') 'status=', trim(result%evidence_status)
    write(unit, '(A,I0)') 'which_band=', result%which_band
    write(unit, '(A,I0)') 'band_idx=', result%band_idx
    write(unit, '(A,A)') 'target_identity=', trim(result%target_identity)
    write(unit, '(A,A)') 'context=', trim(result%context)
    write(unit, '(A,A)') 'confinement=', trim(cfg%confinement)
    if (allocated(cfg%material_names)) then
      write(unit, '(A,A)') 'material=', trim(cfg%material_names(1))
    else
      write(unit, '(A)') 'material=unknown'
    end if
    if (result%which_band == 0 .and. trim(cfg%confinement) == 'bulk') then
      write(unit, '(A)') 'reference=Roth1959'
    else if (result%which_band == 1) then
      write(unit, '(A)') 'reference=BirPikus'
    else
      write(unit, '(A)') 'reference=none'
    end if
    write(unit, '(A,2(I0,1X))') 'target_state_indices=', result%state_indices
    write(unit, '(A,ES24.16)') 'target_energy=', result%target_energy
    write(unit, '(A,ES24.16)') 'pair_spread=', result%pair_spread
    write(unit, '(A,ES24.16)') 'cb_pair_weight=', result%cb_pair_weight
    write(unit, '(A,ES24.16)') 'vb_pair_weight=', result%vb_pair_weight
    write(unit, '(A,I0)') 'complement_count=', result%complement_count
    if (result%complete_complement) then
      write(unit, '(A)') 'complete_complement=true'
    else
      write(unit, '(A)') 'complete_complement=false'
    end if
    if (result%solver_complete) then
      write(unit, '(A)') 'solver_complete=true'
    else
      write(unit, '(A)') 'solver_complete=false'
    end if
    write(unit, '(A,A)') 'completeness_certificate=', trim(result%completeness_certificate)
    write(unit, '(A,I0)') 'parallel_threads=', result%parallel_threads
    write(unit, '(A,A)') 'operator_provenance=', trim(result%operator_provenance)
    write(unit, '(A,ES24.16)') 'denominator_tolerance=', result%denominator_tolerance
    write(unit, '(A,ES24.16)') 'hermitian_tolerance=', result%hermitian_tolerance
    write(unit, '(A,ES24.16)') 'spin_norm_tolerance=', result%spin_norm_tolerance
    write(unit, '(A,ES24.16)') 'covariance_tolerance=', result%covariance_tolerance
    write(unit, '(A,A)') 'symmetry_zero_spin_axes=', trim(result%symmetry_zero_spin_axes)
    write(unit, '(A,ES24.16)') 'time_reversal_residual=', result%time_reversal_residual
    write(unit, '(A,ES24.16)') 'covariance_residual=', result%covariance_residual
    write(unit, '(A,3(ES24.16,1X))') 'response_hermitian_residual=', result%response_hermitian_residual
    write(unit, '(A,ES24.16)') 'g_x=', result%g_components(1)
    write(unit, '(A,ES24.16)') 'g_y=', result%g_components(2)
    write(unit, '(A,ES24.16)') 'g_z=', result%g_components(3)
    if (result%certified) then
      write(unit, '(A)') 'g_component_definition=spin-projection-coefficient'
      write(unit, '(A)') 'g_splitting_definition=linear-response-eigenvalue-gap'
      write(unit, '(A)') 'g_splitting_scope=certified-degenerate-doublet'
      do direction = 1, 3
        write(unit, '(A,A,A,ES24.16)') 'g_splitting_', axes(direction), '=', &
          linear_response_splitting_g(result%response(:,:,direction))
        write(unit, '(A,A,A,ES24.16)') 'projected_spin_radius_', axes(direction), '=', &
          0.5_dp*linear_response_splitting_g(result%spin_projection(:,:,direction))
      end do
    end if

    write(unit, '(A,A)') 'diagnostic=', trim(result%diagnostic)
    close(unit)
  end subroutine write_gfactor_certificate

end program gfactor
