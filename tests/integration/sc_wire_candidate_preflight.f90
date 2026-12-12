! Test-only production FEAST preflight for the SC-local wire candidate seam.
!
! Arguments: <grid_size> <kpar_points> <k_start> <k_end> <fragment.csv>
! The input parser intentionally reads input.toml from the process working
! directory.  The Python aggregator stages the checked-in certificate fixture
! in that directory and runs one bounded process per independent k-point
! chunk.
program sc_wire_candidate_preflight

  use, intrinsic :: iso_fortran_env, only: dp => real64, output_unit
  use definitions, only: init_grid_from_config, simulation_config, validate_semantic, &
    wavevector
  use eigensolver, only: EIGEN_MODE_ENERGY, EIGEN_PROVENANCE_ENERGY, &
    EIGEN_STATUS_CONVERGED, eigensolver_config, eigensolver_config_validate, &
    eigensolver_result, eigensolver_result_free, feast_workspace, solve_feast
  use geometry, only: grid_free, init_wire_from_config
  use input_parser, only: read_config
  use sc_loop, only: SC_WIRE_CANDIDATE_EMAX, SC_WIRE_CANDIDATE_EMIN, &
    SC_WIRE_KPAR_MAX, SC_WIRE_POTENTIAL_MAX, SC_WIRE_POTENTIAL_MIN, &
    SC_WIRE_SELECTED_STATES, select_sc_wire_candidates
  use simulation_setup_mod, only: setup_build_H, simulation_setup, &
    simulation_setup_free, simulation_setup_init

  implicit none

  real(kind=dp), parameter :: BASE_EMIN = -2.25_dp
  real(kind=dp), parameter :: BASE_EMAX = 6.0_dp
  real(kind=dp), parameter :: DOMAIN_WIDTH = 55.0_dp
  real(kind=dp), parameter :: OFFSETS(3) = [-0.5_dp, 0.0_dp, 0.5_dp]
  real(kind=dp), parameter :: OFFSET_TOL = 1.0e-12_dp
  integer, parameter :: BOOTSTRAP_LIMIT = 256

  type(simulation_config) :: cfg
  type(simulation_setup) :: setup
  type(eigensolver_config) :: solve_cfg
  type(eigensolver_result) :: result
  type(feast_workspace) :: feast_ws
  type(wavevector) :: kvec
  real(kind=dp), allocatable :: filtered_values(:), selected_values(:)
  complex(kind=dp), allocatable :: filtered_vectors(:,:), selected_vectors(:,:)
  character(len=256) :: argument, fragment_path
  character(len=2048) :: context
  character(len=2048) :: failure
  character(len=32) :: backend
  logical :: selected_ok
  integer :: grid_size, nk, k_start, k_end, k_idx, offset_idx, i, candidate_count
  integer :: num_cb, num_vb, unit, count_zero
  real(kind=dp) :: kpar, offset, candidate_energy

  call read_integer_argument(1, grid_size, 'grid_size')
  call read_integer_argument(2, nk, 'kpar_points')
  call read_integer_argument(3, k_start, 'k_start')
  call read_integer_argument(4, k_end, 'k_end')
  call get_command_argument(5, fragment_path)
  if (len_trim(fragment_path) == 0) error stop 'usage: sc_wire_candidate_preflight <grid_size> <kpar_points> <k_start> <k_end> <fragment.csv>'
  if (grid_size < 3 .or. mod(grid_size, 2) == 0) then
    error stop 'preflight: grid_size must be an odd integer >= 3'
  end if
  if (nk < 2) error stop 'preflight: kpar_points must be >= 2'
  if (k_start < 1 .or. k_end < k_start .or. k_end > nk) then
    error stop 'preflight: k-point chunk must satisfy 1 <= k_start <= k_end <= kpar_points'
  end if

  call read_config(cfg)
  if (trim(cfg%confinement) /= 'wire') then
    error stop 'preflight: geometry=wire is required by the production candidate certificate'
  end if
  if (trim(cfg%wire%geom%shape) /= 'rectangle' .or. &
      abs(cfg%wire%geom%width - DOMAIN_WIDTH) > OFFSET_TOL .or. &
      abs(cfg%wire%geom%height - DOMAIN_WIDTH) > OFFSET_TOL) then
    error stop 'preflight: certificate fixture must be a 55 Angstrom rectangle'
  end if
  if (cfg%solver%emin /= BASE_EMIN .or. cfg%solver%emax /= BASE_EMAX) then
    error stop 'preflight: base FEAST window must be exactly [-2.25,6.0] eV'
  end if

  ! Reuse one checked-in fixture while keeping each grid in an independent
  ! process.  Reinitialization is deliberately explicit so the driver cannot
  ! silently inherit the fixture's 11^2 grid for the larger production cases.
  call grid_free(cfg%grid)
  cfg%wire%nx = grid_size
  cfg%wire%ny = grid_size
  cfg%wire%dx = DOMAIN_WIDTH / real(grid_size, kind=dp)
  cfg%wire%dy = DOMAIN_WIDTH / real(grid_size, kind=dp)
  call init_grid_from_config(cfg)
  call init_wire_from_config(cfg)
  call cfg%validate()
  call validate_semantic(cfg, 'bandStructure')

  cfg%evnum = SC_WIRE_SELECTED_STATES
  call simulation_setup_init(cfg, setup, skip_sc=.true.)
  backend = trim(setup%eigen_solver%backend_name())
  if (trim(backend) /= 'FEAST') then
    write(failure, '(A,A,A,I0)') 'preflight: backend=', trim(backend), &
      ', grid=', grid_size, ', expected FEAST'
    error stop trim(failure)
  end if

  solve_cfg = setup%eigen_cfg
  solve_cfg%method = 'FEAST'
  solve_cfg%mode = EIGEN_MODE_ENERGY
  solve_cfg%nev = 0
  solve_cfg%il = 1
  solve_cfg%iu = setup%Ntot
  solve_cfg%emin = BASE_EMIN
  solve_cfg%emax = BASE_EMAX
  solve_cfg%m0 = min(BOOTSTRAP_LIMIT, setup%Ntot)
  if (solve_cfg%m0 <= 0 .or. solve_cfg%m0 > BOOTSTRAP_LIMIT) then
    error stop 'preflight: invalid fixed bootstrap m0=min(256,Ntot)'
  end if
  call eigensolver_config_validate(solve_cfg)

  open(newunit=unit, file=trim(fragment_path), status='replace', action='write', &
    iostat=i)
  if (i /= 0) error stop 'preflight: could not open per-grid fragment'
  write(unit, '(A)') 'grid_size,k_index,kpar_A_inv,offset_eV,returned_count,cb_count,vb_count'

  do k_idx = k_start, k_end
    kpar = SC_WIRE_KPAR_MAX * real(k_idx - 1, kind=dp) / real(nk - 1, kind=dp)
    if (kpar < 0.0_dp .or. kpar > SC_WIRE_KPAR_MAX) then
      error stop 'preflight: generated k_parallel point is outside [0,0.2] A^-1'
    end if
    kvec%kx = 0.0_dp
    kvec%ky = 0.0_dp
    kvec%kz = kpar

    ! Exactly one production Hamiltonian construction and FEAST solve per k.
    call setup_build_H(setup, cfg, kvec)
    ! Use the production FEAST routine with its workspace explicitly retained
    ! across k points.  The polymorphic setup solver remains the backend
    ! authority check; this avoids rebuilding identical CSR/FEAST structure
    ! for every independent k solve while preserving the exact same numerical
    ! certification performed by the production routine.
    call solve_feast(setup%HT_csr_ptr, solve_cfg, result, fw=feast_ws)
    call check_solver_result(result, setup%Ntot, grid_size, k_idx, kpar, backend, solve_cfg)

    do offset_idx = 1, size(OFFSETS)
      offset = OFFSETS(offset_idx)
      if (offset < SC_WIRE_POTENTIAL_MIN .or. offset > SC_WIRE_POTENTIAL_MAX) then
        error stop 'preflight: runtime potential offset is outside [-0.5,0.5] eV'
      end if

      candidate_count = 0
      do i = 1, result%nev_found
        candidate_energy = result%eigenvalues(i) - offset
        if (candidate_energy >= SC_WIRE_CANDIDATE_EMIN .and. &
            candidate_energy <= SC_WIRE_CANDIDATE_EMAX) then
          candidate_count = candidate_count + 1
        end if
      end do

      allocate(filtered_values(candidate_count), filtered_vectors(setup%Ntot, candidate_count))
      count_zero = 0
      do i = 1, result%nev_found
        candidate_energy = result%eigenvalues(i) - offset
        if (candidate_energy >= SC_WIRE_CANDIDATE_EMIN .and. &
            candidate_energy <= SC_WIRE_CANDIDATE_EMAX) then
          count_zero = count_zero + 1
          filtered_values(count_zero) = candidate_energy
          filtered_vectors(:, count_zero) = result%eigenvectors(:, i)
        end if
      end do

      allocate(selected_values(SC_WIRE_SELECTED_STATES), &
        selected_vectors(setup%Ntot, SC_WIRE_SELECTED_STATES))
      call make_context(context, backend, grid_size, k_idx, kpar, offset, &
        result%nev_found, solve_cfg%m0, 'candidate-selection')
      call select_sc_wire_candidates(filtered_values, filtered_vectors, &
        selected_values, selected_vectors, selected_ok, failure, context=trim(context), &
        num_cb_out=num_cb, num_vb_out=num_vb)
      if (.not. selected_ok) then
        close(unit, status='delete')
        error stop trim(failure)
      end if
      if (num_cb < 4 .or. num_vb < 8) then
        write(failure, '(A,A,A,I0,A,I0)') trim(context), &
          ': incomplete selected manifold cb=', num_cb, ', vb=', num_vb
        close(unit, status='delete')
        error stop trim(failure)
      end if

      write(unit, '(I0,A,I0,A,ES24.16,A,ES24.16,A,I0,A,I0,A,I0)') &
        grid_size, ',', k_idx, ',', kpar, ',', offset, ',', candidate_count, ',', &
        num_cb, ',', num_vb
      write(output_unit, '(A,I0,A,I0,A,I0,A,F10.6,A,F10.6,A,I0)') &
        'progress grid=', grid_size, ' k_index=', k_idx, ' offset_index=', offset_idx, &
        ' kpar=', kpar, ' offset=', offset, ' returned_count=', candidate_count
      flush(output_unit)

      deallocate(filtered_values, filtered_vectors, selected_values, selected_vectors)
    end do
    call eigensolver_result_free(result)
  end do

  close(unit)
  call simulation_setup_free(setup)
  write(output_unit, '(A,I0,A,I0,A,I0,A,I0,A)') 'complete grid=', grid_size, &
    ' kpar_points=', nk, ' k_start=', k_start, ' k_end=', k_end, ' offsets=3'

contains

  subroutine read_integer_argument(position, value, name)
    integer, intent(in) :: position
    integer, intent(out) :: value
    character(len=*), intent(in) :: name
    integer :: ios

    call get_command_argument(position, argument)
    if (len_trim(argument) == 0) error stop 'usage: missing ' // trim(name)
    read(argument, *, iostat=ios) value
    if (ios /= 0) error stop 'usage: invalid ' // trim(name)
  end subroutine read_integer_argument

  subroutine make_context(value, backend_name_local, grid, k_index, k_value, &
      potential, returned, capacity, status)
    character(len=*), intent(out) :: value
    character(len=*), intent(in) :: backend_name_local, status
    integer, intent(in) :: grid, k_index, returned, capacity
    real(kind=dp), intent(in) :: k_value, potential

    write(value, '(A,A,A,I0,A,I0,A,F10.6,A,F10.6,A,F10.6,A,F10.6,A,F10.6,A,I0,A,I0,A,A)') &
      'backend=', trim(backend_name_local), ', grid=', grid, ', iteration=0, k_index=', &
      k_index, ', kpar=', k_value, ', potential=[', potential, ',', potential, &
      '], window=[', SC_WIRE_CANDIDATE_EMIN, ',', SC_WIRE_CANDIDATE_EMAX, &
      '], returned_count=', returned, ', capacity=', capacity, ', status=', trim(status)
  end subroutine make_context

  subroutine check_solver_result(value, dimension, grid, k_index, k_value, &
      backend_name_local, config_local)
    type(eigensolver_result), intent(in) :: value
    integer, intent(in) :: dimension, grid, k_index
    real(kind=dp), intent(in) :: k_value
    character(len=*), intent(in) :: backend_name_local
    type(eigensolver_config), intent(in) :: config_local
    character(len=2048) :: value_context

    call make_context(value_context, backend_name_local, grid, k_index, k_value, 0.0_dp, &
      value%nev_found, value%m0_used, 'solver-result')
    if (value%backend_info == 3) then
      error stop trim(value_context) // ': FEAST returned info=3; subspace saturated'
    end if
    if (value%backend_info /= 0) then
      error stop trim(value_context) // ': FEAST backend failed, info=' // &
        trim(integer_string(value%backend_info))
    end if
    if (trim(value%backend_name) /= 'FEAST' .or. trim(backend_name_local) /= 'FEAST') then
      error stop trim(value_context) // ': backend is not FEAST'
    end if
    if (value%requested_mode /= EIGEN_MODE_ENERGY .or. &
        value%requested_count /= 0 .or. value%provenance /= EIGEN_PROVENANCE_ENERGY .or. &
        value%requested_emin /= config_local%emin .or. value%requested_emax /= config_local%emax) then
      error stop trim(value_context) // ': result metadata is not the requested variable ENERGY contract'
    end if
    if (.not. value%converged .or. .not. value%selection_complete .or. &
        .not. value%numerically_certified .or. value%status_quality /= EIGEN_STATUS_CONVERGED) then
      error stop trim(value_context) // ': result is incomplete, nonconverged, or uncertified: ' // &
        trim(value%diagnostic)
    end if
    if (value%m0_used <= 0 .or. value%m0_used > BOOTSTRAP_LIMIT .or. &
        value%m0_used /= config_local%m0) then
      error stop trim(value_context) // ': m0_used violates fixed m0=min(256,Ntot)'
    end if
    if (value%nev_found <= 0 .or. value%nev_found >= value%m0_used .or. &
        value%returned_count /= value%nev_found) then
      error stop trim(value_context) // ': returned count is empty, saturated, or inconsistent'
    end if
    if (.not. allocated(value%eigenvalues) .or. .not. allocated(value%eigenvectors) .or. &
        .not. allocated(value%global_indices) .or. size(value%eigenvalues) /= value%nev_found .or. &
        size(value%eigenvectors, 1) /= dimension .or. size(value%eigenvectors, 2) /= value%nev_found .or. &
        size(value%global_indices) /= value%nev_found) then
      error stop trim(value_context) // ': returned eigenpair storage is incomplete'
    end if
  end subroutine check_solver_result

  function integer_string(value) result(text)
    integer, intent(in) :: value
    character(len=32) :: text
    write(text, '(I0)') value
  end function integer_string

end program sc_wire_candidate_preflight
