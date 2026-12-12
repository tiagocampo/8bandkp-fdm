program gfactor_field_oracle

  use definitions, only: dp, g_free, hbar2O2m0, mu_B, simulation_config, &
    validate_semantic, wavevector
  use input_parser, only: read_config
  use simulation_setup_mod, only: simulation_setup, simulation_setup_init, &
    simulation_setup_free, setup_build_H, setup_build_velocity_matrices
  use sparse_matrices, only: csr_to_dense_work
  use velocity_observables, only: velocity_operator_to_dense
  use eigensolver, only: EIGEN_MODE_FULL, eigensolver_config, eigensolver_result, &
    eigensolver_result_free
  use gfactorFunctions, only: get_spin_operators_qw
  use gfactor_certification, only: gfactor_target, select_certified_wire_gfactor_target
  use kramers_convention, only: wire_kramers_phase

  implicit none

  type(simulation_config) :: cfg
  type(simulation_setup) :: setup
  type(eigensolver_config) :: full_config
  type(eigensolver_result) :: eigen_result
  type(gfactor_target) :: target
  type(wavevector) :: gamma
  real(kind=dp), allocatable :: energies(:)
  complex(kind=dp), allocatable :: hamiltonian(:,:), eigenvectors(:,:), pair(:,:)
  complex(kind=dp), allocatable :: velocity(:,:,:), spin(:,:,:), moments(:,:,:)
  complex(kind=dp), allocatable :: zero_operator(:,:), velocity_slice(:,:), coordinate(:,:)
  character(len=4096) :: diagnostic
  logical :: ok
  integer :: n, ngrid, direction, unit
  real(kind=dp) :: g_field(3), field_strength

  call read_config(cfg)
  call validate_semantic(cfg, 'gfactor')
  if (trim(cfg%confinement) /= 'wire') then
    error stop 'finite-field oracle: only wire geometry has a gauge-complete r×v check'
  end if

  cfg%evnum = 8 * cfg%grid%npoints()
  call simulation_setup_init(cfg, setup)
  gamma%kx = 0.0_dp
  gamma%ky = 0.0_dp
  gamma%kz = 0.0_dp
  n = setup%Ntot
  allocate(hamiltonian(n, n))
  call setup_build_H(setup, cfg, gamma, hamiltonian)
  call csr_to_dense_work(setup%HT_csr_ptr, hamiltonian, n)

  full_config = setup%eigen_cfg
  full_config%mode = EIGEN_MODE_FULL
  full_config%nev = n
  full_config%il = 1
  full_config%iu = n
  full_config%m0 = n
  call setup%eigen_solver%solve_dense(hamiltonian, full_config, eigen_result)
  if (.not. eigen_result%converged .or. eigen_result%returned_count /= n) then
    error stop 'finite-field oracle: full diagonalization failed'
  end if
  allocate(energies(n), eigenvectors(n, n))
  energies = eigen_result%eigenvalues
  eigenvectors = eigen_result%eigenvectors
  call eigensolver_result_free(eigen_result)

  call setup_build_velocity_matrices(setup, cfg)
  allocate(velocity(n, n, 3), velocity_slice(n, n))
  do direction = 1, 3
    call velocity_operator_to_dense(setup%velocity(direction), velocity_slice)
    velocity(:,:,direction) = velocity_slice
  end do
  deallocate(velocity_slice)

  ngrid = cfg%grid%npoints()
  call get_spin_operators_qw(spin, ngrid)
  call select_certified_wire_gfactor_target(energies, eigenvectors, cfg%which_band, &
    cfg%band_idx, target, ok, diagnostic, time_reversal_phase=wire_kramers_phase)
  if (.not. ok) error stop 'finite-field oracle: target selection failed'

  allocate(pair(n, 2))
  if (allocated(target%pair_vectors)) then
    pair = target%pair_vectors
  else
    pair = eigenvectors(:, target%state_indices)
  end if

  allocate(moments(n, n, 3), zero_operator(n, n), coordinate(n, n))
  moments = cmplx(0.0_dp, 0.0_dp, kind=dp)
  zero_operator = cmplx(0.0_dp, 0.0_dp, kind=dp)
  call coordinate_matrix_wire(coordinate, cfg%grid%coords(1,:), ngrid)
  moments(:,:,3) = symmetrized_product(coordinate, velocity(:,:,2))
  call coordinate_matrix_wire(coordinate, cfg%grid%coords(2,:), ngrid)
  moments(:,:,3) = (moments(:,:,3) - symmetrized_product(coordinate, velocity(:,:,1))) / &
    (2.0_dp * hbar2O2m0)

  field_strength = 1.0e-6_dp
  g_field = 0.0_dp
  g_field(3) = finite_field_splitting(pair, moments(:,:,3), spin(:,:,3), &
    field_strength, mu_B)

  call execute_command_line('mkdir -p output')
  open(newunit=unit, file='output/gfactor_field_reference.dat', status='replace', action='write')
  write(unit, '(A)') 'status=finite-field-reference'
  write(unit, '(A,A)') 'geometry=', trim(cfg%confinement)
  write(unit, '(A,ES24.16)') 'field_tesla=', field_strength
  write(unit, '(A,3(ES24.16,1X))') 'g_xyz=', g_field
  write(unit, '(A,ES24.16)') 'g_x=', g_field(1)
  write(unit, '(A,ES24.16)') 'g_y=', g_field(2)
  write(unit, '(A,ES24.16)') 'g_z=', g_field(3)
  write(unit, '(A)') 'g_component_definition=spin-projection-coefficient'
  write(unit, '(A)') 'g_splitting_definition=linear-response-eigenvalue-gap'
  write(unit, '(A,ES24.16)') 'g_spin_normalized_z=', direct_spin_coefficient(pair, moments(:,:,3), spin(:,:,3))

  write(unit, '(A,ES24.16)') 'g_orbital_z=', finite_field_splitting(pair, moments(:,:,3), &
    zero_operator, field_strength, mu_B)
  write(unit, '(A,ES24.16)') 'g_spin_z=', finite_field_splitting(pair, zero_operator, &
    spin(:,:,3), field_strength, mu_B)
  close(unit)

  deallocate(hamiltonian, energies, eigenvectors, pair, velocity, spin, moments, &
    zero_operator, coordinate)
  call simulation_setup_free(setup)

contains

  pure function direct_spin_coefficient(pair_local, orbital_moment, spin_local) result(g)
    complex(kind=dp), intent(in) :: pair_local(:,:), orbital_moment(:,:), spin_local(:,:)
    real(kind=dp) :: g
    complex(kind=dp) :: response(2,2), projected_spin(2,2)

    projected_spin = matmul(conjg(transpose(pair_local)),matmul(spin_local,pair_local))
    response = matmul(conjg(transpose(pair_local)),matmul(orbital_moment,pair_local)) - &
      (g_free/2.0_dp)*projected_spin
    g = -2.0_dp*real(sum(response*conjg(projected_spin)),dp)/sum(abs(projected_spin)**2)
  end function direct_spin_coefficient

  pure function symmetrized_product(left, right) result(product)
    complex(kind=dp), intent(in), contiguous :: left(:,:), right(:,:)
    complex(kind=dp) :: product(size(left, 1), size(left, 2))

    product = 0.5_dp * (matmul(left, right) + matmul(right, left))
  end function symmetrized_product

  subroutine coordinate_matrix_wire(matrix, coordinates, ngrid_local)
    complex(kind=dp), intent(out) :: matrix(:,:)
    real(kind=dp), intent(in) :: coordinates(:)
    integer, intent(in) :: ngrid_local
    integer :: band, site, index

    matrix = cmplx(0.0_dp, 0.0_dp, kind=dp)
    do band = 1, 8
      do site = 1, ngrid_local
        index = (band - 1) * ngrid_local + site
        matrix(index, index) = cmplx(coordinates(site), 0.0_dp, kind=dp)
      end do
    end do
  end subroutine coordinate_matrix_wire

  pure function finite_field_splitting(pair_local, orbital_moment, spin_local, &
      b_field, mu_b_local) result(g)
    complex(kind=dp), intent(in), contiguous :: pair_local(:,:), orbital_moment(:,:), spin_local(:,:)
    real(kind=dp), intent(in) :: b_field, mu_b_local
    real(kind=dp) :: g
    complex(kind=dp) :: field_hamiltonian(2,2)
    real(kind=dp) :: radius

    field_hamiltonian = mu_b_local * b_field * matmul(conjg(transpose(pair_local)), &
      matmul(orbital_moment - (g_free / 2.0_dp) * spin_local, pair_local))
    radius = sqrt(max(0.0_dp, (0.5_dp * real(field_hamiltonian(1,1), kind=dp) - &
      0.5_dp * real(field_hamiltonian(2,2), kind=dp))**2 + abs(field_hamiltonian(1,2))**2))
    g = 2.0_dp * radius / (mu_b_local * b_field)
  end function finite_field_splitting

end program gfactor_field_oracle
