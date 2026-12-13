! Independent numerical cross-check for the two 13x13 wire sweep fixtures.
! Assemble each slice directly and solve the lower triangle, eigenvalues only.
! This shares the physical Hamiltonian but bypasses the app's stack, FEAST,
! eigenvector dispatch, k-grid reducer, and Pfaffian implementation.
program wire_bdg_gap_reference
  use definitions, only: dp, simulation_config, validate_semantic
  use input_parser, only: read_config
  use bdg_hamiltonian, only: build_bdg_hamiltonian_1d
  use wire_setup_mod, only: wire_setup, wire_setup_init, wire_setup_free
  use sparse_matrices, only: csr_matrix, csr_to_dense_work, csr_free
  use linalg, only: zheev
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none

  type(simulation_config) :: cfg
  integer :: ib, imu, ik
  real(dp) :: bx, mu, kz

  call read_config(cfg)
  call validate_semantic(cfg, 'topologicalAnalysis')
  if (trim(cfg%topo%sweep_model) /= 'wire_bdg' .or. cfg%grid%nx /= 13 .or. cfg%grid%ny /= 13) &
    error stop 'expected a 13x13 wire_bdg regression case'
  print '(A)', '# Bx_T mu_eV kz_invA states gap_eV states_within_5meV'
  do ib = 1, cfg%topo%gap_sweep_nB
    bx = sample(ib, cfg%topo%gap_sweep_nB, cfg%topo%gap_sweep_B_min, cfg%topo%gap_sweep_B_max)
    do imu = 1, cfg%topo%gap_sweep_nMu
      mu = sample(imu, cfg%topo%gap_sweep_nMu, cfg%topo%gap_sweep_mu_min, cfg%topo%gap_sweep_mu_max)
      do ik = 1, cfg%bdg%nk_par
        kz = 0.0_dp
        if (cfg%bdg%nk_par > 1) kz = sample(ik, cfg%bdg%nk_par, cfg%bdg%k_par_min, cfg%bdg%k_par_max)
        call solve_point(cfg, bx, mu, kz)
      end do
    end do
  end do

contains
  pure real(dp) function sample(i, count, lo, hi)
    integer, intent(in) :: i, count
    real(dp), intent(in) :: lo, hi
    sample = lo + (i-1) * ((hi-lo) / max(1, count-1))
  end function sample

  subroutine solve_point(base, field, chemical_potential, k)
    type(simulation_config), intent(in) :: base
    real(dp), intent(in) :: field, chemical_potential, k
    type(simulation_config) :: point
    type(wire_setup) :: setup
    type(csr_matrix) :: csr
    complex(dp), allocatable :: matrix(:,:), work(:)
    real(dp), allocatable :: energy(:), rwork(:)
    complex(dp) :: query(1)
    integer :: n, info

    point = base
    point%bdg%B_vec = [field, 0.0_dp, 0.0_dp]
    point%bdg%mu = chemical_potential
    call wire_setup_init(setup, point)
    call build_bdg_hamiltonian_1d(csr, point, setup%profile_2d, setup%kpterms_2d, k, &
      chemical_potential, point%bdg%delta_0, setup%ws, point%bdg%B_vec, point%bdg%g_factor)
    n = csr%nrows
    if (n /= 2704) error stop 'incorrect BdG dimension'
    allocate(matrix(n,n), energy(n), rwork(3*n))
    call csr_to_dense_work(csr, matrix, n)
    call csr_free(csr)
    call wire_setup_free(setup)

    call zheev('N', 'L', n, matrix, n, energy, query, -1, rwork, info)
    if (info /= 0) error stop 'ZHEEV workspace query failed'
    allocate(work(nint(real(query(1), dp))))
    call zheev('N', 'L', n, matrix, n, energy, work, size(work), rwork, info)
    if (info /= 0 .or. .not. all(ieee_is_finite(energy))) error stop 'invalid dense reference'
    if (abs(energy(n/2) + energy(n/2+1)) > 1e-10_dp) error stop 'central pair is asymmetric'
    print '(A,3(1X,ES24.16),1X,I0,1X,ES24.16,1X,I0)', 'REFERENCE', field, chemical_potential, k, &
      n, 2 * minval(abs(energy)), count(abs(energy) <= 0.005_dp)
  end subroutine solve_point
end program wire_bdg_gap_reference
