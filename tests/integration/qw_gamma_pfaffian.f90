program qw_gamma_pfaffian
  use definitions, only: dp, simulation_config, validate_semantic, external_field_config
  use input_parser, only: read_config
  use simulation_setup_mod, only: simulation_setup, simulation_setup_init, simulation_setup_free
  use bdg_hamiltonian, only: build_bdg_hamiltonian_qw
  use pfaffian, only: lattice_trim_log_candidate
  use ieee_arithmetic, only: ieee_is_finite
  implicit none
  type(simulation_config) :: cfg
  type(simulation_setup) :: setup
  complex(dp), allocatable :: h(:,:)
  real(dp), parameter :: fields(2) = [3.879_dp, 3.883_dp]
  ! Minimum |E| in eV from the dense InAsW driver (ccc2359).
  real(dp), parameter :: reference(2) = [4.912728366511e-7_dp, 2.028406441177e-7_dp]
  integer, parameter :: expected(2) = [1, -1]
  integer :: i, product_sign, signs(2), status
  real(dp) :: logs(2), gaps(2)

  call read_config(cfg)
  cfg%external_field = external_field_config(.true., 'EF', 0.0001_dp)
  ! Remove the constant potential offset at the center of the 60 A well.
  cfg%bdg%mu = cfg%bdg%mu - 30._dp * cfg%external_field%value
  call validate_semantic(cfg, 'topologicalAnalysis')
  call simulation_setup_init(cfg, setup, skip_sc=.true.)
  do i = 1, size(fields)
    cfg%bdg%B_vec = [fields(i), 0._dp, 0._dp]
    call build_bdg_hamiltonian_qw(h, cfg, setup%profile, setup%kpterms, &
        0._dp, cfg%bdg%mu, cfg%bdg%delta_0, cfg%bdg%B_vec, cfg%bdg%g_factor)
    if (any(shape(h) /= 128)) error stop 'Unexpected dense QW dimension'
    ! Zero hopping repeats Gamma. Only compare the first sign across fields.
    ! The endpoint product here has no meaning as a Majorana invariant.
    call lattice_trim_log_candidate(h, 0._dp*h, product_sign, signs, logs, gaps, status)
    if (status /= 0) error stop 'Gamma Pfaffian evaluation failed'
    print *, 'Bx (T), Gamma sign, min |E| (eV)', fields(i), signs(1), gaps(1)
    if (signs(1) /= expected(i)) error stop 'Wrong Gamma Pfaffian sign'
    if (.not. ieee_is_finite(gaps(1)) .or. abs(gaps(1)-reference(i)) > 1.e-10_dp) &
        error stop 'Gamma gap differs from dense spectrum'
  end do
  call simulation_setup_free(setup)
end program qw_gamma_pfaffian
