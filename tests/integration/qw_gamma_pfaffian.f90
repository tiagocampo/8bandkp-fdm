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
  real(dp), parameter :: fields(2) = [3.879_dp, 3.883_dp]
  ! Minimum |E| in eV from the dense InAsW driver (ccc2359).
  real(dp), parameter :: reference(2) = [4.912728366511e-7_dp, 2.028406441177e-7_dp]
  integer, parameter :: expected(2) = [1, -1]
  ! Independent B=0 minimum |E| from topologicalAnalysis, EF=0.0001 V/A,
  ! centered chemical potential shifted by -0.1 and +0.1 meV respectively.
  real(dp), parameter :: shifts(2) = [-1.e-4_dp, 1.e-4_dp]
  real(dp), parameter :: zero_levels(2) = [7.458935970395e-4_dp, 6.092119430628e-4_dp]
  real(dp), parameter :: mu_b = 5.7883818012e-5_dp  ! eV/T
  real(dp) :: center, estimate
  integer :: i

  call read_config(cfg)
  cfg%external_field = external_field_config(.true., 'EF', 0.0001_dp)
  ! Remove the constant potential offset at the center of the 60 A well.
  cfg%bdg%mu = cfg%bdg%mu - 30._dp * cfg%external_field%value
  call validate_semantic(cfg, 'topologicalAnalysis')
  call simulation_setup_init(cfg, setup, skip_sc=.true.)
  center = cfg%bdg%mu
  call check_bracket(fields, reference)
  do i = 1, size(shifts)
    cfg%bdg%mu = center + shifts(i)
    ! Same 1% Zeeman scale allowance as the dense QW slope control.
    estimate = 2._dp * zero_levels(i) / (cfg%bdg%g_factor * mu_b)
    call check_bracket(estimate * [0.99_dp, 1.01_dp])
  end do
  call simulation_setup_free(setup)

contains
  subroutine check_bracket(bx, gaps_ref)
    real(dp), intent(in) :: bx(2)
    real(dp), optional, intent(in) :: gaps_ref(2)
    complex(dp), allocatable :: h(:,:)
    real(dp) :: logs(2), gaps(2)
    integer :: j, product_sign, signs(2), status

    do j = 1, size(bx)
      cfg%bdg%B_vec = [bx(j), 0._dp, 0._dp]
      call build_bdg_hamiltonian_qw(h, cfg, setup%profile, setup%kpterms, &
          0._dp, cfg%bdg%mu, cfg%bdg%delta_0, cfg%bdg%B_vec, cfg%bdg%g_factor)
      if (any(shape(h) /= 128)) error stop 'Unexpected dense QW dimension'
      ! Zero hopping repeats Gamma. Only compare the first sign across fields.
      ! The endpoint product here has no meaning as a Majorana invariant.
      call lattice_trim_log_candidate(h, 0._dp*h, product_sign, signs, logs, gaps, status)
      if (status /= 0) error stop 'Gamma Pfaffian evaluation failed'
      print *, 'mu (eV), Bx (T), Gamma sign, min |E| (eV)', cfg%bdg%mu, bx(j), signs(1), gaps(1)
      if (signs(1) /= expected(j)) error stop 'Wrong Gamma Pfaffian sign'
      if (.not. ieee_is_finite(gaps(1)) .or. gaps(1) <= 0._dp) error stop 'Invalid Gamma gap'
      if (present(gaps_ref)) then
        if (abs(gaps(1)-gaps_ref(j)) > 1.e-10_dp) error stop 'Gamma gap differs from dense spectrum'
      end if
    end do
  end subroutine check_bracket
end program qw_gamma_pfaffian
