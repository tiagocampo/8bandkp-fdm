module optical_spectra

  use definitions, only: IU, ZERO, c, dp, e, e0, hbar, hbar2O2m0, &
    kB_eV, m0, mu_B, optics_config, pi_dp
  use sparse_matrices, only: csr_matrix, csr_spmv
  use charge_density, only: fermi_dirac
  use spin_projection, only: spin_weights
  use utils, only: ensure_output_dir, get_unit
  use linalg, only: zdotc
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none

  private

  public :: optics_engine, optics_init, optics_free
  public :: optics_accumulate, optics_accumulate_spontaneous
  public :: optics_apply_prefactor, optics_write_output, optics_write_represented_output
  public :: optics_write_transition_witness
  public :: compute_gain_qw, gain_reset
  public :: optics_set_wire_gain_populations_from_sweep
  public :: optics_set_gain_populations_from_sweep
  public :: compute_isbt_absorption, compute_intersubband_transitions

  ! Minimum transition energy threshold (eV)
  real(kind=dp), parameter :: DE_MIN = 1.0e-6_dp

  ! Per-engine transition work.  The application supplies a k-point token so
  ! this state is never shared across active k-point/thread contexts.
  type :: optical_transition_work
    integer :: dim = 0
    integer :: nvb = 0
    integer :: ncb = 0
    integer :: context_token = 0
    logical :: interband_ready = .false.
    logical :: isbt_ready = .false.
    complex(kind=dp), allocatable :: image(:)
    real(kind=dp), allocatable :: interband_abs2(:,:,:)
    real(kind=dp), allocatable :: isbt_abs2(:,:,:)
  end type optical_transition_work

  ! ------------------------------------------------------------------
  ! optics_engine: encapsulates all optical accumulation state.
  ! Public allocatable arrays for hot-path access (same pattern as
  ! csr_matrix).
  ! ------------------------------------------------------------------
  type optics_engine
    ! Stored configuration
    type(optics_config)  :: config
    ! Grid state
    integer              :: nE = 0
    ! Unconditional accumulation arrays
    real(kind=dp), allocatable :: E_grid(:)
    real(kind=dp), allocatable :: alpha_te(:)
    real(kind=dp), allocatable :: alpha_tm(:)
    real(kind=dp), allocatable :: alpha_isbt(:)
    ! Conditional: gain
    real(kind=dp), allocatable :: alpha_gain_te(:)
    real(kind=dp), allocatable :: alpha_gain_tm(:)
    ! Conditional: spontaneous emission
    real(kind=dp), allocatable :: spont_te(:)
    real(kind=dp), allocatable :: spont_tm(:)
    ! Auxiliary homogeneous photon bath; never rescaled by the legacy prefactor.
    real(dp), allocatable, private :: photon_transverse(:), photon_longitudinal(:)
    ! Conditional: spin-resolved
    real(kind=dp), allocatable :: alpha_te_up(:)
    real(kind=dp), allocatable :: alpha_te_dw(:)
    real(kind=dp), allocatable :: alpha_tm_up(:)
    real(kind=dp), allocatable :: alpha_tm_dw(:)
    ! A5 scratch is an implementation detail; callers observe only spectra.
    type(optical_transition_work), private :: transition_work
    ! Gain quasi-Fermi level state
    real(kind=dp) :: mu_e = 0.0_dp
    real(kind=dp) :: mu_h = 0.0_dp
    logical       :: gain_fermi_computed = .false.
    logical       :: was_freed = .false.
  contains
    procedure :: free => optics_free_tbp
    final :: optics_engine_finalize
  end type optics_engine

contains

  subroutine transition_work_prepare(oe, eigvecs, nvb, ncb, context_token)
    type(optics_engine), intent(inout) :: oe
    complex(kind=dp), intent(in), contiguous :: eigvecs(:,:)
    integer, intent(in) :: nvb, ncb
    integer, intent(in), optional :: context_token

    integer :: dim, token
    logical :: context_changed

    dim = size(eigvecs, 1)
    token = oe%transition_work%context_token
    if (present(context_token)) then
      token = context_token
    else
      ! Without an application-owned context token, the caller gives no
      ! identity guarantee for eigvectors/operators between calls.
      token = 0
    end if

    context_changed = .not. oe%transition_work%interband_ready .and. &
      & .not. oe%transition_work%isbt_ready
    context_changed = context_changed .or. oe%transition_work%dim /= dim
    context_changed = context_changed .or. oe%transition_work%nvb /= nvb
    context_changed = context_changed .or. oe%transition_work%ncb /= ncb
    if (present(context_token)) then
      context_changed = context_changed .or. oe%transition_work%context_token /= token
    else
      context_changed = .true.
    end if

    if (context_changed) then
      if (allocated(oe%transition_work%interband_abs2)) then
        deallocate(oe%transition_work%interband_abs2)
      end if
      if (allocated(oe%transition_work%isbt_abs2)) then
        deallocate(oe%transition_work%isbt_abs2)
      end if
      oe%transition_work%dim = dim
      oe%transition_work%nvb = nvb
      oe%transition_work%ncb = ncb
      oe%transition_work%context_token = token
      oe%transition_work%interband_ready = .false.
      oe%transition_work%isbt_ready = .false.
    end if

    if (.not. allocated(oe%transition_work%image)) then
      allocate(oe%transition_work%image(dim))
    else if (size(oe%transition_work%image) /= dim) then
      deallocate(oe%transition_work%image)
      allocate(oe%transition_work%image(dim))
    end if
  end subroutine transition_work_prepare


  subroutine transition_work_free(work)
    type(optical_transition_work), intent(inout) :: work

    if (allocated(work%image)) deallocate(work%image)
    if (allocated(work%interband_abs2)) deallocate(work%interband_abs2)
    if (allocated(work%isbt_abs2)) deallocate(work%isbt_abs2)
    work%dim = 0
    work%nvb = 0
    work%ncb = 0
    work%context_token = 0
    work%interband_ready = .false.
    work%isbt_ready = .false.
  end subroutine transition_work_free


  subroutine compute_transition_magnitudes(oe, eigvecs, vel, source_states, &
    & target_states, directions, magnitudes)
    type(optics_engine), intent(inout) :: oe
    complex(kind=dp), intent(in), contiguous :: eigvecs(:,:)
    type(csr_matrix), intent(in) :: vel(:)
    integer, intent(in), contiguous :: source_states(:)
    integer, intent(in), contiguous :: target_states(:)
    integer, intent(in), contiguous :: directions(:)
    real(kind=dp), intent(out), contiguous :: magnitudes(:,:,:)

    integer :: source_ordinal, target_ordinal, direction_index, direction
    integer :: dim
    complex(kind=dp) :: matrix_element
    complex(kind=dp), parameter :: ONE = cmplx(1.0_dp, 0.0_dp, kind=dp)

    dim = size(eigvecs, 1)
    do source_ordinal = 1, size(source_states)
      do direction_index = 1, size(directions)
        direction = directions(direction_index)
        call csr_spmv(vel(direction), eigvecs(:,source_states(source_ordinal)), &
          & oe%transition_work%image, ONE, ZERO)
        do target_ordinal = 1, size(target_states)
          matrix_element = zdotc(dim, eigvecs(:,target_states(target_ordinal)), 1, &
            & oe%transition_work%image, 1)
          magnitudes(direction, source_ordinal, target_ordinal) = &
            & real(matrix_element * conjg(matrix_element), kind=dp)
        end do
      end do
    end do
  end subroutine compute_transition_magnitudes


  subroutine ensure_interband_transition_work(oe, eigvecs, vel, numvb, numcb, context_token)
    type(optics_engine), intent(inout) :: oe
    complex(kind=dp), intent(in), contiguous :: eigvecs(:,:)
    type(csr_matrix), intent(in) :: vel(3)
    integer, intent(in) :: numvb, numcb
    integer, intent(in), optional :: context_token

    integer :: i
    integer :: source_states(numvb), target_states(numcb)
    integer, parameter :: directions(3) = [1, 2, 3]

    call transition_work_prepare(oe, eigvecs, numvb, numcb, context_token)
    if (oe%transition_work%interband_ready) return

    if (.not. allocated(oe%transition_work%interband_abs2)) then
      allocate(oe%transition_work%interband_abs2(3, numvb, numcb))
    end if
    do i = 1, numvb
      source_states(i) = i
    end do
    do i = 1, numcb
      target_states(i) = numvb + i
    end do
    call compute_transition_magnitudes(oe, eigvecs, vel, source_states, target_states, &
      & directions, oe%transition_work%interband_abs2)
    oe%transition_work%interband_ready = .true.
  end subroutine ensure_interband_transition_work


  subroutine ensure_isbt_transition_work(oe, eigvecs, vel, numvb, numcb, context_token)
    type(optics_engine), intent(inout) :: oe
    complex(kind=dp), intent(in), contiguous :: eigvecs(:,:)
    type(csr_matrix), intent(in) :: vel(3)
    integer, intent(in) :: numvb, numcb
    integer, intent(in), optional :: context_token

    integer :: i
    integer :: source_states(numcb), target_states(numcb)
    integer, parameter :: directions(1) = [3]

    call transition_work_prepare(oe, eigvecs, numvb, numcb, context_token)
    if (oe%transition_work%isbt_ready) return

    if (.not. allocated(oe%transition_work%isbt_abs2)) then
      allocate(oe%transition_work%isbt_abs2(3, numcb, numcb))
    end if
    do i = 1, numcb
      source_states(i) = numvb + i
      target_states(i) = numvb + i
    end do
    call compute_transition_magnitudes(oe, eigvecs, vel, source_states, target_states, &
      & directions, oe%transition_work%isbt_abs2)
    oe%transition_work%isbt_ready = .true.
  end subroutine ensure_isbt_transition_work

  ! ------------------------------------------------------------------
  ! Private helper: compute z-dipole matrix element between two
  ! eigenstates of the 8-band k.p Hamiltonian.
  !
  ! z_ij = dz * sum_n [ sum_b conjg(eigvecs((n-1)*8+b, state_i))
  !               * z_grid(n) * eigvecs((n-1)*8+b, state_j)) ]
  !
  ! Returns the complex z_ij in units of AA.
  ! ------------------------------------------------------------------
  function z_dipole(eigvecs, z_grid, fdstep, state_i, state_j) result(z_ij)
    complex(kind=dp), intent(in), contiguous :: eigvecs(:,:)
    real(kind=dp), intent(in)    :: z_grid(:)
    integer, intent(in)          :: fdstep, state_i, state_j
    complex(kind=dp)             :: z_ij

    integer :: n, b, idx

    z_ij = ZERO
    do n = 1, fdstep
      do b = 1, 8
        idx = (b - 1) * fdstep + n
        z_ij = z_ij + conjg(eigvecs(idx, state_i)) &
          & * z_grid(n) * eigvecs(idx, state_j)
      end do
    end do

  end function z_dipole


  ! ------------------------------------------------------------------
  ! Pseudo-Voigt profile: weighted sum of Lorentzian and Gaussian.
  !
  ! V(E) = eta * L(E; E0, gamma_l) + (1-eta) * G(E; E0, gamma_g)
  !
  ! where eta = fwhm_L / (fwhm_L + fwhm_G) (Thompson mixing parameter).
  !
  ! Input gamma_l, gamma_g are HWHM (half-width at half-maximum).
  ! Returns the profile value (un-normalized in the sense that the
  ! peak value at E=E0 is ~1/(pi*gamma_l) for pure Lorentzian).
  ! ------------------------------------------------------------------
  function lineshape_voigt(E, E0, gamma_l, gamma_g) result(V)
    real(kind=dp), intent(in) :: E, E0, gamma_l, gamma_g
    real(kind=dp) :: V

    real(kind=dp) :: fwhm_l, fwhm_g, eta
    real(kind=dp) :: lorentz, gaussian
    real(kind=dp) :: x, sigma

    fwhm_l = 2.0_dp * gamma_l
    fwhm_g = 2.0_dp * gamma_g

    ! Mixing parameter (Thompson et al. approximation)
    if (fwhm_l + fwhm_g > 0.0_dp) then
      eta = fwhm_l / (fwhm_l + fwhm_g)
    else
      eta = 0.5_dp
    end if

    ! Lorentzian: L(E) = gamma_l / (pi * ((E-E0)^2 + gamma_l^2))
    if (gamma_l > 0.0_dp) then
      lorentz = gamma_l / (pi_dp * ((E - E0)**2 + gamma_l**2))
    else
      lorentz = 0.0_dp
    end if

    ! Gaussian: G(E) = (1/(sigma*sqrt(2*pi))) * exp(-(E-E0)^2/(2*sigma^2))
    ! sigma = fwhm_g / (2*sqrt(2*ln2))
    if (gamma_g > 0.0_dp) then
      sigma = fwhm_g / (2.0_dp * sqrt(2.0_dp * log(2.0_dp)))
      x = (E - E0) / sigma
      gaussian = exp(-0.5_dp * x**2) / (sigma * sqrt(2.0_dp * pi_dp))
    else
      gaussian = 0.0_dp
    end if

    V = eta * lorentz + (1.0_dp - eta) * gaussian

  end function lineshape_voigt

  ! ------------------------------------------------------------------
  ! Intersubband transitions: z-dipole matrix elements between CB
  ! subbands.  Outputs transition table to output/isbt_transitions.dat.
  !
  ! z_ij = sum_n,b conjg(u_i((b-1)*N+n)) * z_n * u_j((b-1)*N+n)
  ! Euclidean-normalized eigenvectors require no extra dz factor. The
  ! public dz argument is retained for call compatibility.
  !
  ! Oscillator strength: f_ij = E_ij * |z_ij|^2 / hbar2O2m0
  ! ------------------------------------------------------------------
  subroutine compute_intersubband_transitions(eigvals, eigvecs, z_grid, dz, &
    & numcb, numvb, fdstep, transitions_file)

    real(kind=dp), intent(in), contiguous    :: eigvals(:)           ! (nstates) eigenvalues ascending
    complex(kind=dp), intent(in), contiguous :: eigvecs(:,:)         ! (8*fdstep, nstates)
    real(kind=dp), intent(in), contiguous    :: z_grid(:)            ! (fdstep) z-coords (AA)
    real(kind=dp), intent(in)    :: dz                   ! grid spacing (AA)
    integer, intent(in)          :: numcb, numvb, fdstep
    character(len=*), intent(in) :: transitions_file

    integer :: i, j, state_i, state_j
    integer :: iounit
    real(kind=dp) :: E_ij, z_ij_re, z_ij_im, z_ij_abs2, f_ij
    complex(kind=dp) :: z_ij

    call ensure_output_dir()
    call get_unit(iounit)
    open(unit=iounit, file=transitions_file, status='replace', action='write')
    write(iounit, '(a)') '# Intersubband transitions (ISBT); Euclidean-normalized discrete eigenvectors'
    write(iounit, '(a)') '# i  j  E_ij(eV)  Re(z_ij)(AA)  Im(z_ij)(AA)' &
      & // '  |z_ij|^2(AA^2)  f_ij(osc.str.)'
    write(iounit, '(a)') '# CB state indices are 1-based within CB manifold'

    ! Loop over all CB-CB pairs (i < j)
    do i = 1, numcb
      do j = i + 1, numcb
        ! Map to eigenvalue index: CB starts at numvb+1
        state_i = numvb + i
        state_j = numvb + j

        ! Transition energy
        E_ij = eigvals(state_j) - eigvals(state_i)
        if (E_ij < DE_MIN) cycle

        ! z-dipole matrix element via helper
        z_ij = z_dipole(eigvecs, z_grid, fdstep, state_i, state_j)

        z_ij_re = real(z_ij, kind=dp)
        z_ij_im = aimag(z_ij)
        z_ij_abs2 = z_ij_re**2 + z_ij_im**2

        ! Oscillator strength: f_ij = E_ij * |z_ij|^2 / hbar2O2m0
        f_ij = E_ij * z_ij_abs2 / hbar2O2m0

        write(iounit, '(i4,1x,i4,1x,es14.6,1x,es14.6,1x,es14.6,1x,es14.6,1x,es14.6)') &
          & i, j, E_ij, z_ij_re, z_ij_im, z_ij_abs2, f_ij
      end do
    end do

    close(iounit)

  end subroutine compute_intersubband_transitions



  ! ------------------------------------------------------------------
  ! Find quasi-Fermi level by bisection for a given 2D carrier density.
  !
  ! For parabolic subbands in 2D:
  !   n_2D = sum_i (m_eff_i * kB*T) / (pi*hbar^2) * ln(1 + exp((mu-E_i)/(kBT)))
  !
  ! This legacy model uses free-electron mass m0 for each explicit subband.
  ! Its numerical inversion is checked against that density equation; it does
  ! not enforce carrier density on the actual k.p dispersion or establish the
  ! dimensional density model for a wire/bulk calculation.
  !
  ! NOTE: carrier_density is in cm^-2.  We convert to AA^-2 internally
  ! (1 cm^-2 = 1e-16 AA^-2).
  ! ------------------------------------------------------------------
  function find_quasi_fermi(eigvals, temperature, carrier_density_cm2, &
    & n_states, state_offset) result(mu)

    real(kind=dp), intent(in), contiguous :: eigvals(:)       ! all eigenvalues at k=0
    real(kind=dp), intent(in) :: temperature       ! K
    real(kind=dp), intent(in) :: carrier_density_cm2  ! cm^-2
    integer, intent(in)       :: n_states          ! number of subbands to sum
    integer, intent(in)       :: state_offset      ! index offset (numvb for CB)
    real(kind=dp)             :: mu                ! quasi-Fermi level (eV)

    real(dp), parameter :: CM2_TO_AA2 = 1.0e-16_dp
    real(dp) :: thermal, dos, target, current, mu_lo, mu_hi, step, initial_step
    integer :: iteration
    integer, parameter :: MAX_ITER = 256
    real(dp), parameter :: LOG_DENSITY_TOL = 1.0e-10_dp
    real(dp), parameter :: ENERGY_TOL = 1.0e-10_dp

    if (n_states < 1 .or. state_offset < 0 .or. state_offset+n_states > size(eigvals)) &
      error stop 'optical density inversion: invalid subband range'
    if (.not. all(ieee_is_finite(eigvals(state_offset+1:state_offset+n_states)))) &
      error stop 'optical density inversion: non-finite subband energy'
    if (.not. ieee_is_finite(temperature) .or. temperature <= 0.0_dp .or. &
        .not. ieee_is_finite(carrier_density_cm2) .or. carrier_density_cm2 <= 0.0_dp) &
      error stop 'optical density inversion: positive finite temperature and density required'
    thermal = kB_eV * temperature
    ! Same m0 2D DOS, reordered to avoid a tiny m0*kBT intermediate.
    dos = (m0 / (pi_dp * hbar**2)) * thermal
    target = (carrier_density_cm2 * CM2_TO_AA2) / dos
    if (.not. ieee_is_finite(target) .or. target <= 0.0_dp .or. thermal <= 0.0_dp) &
      error stop 'optical density inversion: density or temperature outside representable range'

    initial_step = max(50.0_dp * thermal, &
      16.0_dp * max(spacing(minval(eigvals(state_offset+1:state_offset+n_states))), &
                   spacing(maxval(eigvals(state_offset+1:state_offset+n_states)))))
    mu_lo = minval(eigvals(state_offset+1:state_offset+n_states)) - initial_step
    mu_hi = maxval(eigvals(state_offset+1:state_offset+n_states)) + initial_step
    ! The old fixed +/-50*kBT bracket was not checked against the target.
    ! Expand each side until monotonicity proves that it brackets the root.
    step = initial_step
    do iteration = 1, MAX_ITER
      current = dimensionless_density(mu_lo)
      if (current <= target) exit
      mu_lo = mu_lo - step
      step = 2.0_dp * step
      if (.not. ieee_is_finite(mu_lo) .or. .not. ieee_is_finite(step)) &
        error stop 'optical density inversion: lower bracket overflow'
    end do
    if (iteration > MAX_ITER) error stop 'optical density inversion: lower root not bracketed'
    step = initial_step
    do iteration = 1, MAX_ITER
      current = dimensionless_density(mu_hi)
      if (current >= target) exit
      mu_hi = mu_hi + step
      step = 2.0_dp * step
      if (.not. ieee_is_finite(mu_hi) .or. .not. ieee_is_finite(step)) &
        error stop 'optical density inversion: upper bracket overflow'
    end do
    if (iteration > MAX_ITER) error stop 'optical density inversion: upper root not bracketed'

    do iteration = 1, MAX_ITER
      mu = 0.5_dp * mu_lo + 0.5_dp * mu_hi
      current = dimensionless_density(mu)
      if (current > 0.0_dp) then
        if (abs(log(current)-log(target)) <= LOG_DENSITY_TOL) then
          if (mu_hi-mu_lo <= max(ENERGY_TOL*thermal, 8.0_dp*spacing(mu)) .or. &
              mu == mu_lo .or. mu == mu_hi) return
        end if
      end if
      if (mu == mu_lo .or. mu == mu_hi) &
        error stop 'optical density inversion: density unresolved at floating-point energy resolution'
      if (current < target) then
        mu_lo = mu
      else
        mu_hi = mu
      end if
    end do
    error stop 'optical density inversion: density residual did not converge'

  contains
    function dimensionless_density(fermi_level) result(population)
      real(dp), intent(in) :: fermi_level
      real(dp) :: population, x, tail, total
      integer :: state
      population = 0.0_dp
      do state = state_offset+1, state_offset+n_states
        x = (fermi_level-eigvals(state)) / thermal
        tail = exp(-abs(x))
        ! Compensated log(1+tail) retains small, representable populations.
        total = 1.0_dp + tail
        if (total == 1.0_dp) then
          population = population + max(x,0.0_dp) + tail
        else
          population = population + max(x,0.0_dp) + log(total) * (tail/(total-1.0_dp))
        end if
      end do
      if (.not. ieee_is_finite(population)) &
        error stop 'optical density inversion: population overflow'
    end function dimensionless_density
  end function find_quasi_fermi


  ! ------------------------------------------------------------------
  ! Find quasi-Fermi level for holes in the VB manifold.
  !
  ! Hole density: p = sum_i (1 - f(E_i, mu_h)) = sum_i f(-E_i, -mu_h)
  ! We want p = carrier_density.
  !
  ! Using the identity 1 - f(E, mu) = f(-E, -mu), we negate the VB
  ! eigenvalues and search for -mu_h using the same 2D DOS formula:
  !   p = sum_i N_2D * ln(1 + exp((mu_h' - (-E_i)) / kBT))
  ! where mu_h' = -mu_h is the returned value, and -E_i are the
  ! negated VB energies.  The actual mu_h = -mu_h'.
  ! ------------------------------------------------------------------
  function find_quasi_fermi_holes(eigvals, temperature, carrier_density_cm2, &
    & numvb) result(mu_h)

    real(kind=dp), intent(in) :: eigvals(:)       ! all eigenvalues at k=0
    real(kind=dp), intent(in) :: temperature       ! K
    real(kind=dp), intent(in) :: carrier_density_cm2  ! cm^-2
    integer, intent(in)       :: numvb             ! number of VB states
    real(kind=dp)             :: mu_h              ! hole quasi-Fermi level (eV)

    real(dp), allocatable :: neg_Evb(:)

    if (numvb < 1 .or. numvb > size(eigvals)) &
      error stop 'optical density inversion: invalid valence subband range'
    neg_Evb = -eigvals(1:numvb)
    mu_h = -find_quasi_fermi(neg_Evb, temperature, carrier_density_cm2, numvb, 0)
  end function find_quasi_fermi_holes


  ! ==================================================================
  ! optics_engine lifecycle routines
  ! ==================================================================

  ! ------------------------------------------------------------------
  ! Initialize the optics_engine: store config, allocate and zero all
  ! arrays based on config flags.
  ! ------------------------------------------------------------------
  subroutine optics_init(oe, optcfg)
    type(optics_engine), intent(inout) :: oe
    type(optics_config), intent(in)    :: optcfg

    integer :: i
    real(kind=dp) :: dE

    ! Defensive cleanup in case of prior initialization
    call optics_free(oe)
    oe%was_freed = .false.

    ! Store config
    oe%config = optcfg

    ! Grid size
    oe%nE = optcfg%num_energy_points

    ! Unconditional arrays: E_grid, alpha_te, alpha_tm, alpha_isbt
    allocate(oe%E_grid(oe%nE))
    allocate(oe%alpha_te(oe%nE))
    allocate(oe%alpha_tm(oe%nE))
    allocate(oe%alpha_isbt(oe%nE))

    ! Build linear energy grid
    dE = (optcfg%E_max - optcfg%E_min) / max(oe%nE - 1, 1)
    do i = 1, oe%nE
      oe%E_grid(i) = optcfg%E_min + (i - 1) * dE
    end do

    ! Zero unconditional arrays
    oe%alpha_te = 0.0_dp
    oe%alpha_tm = 0.0_dp
    oe%alpha_isbt = 0.0_dp

    ! Conditional: gain
    if (optcfg%gain_enabled) then
      allocate(oe%alpha_gain_te(oe%nE))
      allocate(oe%alpha_gain_tm(oe%nE))
      oe%alpha_gain_te = 0.0_dp
      oe%alpha_gain_tm = 0.0_dp
    end if

    ! Conditional: spontaneous emission
    if (optcfg%spontaneous_enabled) then
      allocate(oe%spont_te(oe%nE))
      allocate(oe%spont_tm(oe%nE))
      oe%spont_te = 0.0_dp
      oe%spont_tm = 0.0_dp
      allocate(oe%photon_transverse(oe%nE),oe%photon_longitudinal(oe%nE))
      oe%photon_transverse=0.0_dp;oe%photon_longitudinal=0.0_dp
    end if

    ! Conditional: spin-resolved
    if (optcfg%spin_resolved) then
      allocate(oe%alpha_te_up(oe%nE))
      allocate(oe%alpha_te_dw(oe%nE))
      allocate(oe%alpha_tm_up(oe%nE))
      allocate(oe%alpha_tm_dw(oe%nE))
      oe%alpha_te_up = 0.0_dp
      oe%alpha_te_dw = 0.0_dp
      oe%alpha_tm_up = 0.0_dp
      oe%alpha_tm_dw = 0.0_dp
    end if

    ! Reset gain state
    oe%gain_fermi_computed = .false.
    oe%mu_e = 0.0_dp
    oe%mu_h = 0.0_dp

  end subroutine optics_init


  ! ------------------------------------------------------------------
  ! Deallocate all arrays in the optics_engine and reset scalars.
  ! Safe to call multiple times (double-free safe).
  ! ------------------------------------------------------------------
  subroutine optics_free(oe)
    type(optics_engine), intent(inout) :: oe

    if (oe%was_freed) return
    oe%was_freed = .true.
    if (allocated(oe%E_grid))         deallocate(oe%E_grid)
    if (allocated(oe%alpha_te))       deallocate(oe%alpha_te)
    if (allocated(oe%alpha_tm))       deallocate(oe%alpha_tm)
    if (allocated(oe%alpha_isbt))     deallocate(oe%alpha_isbt)
    if (allocated(oe%alpha_gain_te))  deallocate(oe%alpha_gain_te)
    if (allocated(oe%alpha_gain_tm))  deallocate(oe%alpha_gain_tm)
    if (allocated(oe%spont_te))       deallocate(oe%spont_te)
    if (allocated(oe%spont_tm))       deallocate(oe%spont_tm)
    if (allocated(oe%photon_transverse)) deallocate(oe%photon_transverse)
    if (allocated(oe%photon_longitudinal)) deallocate(oe%photon_longitudinal)
    if (allocated(oe%alpha_te_up))    deallocate(oe%alpha_te_up)
    if (allocated(oe%alpha_te_dw))    deallocate(oe%alpha_te_dw)
    if (allocated(oe%alpha_tm_up))    deallocate(oe%alpha_tm_up)
    if (allocated(oe%alpha_tm_dw))    deallocate(oe%alpha_tm_dw)
    call transition_work_free(oe%transition_work)

    oe%nE = 0
    oe%gain_fermi_computed = .false.
    oe%mu_e = 0.0_dp
    oe%mu_h = 0.0_dp

  end subroutine optics_free


  ! ------------------------------------------------------------------
  ! Type-bound procedure wrapper for free (delegates to free subroutine)
  ! ------------------------------------------------------------------
  subroutine optics_free_tbp(oe)
    class(optics_engine), intent(inout) :: oe
    call optics_free(oe)
  end subroutine optics_free_tbp


  ! ------------------------------------------------------------------
  ! Finalizer: delegates to optics_free for automatic cleanup
  ! when an optics_engine variable goes out of scope.
  ! ------------------------------------------------------------------
  subroutine optics_engine_finalize(oe)
    type(optics_engine), intent(inout) :: oe
    call optics_free(oe)
  end subroutine optics_engine_finalize


  ! ==================================================================
  ! optics_engine accumulate/finalize routines
  !
  ! All state is read/written through the optics_engine type.
  ! ==================================================================

  ! ------------------------------------------------------------------
  ! Accumulate absorption contributions from one k_par point.
  ! Reads config from oe%config instead of optcfg argument.
  ! Reads/writes oe%E_grid, oe%alpha_te, oe%alpha_tm, etc.
  ! ------------------------------------------------------------------
  subroutine optics_accumulate(oe, eigvals, eigvecs, k_weight, &
    & vel, numcb, numvb, fermi_level, context_token)

    type(optics_engine), intent(inout) :: oe
    real(kind=dp), intent(in), contiguous :: eigvals(:)
    complex(kind=dp), intent(in), contiguous :: eigvecs(:,:)
    real(kind=dp), intent(in) :: k_weight
    type(csr_matrix), intent(in) :: vel(3)
    integer, intent(in) :: numcb, numvb
    real(kind=dp), intent(in) :: fermi_level
    integer, intent(in), optional :: context_token

    integer :: i, j, ie, dim, Ngrid
    real(kind=dp) :: dE, f_c, f_v, occ_factor
    real(kind=dp) :: px, py, pz, te, tm
    real(kind=dp) :: gamma_l, gamma_g
    real(kind=dp) :: w_up_i, w_dw_i, w_up_j, w_dw_j

    if (oe%nE == 0) return

    dim = size(eigvecs, 1)
    Ngrid = dim / 8
    call ensure_interband_transition_work(oe, eigvecs, vel, numvb, numcb, context_token)

    ! Half-widths at half-maximum from FWHM
    gamma_l = oe%config%linewidth_lorentzian / 2.0_dp
    gamma_g = oe%config%linewidth_gaussian / 2.0_dp

    do i = 1, numvb
      f_v = fermi_dirac(eigvals(i), fermi_level, oe%config%temperature)

      do j = 1, numcb
        f_c = fermi_dirac(eigvals(numvb + j), fermi_level, oe%config%temperature)

        occ_factor = f_v - f_c
        if (occ_factor < 1.0e-30_dp) cycle

        dE = eigvals(numvb + j) - eigvals(i)
        if (dE < DE_MIN) cycle

        ! Direction-resolved raw work is shared with the other interband
        ! observables for this active k-point context.
        px = oe%transition_work%interband_abs2(1, i, j)
        py = oe%transition_work%interband_abs2(2, i, j)
        pz = oe%transition_work%interband_abs2(3, i, j)
        call interband_polarizations(oe%config%confinement, px, py, pz, te, tm)

        ! Broaden and accumulate onto the energy grid
        do ie = 1, oe%nE
          oe%alpha_te(ie) = oe%alpha_te(ie) + occ_factor * te &
            & * lineshape_voigt(oe%E_grid(ie), dE, gamma_l, gamma_g) * k_weight
          oe%alpha_tm(ie) = oe%alpha_tm(ie) + occ_factor * tm &
            & * lineshape_voigt(oe%E_grid(ie), dE, gamma_l, gamma_g) * k_weight
        end do

        ! Spin-resolved accumulation
        if (oe%config%spin_resolved) then
          call spin_weights(eigvecs(:,numvb+j), Ngrid, w_up_j, w_dw_j)
          call spin_weights(eigvecs(:,i), Ngrid, w_up_i, w_dw_i)
          do ie = 1, oe%nE
            oe%alpha_te_up(ie) = oe%alpha_te_up(ie) + occ_factor * (px + py) &
              & * w_up_i * w_up_j * lineshape_voigt(oe%E_grid(ie), dE, gamma_l, gamma_g) * k_weight
            oe%alpha_tm_up(ie) = oe%alpha_tm_up(ie) + occ_factor * pz &
              & * w_up_i * w_up_j * lineshape_voigt(oe%E_grid(ie), dE, gamma_l, gamma_g) * k_weight
            oe%alpha_te_dw(ie) = oe%alpha_te_dw(ie) + occ_factor * (px + py) &
              & * w_dw_i * w_dw_j * lineshape_voigt(oe%E_grid(ie), dE, gamma_l, gamma_g) * k_weight
            oe%alpha_tm_dw(ie) = oe%alpha_tm_dw(ie) + occ_factor * pz &
              & * w_dw_i * w_dw_j * lineshape_voigt(oe%E_grid(ie), dE, gamma_l, gamma_g) * k_weight
          end do
        end if

      end do
    end do

  end subroutine optics_accumulate


  ! ------------------------------------------------------------------
  ! Accumulate spontaneous emission contributions from one k_par point.
  ! ------------------------------------------------------------------
  subroutine optics_accumulate_spontaneous(oe, eigvals, eigvecs, k_weight, &
    & vel, numcb, numvb, fermi_level, context_token)

    type(optics_engine), intent(inout) :: oe
    real(kind=dp), intent(in), contiguous :: eigvals(:)
    complex(kind=dp), intent(in), contiguous :: eigvecs(:,:)
    real(kind=dp), intent(in) :: k_weight
    type(csr_matrix), intent(in) :: vel(3)
    integer, intent(in) :: numcb, numvb
    real(kind=dp), intent(in) :: fermi_level
    integer, intent(in), optional :: context_token

    integer :: i, j, ie
    real(kind=dp) :: dE, hole_v, occ_factor, mu_e, mu_h
    real(kind=dp) :: px, py, pz, te, tm
    real(kind=dp) :: gamma_l, gamma_g
    real(dp) :: rate_per_abs2, photon_profile

    if (oe%nE == 0) return
    if (.not. allocated(oe%spont_te)) return

    call ensure_interband_transition_work(oe, eigvecs, vel, numvb, numcb, context_token)

    mu_e = fermi_level
    mu_h = fermi_level
    if (oe%config%gain_enabled) then
      call ensure_gain_populations(oe, eigvals, numcb, numvb, oe%config%gain_carrier_density)
      mu_e = oe%mu_e
      mu_h = oe%mu_h
    end if

    gamma_l = oe%config%linewidth_lorentzian / 2.0_dp
    gamma_g = oe%config%linewidth_gaussian / 2.0_dp

    do i = 1, numvb
      ! Evaluate the hole directly to retain representable thermal tails.
      ! Preserve fermi_dirac's existing zero-temperature boundary convention.
      if (oe%config%temperature < 1.0e-30_dp) then
        hole_v = 1.0_dp - fermi_dirac(eigvals(i), mu_h, oe%config%temperature)
      else
        hole_v = fermi_dirac(-eigvals(i), -mu_h, oe%config%temperature)
      end if

      do j = 1, numcb
        occ_factor = fermi_dirac(eigvals(numvb + j), mu_e, oe%config%temperature) * hole_v

        ! Spontaneous emission: f_c * (1 - f_v)
        if (occ_factor < 1.0e-30_dp) cycle

        dE = eigvals(numvb + j) - eigvals(i)
        if (dE < DE_MIN) cycle

        px = oe%transition_work%interband_abs2(1, i, j)
        py = oe%transition_work%interband_abs2(2, i, j)
        pz = oe%transition_work%interband_abs2(3, i, j)
        call interband_polarizations(oe%config%confinement, px, py, pz, te, tm)

        ! Kosik et al. arXiv1911.06166v2 Eq24, homogeneous electric-dipole
        ! reference. W has eV*AA units; evaluate the rate at actual DeltaE.
        rate_per_abs2=oe%config%refractive_index*e*dE/(3*pi_dp*(e0/10.0_dp)*hbar**4*c**3)
        do ie = 1, oe%nE
          if(oe%E_grid(ie)>0.0_dp)then
            photon_profile=occ_factor*rate_per_abs2*k_weight &
              *lineshape_voigt(oe%E_grid(ie),dE,gamma_l,gamma_g)
            oe%photon_transverse(ie)=oe%photon_transverse(ie)+photon_profile*(px+py)
            oe%photon_longitudinal(ie)=oe%photon_longitudinal(ie)+photon_profile*pz
          endif
          oe%spont_te(ie) = oe%spont_te(ie) + occ_factor * te &
            & * lineshape_voigt(oe%E_grid(ie), dE, gamma_l, gamma_g) * k_weight
          oe%spont_tm(ie) = oe%spont_tm(ie) + occ_factor * tm &
            & * lineshape_voigt(oe%E_grid(ie), dE, gamma_l, gamma_g) * k_weight
        end do

      end do
    end do

  end subroutine optics_accumulate_spontaneous


  ! QW sheet populations from the retained, application-certified sweep.
  ! weights include the radial dk*k/(2*pi) state-counting measure (AA^-2).
  ! Every explicit eigenstate is counted once; no extra spin multiplier.
  subroutine optics_set_gain_populations_from_sweep(oe, eigvals, weights, numcb, numvb)
    type(optics_engine), intent(inout) :: oe
    real(dp), intent(in) :: eigvals(:,:), weights(:)
    integer, intent(in) :: numcb, numvb
    if (oe%config%confinement /= 'qw' .or. .not. oe%config%gain_enabled) &
      error stop 'optical QW density: requires an enabled QW gain configuration'
    call set_gain_sweep_populations(oe,eigvals,weights,numcb,numvb,oe%config%gain_carrier_density,1.0e-16_dp)
    print '(a)', ' QW gain populations: retained sweep, radial 2D state-counting measure'
  end subroutine optics_set_gain_populations_from_sweep

  ! Wire line density, dk/(2*pi) on a signed longitudinal domain (AA^-1).
  ! The caller certifies each explicit state; no assumed +/-k folding.
  subroutine optics_set_wire_gain_populations_from_sweep(oe,eigvals,weights,numcb,numvb)
    type(optics_engine), intent(inout) :: oe
    real(dp), intent(in) :: eigvals(:,:), weights(:)
    integer, intent(in) :: numcb, numvb
    if (oe%config%confinement /= 'wire' .or. .not. oe%config%gain_enabled) &
      error stop 'optical wire density: requires an enabled wire gain configuration'
    call set_gain_sweep_populations(oe,eigvals,weights,numcb,numvb,oe%config%gain_line_density,1.0e-8_dp)
    print '(a)', ' Wire gain populations: retained signed sweep, 1D state-counting measure'
  end subroutine optics_set_wire_gain_populations_from_sweep

  subroutine set_gain_sweep_populations(oe,eigvals,weights,numcb,numvb,density,unit_conversion)
    type(optics_engine), intent(inout) :: oe
    real(dp), intent(in) :: eigvals(:,:), weights(:), density, unit_conversion
    integer, intent(in) :: numcb,numvb
    real(dp) :: target,electron_mu,hole_mu
    if (numcb < 1 .or. numvb < 1 .or. size(eigvals,1) /= numvb+numcb .or. &
        size(eigvals,2) /= size(weights) .or. size(weights) < 2) &
      error stop 'optical sweep density: inconsistent retained sweep dimensions'
    if (.not. all(ieee_is_finite(eigvals)) .or. .not. all(ieee_is_finite(weights))) &
      error stop 'optical sweep density: non-finite sweep'
    if (any(weights < 0.0_dp) .or. .not. any(weights > 0.0_dp)) &
      error stop 'optical sweep density: nonnegative weights with a positive k-space measure required'
    if (.not. ieee_is_finite(oe%config%temperature) .or. oe%config%temperature <= 0.0_dp .or. &
        .not. ieee_is_finite(density) .or. density <= 0.0_dp) &
      error stop 'optical sweep density: positive finite temperature and carrier density required'
    target = density * unit_conversion
    if (.not. ieee_is_finite(target) .or. target <= 0.0_dp) &
      error stop 'optical sweep density: target outside representable range'
    electron_mu = sweep_quasi_fermi(eigvals(numvb+1:,:), weights, oe%config%temperature, target, .false.)
    hole_mu = sweep_quasi_fermi(eigvals(:numvb,:), weights, oe%config%temperature, target, .true.)
    oe%mu_e = electron_mu
    oe%mu_h = hole_mu
    oe%gain_fermi_computed = .true.
    print '(a,es14.6,a)', '  Gain: mu_e = ',oe%mu_e,' eV'
    print '(a,es14.6,a)', '  Gain: mu_h = ',oe%mu_h,' eV'
  end subroutine set_gain_sweep_populations


  function sweep_quasi_fermi(energies, weights, temperature, target, holes) result(fermi_level)
    real(dp), intent(in) :: energies(:,:), weights(:), temperature, target
    logical, intent(in) :: holes
    real(dp) :: fermi_level, capacity, thermal, energy_sign, lo, hi, step, initial_step, mu, density
    integer :: iteration, point
    integer, parameter :: MAX_ITER = 256

    capacity = real(size(energies,1),dp) * sum(weights)
    if (.not. ieee_is_finite(capacity) .or. target >= capacity) &
      error stop 'optical sweep density: target exceeds retained k-space state capacity; increase k range or bands'
    thermal = kB_eV * temperature
    if (.not. ieee_is_finite(thermal) .or. thermal <= 0.0_dp) &
      error stop 'optical sweep density: temperature outside representable range'
    energy_sign = 1.0_dp
    lo = huge(1.0_dp)
    hi = -huge(1.0_dp)
    if (holes) energy_sign = -1.0_dp
    do point=1,size(weights)
      if (weights(point)==0.0_dp) cycle
      if (holes) then
        lo = min(lo,-maxval(energies(:,point)))
        hi = max(hi,-minval(energies(:,point)))
      else
        lo = min(lo,minval(energies(:,point)))
        hi = max(hi,maxval(energies(:,point)))
      end if
    end do
    initial_step = max(50.0_dp*thermal,16.0_dp*max(spacing(lo),spacing(hi)))
    lo = lo-initial_step
    hi = hi+initial_step
    step = initial_step
    do iteration=1,MAX_ITER
      if (population(lo) <= target) exit
      lo = lo-step
      step = 2.0_dp*step
      if (.not. ieee_is_finite(lo) .or. .not. ieee_is_finite(step)) &
        error stop 'optical sweep density: lower bracket overflow'
    end do
    if (iteration>MAX_ITER) error stop 'optical sweep density: lower root not bracketed'
    step = initial_step
    do iteration=1,MAX_ITER
      if (population(hi) >= target) exit
      hi = hi+step
      step = 2.0_dp*step
      if (.not. ieee_is_finite(hi) .or. .not. ieee_is_finite(step)) &
        error stop 'optical sweep density: upper bracket overflow'
    end do
    if (iteration>MAX_ITER) error stop 'optical sweep density: upper root not bracketed'
    do iteration=1,MAX_ITER
      mu = 0.5_dp*lo+0.5_dp*hi
      density = population(mu)
      if (density>0.0_dp) then
        if (abs(log(density)-log(target)) <= 1.0e-10_dp) then
          if (hi-lo <= max(1.0e-10_dp*thermal,8.0_dp*spacing(mu)) .or. mu==lo .or. mu==hi) then
            fermi_level=energy_sign*mu
            return
          end if
        end if
      end if
      if (mu==lo .or. mu==hi) &
        error stop 'optical sweep density: density unresolved at floating-point energy resolution'
      if (density<target) then
        lo=mu
      else
        hi=mu
      end if
    end do
    error stop 'optical sweep density: density residual did not converge'
  contains
    function population(mu_trial) result(total)
      real(dp), intent(in) :: mu_trial
      real(dp) :: total
      integer :: point, state
      total=0.0_dp
      do point=1,size(weights)
        if (weights(point)==0.0_dp) cycle
        do state=1,size(energies,1)
          total=total+weights(point)*fermi_dirac(energy_sign*energies(state,point),mu_trial,temperature)
        end do
      end do
      if (.not. ieee_is_finite(total)) error stop 'optical sweep density: population overflow'
    end function population
  end function sweep_quasi_fermi


  ! Keep one carrier population for gain, ISBT and injected spontaneous
  ! emission, independent of observable call order at the first k-point.
  ! The existing m0 2D DOS approximation is retained; this is not a density
  ! certificate for the computed dispersion or for bulk/wire geometry.
  subroutine ensure_gain_populations(oe, eigvals, numcb, numvb, carrier_density)
    type(optics_engine), intent(inout) :: oe
    real(dp), intent(in), contiguous :: eigvals(:)
    integer, intent(in) :: numcb, numvb
    real(dp), intent(in) :: carrier_density

    ! Compute quasi-Fermi levels once on the first k-point call
    if (.not. oe%gain_fermi_computed) then
      if (oe%config%confinement == 'wire') &
        error stop 'optical wire density: certified signed population sweep must be initialized first'
      oe%mu_e = find_quasi_fermi(eigvals, oe%config%temperature, &
        & carrier_density, numcb, numvb)
      oe%mu_h = find_quasi_fermi_holes(eigvals, oe%config%temperature, &
        & carrier_density, numvb)
      oe%gain_fermi_computed = .true.
      print '(a,es14.6,a)', '  Gain: mu_e = ', oe%mu_e, ' eV'
      print '(a,es14.6,a)', '  Gain: mu_h = ', oe%mu_h, ' eV'
      print '(a,es10.2,a)', '  Gain: carrier density = ', carrier_density, ' cm^-2'
    end if

  end subroutine ensure_gain_populations


  pure subroutine interband_polarizations(confinement, px, py, pz, te, tm)
    character(len=*), intent(in) :: confinement
    real(dp), intent(in) :: px, py, pz
    real(dp), intent(out) :: te, tm
    if (confinement == 'bulk') then
      te = (px + py + pz) * 0.5_dp
      tm = te
    else
      te = px + py
      tm = pz
    end if
  end subroutine interband_polarizations


  ! ------------------------------------------------------------------
  ! Gain spectrum for a QW with population inversion (engine version).
  ! ------------------------------------------------------------------
  subroutine compute_gain_qw(oe, eigvals, eigvecs, k_weight, &
    & vel, numcb, numvb, carrier_density, context_token)

    type(optics_engine), intent(inout) :: oe
    real(kind=dp), intent(in), contiguous :: eigvals(:)
    complex(kind=dp), intent(in), contiguous :: eigvecs(:,:)
    real(kind=dp), intent(in) :: k_weight
    type(csr_matrix), intent(in) :: vel(3)
    integer, intent(in) :: numcb, numvb
    real(kind=dp), intent(in) :: carrier_density
    integer, intent(in), optional :: context_token

    integer :: i, j, ie
    real(kind=dp) :: dE, f_c, f_v, occ_factor
    real(kind=dp) :: px, py, pz, te, tm
    real(kind=dp) :: gamma_l, gamma_g

    if (oe%nE == 0) return
    if (.not. allocated(oe%alpha_gain_te)) return

    call ensure_interband_transition_work(oe, eigvecs, vel, numvb, numcb, context_token)

    call ensure_gain_populations(oe, eigvals, numcb, numvb, carrier_density)

    gamma_l = oe%config%linewidth_lorentzian / 2.0_dp
    gamma_g = oe%config%linewidth_gaussian / 2.0_dp

    do i = 1, numvb
      f_v = fermi_dirac(eigvals(i), oe%mu_h, oe%config%temperature)

      do j = 1, numcb
        f_c = fermi_dirac(eigvals(numvb + j), oe%mu_e, oe%config%temperature)

        occ_factor = f_v - f_c

        dE = eigvals(numvb + j) - eigvals(i)
        if (dE < DE_MIN) cycle

        if (abs(occ_factor) < 1.0e-30_dp) cycle

        px = oe%transition_work%interband_abs2(1, i, j)
        py = oe%transition_work%interband_abs2(2, i, j)
        pz = oe%transition_work%interband_abs2(3, i, j)
        call interband_polarizations(oe%config%confinement, px, py, pz, te, tm)

        do ie = 1, oe%nE
          oe%alpha_gain_te(ie) = oe%alpha_gain_te(ie) + occ_factor * te &
            & * lineshape_voigt(oe%E_grid(ie), dE, gamma_l, gamma_g) * k_weight
          oe%alpha_gain_tm(ie) = oe%alpha_gain_tm(ie) + occ_factor * tm &
            & * lineshape_voigt(oe%E_grid(ie), dE, gamma_l, gamma_g) * k_weight
        end do

      end do
    end do

  end subroutine compute_gain_qw


  ! ------------------------------------------------------------------
  ! ISBT absorption spectrum: TM-polarized (engine version).
  ! ------------------------------------------------------------------
  subroutine compute_isbt_absorption(oe, eigvals, eigvecs, &
    & vel, numcb, numvb, k_weight, fermi_level, context_token)

    type(optics_engine), intent(inout) :: oe
    real(kind=dp), intent(in), contiguous :: eigvals(:)
    complex(kind=dp), intent(in), contiguous :: eigvecs(:,:)
    type(csr_matrix), intent(in) :: vel(3)
    integer, intent(in)          :: numcb, numvb
    real(kind=dp), intent(in)    :: k_weight
    real(kind=dp), intent(in)    :: fermi_level
    integer, intent(in), optional :: context_token

    integer :: i, j, ie, state_i, state_j
    real(kind=dp) :: E_ij, occ_factor, f_i, f_j
    real(kind=dp) :: gamma_l, gamma_g
    real(kind=dp) :: p_abs2

    real(kind=dp) :: ef_cb

    if (oe%nE == 0) return

    call ensure_isbt_transition_work(oe, eigvecs, vel, numvb, numcb, context_token)

    gamma_l = oe%config%linewidth_lorentzian / 2.0_dp
    gamma_g = oe%config%linewidth_gaussian / 2.0_dp

    if (oe%gain_fermi_computed) then
      ef_cb = oe%mu_e
    else
      ef_cb = fermi_level
    end if

    do i = 1, numcb
      state_i = numvb + i
      f_i = fermi_dirac(eigvals(state_i), ef_cb, oe%config%temperature)

      do j = i + 1, numcb
        state_j = numvb + j
        f_j = fermi_dirac(eigvals(state_j), ef_cb, oe%config%temperature)

        occ_factor = f_i - f_j
        if (occ_factor < 1.0e-30_dp) cycle

        E_ij = eigvals(state_j) - eigvals(state_i)
        if (E_ij < DE_MIN) cycle

        ! Preserve the pre-A5 orientation: SpMV acts on CB j and the dot
        ! product is taken with CB i.  ISBT has its own cache and pair set.
        p_abs2 = oe%transition_work%isbt_abs2(3, j, i)

        do ie = 1, oe%nE
          oe%alpha_isbt(ie) = oe%alpha_isbt(ie) + occ_factor * p_abs2 &
            & * lineshape_voigt(oe%E_grid(ie), E_ij, gamma_l, gamma_g) * k_weight
        end do

      end do
    end do

  end subroutine compute_isbt_absorption


  ! ------------------------------------------------------------------
  ! Reset the gain quasi-Fermi level state (engine version).
  ! ------------------------------------------------------------------
  subroutine gain_reset(oe)
    type(optics_engine), intent(inout) :: oe

    oe%gain_fermi_computed = .false.
    oe%mu_e = 0.0_dp
    oe%mu_h = 0.0_dp
  end subroutine gain_reset


  ! ------------------------------------------------------------------
  ! Apply the physical prefactor to all accumulation arrays.
  ! No file I/O.  Reads refractive_index from oe%config.
  ! ------------------------------------------------------------------
  subroutine optics_apply_prefactor(oe)
    type(optics_engine), intent(inout) :: oe

    integer :: ie

    real(kind=dp), parameter :: AA_TO_CM = 1.0e8_dp

    if (oe%nE == 0) return

    ! Apply prefactor to unconditional arrays
    do concurrent (ie = 1:oe%nE)
      oe%alpha_te(ie) = optics_energy_prefactor(oe%E_grid(ie), oe%config%refractive_index) &
        & * oe%alpha_te(ie) * AA_TO_CM
      oe%alpha_tm(ie) = optics_energy_prefactor(oe%E_grid(ie), oe%config%refractive_index) &
        & * oe%alpha_tm(ie) * AA_TO_CM
      oe%alpha_isbt(ie) = optics_energy_prefactor(oe%E_grid(ie), oe%config%refractive_index) &
        & * oe%alpha_isbt(ie) * AA_TO_CM
    end do

    ! Apply prefactor to gain arrays
    if (oe%config%gain_enabled .and. allocated(oe%alpha_gain_te)) then
      do concurrent (ie = 1:oe%nE)
        oe%alpha_gain_te(ie) = optics_energy_prefactor(oe%E_grid(ie), oe%config%refractive_index) &
          & * oe%alpha_gain_te(ie) * AA_TO_CM
        oe%alpha_gain_tm(ie) = optics_energy_prefactor(oe%E_grid(ie), oe%config%refractive_index) &
          & * oe%alpha_gain_tm(ie) * AA_TO_CM
      end do
    end if

    ! Apply prefactor to spontaneous emission arrays
    if (oe%config%spontaneous_enabled .and. allocated(oe%spont_te)) then
      do concurrent (ie = 1:oe%nE)
        oe%spont_te(ie) = optics_energy_prefactor(oe%E_grid(ie), oe%config%refractive_index) &
          & * oe%spont_te(ie) * AA_TO_CM
        oe%spont_tm(ie) = optics_energy_prefactor(oe%E_grid(ie), oe%config%refractive_index) &
          & * oe%spont_tm(ie) * AA_TO_CM
      end do
    end if

    ! Apply prefactor to spin-resolved arrays
    if (oe%config%spin_resolved .and. allocated(oe%alpha_te_up)) then
      do concurrent (ie = 1:oe%nE)
        oe%alpha_te_up(ie) = optics_energy_prefactor(oe%E_grid(ie), oe%config%refractive_index) &
          & * oe%alpha_te_up(ie) * AA_TO_CM
        oe%alpha_te_dw(ie) = optics_energy_prefactor(oe%E_grid(ie), oe%config%refractive_index) &
          & * oe%alpha_te_dw(ie) * AA_TO_CM
        oe%alpha_tm_up(ie) = optics_energy_prefactor(oe%E_grid(ie), oe%config%refractive_index) &
          & * oe%alpha_tm_up(ie) * AA_TO_CM
        oe%alpha_tm_dw(ie) = optics_energy_prefactor(oe%E_grid(ie), oe%config%refractive_index) &
          & * oe%alpha_tm_dw(ie) * AA_TO_CM
      end do
    end if

  end subroutine optics_apply_prefactor


  elemental pure function optics_energy_prefactor(energy, refractive_index) result(prefactor)
    real(kind=dp), intent(in) :: energy, refractive_index
    real(kind=dp) :: prefactor

    if (energy > 0.0_dp) then
      prefactor = (2.0_dp * pi_dp * e**2) &
        & / (refractive_index * c * (e0 / 10.0_dp) * hbar**2 * energy)
    else
      prefactor = 0.0_dp
    end if
  end function optics_energy_prefactor


  ! ------------------------------------------------------------------
  ! Write all spectra files from oe% components.
  ! Uses oe%config for conditional output (gain, spontaneous, spin-resolved).
  ! ------------------------------------------------------------------
  subroutine optics_write_output(oe)
    type(optics_engine), intent(in) :: oe

    integer :: ie, iounit

    if (oe%nE == 0) return

    call ensure_output_dir()
    call get_unit(iounit)

    ! --- TE absorption ---
    open(unit=iounit, file='output/absorption_TE.dat', status='replace', &
      & action='write')
    write(iounit, '(a)') '# Interband TE absorption spectrum (alpha_TE vs E)'
    write(iounit, '(a)') '# E(eV)  alpha(cm^-1)'
    do ie = 1, oe%nE
      write(iounit, '(es16.8, 2x, es16.8)') oe%E_grid(ie), oe%alpha_te(ie)
    end do
    call write_optical_normalization_scope(iounit, oe%config%confinement)
    close(iounit)

    ! --- TM absorption ---
    open(unit=iounit, file='output/absorption_TM.dat', status='replace', &
      & action='write')
    write(iounit, '(a)') '# Interband TM absorption spectrum (alpha_TM vs E)'
    write(iounit, '(a)') '# E(eV)  alpha(cm^-1)'
    do ie = 1, oe%nE
      write(iounit, '(es16.8, 2x, es16.8)') oe%E_grid(ie), oe%alpha_tm(ie)
    end do
    call write_optical_normalization_scope(iounit, oe%config%confinement)
    close(iounit)

    ! --- ISBT absorption ---
    open(unit=iounit, file='output/absorption_ISBT.dat', status='replace', &
      & action='write')
    write(iounit, '(a)') '# ISBT absorption spectrum (TM-polarized, z-dipole only)'
    write(iounit, '(a)') '# E(eV)  alpha(cm^-1)'
    do ie = 1, oe%nE
      write(iounit, '(es16.8, 2x, es16.8)') oe%E_grid(ie), oe%alpha_isbt(ie)
    end do
    call write_optical_normalization_scope(iounit, oe%config%confinement)
    close(iounit)

    print '(a)', 'Optical spectra written to output/absorption_TE.dat, output/absorption_TM.dat, and output/absorption_ISBT.dat'

    ! --- Gain output ---
    if (oe%config%gain_enabled .and. allocated(oe%alpha_gain_te)) then
      open(unit=iounit, file='output/gain_TE.dat', status='replace', &
        & action='write')
      write(iounit, '(a)') '# Interband TE gain spectrum (gain_TE vs E)'
      if (oe%config%confinement == 'wire') then
        write(iounit,'(a,es10.2,a)') '# Line carrier density = ',oe%config%gain_line_density,' cm^-1'
        write(iounit,'(a)') '# Optical integral retains positive-k domain; absolute normalization uncertified'
      else
        write(iounit,'(a,es10.2,a)') '# Carrier density = ',oe%config%gain_carrier_density,' cm^-2'
      end if
      write(iounit, '(a)') '# E(eV)  gain(cm^-1)'
      do ie = 1, oe%nE
        write(iounit, '(es16.8, 2x, es16.8)') oe%E_grid(ie), oe%alpha_gain_te(ie)
      end do
      call write_optical_normalization_scope(iounit, oe%config%confinement)
      close(iounit)

      open(unit=iounit, file='output/gain_TM.dat', status='replace', &
        & action='write')
      write(iounit, '(a)') '# Interband TM gain spectrum (gain_TM vs E)'
      if (oe%config%confinement == 'wire') then
        write(iounit,'(a,es10.2,a)') '# Line carrier density = ',oe%config%gain_line_density,' cm^-1'
        write(iounit,'(a)') '# Optical integral retains positive-k domain; absolute normalization uncertified'
      else
        write(iounit,'(a,es10.2,a)') '# Carrier density = ',oe%config%gain_carrier_density,' cm^-2'
      end if
      write(iounit, '(a)') '# E(eV)  gain(cm^-1)'
      do ie = 1, oe%nE
        write(iounit, '(es16.8, 2x, es16.8)') oe%E_grid(ie), oe%alpha_gain_tm(ie)
      end do
      call write_optical_normalization_scope(iounit, oe%config%confinement)
      close(iounit)

      print '(a)', 'Gain spectra written to output/gain_TE.dat and output/gain_TM.dat'
    end if

    ! --- Spontaneous emission output ---
    if (oe%config%spontaneous_enabled .and. allocated(oe%spont_te)) then
      open(unit=iounit, file='output/spontaneous_TE.dat', status='replace', action='write')
      write(iounit, '(a)') '# TE emission occupation kernel (absorption-prefactor normalization)'
      write(iounit, '(a)') '# E(eV)  kernel (not an absolute emission rate)'
      do ie = 1, oe%nE
        write(iounit, '(es16.8, 2x, es16.8)') oe%E_grid(ie), oe%spont_te(ie)
      end do
      call write_optical_normalization_scope(iounit, oe%config%confinement)
      close(iounit)

      open(unit=iounit, file='output/spontaneous_TM.dat', status='replace', action='write')
      write(iounit, '(a)') '# TM emission occupation kernel (absorption-prefactor normalization)'
      write(iounit, '(a)') '# E(eV)  kernel (not an absolute emission rate)'
      do ie = 1, oe%nE
        write(iounit, '(es16.8, 2x, es16.8)') oe%E_grid(ie), oe%spont_tm(ie)
      end do
      call write_optical_normalization_scope(iounit, oe%config%confinement)
      close(iounit)

      print '(a)', 'Spontaneous emission written to output/spontaneous_TE.dat and output/spontaneous_TM.dat'
    end if

    ! --- Spin-resolved absorption output ---
    if (oe%config%spin_resolved .and. allocated(oe%alpha_te_up)) then
      open(unit=iounit, file='output/absorption_TE_up.dat', status='replace', action='write')
      write(iounit, '(a)') '# Spin-up TE absorption spectrum (alpha_TE_up vs E)'
      write(iounit, '(a)') '# E(eV)  alpha(cm^-1)'
      do ie = 1, oe%nE
        write(iounit, '(es16.8, 2x, es16.8)') oe%E_grid(ie), oe%alpha_te_up(ie)
      end do
      call write_optical_normalization_scope(iounit, oe%config%confinement)
      close(iounit)

      open(unit=iounit, file='output/absorption_TE_dw.dat', status='replace', action='write')
      write(iounit, '(a)') '# Spin-down TE absorption spectrum (alpha_TE_dw vs E)'
      write(iounit, '(a)') '# E(eV)  alpha(cm^-1)'
      do ie = 1, oe%nE
        write(iounit, '(es16.8, 2x, es16.8)') oe%E_grid(ie), oe%alpha_te_dw(ie)
      end do
      call write_optical_normalization_scope(iounit, oe%config%confinement)
      close(iounit)

      open(unit=iounit, file='output/absorption_TM_up.dat', status='replace', action='write')
      write(iounit, '(a)') '# Spin-up TM absorption spectrum (alpha_TM_up vs E)'
      write(iounit, '(a)') '# E(eV)  alpha(cm^-1)'
      do ie = 1, oe%nE
        write(iounit, '(es16.8, 2x, es16.8)') oe%E_grid(ie), oe%alpha_tm_up(ie)
      end do
      call write_optical_normalization_scope(iounit, oe%config%confinement)
      close(iounit)

      open(unit=iounit, file='output/absorption_TM_dw.dat', status='replace', action='write')
      write(iounit, '(a)') '# Spin-down TM absorption spectrum (alpha_TM_dw vs E)'
      write(iounit, '(a)') '# E(eV)  alpha(cm^-1)'
      do ie = 1, oe%nE
        write(iounit, '(es16.8, 2x, es16.8)') oe%E_grid(ie), oe%alpha_tm_dw(ie)
      end do
      call write_optical_normalization_scope(iounit, oe%config%confinement)
      close(iounit)

      print '(a)', 'Spin-resolved spectra written to output/absorption_TE_up.dat, output/absorption_TE_dw.dat, output/absorption_TM_up.dat, output/absorption_TM_dw.dat'
    end if

    call optics_write_represented_output(oe)
  end subroutine optics_write_output

  ! Serialize already evaluated transition magnitudes without exposing the cache.
  subroutine optics_write_transition_witness(oe, unit, point, kz, weight, values, isbt_only)
    type(optics_engine), intent(in) :: oe
    integer, intent(in) :: unit, point
    real(dp), intent(in) :: kz, weight, values(:)
    logical, intent(in), optional :: isbt_only
    logical :: isbt
    isbt=.false.
    if(present(isbt_only))isbt=isbt_only
    if(isbt)then
      if (.not. oe%transition_work%isbt_ready) &
        error stop 'optical transition witness: no active ISBT work'
    else
      if (.not. oe%transition_work%interband_ready) &
        error stop 'optical transition witness: no active interband work'
    endif
    if (size(values) /= oe%transition_work%nvb + oe%transition_work%ncb) &
      error stop 'optical transition witness: manifold size mismatch'
    if(isbt)then
      write(unit,'(i0,*(1x,es25.17e3))') point,kz,weight,values,oe%transition_work%isbt_abs2(3,:,:)
    else
      write(unit,'(i0,*(1x,es25.17e3))') point,kz,weight,values,oe%transition_work%interband_abs2
    endif
  end subroutine optics_write_transition_witness

  subroutine optics_write_represented_output(oe, full_signed_wire)
    type(optics_engine),intent(in) :: oe
    logical,intent(in),optional :: full_signed_wire
    logical :: signed_wire
    signed_wire=.false.
    if(present(full_signed_wire))signed_wire=full_signed_wire
    if(signed_wire.and.oe%config%confinement/='wire') &
      error stop 'represented optical output: signed flag is wire-only'
    call write_represented_optical_spectrum('represented_absorption_TE.dat',oe%E_grid, &
      oe%alpha_te,oe%config%confinement,'TE',signed_wire)
    call write_represented_optical_spectrum('represented_absorption_TM.dat',oe%E_grid, &
      oe%alpha_tm,oe%config%confinement,'TM',signed_wire)
    if(oe%config%isbt_enabled)then
      call write_represented_optical_spectrum('represented_absorption_ISBT.dat',oe%E_grid, &
        oe%alpha_isbt,oe%config%confinement,'ISBT',signed_wire)
    endif
    if(oe%config%gain_enabled.and.allocated(oe%alpha_gain_te))then
      call write_represented_optical_spectrum('represented_gain_TE.dat',oe%E_grid, &
        oe%alpha_gain_te,oe%config%confinement,'TE',signed_wire)
      call write_represented_optical_spectrum('represented_gain_TM.dat',oe%E_grid, &
        oe%alpha_gain_tm,oe%config%confinement,'TM',signed_wire)
    end if
    if(oe%config%spontaneous_enabled.and.allocated(oe%photon_transverse)) &
      call write_reference_photon_output(oe,signed_wire)
  end subroutine optics_write_represented_output

  subroutine write_reference_photon_output(oe,full_signed_wire)
    type(optics_engine),intent(in) :: oe
    logical,intent(in) :: full_signed_wire
    character(len=48),parameter :: files(3)=[character(len=48) :: &
      'reference_photon_emission_transverse.dat','reference_photon_emission_longitudinal.dat', &
      'reference_photon_emission_total.dat']
    character(len=32) :: domain,units
    character(len=32),parameter :: components(3)=[character(len=32) :: &
      'transverse-dipole-sum','longitudinal-dipole','three-dipole-component-sum']
    real(dp) :: scale,response
    integer :: dimension,unit,point,channel
    select case(oe%config%confinement)
    case('bulk')
      dimension=3;domain='axial-spherical-proxy'
    case('qw')
      dimension=2;domain='positive-kx-radial-proxy'
    case('wire')
      dimension=1;domain='positive-kz-restricted'
      if(full_signed_wire)domain='signed-kz-retained'
    case default
      error stop 'reference photon output: unsupported geometry'
    end select
    scale=1.0e8_dp**dimension
    if(oe%config%confinement=='qw')scale=scale/(2*pi_dp)**2
    write(units,'(a,i0)')'photons s^-1 eV^-1 cm^-',dimension
    do channel=1,3
      open(newunit=unit,file='output/'//trim(files(channel)),status='replace',action='write')
      write(unit,'(a)') '# Homogeneous photon bath reference; no material emission certificate'
      write(unit,'(a,a)') '# E(eV) rate_density(',trim(units)//')'
      do point=1,oe%nE
        select case(channel)
        case(1)
          response=oe%photon_transverse(point)
        case(2)
          response=oe%photon_longitudinal(point)
        case(3)
          response=oe%photon_transverse(point)+oe%photon_longitudinal(point)
        end select
        write(unit,'(2(es25.17e3,1x))')oe%E_grid(point),scale*response
      end do
      write(unit,'(a)') '# emission_model=homogeneous-isotropic-electric-dipole'
      write(unit,'(a,es25.17e3)') '# refractive_index=',oe%config%refractive_index
      write(unit,'(a,a)') '# quantity_units=',trim(units)
      write(unit,'(a,a)') '# normalization_geometry=',oe%config%confinement
      write(unit,'(a,a)') '# represented_domain=',trim(domain)
      write(unit,'(a,a)') '# dipole_component=',trim(components(channel))
      write(unit,'(a)') '# rates_evaluated_at=transition-energy'
      write(unit,'(a)') '# broadening=post-rate-pseudo-Voigt'
      write(unit,'(a)') '# interfaces_included=false'
      write(unit,'(a)') '# local_field_included=false'
      write(unit,'(a)') '# photon_momentum_included=false'
      if(full_signed_wire)then
        write(unit,'(a)') '# full_signed_grid_covered=true'
      else
        write(unit,'(a)') '# full_signed_grid_covered=false'
      endif
      write(unit,'(a)') '# absolute_material_emission_certified=false'
      write(unit,'(a)') '# continuum_emission_certified=false'
      close(unit)
    end do
  end subroutine write_reference_photon_output

  subroutine write_represented_optical_spectrum(filename, energies, legacy_values, confinement, polarization, full_signed_wire)
    character(len=*),intent(in) :: filename,confinement,polarization
    real(dp),intent(in) :: energies(:),legacy_values(:)
    logical,intent(in) :: full_signed_wire
    real(dp) :: scale
    character(len=32) :: units,domain
    integer :: unit,point
    ! The writer receives the legacy post-prefactor arrays. Undo that mixed
    ! unit prefactor and convert the same represented kernel by SI power/flux.
    ! No volume thickness, transverse area, angular average or negative-k
    ! folding is inferred. Geometry controls the response dimension.
    scale=hbar/(2.0_dp*e)
    select case(confinement)
    case('bulk')
      if(polarization/='ISBT')scale=scale*(2.0_dp/3.0_dp)
      units='cm^-1';domain='axial-spherical-proxy'
    case('qw')
      scale=scale/(1.0e8_dp*(2.0_dp*pi_dp)**2)
      if(polarization=='TE')scale=scale/2.0_dp
      units='dimensionless';domain='positive-kx-radial-proxy'
    case('wire')
      scale=scale/1.0e16_dp
      if(polarization=='TE')scale=scale/2.0_dp
      units='cm';domain='positive-kz-restricted'
      if(full_signed_wire)domain='signed-kz-retained'
    case default
      error stop 'represented optical output: unsupported geometry'
    end select
    open(newunit=unit,file='output/'//filename,status='replace',action='write')
    write(unit,'(a)') '# SI unit conversion of represented optical kernel'
    write(unit,'(a,a)') '# E(eV) response(',trim(units)//')'
    do point=1,size(energies)
      write(unit,'(2(es25.17e3,1x))')energies(point),scale*legacy_values(point)
    end do
    write(unit,'(a)') '# normalization_scope=SI-conversion-of-represented-kernel'
    write(unit,'(a,a)') '# quantity_units=',trim(units)
    write(unit,'(a,a)') '# normalization_geometry=',trim(confinement)
    write(unit,'(a,a)') '# represented_domain=',trim(domain)
    if(polarization=='ISBT')then
      write(unit,'(a)') '# transition_scope=CB-CB-z'
      write(unit,'(a)') '# polarization=single-z'
    else if(confinement=='bulk')then
      write(unit,'(a)') '# polarization=three-axis-mean'
    else if(polarization=='TE')then
      write(unit,'(a)') '# polarization=two-axis-mean'
    else
      write(unit,'(a)') '# polarization=single-z'
    end if
    if(full_signed_wire)then
      write(unit,'(a)') '# full_signed_grid_covered=true'
    else
      write(unit,'(a)') '# full_signed_grid_covered=false'
    end if
    write(unit,'(a)') '# angular_or_signed_domain_certified=false'
    write(unit,'(a)') '# absolute_material_response_certified=false'
    write(unit,'(a)') '# continuum_optical_response_certified=false'
    close(unit)
  end subroutine write_represented_optical_spectrum

  subroutine write_optical_normalization_scope(unit, confinement)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: confinement
    ! Footer comments preserve the legacy two-header numeric table readers.
    ! Solver/state certification does not certify the legacy amplitude units.
    write(unit,'(a)') '# normalization_scope=legacy-prefactor-and-measure'
    write(unit,'(a)') '# absolute_normalization_certified=false'
    write(unit,'(a)') '# continuum_optical_response_certified=false'
    write(unit,'(a,a)') '# normalization_geometry=',trim(confinement)
  end subroutine write_optical_normalization_scope

end module optical_spectra
