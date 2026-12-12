module kramers_convention

  use definitions, only: dp

  implicit none

  private

  ! Fixed canonical bulk eight-band time-reversal convention used by the
  ! bulk g-factor and BdG paths.
  integer, parameter, public :: kramers_partner(8) = [4, 3, 2, 1, 6, 5, 8, 7]
  real(kind=dp), parameter, public :: kramers_phase(8) = [ &
    1.0_dp, 1.0_dp, -1.0_dp, -1.0_dp, 1.0_dp, -1.0_dp, 1.0_dp, -1.0_dp]

  ! QW confinement uses the same band ordering and partner permutation, but
  ! the finite-difference k_z block table carries a different fixed basis
  ! phase gauge.  Keep it explicit at this seam instead of changing the
  ! real pairing convention shared by the BdG builders.
  complex(kind=dp), parameter, public :: qw_kramers_phase(8) = [ &
    cmplx(1.0_dp, 0.0_dp, kind=dp), cmplx(0.0_dp, -1.0_dp, kind=dp), &
    cmplx(0.0_dp, 1.0_dp, kind=dp), cmplx(-1.0_dp, 0.0_dp, kind=dp), &
    cmplx(0.0_dp, 1.0_dp, kind=dp), cmplx(0.0_dp, -1.0_dp, kind=dp), &
    cmplx(1.0_dp, 0.0_dp, kind=dp), cmplx(-1.0_dp, 0.0_dp, kind=dp)]

  ! Diagonal observable gauge relating the canonical eight-band spin matrices
  ! to the QW time-reversal convention.  It must be applied to band-space
  ! spin operators lifted into the QW basis.
  complex(kind=dp), parameter, public :: qw_spin_phase(8) = [ &
    cmplx(1.0_dp, 0.0_dp, kind=dp), cmplx(0.0_dp, 1.0_dp, kind=dp), &
    cmplx(0.0_dp, 1.0_dp, kind=dp), cmplx(0.0_dp, 1.0_dp, kind=dp), &
    cmplx(0.0_dp, 1.0_dp, kind=dp), cmplx(0.0_dp, 1.0_dp, kind=dp), &
    cmplx(0.0_dp, 1.0_dp, kind=dp), cmplx(0.0_dp, 1.0_dp, kind=dp)]

  ! Wire 2D-confined geometry shares the band-major CSR layout and the FD
  ! k_|| gauge of the QW basis through get_kp_block_table(): the same eight
  ! k.p terms drive both confinement patterns, so the kramers pairing phase
  ! and the spin observable gauge are identical.  Aliasing them here keeps
  ! the wire path co-aligned with the QW SSOT instead of duplicating the
  ! complex tables.  See ADR 0006.
  complex(kind=dp), parameter, public :: wire_kramers_phase(8) = qw_kramers_phase
  complex(kind=dp), parameter, public :: wire_spin_phase(8) = qw_spin_phase

end module kramers_convention
