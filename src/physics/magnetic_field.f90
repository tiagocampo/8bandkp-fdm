module magnetic_field

  use definitions, only: dp, hbar, mu_B, spatial_grid
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use spin_matrices_8band, only: get_spin_matrices_8band
  implicit none
  private

  public :: compute_zeeman_block_8band
  public :: wire_kinetic_momentum, compute_zeeman_vz, compute_gauge_shifts
  public :: zeeman_entry, get_zeeman_table, init_zeeman_cache

  ! 8x8 spin matrices in zinc-blende basis (HH↑,LH↑,LH↓,HH↓,SO↑,SO↓,CB↓,CB↑)
  ! Winkler ordering: bands 1-4 = valence (HH,LH,LH,HH), 5-6 = SO, 7-8 = CB
  ! Zeeman: Vz(b) = g_eff(b) * mu_B * B_mag, Kramers partners split opposite
  ! mu_B = e * hbar / (2 * m0) = 5.7884e-5 eV/T

  ! ------------------------------------------------------------------
  ! Zeeman diagonal table entry: describes the g_multiplier for one band.
  ! band_index is 0-based (0-7). The Zeeman energy for band b is:
  !   Vz(b) = g_factor * g_multiplier(b) * mu_B * B_mag
  ! Coefficients from compute_zeeman_vz (magnetic_field.f90):
  !   Band 0 (HH mJ=+3/2): -1.5,  Band 1 (LH mJ=+1/2): +0.5
  !   Band 2 (LH mJ=-1/2): -0.5,  Band 3 (HH mJ=-3/2): +1.5
  !   Band 4 (SO mJ=+1/2): -0.5,  Band 5 (SO mJ=-1/2): +0.5
  !   Band 6 (CB mJ=-1/2): -1.0,  Band 7 (CB mJ=+1/2): +1.0
  ! ------------------------------------------------------------------
  type :: zeeman_entry
    integer               :: band_index     ! 0-based band offset (0-7)
    real(kind=dp)         :: g_multiplier   ! spin-dependent coefficient c_b
  end type zeeman_entry

  ! Module-level cache for the Zeeman table (8-entry compile-time constant)
  logical, save :: zeeman_table_cached = .false.
  type(zeeman_entry), save :: zeeman_table_cache(8)

contains

  ! Explicit signed bare-spin model; SIGMA is opposite physical spin.
  pure subroutine compute_zeeman_block_8band(B_x, B_y, B_z, g_factor, H_z)
    real(dp), intent(in) :: B_x, B_y, B_z, g_factor
    complex(dp), intent(out) :: H_z(8,8)
    complex(dp) :: sx(8,8), sy(8,8), sz(8,8)
    call get_spin_matrices_8band(sx, sy, sz)
    H_z = -0.5_dp*g_factor*mu_B*(B_x*sx + B_y*sy + B_z*sz)
  end subroutine compute_zeeman_block_8band


  ! ==================================================================
  ! Build the 8-entry Zeeman diagonal table.
  !
  ! Each entry maps band_index to its g_multiplier coefficient c_b
  ! such that the Zeeman energy for band b is:
  !   Vz(b) = g_factor * c_b * mu_B * B_mag
  !
  ! Coefficients are g_J * m_J for each band in the Winkler basis
  ! (single source of truth for Zeeman diagonal g-multipliers).
  ! ==================================================================
  function build_zeeman_table() result(table)
    type(zeeman_entry) :: table(8)

    table(1) = zeeman_entry(0, -1.5_dp)  ! HH  (mJ = +3/2)
    table(2) = zeeman_entry(1,  0.5_dp)  ! LH  (mJ = +1/2)
    table(3) = zeeman_entry(2, -0.5_dp)  ! LH  (mJ = -1/2)
    table(4) = zeeman_entry(3,  1.5_dp)  ! HH  (mJ = -3/2)
    table(5) = zeeman_entry(4, -0.5_dp)  ! SO  (mJ = +1/2)
    table(6) = zeeman_entry(5,  0.5_dp)  ! SO  (mJ = -1/2)
    table(7) = zeeman_entry(6, -1.0_dp)  ! CB  (mJ = -1/2)
    table(8) = zeeman_entry(7,  1.0_dp)  ! CB  (mJ = +1/2)

  end function build_zeeman_table

  function get_zeeman_table() result(table)
    type(zeeman_entry) :: table(8)
    if (.not. zeeman_table_cached) then
      zeeman_table_cache = build_zeeman_table()
      zeeman_table_cached = .true.
    end if
    table = zeeman_table_cache
  end function get_zeeman_table

  ! ==================================================================
  ! Pre-initialize the Zeeman table cache (thread-safety).
  ! Call before OpenMP fork to avoid races on the SAVE cache.
  ! ==================================================================
  subroutine init_zeeman_cache()
    type(zeeman_entry) :: dummy(8)
    dummy = get_zeeman_table()
  end subroutine init_zeeman_cache

  ! Electron charge -e, plane wave exp(+ikz), A = (0,0,Bx*(y-y0)).
  ! A real uniform pairing phase fixes the gauge origin. Use the midpoint
  ! of the computational cross section, including masked cells. This does
  ! not solve the current distribution of an asymmetric superconductor.
  subroutine wire_kinetic_momentum(grid, kz, bx, momentum)
    type(spatial_grid), intent(in) :: grid
    real(dp), intent(in) :: kz, bx
    real(dp), intent(out) :: momentum(grid%npoints())
    real(dp) :: center
    integer :: j

    if (grid%nx < 1 .or. grid%ny < 1) error stop 'wire orbital coupling: invalid grid'
    if (allocated(grid%coords)) then
      if (size(grid%coords,1) < 2 .or. size(grid%coords,2) /= size(momentum)) &
        error stop 'wire orbital coupling: invalid coordinates'
      momentum = grid%coords(2,:)
    else if (allocated(grid%z)) then
      ! In wire mode grid%z holds the y axis, with x varying fastest.
      if (size(grid%z) /= grid%ny) error stop 'wire orbital coupling: invalid y axis'
      do j = 1, grid%ny
        momentum((j-1)*grid%nx+1:j*grid%nx) = grid%z(j)
      end do
    else
      if (.not. (grid%dy > 0.0_dp)) error stop 'wire orbital coupling: missing y coordinates'
      do j = 1, grid%ny
        momentum((j-1)*grid%nx+1:j*grid%nx) = (j-0.5_dp)*grid%dy
      end do
    end if
    if (.not. all(ieee_is_finite(momentum))) error stop 'wire orbital coupling: nonfinite y'
    center = 0.5_dp*(minval(momentum)+maxval(momentum))
    ! With hbar in eV s the charge cancels. Convert both lengths from Angstrom.
    momentum = kz + (bx*1.0e-20_dp/hbar)*(momentum-center)
    if (.not. all(ieee_is_finite(momentum))) error stop 'wire orbital coupling: nonfinite momentum'
  end subroutine wire_kinetic_momentum

  pure subroutine compute_gauge_shifts(x_grid, B_vec, ky, kz, Pi_y, Pi_z)
    ! Landau gauge A = (0, Bz*x, -By*x) for B = (Bx, By, Bz).
    ! Canonical momentum shifts in 1/AA:
    !   Pi_y(i) = ky + Bz * x(i) * 1e-20 / hbar
    !   Pi_z(i) = kz - By * x(i) * 1e-20 / hbar
    real(kind=dp), intent(in), contiguous :: x_grid(:)
    real(kind=dp), intent(in) :: B_vec(3), ky, kz
    real(kind=dp), intent(out), contiguous :: Pi_y(:), Pi_z(:)

    real(kind=dp), parameter :: inv_hbar_AA = 1.0e-20_dp / hbar  ! 1/(eV*s*T*AA) -> shift factor
    integer :: i

    do i = 1, size(x_grid)
      Pi_y(i) = ky + B_vec(3) * x_grid(i) * inv_hbar_AA
      Pi_z(i) = kz - B_vec(2) * x_grid(i) * inv_hbar_AA
    end do
  end subroutine compute_gauge_shifts

  subroutine compute_zeeman_vz(g_factor, mu_B_val, B_mag, Vz)
    ! Computes the 8-component Zeeman splitting vector by reading from the
    ! Zeeman table (single source of truth). Each band gets:
    !   Vz(b) = g_factor * g_multiplier(b) * mu_B * B_mag
    ! Note: no longer pure — reads from SAVE cache via get_zeeman_table().
    ! The cache is pre-warmed by init_zeeman_cache() before OpenMP fork.
    real(kind=dp), intent(in) :: g_factor, mu_B_val, B_mag
    real(kind=dp), intent(out) :: Vz(8)
    type(zeeman_entry) :: ztable(8)
    integer :: b
    real(kind=dp) :: E0

    E0 = g_factor * mu_B_val * B_mag
    ztable = get_zeeman_table()
    do b = 1, 8
      Vz(b) = ztable(b)%g_multiplier * E0
    end do
  end subroutine compute_zeeman_vz

end module magnetic_field
