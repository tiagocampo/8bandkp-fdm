module strain_pde

  ! ==============================================================================
  ! Navier-Cauchy elasticity PDE solver for wire plane-strain (Issue #06,
  ! ADR 0005).
  !
  ! Split out of strain_solver.f90 along the concern boundary identified
  ! in ADR 0005: this module owns ONLY the 2D displacement PDE (stiffness
  ! assembly + MKL PARDISO solve + strain-from-displacement recovery).
  ! The Bir-Pikus formulas, strain table, and QW biaxial strain remain in
  ! strain_solver.f90; the strain_result type lives in the leaf module
  ! strain_types.f90 (shared by both, avoiding a circular `use`).
  !
  ! Cross-concern SAVE coupling resolved: the original strain_solver.f90
  ! shared a single module-level `warned_invalid_mat` flag across the
  ! displacement-PDE concern and the Bir-Pikus concern. After the split
  ! each concern encapsulates its own warn-once flag. The worst-case
  ! behavioural change is that an invalid material_id in wire mode now
  ! emits at most two warning lines (one per concern) instead of one;
  ! the physics (skip invalid grid points) is unchanged.
  !
  ! Coordinate system and DOF convention (wire cross-section is the x-y grid):
  !   Physical wire cross-section is in the x-y plane (grid x is physical x,
  !   grid y is physical y with spacings dx, dy).
  !   Axial propagation axis is z.
  !   Degrees of freedom:
  !     comp=1 is u_x (DOF index ij)
  !     comp=2 is u_y (DOF index ngrid + ij)
  !   Prescribed axial strain:
  !     eps_zz_fixed(ij) = (a0_ref - a0(ij)) / a0(ij)
  !   6-component strain tensor recovery:
  !     eps_xx = du_x/dx
  !     eps_yy = du_y/dy
  !     eps_zz = eps_zz_fixed
  !     eps_xy = 0.5 * (du_x/dy + du_y/dx)
  !     eps_xz = 0.0
  !     eps_yz = 0.0
  ! ==============================================================================

  use definitions, only: dp, paramStruct, spatial_grid, grid_ngrid
  use linalg, only: pardiso_real
  use strain_types, only: strain_result
  use, intrinsic :: iso_c_binding, only: c_intptr_t

  implicit none

  ! Module-level flag to warn about invalid material_id only once
  ! (encapsulated in this concern; see module header).
  logical, save :: warned_invalid_mat_pde = .false.

  private

  public :: compute_strain_wire

contains

  ! ==================================================================
  ! Wire plane-strain PDE: solve Navier-Cauchy elasticity on the 2D
  ! cross-section for the in-plane displacement (u_x, u_y) under the
  ! prescribed axial lattice-mismatch source eps_zz_fixed, then recover
  ! the 6-component strain tensor.
  !
  ! Stiffness matrix assembled in COO (real, face-fraction-weighted
  ! averages at material interfaces), converted to CSR, solved with
  ! MKL PARDISO (real unsymmetric, mtype=11 — cross-derivative face
  ! weights make the matrix nonsymmetric at interfaces).
  ! ==================================================================
  subroutine compute_strain_wire(grid, params, material_id, a0_ref, strain_out, &
      eps_composition, periodic_x)

    type(spatial_grid), intent(in)  :: grid
    type(paramStruct), intent(in)   :: params(:)
    integer, intent(in)             :: material_id(:)
    real(kind=dp), intent(in)       :: a0_ref
    type(strain_result), intent(inout) :: strain_out
    real(kind=dp), intent(in), optional :: eps_composition(:)
    logical, intent(in), optional :: periodic_x

    integer :: nx, ny, ngrid, ndof
    integer :: ix, iy, ij, mid, comp, dof
    integer :: nnz_est, coo_idx
    real(kind=dp) :: dx, dy

    ! COO assembly arrays (real-valued for strain PDE)
    integer, allocatable  :: coo_rows(:), coo_cols(:)
    real(kind=dp), allocatable :: coo_vals(:)
    real(kind=dp), allocatable :: rhs(:), sol(:)

    ! PARDISO arrays
    integer(kind=c_intptr_t) :: pt(64)
    integer :: iparm(64)
    integer :: maxfct, mnum, mtype, phase, nrhs, msglvl, error
    integer, allocatable :: perm(:)

    ! CSR arrays for PARDISO
    integer, allocatable :: ia(:), ja(:)
    real(kind=dp), allocatable :: a_csr(:)

    ! Elastic constants and fixed axial strain at each grid point
    real(kind=dp), allocatable :: C11(:), C12(:), C44(:)
    real(kind=dp), allocatable :: eps_zz_fixed(:)

    ! Face fraction averages for box-integration weighting
    real(kind=dp), allocatable :: ff_x(:), ff_y(:)

    ! Working variables for stencil
    real(kind=dp) :: c11_c, c11_e, c11_w, c11_n, c11_s
    real(kind=dp) :: c12_c, c44_c, c44_e, c44_w, c44_n, c44_s
    real(kind=dp) :: c12p44_c, c12p44_n, c12p44_s
    real(kind=dp) :: rhs_x, rhs_y
    real(kind=dp) :: ffx_c, ffy_c
    real(kind=dp) :: c11_avg_e, c11_avg_w, c11_avg_n, c11_avg_s
    real(kind=dp) :: c44_avg_e, c44_avg_w, c44_avg_n, c44_avg_s
    real(kind=dp) :: c12p44_avg_en, c12p44_avg_wn, c12p44_avg_es, c12p44_avg_ws

    nx    = grid%nx
    ny    = grid%ny
    ngrid = grid%npoints()
    ndof  = 2 * ngrid   ! two DOFs per grid point: u_x, u_y
    dx    = grid%dx
    dy    = grid%dy

    ! Initialize all 6 arrays in strain_out to length ngrid
    if (allocated(strain_out%eps_xx)) then
      if (size(strain_out%eps_xx) /= ngrid) then
        deallocate(strain_out%eps_xx)
        allocate(strain_out%eps_xx(ngrid))
      end if
    else
      allocate(strain_out%eps_xx(ngrid))
    end if
    if (allocated(strain_out%eps_yy)) then
      if (size(strain_out%eps_yy) /= ngrid) then
        deallocate(strain_out%eps_yy)
        allocate(strain_out%eps_yy(ngrid))
      end if
    else
      allocate(strain_out%eps_yy(ngrid))
    end if
    if (allocated(strain_out%eps_zz)) then
      if (size(strain_out%eps_zz) /= ngrid) then
        deallocate(strain_out%eps_zz)
        allocate(strain_out%eps_zz(ngrid))
      end if
    else
      allocate(strain_out%eps_zz(ngrid))
    end if
    if (allocated(strain_out%eps_xy)) then
      if (size(strain_out%eps_xy) /= ngrid) then
        deallocate(strain_out%eps_xy)
        allocate(strain_out%eps_xy(ngrid))
      end if
    else
      allocate(strain_out%eps_xy(ngrid))
    end if
    if (allocated(strain_out%eps_xz)) then
      if (size(strain_out%eps_xz) /= ngrid) then
        deallocate(strain_out%eps_xz)
        allocate(strain_out%eps_xz(ngrid))
      end if
    else
      allocate(strain_out%eps_xz(ngrid))
    end if
    if (allocated(strain_out%eps_yz)) then
      if (size(strain_out%eps_yz) /= ngrid) then
        deallocate(strain_out%eps_yz)
        allocate(strain_out%eps_yz(ngrid))
      end if
    else
      allocate(strain_out%eps_yz(ngrid))
    end if

    strain_out%eps_xx = 0.0_dp
    strain_out%eps_yy = 0.0_dp
    strain_out%eps_zz = 0.0_dp
    strain_out%eps_xy = 0.0_dp
    strain_out%eps_xz = 0.0_dp
    strain_out%eps_yz = 0.0_dp

    if (present(eps_composition) .neqv. present(periodic_x)) &
      error stop 'compute_strain_wire: eps_composition and periodic_x must be supplied together'
    if (present(eps_composition)) then
      call compute_periodic_eigenstrain(grid, params, material_id, &
        eps_composition, periodic_x, strain_out)
      return
    end if

    ! Allocate elastic constant arrays
    allocate(C11(ngrid), C12(ngrid), C44(ngrid))
    allocate(eps_zz_fixed(ngrid))
    C11 = 0.0_dp; C12 = 0.0_dp; C44 = 0.0_dp
    eps_zz_fixed = 0.0_dp

    ! Fill elastic constants and axial strain at each grid point
    do ij = 1, ngrid
      mid = material_id(ij)
      if (mid < 1 .or. mid > size(params)) then
        if (.not. warned_invalid_mat_pde) then
          print *, 'WARNING: invalid material_id=', mid, &
            ' at grid point', ij, '(range: 1..', size(params), '). Skipping.'
          warned_invalid_mat_pde = .true.
        end if
        cycle
      end if

      C11(ij) = params(mid)%C11
      C12(ij) = params(mid)%C12
      C44(ij) = params(mid)%C44

      if (params(mid)%a0 > 0.0_dp) then
        eps_zz_fixed(ij) = (a0_ref - params(mid)%a0) / params(mid)%a0
      end if
    end do

    ! Set axial strain in output
    strain_out%eps_zz = eps_zz_fixed

    ! Allocate face fraction averages
    allocate(ff_x(ngrid), ff_y(ngrid))
    ff_x = 1.0_dp
    ff_y = 1.0_dp

    if (allocated(grid%face_fraction_x) .and. allocated(grid%face_fraction_y)) then
      do ij = 1, ngrid
        ff_x(ij) = 0.5_dp * (grid%face_fraction_x(ij, 1) + grid%face_fraction_x(ij, 2))
        ff_y(ij) = 0.5_dp * (grid%face_fraction_y(ij, 1) + grid%face_fraction_y(ij, 2))
      end do
    end if

    ! ==================================================================
    ! Estimate COO size and allocate
    ! ==================================================================
    ! Each active grid point contributes up to 13 entries (diagonal + 4
    ! neighbors x 2 components + cross-derivative coupling).
    ! For 2 DOFs per point, each interior point gives ~13 nonzeros per
    ! row.  Total upper bound: ndof * 13.
    nnz_est = ndof * 13
    allocate(coo_rows(nnz_est), coo_cols(nnz_est), coo_vals(nnz_est))
    coo_idx = 0

    allocate(rhs(ndof), sol(ndof))
    rhs = 0.0_dp
    sol = 0.0_dp

    ! ==================================================================
    ! Assemble stiffness matrix in COO format
    ! ==================================================================
    ! DOF ordering: comp=1 is u_x, comp=2 is u_y
    ! DOF index = (comp-1)*ngrid + ij

    do iy = 1, ny
      do ix = 1, nx
        ij = wire_flat_idx(nx, ix, iy)
        mid = material_id(ij)

        ! Skip inactive cells (cell_volume == 0)
        if (allocated(grid%cell_volume)) then
          if (grid%cell_volume(ij) < 0.5_dp) cycle
        end if

        c11_c = C11(ij)
        c12_c = C12(ij)
        c44_c = C44(ij)
        c12p44_c = c12_c + c44_c
        ffx_c = ff_x(ij)
        ffy_c = ff_y(ij)

        ! Neighbor elastic constants (use current cell if at boundary)
        if (ix > 1) then
          c11_w = C11(wire_flat_idx(nx, ix-1, iy))
          c44_w = C44(wire_flat_idx(nx, ix-1, iy))
        else
          c11_w = c11_c
          c44_w = c44_c
        end if
        if (ix < nx) then
          c11_e = C11(wire_flat_idx(nx, ix+1, iy))
          c44_e = C44(wire_flat_idx(nx, ix+1, iy))
        else
          c11_e = c11_c
          c44_e = c44_c
        end if
        if (iy > 1) then
          c11_s = C11(wire_flat_idx(nx, ix, iy-1))
          c44_s = C44(wire_flat_idx(nx, ix, iy-1))
          c12p44_s = C12(wire_flat_idx(nx, ix, iy-1)) + C44(wire_flat_idx(nx, ix, iy-1))
        else
          c11_s = c11_c
          c44_s = c44_c
          c12p44_s = c12p44_c
        end if
        if (iy < ny) then
          c11_n = C11(wire_flat_idx(nx, ix, iy+1))
          c44_n = C44(wire_flat_idx(nx, ix, iy+1))
          c12p44_n = C12(wire_flat_idx(nx, ix, iy+1)) + C44(wire_flat_idx(nx, ix, iy+1))
        else
          c11_n = c11_c
          c44_n = c44_c
          c12p44_n = c12p44_c
        end if

        ! Face-fraction-weighted averages for interface elastic constants
        ! East face average: (C_center + C_east)/2 * ff
        if (ix < nx) then
          c11_avg_e = 0.5_dp * (c11_c + c11_e) * ffx_c
          c44_avg_e = 0.5_dp * (c44_c + c44_e) * ffx_c
        else
          c11_avg_e = 0.0_dp  ! boundary: no flux
          c44_avg_e = 0.0_dp
        end if
        ! West face average
        if (ix > 1) then
          c11_avg_w = 0.5_dp * (c11_c + c11_w) * ffx_c
          c44_avg_w = 0.5_dp * (c44_c + c44_w) * ffx_c
        else
          c11_avg_w = 0.0_dp
          c44_avg_w = 0.0_dp
        end if
        ! North face average
        if (iy < ny) then
          c11_avg_n = 0.5_dp * (c11_c + c11_n) * ffy_c
          c44_avg_n = 0.5_dp * (c44_c + c44_n) * ffy_c
        else
          c11_avg_n = 0.0_dp
          c44_avg_n = 0.0_dp
        end if
        ! South face average
        if (iy > 1) then
          c11_avg_s = 0.5_dp * (c11_c + c11_s) * ffy_c
          c44_avg_s = 0.5_dp * (c44_c + c44_s) * ffy_c
        else
          c11_avg_s = 0.0_dp
          c44_avg_s = 0.0_dp
        end if

        ! Cross-derivative coupling (C12+C44) at corners
        if (ix < nx .and. iy < ny) then
          c12p44_avg_en = 0.5_dp * (c12p44_c + c12p44_n) * &
                          sqrt(ff_x(wire_flat_idx(nx, ix, iy+1)) * ffx_c)
        else
          c12p44_avg_en = 0.0_dp
        end if
        if (ix > 1 .and. iy < ny) then
          c12p44_avg_wn = 0.5_dp * (c12p44_c + c12p44_n) * &
                          sqrt(ff_x(wire_flat_idx(nx, ix-1, iy+1)) * ffx_c)
        else
          c12p44_avg_wn = 0.0_dp
        end if
        if (ix < nx .and. iy > 1) then
          c12p44_avg_es = 0.5_dp * (c12p44_c + c12p44_s) * &
                          sqrt(ff_x(wire_flat_idx(nx, ix, iy-1)) * ffx_c)
        else
          c12p44_avg_es = 0.0_dp
        end if
        if (ix > 1 .and. iy > 1) then
          c12p44_avg_ws = 0.5_dp * (c12p44_c + c12p44_s) * &
                          sqrt(ff_x(wire_flat_idx(nx, ix-1, iy-1)) * ffx_c)
        else
          c12p44_avg_ws = 0.0_dp
        end if

        ! ============================================================
        ! Row for u_x equation (comp=1):
        !   C11*d2(ux)/dx2 + C44*d2(ux)/dy2 + (C12+C44)*d2(uy)/dxdy
        !   = -d(C12 * eps_zz)/dx  (source from axial mismatch gradient)
        !
        ! Physical coordinate convention (cross-section in x-y plane, axial z):
        !   grid x-direction (ix) -> physical x (spacing dx)
        !   grid y-direction (iy) -> physical y (spacing dy)
        ! ============================================================

        ! --- u_x equation ---
        dof = ij  ! comp=1: DOF = ij

        ! Diagonal: -(c11_avg_e + c11_avg_w)/dx^2 - (c44_avg_n + c44_avg_s)/dy^2
        call add_coo_entry(coo_rows, coo_cols, coo_vals, nnz_est, coo_idx, &
          dof, dof, &
          -(c11_avg_e + c11_avg_w) / dx**2 - (c44_avg_n + c44_avg_s) / dy**2)

        ! East neighbor (ix+1): u_x coupling (C11 in x-direction)
        if (ix < nx) then
          call add_coo_entry(coo_rows, coo_cols, coo_vals, nnz_est, coo_idx, &
            dof, wire_flat_idx(nx, ix+1, iy), c11_avg_e / dx**2)
        end if

        ! West neighbor (ix-1): u_x coupling (C11 in x-direction)
        if (ix > 1) then
          call add_coo_entry(coo_rows, coo_cols, coo_vals, nnz_est, coo_idx, &
            dof, wire_flat_idx(nx, ix-1, iy), c11_avg_w / dx**2)
        end if

        ! North neighbor (iy+1): u_x coupling (C44 in y-direction)
        if (iy < ny) then
          call add_coo_entry(coo_rows, coo_cols, coo_vals, nnz_est, coo_idx, &
            dof, wire_flat_idx(nx, ix, iy+1), c44_avg_n / dy**2)
        end if

        ! South neighbor (iy-1): u_x coupling (C44 in y-direction)
        if (iy > 1) then
          call add_coo_entry(coo_rows, coo_cols, coo_vals, nnz_est, coo_idx, &
            dof, wire_flat_idx(nx, ix, iy-1), c44_avg_s / dy**2)
        end if

        ! Cross-derivative coupling: (C12+C44)/(4*dx*dy) * (uy_{i+1,j+1} - uy_{i+1,j-1}
        !                                                 - uy_{i-1,j+1} + uy_{i-1,j-1})
        ! Northeast (ix+1, iy+1): uy coupling (+c12p44/(4*dx*dy))
        if (ix < nx .and. iy < ny) then
          call add_coo_entry(coo_rows, coo_cols, coo_vals, nnz_est, coo_idx, &
            dof, ngrid + wire_flat_idx(nx, ix+1, iy+1), &
            c12p44_avg_en / (4.0_dp * dx * dy))
        end if
        ! Northwest (ix-1, iy+1): uy coupling (-c12p44/(4*dx*dy))
        if (ix > 1 .and. iy < ny) then
          call add_coo_entry(coo_rows, coo_cols, coo_vals, nnz_est, coo_idx, &
            dof, ngrid + wire_flat_idx(nx, ix-1, iy+1), &
            -c12p44_avg_wn / (4.0_dp * dx * dy))
        end if
        ! Southeast (ix+1, iy-1): uy coupling (-c12p44/(4*dx*dy))
        if (ix < nx .and. iy > 1) then
          call add_coo_entry(coo_rows, coo_cols, coo_vals, nnz_est, coo_idx, &
            dof, ngrid + wire_flat_idx(nx, ix+1, iy-1), &
            -c12p44_avg_es / (4.0_dp * dx * dy))
        end if
        ! Southwest (ix-1, iy-1): uy coupling (+c12p44/(4*dx*dy))
        if (ix > 1 .and. iy > 1) then
          call add_coo_entry(coo_rows, coo_cols, coo_vals, nnz_est, coo_idx, &
            dof, ngrid + wire_flat_idx(nx, ix-1, iy-1), &
            c12p44_avg_ws / (4.0_dp * dx * dy))
        end if

        ! RHS for u_x equation: source from gradient of C12*eps_zz
        ! -d(C12*eps_zz)/dx approximated by central differences
        rhs_x = 0.0_dp
        if (ix > 1 .and. ix < nx) then
          rhs_x = -(0.5_dp * (C12(wire_flat_idx(nx, ix+1, iy)) * eps_zz_fixed(wire_flat_idx(nx, ix+1, iy)) &
                    - C12(wire_flat_idx(nx, ix-1, iy)) * eps_zz_fixed(wire_flat_idx(nx, ix-1, iy))) / dx)
        else if (ix == 1 .and. nx > 1) then
          rhs_x = -(C12(wire_flat_idx(nx, ix+1, iy)) * eps_zz_fixed(wire_flat_idx(nx, ix+1, iy)) &
                    - C12(ij) * eps_zz_fixed(ij)) / dx
        else if (ix == nx .and. nx > 1) then
          rhs_x = -(C12(ij) * eps_zz_fixed(ij) &
                    - C12(wire_flat_idx(nx, ix-1, iy)) * eps_zz_fixed(wire_flat_idx(nx, ix-1, iy))) / dx
        end if
        rhs(dof) = rhs_x

        ! ============================================================
        ! Row for u_y equation (comp=2):
        !   C44*d2(uy)/dx2 + C11*d2(uy)/dy2 + (C12+C44)*d2(ux)/dxdy
        !   = -d(C12 * eps_zz)/dy  (source from axial mismatch gradient)
        ! ============================================================
        dof = ngrid + ij

        ! Diagonal: -(c44_avg_e + c44_avg_w)/dx^2 - (c11_avg_n + c11_avg_s)/dy^2
        call add_coo_entry(coo_rows, coo_cols, coo_vals, nnz_est, coo_idx, &
          dof, dof, &
          -(c44_avg_e + c44_avg_w) / dx**2 - (c11_avg_n + c11_avg_s) / dy**2)

        ! East neighbor (ix+1): u_y coupling (C44 in x-direction)
        if (ix < nx) then
          call add_coo_entry(coo_rows, coo_cols, coo_vals, nnz_est, coo_idx, &
            dof, ngrid + wire_flat_idx(nx, ix+1, iy), c44_avg_e / dx**2)
        end if

        ! West neighbor (ix-1): u_y coupling (C44 in x-direction)
        if (ix > 1) then
          call add_coo_entry(coo_rows, coo_cols, coo_vals, nnz_est, coo_idx, &
            dof, ngrid + wire_flat_idx(nx, ix-1, iy), c44_avg_w / dx**2)
        end if

        ! North neighbor (iy+1): u_y coupling (C11 in y-direction)
        if (iy < ny) then
          call add_coo_entry(coo_rows, coo_cols, coo_vals, nnz_est, coo_idx, &
            dof, ngrid + wire_flat_idx(nx, ix, iy+1), c11_avg_n / dy**2)
        end if

        ! South neighbor (iy-1): u_y coupling (C11 in y-direction)
        if (iy > 1) then
          call add_coo_entry(coo_rows, coo_cols, coo_vals, nnz_est, coo_idx, &
            dof, ngrid + wire_flat_idx(nx, ix, iy-1), c11_avg_s / dy**2)
        end if

        ! Cross-derivative coupling: same corners but coupling to u_x
        ! Northeast (ix+1, iy+1)
        if (ix < nx .and. iy < ny) then
          call add_coo_entry(coo_rows, coo_cols, coo_vals, nnz_est, coo_idx, &
            dof, wire_flat_idx(nx, ix+1, iy+1), &
            c12p44_avg_en / (4.0_dp * dx * dy))
        end if
        ! Northwest (ix-1, iy+1)
        if (ix > 1 .and. iy < ny) then
          call add_coo_entry(coo_rows, coo_cols, coo_vals, nnz_est, coo_idx, &
            dof, wire_flat_idx(nx, ix-1, iy+1), &
            -c12p44_avg_wn / (4.0_dp * dx * dy))
        end if
        ! Southeast (ix+1, iy-1)
        if (ix < nx .and. iy > 1) then
          call add_coo_entry(coo_rows, coo_cols, coo_vals, nnz_est, coo_idx, &
            dof, wire_flat_idx(nx, ix+1, iy-1), &
            -c12p44_avg_es / (4.0_dp * dx * dy))
        end if
        ! Southwest (ix-1, iy-1)
        if (ix > 1 .and. iy > 1) then
          call add_coo_entry(coo_rows, coo_cols, coo_vals, nnz_est, coo_idx, &
            dof, wire_flat_idx(nx, ix-1, iy-1), &
            c12p44_avg_ws / (4.0_dp * dx * dy))
        end if

        ! RHS for u_y equation: -d(C12*eps_zz)/dy
        rhs_y = 0.0_dp
        if (iy > 1 .and. iy < ny) then
          rhs_y = -(0.5_dp * (C12(wire_flat_idx(nx, ix, iy+1)) * eps_zz_fixed(wire_flat_idx(nx, ix, iy+1)) &
                    - C12(wire_flat_idx(nx, ix, iy-1)) * eps_zz_fixed(wire_flat_idx(nx, ix, iy-1))) / dy)
        else if (iy == 1 .and. ny > 1) then
          rhs_y = -(C12(wire_flat_idx(nx, ix, iy+1)) * eps_zz_fixed(wire_flat_idx(nx, ix, iy+1)) &
                    - C12(ij) * eps_zz_fixed(ij)) / dy
        else if (iy == ny .and. ny > 1) then
          rhs_y = -(C12(ij) * eps_zz_fixed(ij) &
                    - C12(wire_flat_idx(nx, ix, iy-1)) * eps_zz_fixed(wire_flat_idx(nx, ix, iy-1))) / dy
        end if
        rhs(dof) = rhs_y

      end do
    end do

    ! ==================================================================
    ! Convert COO to CSR for PARDISO
    ! ==================================================================
    call coo_to_csr_real(ndof, ndof, coo_idx, coo_rows, coo_cols, coo_vals, &
      ia, ja, a_csr)

    deallocate(coo_rows, coo_cols, coo_vals)
    deallocate(C11, C12, C44, eps_zz_fixed)
    deallocate(ff_x, ff_y)

    ! ==================================================================
    ! Solve with MKL PARDISO
    ! ==================================================================
    ! Initialize PARDISO
    pt = 0
    iparm = 0
    maxfct = 1
    mnum = 1
    nrhs = 1
    error = 0

    ! Matrix type: real unsymmetric
    ! The stiffness matrix has cross-derivative coupling terms (C12+C44)
    ! whose face-fraction-weighted averages differ between (i,j) and (j,i)
    ! entries at material interfaces, making the matrix nonsymmetric.
    ! Use mtype=11 (real unsymmetric).
    mtype = 11
    msglvl = 0  ! no output

    ! Set default iparm values
    iparm(1)  = 1     ! no solver default
    iparm(2)  = 2     ! fill-in reordering from METIS
    iparm(8)  = 10    ! max number of iterative refinement steps
    iparm(10) = 13    ! perturb the pivot elements with 1E-13
    iparm(11) = 1     ! use nonsymmetric permutation and scaling MPS
    iparm(13) = 1     ! maximum weighted matching algorithm
    iparm(21) = 1     ! 1x1 and 2x2 Bunch-Kaufman pivoting
    iparm(24) = 2     ! parallel factorization control
    iparm(25) = 0     ! no parallel reordering

    allocate(perm(ndof))

    ! Phase 13: Analysis + Factorization + Solve
    phase = 13
    call pardiso_real(pt, maxfct, mnum, mtype, phase, ndof, a_csr, ia, ja, &
      perm, nrhs, iparm, msglvl, rhs, sol, error)

    if (error /= 0) then
      print *, 'ERROR: Strain PDE solve failed (PARDISO error=', error, '). Aborting.'
      ! Release PARDISO internal memory before cleanup
      phase = -1
      call pardiso_real(pt, maxfct, mnum, mtype, phase, ndof, a_csr, ia, ja, &
        perm, nrhs, iparm, msglvl, rhs, sol, error)
      deallocate(ia, ja, a_csr, rhs, sol, perm)
      error stop 'compute_strain_wire: PARDISO solve failed'
    end if

    ! Phase -1: Release memory
    phase = -1
    call pardiso_real(pt, maxfct, mnum, mtype, phase, ndof, a_csr, ia, ja, &
      perm, nrhs, iparm, msglvl, rhs, sol, error)

    deallocate(ia, ja, a_csr, rhs, perm)

    ! ==================================================================
    ! Compute strain from displacement solution
    ! ==================================================================
    ! eps_xx = du_x/dx,  eps_yy = du_y/dy,
    ! eps_zz = eps_zz_fixed (already set),
    ! eps_xy = 0.5*(du_x/dy + du_y/dx),
    ! eps_xz = 0.0, eps_yz = 0.0.
    ! Using first-order forward/backward FD (central where possible).
    do iy = 1, ny
      do ix = 1, nx
        ij = wire_flat_idx(nx, ix, iy)

        ! Skip inactive cells
        if (allocated(grid%cell_volume)) then
          if (grid%cell_volume(ij) < 0.5_dp) cycle
        end if

        ! eps_xx = du_x/dx (from sol(1..ngrid))
        if (ix > 1 .and. ix < nx) then
          strain_out%eps_xx(ij) = &
            (sol(wire_flat_idx(nx, ix+1, iy)) - sol(wire_flat_idx(nx, ix-1, iy))) / (2.0_dp * dx)
        else if (ix == 1 .and. nx > 1) then
          strain_out%eps_xx(ij) = &
            (sol(wire_flat_idx(nx, ix+1, iy)) - sol(ij)) / dx
        else if (ix == nx .and. nx > 1) then
          strain_out%eps_xx(ij) = &
            (sol(ij) - sol(wire_flat_idx(nx, ix-1, iy))) / dx
        end if

        ! eps_yy = du_y/dy (from sol(ngrid+1..2*ngrid))
        if (iy > 1 .and. iy < ny) then
          strain_out%eps_yy(ij) = &
            (sol(ngrid + wire_flat_idx(nx, ix, iy+1)) - sol(ngrid + wire_flat_idx(nx, ix, iy-1))) / (2.0_dp * dy)
        else if (iy == 1 .and. ny > 1) then
          strain_out%eps_yy(ij) = &
            (sol(ngrid + wire_flat_idx(nx, ix, iy+1)) - sol(ngrid + ij)) / dy
        else if (iy == ny .and. ny > 1) then
          strain_out%eps_yy(ij) = &
            (sol(ngrid + ij) - sol(ngrid + wire_flat_idx(nx, ix, iy-1))) / dy
        end if

        ! eps_xy = 0.5*(du_x/dy + du_y/dx)
        strain_out%eps_xy(ij) = 0.0_dp

        ! du_x/dy contribution
        if (iy > 1 .and. iy < ny) then
          strain_out%eps_xy(ij) = strain_out%eps_xy(ij) + &
            (sol(wire_flat_idx(nx, ix, iy+1)) - sol(wire_flat_idx(nx, ix, iy-1))) / (2.0_dp * dy)
        else if (iy == 1 .and. ny > 1) then
          strain_out%eps_xy(ij) = strain_out%eps_xy(ij) + &
            (sol(wire_flat_idx(nx, ix, iy+1)) - sol(ij)) / dy
        else if (iy == ny .and. ny > 1) then
          strain_out%eps_xy(ij) = strain_out%eps_xy(ij) + &
            (sol(ij) - sol(wire_flat_idx(nx, ix, iy-1))) / dy
        end if

        ! du_y/dx contribution
        if (ix > 1 .and. ix < nx) then
          strain_out%eps_xy(ij) = strain_out%eps_xy(ij) + &
            (sol(ngrid + wire_flat_idx(nx, ix+1, iy)) - sol(ngrid + wire_flat_idx(nx, ix-1, iy))) / (2.0_dp * dx)
        else if (ix == 1 .and. nx > 1) then
          strain_out%eps_xy(ij) = strain_out%eps_xy(ij) + &
            (sol(ngrid + wire_flat_idx(nx, ix+1, iy)) - sol(ngrid + ij)) / dx
        else if (ix == nx .and. nx > 1) then
          strain_out%eps_xy(ij) = strain_out%eps_xy(ij) + &
            (sol(ngrid + ij) - sol(ngrid + wire_flat_idx(nx, ix-1, iy))) / dx
        end if

        strain_out%eps_xy(ij) = 0.5_dp * strain_out%eps_xy(ij)

        ! eps_xz and eps_yz are zero for plane strain
        strain_out%eps_xz(ij) = 0.0_dp
        strain_out%eps_yz(ij) = 0.0_dp

      end do
    end do

    deallocate(sol)

  end subroutine compute_strain_wire

  subroutine compute_periodic_eigenstrain(grid, params, material_id, composition, &
      periodic_x, strain_out)
    type(spatial_grid), intent(in) :: grid
    type(paramStruct), intent(in) :: params(:)
    integer, intent(in) :: material_id(:)
    real(kind=dp), intent(in) :: composition(:)
    logical, intent(in) :: periodic_x
    type(strain_result), intent(inout) :: strain_out

    integer :: nx, ny, ngrid, ndof, nelements, nnz_est, coo_idx
    integer :: ix, iy, ix2, ij, node(4), a, b, qa, qb, comp_a, comp_b, row, col
    integer :: pin_ij, pin_x, pin_y, mid, error
    integer, allocatable :: coo_rows(:), coo_cols(:), ia(:), ja(:), perm(:)
    real(kind=dp), allocatable :: coo_vals(:), a_csr(:), rhs(:), sol(:)
    real(kind=dp) :: xi, eta, weight, det_j, mean_c, scale_c, tol
    real(kind=dp) :: shape(4), dndx(4), dndy(4), c_q, c11_q, c12_q, c44_q
    real(kind=dp) :: ba(3), bb(3), db(3), sigma0(3), value
    integer(kind=c_intptr_t) :: pt(64)
    integer :: iparm(64), maxfct, mnum, mtype, phase, nrhs, msglvl

    nx = grid%nx
    ny = grid%ny
    ngrid = grid%npoints()
    ndof = 2 * ngrid

    if (.not. periodic_x) error stop 'compute_strain_wire: periodic_x must be true'
    if (size(composition) /= ngrid) &
      error stop 'compute_strain_wire: eps_composition size must equal grid%npoints()'
    if (size(material_id) /= ngrid) &
      error stop 'compute_strain_wire: material_id size must equal grid%npoints()'
    if (nx < 3 .or. ny < 2 .or. ngrid /= nx * ny) &
      error stop 'compute_strain_wire: periodic strip requires nx >= 3 and a rectangular 2-D grid'
    if (allocated(grid%cell_volume)) then
      if (size(grid%cell_volume) /= ngrid .or. &
          any(abs(grid%cell_volume - 1.0_dp) > 100.0_dp * epsilon(1.0_dp))) &
        error stop 'compute_strain_wire: periodic strip requires fully active cells without cut cells'
    end if

    mean_c = sum(composition) / real(ngrid, dp)
    scale_c = max(1.0_dp, maxval(abs(composition)))
    tol = 100.0_dp * epsilon(1.0_dp) * scale_c
    if (abs(mean_c) > tol) &
      error stop 'compute_strain_wire: eps_composition must have zero cell-weighted mean'

    nelements = nx * (ny - 1)
    nnz_est = 256 * nelements + 2
    allocate(coo_rows(nnz_est), coo_cols(nnz_est), coo_vals(nnz_est))
    allocate(rhs(ndof), sol(ndof))
    rhs = 0.0_dp
    sol = 0.0_dp
    coo_idx = 0

    pin_ij = wire_flat_idx(nx, (nx + 1) / 2, (ny + 1) / 2)
    pin_x = pin_ij
    pin_y = ngrid + pin_ij
    det_j = grid%dx * grid%dy / 4.0_dp

    do iy = 1, ny - 1
      do ix = 1, nx
        ix2 = modulo(ix, nx) + 1
        node = [wire_flat_idx(nx, ix, iy), wire_flat_idx(nx, ix2, iy), &
                wire_flat_idx(nx, ix2, iy + 1), wire_flat_idx(nx, ix, iy + 1)]

        do qa = 1, 2
          xi = merge(-1.0_dp, 1.0_dp, qa == 1) / sqrt(3.0_dp)
          do qb = 1, 2
            eta = merge(-1.0_dp, 1.0_dp, qb == 1) / sqrt(3.0_dp)
            weight = det_j
            shape = 0.25_dp * [ (1.0_dp-xi)*(1.0_dp-eta), &
              (1.0_dp+xi)*(1.0_dp-eta), (1.0_dp+xi)*(1.0_dp+eta), &
              (1.0_dp-xi)*(1.0_dp+eta) ]
            dndx = 0.5_dp / grid%dx * [-(1.0_dp-eta), (1.0_dp-eta), &
              (1.0_dp+eta), -(1.0_dp+eta)]
            dndy = 0.5_dp / grid%dy * [-(1.0_dp-xi), -(1.0_dp+xi), &
              (1.0_dp+xi), (1.0_dp-xi)]

            c_q = 0.0_dp
            c11_q = 0.0_dp
            c12_q = 0.0_dp
            c44_q = 0.0_dp
            do a = 1, 4
              mid = material_id(node(a))
              if (mid < 1 .or. mid > size(params)) &
                error stop 'compute_strain_wire: invalid material_id in periodic strip'
              c_q = c_q + shape(a) * composition(node(a))
              c11_q = c11_q + shape(a) * params(mid)%C11
              c12_q = c12_q + shape(a) * params(mid)%C12
              c44_q = c44_q + shape(a) * params(mid)%C44
            end do
            sigma0 = [(c11_q + c12_q) * c_q, (c11_q + c12_q) * c_q, 0.0_dp]

            do a = 1, 4
              do comp_a = 1, 2
                row = (comp_a - 1) * ngrid + node(a)
                if (row == pin_x .or. row == pin_y) cycle
                if (comp_a == 1) then
                  ba = [dndx(a), 0.0_dp, dndy(a)]
                else
                  ba = [0.0_dp, dndy(a), dndx(a)]
                end if
                rhs(row) = rhs(row) - weight * dot_product(ba, sigma0)

                do b = 1, 4
                  do comp_b = 1, 2
                    col = (comp_b - 1) * ngrid + node(b)
                    if (comp_b == 1) then
                      bb = [dndx(b), 0.0_dp, dndy(b)]
                    else
                      bb = [0.0_dp, dndy(b), dndx(b)]
                    end if
                    db = [c11_q * bb(1) + c12_q * bb(2), &
                          c12_q * bb(1) + c11_q * bb(2), c44_q * bb(3)]
                    value = weight * dot_product(ba, db)
                    call add_coo_entry(coo_rows, coo_cols, coo_vals, nnz_est, &
                      coo_idx, row, col, value)
                  end do
                end do
              end do
            end do
          end do
        end do
      end do
    end do

    call add_coo_entry(coo_rows, coo_cols, coo_vals, nnz_est, coo_idx, pin_x, pin_x, 1.0_dp)
    call add_coo_entry(coo_rows, coo_cols, coo_vals, nnz_est, coo_idx, pin_y, pin_y, 1.0_dp)
    call coo_to_csr_real(ndof, ndof, coo_idx, coo_rows, coo_cols, coo_vals, ia, ja, a_csr)
    deallocate(coo_rows, coo_cols, coo_vals)

    pt = 0
    iparm = 0
    maxfct = 1
    mnum = 1
    mtype = 11
    nrhs = 1
    msglvl = 0
    iparm(1) = 1
    iparm(2) = 2
    iparm(8) = 10
    iparm(10) = 13
    iparm(11) = 1
    iparm(13) = 1
    iparm(21) = 1
    iparm(24) = 2
    iparm(25) = 0
    allocate(perm(ndof))
    phase = 13
    call pardiso_real(pt, maxfct, mnum, mtype, phase, ndof, a_csr, ia, ja, &
      perm, nrhs, iparm, msglvl, rhs, sol, error)
    if (error /= 0) then
      phase = -1
      call pardiso_real(pt, maxfct, mnum, mtype, phase, ndof, a_csr, ia, ja, &
        perm, nrhs, iparm, msglvl, rhs, sol, error)
      error stop 'compute_strain_wire: periodic eigenstrain solve failed'
    end if
    phase = -1
    call pardiso_real(pt, maxfct, mnum, mtype, phase, ndof, a_csr, ia, ja, &
      perm, nrhs, iparm, msglvl, rhs, sol, error)
    deallocate(ia, ja, a_csr, rhs, perm)

    strain_out%eps_zz = -composition
    do iy = 1, ny
      do ix = 1, nx
        ij = wire_flat_idx(nx, ix, iy)
        strain_out%eps_xx(ij) = &
          (sol(wire_flat_idx(nx, modulo(ix, nx) + 1, iy)) - &
           sol(wire_flat_idx(nx, modulo(ix - 2, nx) + 1, iy))) / (2.0_dp * grid%dx)
        if (iy == 1) then
          strain_out%eps_yy(ij) = &
            (sol(ngrid + wire_flat_idx(nx, ix, 2)) - sol(ngrid + ij)) / grid%dy
        else if (iy == ny) then
          strain_out%eps_yy(ij) = &
            (sol(ngrid + ij) - sol(ngrid + wire_flat_idx(nx, ix, ny - 1))) / grid%dy
        else
          strain_out%eps_yy(ij) = &
            (sol(ngrid + wire_flat_idx(nx, ix, iy + 1)) - &
             sol(ngrid + wire_flat_idx(nx, ix, iy - 1))) / (2.0_dp * grid%dy)
        end if

        if (iy == 1) then
          value = (sol(wire_flat_idx(nx, ix, 2)) - sol(ij)) / grid%dy
        else if (iy == ny) then
          value = (sol(ij) - sol(wire_flat_idx(nx, ix, ny - 1))) / grid%dy
        else
          value = (sol(wire_flat_idx(nx, ix, iy + 1)) - &
                   sol(wire_flat_idx(nx, ix, iy - 1))) / (2.0_dp * grid%dy)
        end if
        strain_out%eps_xy(ij) = 0.5_dp * (value + &
          (sol(ngrid + wire_flat_idx(nx, modulo(ix, nx) + 1, iy)) - &
           sol(ngrid + wire_flat_idx(nx, modulo(ix - 2, nx) + 1, iy))) / &
          (2.0_dp * grid%dx))
      end do
    end do
    deallocate(sol)
  end subroutine compute_periodic_eigenstrain

  ! ==================================================================
  ! Private helpers (moved verbatim from strain_solver.f90)
  ! ==================================================================

  ! Local flat_idx to avoid circular dependency on geometry module.
  elemental pure function wire_flat_idx(nx, ix, iy) result(ij)
    integer, intent(in) :: nx, ix, iy
    integer :: ij
    ij = (iy - 1) * nx + ix
  end function wire_flat_idx

  ! ------------------------------------------------------------------
  ! Add a COO entry (no duplicate search -- stencil produces no dupes).
  ! Duplicates are handled during COO-to-CSR merge sort.
  ! ------------------------------------------------------------------
  subroutine add_coo_entry(rows, cols, vals, capacity, idx, row, col, val)
    integer, intent(inout) :: rows(:), cols(:)
    real(kind=dp), intent(inout) :: vals(:)
    integer, intent(in) :: capacity
    integer, intent(inout) :: idx
    integer, intent(in) :: row, col
    real(kind=dp), intent(in) :: val

    if (abs(val) < 1.0e-30_dp) return

    idx = idx + 1
    if (idx > capacity) then
      print *, 'ERROR: COO capacity exceeded in strain solver'
      error stop 'add_coo_entry: COO capacity exceeded'
    end if
    rows(idx) = row
    cols(idx) = col
    vals(idx) = val

  end subroutine add_coo_entry

  ! ------------------------------------------------------------------
  ! Convert COO to CSR format (real-valued, 1-based indexing).
  ! Sorts by (row, col), merges duplicates, produces ia/ja/a_csr
  ! compatible with PARDISO (ia has n+1 entries, 1-based).
  ! ------------------------------------------------------------------
  subroutine coo_to_csr_real(nrows, ncols, nnz_in, rows, cols, vals, &
      ia, ja, a_csr)

    integer, intent(in) :: nrows, ncols, nnz_in
    integer, intent(in) :: rows(nnz_in), cols(nnz_in)
    real(kind=dp), intent(in) :: vals(nnz_in)
    integer, allocatable, intent(out) :: ia(:), ja(:)
    real(kind=dp), allocatable, intent(out) :: a_csr(:)

    integer, allocatable :: idx(:), r_sorted(:), c_sorted(:)
    real(kind=dp), allocatable :: v_sorted(:)
    integer :: i, nnz_final, row

    if (nnz_in == 0) then
      allocate(ia(nrows + 1), ja(0), a_csr(0))
      ia = 1
      return
    end if

    ! Sort COO entries by (row, col)
    allocate(idx(nnz_in))
    do i = 1, nnz_in
      idx(i) = i
    end do
    call merge_sort_coo_real(nnz_in, idx, rows, cols)

    ! Apply permutation and merge duplicates
    allocate(v_sorted(nnz_in), r_sorted(nnz_in), c_sorted(nnz_in))

    v_sorted(1) = vals(idx(1))
    r_sorted(1) = rows(idx(1))
    c_sorted(1) = cols(idx(1))
    nnz_final = 1

    do i = 2, nnz_in
      if (r_sorted(nnz_final) == rows(idx(i)) .and. &
          c_sorted(nnz_final) == cols(idx(i))) then
        v_sorted(nnz_final) = v_sorted(nnz_final) + vals(idx(i))
      else
        nnz_final = nnz_final + 1
        r_sorted(nnz_final) = rows(idx(i))
        c_sorted(nnz_final) = cols(idx(i))
        v_sorted(nnz_final) = vals(idx(i))
      end if
    end do

    ! Build CSR arrays
    allocate(a_csr(nnz_final), ja(nnz_final), ia(nrows + 1))
    a_csr(1:nnz_final) = v_sorted(1:nnz_final)
    ja(1:nnz_final) = c_sorted(1:nnz_final)

    ! Build rowptr
    ia = nnz_final + 1  ! sentinel
    do i = 1, nnz_final
      row = r_sorted(i)
      if (ia(row) > i) ia(row) = i
    end do
    ia(nrows + 1) = nnz_final + 1

    ! Fill empty rows
    do row = nrows, 1, -1
      if (ia(row) == nnz_final + 1) then
        ia(row) = ia(row + 1)
      end if
    end do

    deallocate(idx, v_sorted, r_sorted, c_sorted)

  end subroutine coo_to_csr_real

  ! ------------------------------------------------------------------
  ! Bottom-up merge sort for real COO by (row, col)
  ! ------------------------------------------------------------------
  subroutine merge_sort_coo_real(nnz, idx, rows, cols)
    integer, intent(in) :: nnz
    integer, intent(inout) :: idx(nnz)
    integer, intent(in) :: rows(nnz), cols(nnz)

    integer, allocatable :: work(:)
    integer :: width, start, mid, finish, i, j, k

    if (nnz <= 1) return

    allocate(work(nnz))

    width = 1
    do while (width < nnz)
      start = 1
      do while (start <= nnz)
        mid = min(start + width - 1, nnz)
        finish = min(start + 2*width - 1, nnz)

        if (mid < finish) then
          i = start
          j = mid + 1
          k = start
          do while (i <= mid .and. j <= finish)
            if (rows(idx(i)) < rows(idx(j))) then
              work(k) = idx(i); i = i + 1
            else if (rows(idx(i)) > rows(idx(j))) then
              work(k) = idx(j); j = j + 1
            else
              if (cols(idx(i)) <= cols(idx(j))) then
                work(k) = idx(i); i = i + 1
              else
                work(k) = idx(j); j = j + 1
              end if
            end if
            k = k + 1
          end do

          do while (i <= mid)
            work(k) = idx(i); i = i + 1; k = k + 1
          end do
          do while (j <= finish)
            work(k) = idx(j); j = j + 1; k = k + 1
          end do

          idx(start:finish) = work(start:finish)
        end if

        start = start + 2*width
      end do
      width = width * 2
    end do

    deallocate(work)
  end subroutine merge_sort_coo_real

end module strain_pde
