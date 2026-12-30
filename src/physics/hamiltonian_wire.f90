module hamiltonian_wire

  use definitions, only: IU, RQS2, SQR3, UM, ZERO, bir_pikus_blocks, &
    dp, grid_ngrid, mu_B, paramStruct, simulation_config, spatial_grid
  use sparse_matrices
  use utils
  use hamiltonian_blocks, only: kp_entry, get_kp_block_table, &
    KP_Q, KP_T, KP_S, KP_SC, KP_R, KP_RC, &
    KP_PP, KP_PM, KP_PZ, KP_A, KP_DIFF, KP_HALF_SUM, &
    kp_term_descriptor, resolve_kp_term, &
    KP_KIND_IDENTITY, KP_KIND_DIFF, KP_KIND_HALF_SUM
  use strain_solver, only: bir_pikus_blocks_free, compute_bp_scalar, &
    & strain_entry, build_strain_table, get_strain_table, &
    & lookup_bp_field
  use magnetic_field, only: compute_zeeman_block_8band, wire_kinetic_momentum
  use confinement_init, only: confinementInitialization_2d
  use kramers_convention, only: wire_spin_phase
  use finitedifferences

  implicit none

  private

  ! ------------------------------------------------------------------
  ! Cache for the COO sparsity structure of the wire Hamiltonian.
  !
  ! Stores the mapping from unsorted COO indices to sorted+merged CSR
  ! positions so that subsequent k-points can skip the O(NNZ log NNZ)
  ! sort and just update values in O(NNZ) time.
  !
  ! coo_to_csr(i) gives the CSR position (1..nnz_final) that COO entry i
  ! maps to after sort and duplicate merging.  For duplicate COO entries
  ! that merge into the same CSR position, all their indices map to the
  ! same CSR position.
  !
  ! The nnz of each kp-term block is kz-independent, so this mapping is
  ! fixed across all k-points in a kz sweep.
  ! ------------------------------------------------------------------
  type :: wire_coo_cache
    integer, allocatable          :: coo_to_csr(:)   ! (coo_nnz_in) mapping
    integer                       :: coo_nnz_in = 0  ! input COO count
    logical                       :: initialized = .false.
  contains
    final :: wire_coo_cache_finalize
  end type wire_coo_cache

  ! Pointer wrapper used for tag-indexed CSR block selection.  A raw array of
  ! derived-type pointers is not a Fortran construct, while intrinsic
  ! assignment of csr_matrix would deep-copy its allocatable components.
  type :: csr_matrix_ref
    type(csr_matrix), pointer :: p => null()
  end type csr_matrix_ref

  ! ------------------------------------------------------------------
  ! Workspace for wire Hamiltonian kz-sweep: pre-allocated CSR blocks
  ! and COO buffers.  Structure is fixed from the first kz-point; only
  ! values are updated for subsequent points.
  ! ------------------------------------------------------------------
  type :: wire_workspace
    ! Pre-allocated kp-term CSR blocks (structure from first call, values updated per kz)
    type(csr_matrix) :: blk_Q, blk_T, blk_S, blk_SC
    type(csr_matrix) :: blk_R, blk_RC, blk_PZ, blk_PP, blk_PM, blk_A
    type(csr_matrix) :: blk_diff, blk_temp

    ! Pre-allocated COO buffers
    integer, allocatable          :: coo_rows(:), coo_cols(:)
    complex(kind=dp), allocatable :: coo_vals(:)
    integer                       :: coo_capacity = 0

    ! Diagonal position indices within operator-sparsity CSRs
    ! diag_pos(k) = CSR index of the k-th diagonal entry (row k, col k)
    integer, allocatable          :: diag_pos(:)     ! for blk_Q and blk_T (same sparsity)
    integer, allocatable          :: diag_pos_A(:)   ! for blk_A (different sparsity from Q)

    ! Scatter maps: map each kpterm's nonzero index to the union-structure block position
    integer, allocatable :: scatter_S_14(:)   ! kp14 -> blk_S
    integer, allocatable :: scatter_S_15(:)   ! kp15 -> blk_S
    integer, allocatable :: scatter_PP_12(:)  ! kp12 -> blk_PP
    integer, allocatable :: scatter_PP_13(:)  ! kp13 -> blk_PP
    integer, allocatable :: scatter_R_16(:)   ! kp16 -> blk_R
    integer, allocatable :: scatter_R_11(:)   ! kp11 -> blk_R

    ! COO-to-CSR sort cache (absorbed from wire_coo_cache)
    integer, allocatable          :: coo_to_csr(:)
    integer                       :: coo_nnz_in = 0
    logical                       :: coo_cache_valid = .false.

    logical :: initialized = .false.
  contains
    final :: wire_workspace_finalize
  end type wire_workspace

  public :: wire_coo_cache, wire_coo_cache_free
  public :: wire_workspace, wire_workspace_free
  public :: build_velocity_matrices
  public :: ZB8bandGeneralized
  public :: insert_csr_block_scaled
  public :: insert_main_blocks
  public :: insert_profile_diagonal
  public :: insert_strain_coo
  public :: insert_zeeman_coo
  public :: finalize_coo_to_csr
  public :: build_kp_derived_csr_blocks
  public :: update_kp_derived_csr_values

  interface build_velocity_matrices
    module procedure build_velocity_matrices_2d
    module procedure build_velocity_matrices_1d
  end interface build_velocity_matrices

  contains

    logical function ws_initialized(ws)
      type(wire_workspace), intent(in), optional :: ws
      ws_initialized = .false.
      if (present(ws)) ws_initialized = ws%initialized
    end function ws_initialized

    ! ==================================================================
    ! Build a scatter map from a source CSR to a destination (union) CSR.
    !
    ! For each nonzero in src, binary-search for the same (row, col) in dst
    ! and record the dst index.  Used to map individual kpterm positions to
    ! the corresponding positions in the union-structure workspace blocks.
    ! ==================================================================
    subroutine build_scatter_map(src, dst, scatter_map)
      type(csr_matrix), intent(in) :: src, dst
      integer, allocatable, intent(out) :: scatter_map(:)

      integer :: row, k_src, lo, hi, mid, col_src

      allocate(scatter_map(src%nnz))
      do row = 1, src%nrows
        do k_src = src%rowptr(row), src%rowptr(row + 1) - 1
          col_src = src%colind(k_src)
          lo = dst%rowptr(row)
          hi = dst%rowptr(row + 1) - 1
          do while (lo <= hi)
            mid = (lo + hi) / 2
            if (dst%colind(mid) == col_src) then
              scatter_map(k_src) = mid
              exit
            else if (dst%colind(mid) < col_src) then
              lo = mid + 1
            else
              hi = mid - 1
            end if
          end do
          if (lo > hi) then
            print *, 'ERROR: build_scatter_map: entry not found for row', row, 'col', col_src
            error stop 'build_scatter_map: k.p block column not found in source row (CSR mismatch)'
          end if
        end do
      end do
    end subroutine build_scatter_map

    subroutine ZB8bandGeneralized(HT_csr, kz, profile_2d, kpterms_2d, cfg, coo_cache, ws, g, orbital_bx)

      type(csr_matrix), intent(inout)         :: HT_csr
      real(kind=dp), intent(in)               :: kz
      real(kind=dp), intent(in), contiguous   :: profile_2d(:,:)
      type(csr_matrix), intent(in), contiguous:: kpterms_2d(:)
      type(simulation_config), intent(in)     :: cfg
      type(wire_coo_cache), intent(inout), optional :: coo_cache  ! SC loop only
      type(wire_workspace), intent(inout), optional :: ws
      character(len=2), intent(in), optional  :: g

      real(dp), intent(in), optional :: orbital_bx

      integer :: N, Ntot
      real(dp), allocatable :: momentum(:)
      real(kind=dp) :: kz2
      integer :: gmode_dir  ! 0=none, 1=x, 2=y, 3=z
      logical :: do_init  ! thread-safe init flag

      N = grid_ngrid(cfg%grid)
      Ntot = 8 * N
      kz2 = kz * kz

      gmode_dir = 0
      if (present(g)) then
        if (g == 'g3' .or. g == 'g ') gmode_dir = 3
      end if

      ! Only the BdG wire opts into orbital coupling. Preserve ordinary
      ! band calculations, the zero-field fast path and the g3 derivative.
      if (present(orbital_bx)) then
        if (orbital_bx /= 0.0_dp) then
          if (gmode_dir /= 0) error stop 'wire orbital coupling: unsupported derivative'
          allocate(momentum(N))
          call wire_kinetic_momentum(cfg%grid, kz, orbital_bx, momentum)
        end if
      end if

      if (gmode_dir == 3) then
        ! ==================================================================
        ! g3 builds dH/dkz, whose sparsity and COO mapping differ from
        ! the normal Hamiltonian. Do not initialize or mutate wire_workspace.
        ! ==================================================================
        call zb8_generalized_slow(HT_csr, kz, kz2, profile_2d, kpterms_2d, &
          cfg, N=N, Ntot=Ntot, gmode_dir=gmode_dir)
      else if (present(ws)) then
        ! ==================================================================
        ! Thread-safe init check using double-checked locking.
        ! First check with atomic read (low overhead), then critical section
        ! to safely initialize if needed.
        ! ==================================================================
        !$omp atomic read
        do_init = ws%initialized
        if (.not. do_init) then
          !$omp critical(ws_init)
          if (.not. ws%initialized) then
            call zb8_generalized_slow(HT_csr, kz, kz2, profile_2d, kpterms_2d, &
              cfg, coo_cache, ws, N, Ntot, gmode_dir, momentum)
            !$omp atomic write
            ws%initialized = .true.
          end if
          !$omp end critical(ws_init)
        end if
        ! At this point ws%initialized == .true. (either we just set it,
        ! or another thread did). Use fast path.
        call zb8_generalized_fast(HT_csr, kz, kz2, profile_2d, kpterms_2d, &
          cfg, ws, N, Ntot, gmode_dir, momentum)
      else
        ! ==================================================================
        ! SLOW PATH: no workspace provided — build from scratch
        ! ==================================================================
        call zb8_generalized_slow(HT_csr, kz, kz2, profile_2d, kpterms_2d, &
          cfg, coo_cache, N=N, Ntot=Ntot, gmode_dir=gmode_dir, momentum=momentum)
      end if

    end subroutine ZB8bandGeneralized

    ! For Bx != 0 build the transverse operators once and substitute the
    ! local kinetic momentum before deriving Q-T and (Q+T)/2. This keeps
    ! the cached CSR structure unchanged even at kz=0.
    subroutine build_longitudinal_blocks(kz, kz2, terms, q, t, a, pz, s, sc, momentum, ws)
      real(dp), intent(in) :: kz, kz2
      type(csr_matrix), intent(in), contiguous :: terms(:)
      type(csr_matrix), intent(inout) :: q, t, a, pz, s, sc
      real(dp), intent(in), optional :: momentum(:)
      type(wire_workspace), intent(inout), optional :: ws
      integer :: i, j
      real(dp) :: linear, quadratic

      linear = kz
      quadratic = kz2
      if (present(momentum)) then
        linear = 1.0_dp
        quadratic = 0.0_dp
      end if
      call build_kp_term_Q(quadratic, terms, q, ws)
      call build_kp_term_T(quadratic, terms, t, ws)
      call build_kp_term_A(quadratic, terms, a, ws)
      call build_kp_term_PZ(linear, terms, pz, ws)
      call build_kp_term_S(linear, terms, s, ws)
      if (present(momentum)) then
        do i = 1, size(momentum)
          quadratic = momentum(i)**2
          call add_diagonal(q, i, -quadratic*(terms(1)%values(i)-2*terms(2)%values(i)))
          call add_diagonal(t, i, -quadratic*(terms(1)%values(i)+2*terms(2)%values(i)))
          call add_diagonal(a, i, quadratic*terms(10)%values(i))
          pz%values(i) = momentum(i)*terms(4)%values(i)
          ! Symmetrize K with the existing variable-coefficient mixed
          ! derivative at material interfaces. SC is the adjoint of S.
          do j = s%rowptr(i), s%rowptr(i+1)-1
            s%values(j) = s%values(j)*0.5_dp*(momentum(i)+momentum(s%colind(j)))
          end do
        end do
      end if
      if (ws_initialized(ws)) then
        call csr_conjugate_transpose_to_preallocated(s, sc)
      else
        call csr_conjugate_transpose(s, sc)
      end if
    contains
      subroutine add_diagonal(block, row, value)
        type(csr_matrix), intent(inout) :: block
        integer, intent(in) :: row
        complex(dp), intent(in) :: value
        integer :: pos
        do pos = block%rowptr(row), block%rowptr(row+1)-1
          if (block%colind(pos) /= row) cycle
          block%values(pos) = block%values(pos)+value
          return
        end do
        error stop 'wire orbital coupling: missing diagonal'
      end subroutine add_diagonal
    end subroutine build_longitudinal_blocks


    subroutine zb8_generalized_fast(HT_csr, kz, kz2, profile_2d, kpterms_2d, &
        cfg, ws, N, Ntot, gmode_dir, momentum)

      type(csr_matrix), intent(inout)         :: HT_csr
      real(kind=dp), intent(in)               :: kz, kz2
      real(kind=dp), intent(in), contiguous   :: profile_2d(:,:)
      type(csr_matrix), intent(in), contiguous:: kpterms_2d(:)
      type(simulation_config), intent(in)     :: cfg
      type(wire_workspace), intent(inout)     :: ws
      integer, intent(in)                     :: N, Ntot, gmode_dir
      real(dp), intent(in), optional :: momentum(:)

      integer :: coo_idx, coo_capacity

      associate(blk_Q => ws%blk_Q, blk_T => ws%blk_T, &
                blk_S => ws%blk_S, blk_SC => ws%blk_SC, &
                blk_R => ws%blk_R, blk_RC => ws%blk_RC, &
                blk_PZ => ws%blk_PZ, blk_PP => ws%blk_PP, &
                blk_PM => ws%blk_PM, blk_A => ws%blk_A, &
                blk_diff => ws%blk_diff, blk_temp => ws%blk_temp, &
                coo_rows => ws%coo_rows, coo_cols => ws%coo_cols, &
                coo_vals => ws%coo_vals)

      if (gmode_dir == 3) then
        ! ==================================================================
        ! g='g3' mode (z direction): dH/dkz at kz=0.
        ! ==================================================================
        call build_kp_term_PZ(1.0_dp, kpterms_2d, blk_PZ, ws)
        call build_kp_term_S(1.0_dp, kpterms_2d, blk_S, ws)
        call build_kp_term_SC(1.0_dp, kpterms_2d, blk_SC, ws)

      else
        ! ==================================================================
        ! Build kp-term CSR matrices via fast path
        ! ==================================================================
        call build_longitudinal_blocks(kz, kz2, kpterms_2d, blk_Q, blk_T, blk_A, &
          blk_PZ, blk_S, blk_SC, momentum, ws)
        call build_kp_term_R(kpterms_2d, blk_R, ws)
        call build_kp_term_RC(kpterms_2d, blk_RC, ws)
        call build_kp_term_PP(kz, kpterms_2d, blk_PP, ws)
        call build_kp_term_PM(kz, kpterms_2d, blk_PM, ws)
      end if

      ! ==================================================================
      ! COO capacity estimation and block insertion
      ! ==================================================================
      if (gmode_dir == 3) then
        coo_capacity = ws%coo_capacity
        coo_idx = 0

        call insert_g3_blocks(coo_rows, coo_cols, coo_vals, coo_capacity, &
          coo_idx, blk_S, blk_SC, blk_PZ, N)

      else
        ! ==================================================================
        ! Reuse workspace COO buffers
        ! ==================================================================
        coo_capacity = ws%coo_capacity
        coo_idx = 0

        ! Pre-compute blk_diff = Q - T and blk_temp = 0.5*(Q + T)
        ! (fast-path values-only update; structure was cloned at ws init)
        call update_kp_derived_csr_values(blk_Q, blk_T, blk_diff, blk_temp)

        ! Insert the main 8x8 blocks
        call insert_main_blocks(coo_rows, coo_cols, coo_vals, coo_capacity, &
          coo_idx, blk_Q, blk_T, blk_S, blk_SC, blk_R, blk_RC, blk_PZ, &
          blk_PP, blk_PM, blk_A, blk_diff, blk_temp, N)

        ! ==================================================================
        ! Add band-offset profile to diagonal blocks
        ! ==================================================================
        call insert_profile_diagonal(coo_rows, coo_cols, coo_vals, coo_capacity, &
          coo_idx, profile_2d, N)

        ! ==================================================================
        ! Add Bir-Pikus strain corrections (diagonal + off-diagonal)
        ! ==================================================================
        if (allocated(cfg%strain_blocks%delta_Ec)) then
          call insert_strain_coo(coo_rows, coo_cols, coo_vals, coo_capacity, &
            coo_idx, cfg%strain_blocks, N)
        end if

        ! ==================================================================
        ! Add full signed Zeeman block
        ! ==================================================================
        call insert_zeeman_coo(coo_rows, coo_cols, coo_vals, coo_capacity, &
          coo_idx, cfg%bdg%B_vec, cfg%bdg%g_factor, cfg%grid, N)

      end if

      ! ==================================================================
      ! Build final CSR from COO, or update values if cache is available
      ! ==================================================================
      call apply_wire_basis_gauge(coo_rows, coo_cols, coo_vals, coo_idx, N)
      call finalize_coo_to_csr(HT_csr, Ntot, coo_rows, coo_cols, coo_vals, &
        coo_idx, ws=ws)

      ! COO arrays are workspace-owned — no deallocation needed

      end associate

    end subroutine zb8_generalized_fast
    subroutine zb8_generalized_slow(HT_csr, kz, kz2, profile_2d, kpterms_2d, &
        cfg, coo_cache, ws, N, Ntot, gmode_dir, momentum)

      type(csr_matrix), intent(inout)         :: HT_csr
      real(kind=dp), intent(in)               :: kz, kz2
      real(kind=dp), intent(in), contiguous   :: profile_2d(:,:)
      type(csr_matrix), intent(in), contiguous:: kpterms_2d(:)
      type(simulation_config), intent(in)     :: cfg
      type(wire_coo_cache), intent(inout), optional :: coo_cache
      type(wire_workspace), intent(inout), optional :: ws
      integer, intent(in)                     :: N, Ntot, gmode_dir
      real(dp), intent(in), optional :: momentum(:)

      ! CSR work matrices for the kp terms
      type(csr_matrix) :: blk_Q, blk_T, blk_S, blk_SC
      type(csr_matrix) :: blk_R, blk_RC
      type(csr_matrix) :: blk_PZ, blk_PP, blk_PM, blk_A
      type(csr_matrix) :: blk_temp, blk_diff

      ! COO assembly arrays
      integer, allocatable :: coo_rows(:), coo_cols(:)
      complex(kind=dp), allocatable :: coo_vals(:)
      integer :: coo_idx, coo_capacity, nnz_est
      integer :: i, k  ! workspace init loop variables

      if (gmode_dir == 3) then
        ! ==================================================================
        ! g='g3' mode (z direction): dH/dkz at kz=0.
        ! ==================================================================
        call build_kp_term_PZ(1.0_dp, kpterms_2d, blk_PZ)
        call build_kp_term_S(1.0_dp, kpterms_2d, blk_S)
        call build_kp_term_SC(1.0_dp, kpterms_2d, blk_SC)

      else
        ! ==================================================================
        ! Build kp-term CSR matrices (size N x N each)
        ! ==================================================================
        call build_longitudinal_blocks(kz, kz2, kpterms_2d, blk_Q, blk_T, blk_A, &
          blk_PZ, blk_S, blk_SC, momentum)
        call build_kp_term_R(kpterms_2d, blk_R)
        call build_kp_term_RC(kpterms_2d, blk_RC)
        call build_kp_term_PP(kz, kpterms_2d, blk_PP)
        call build_kp_term_PM(kz, kpterms_2d, blk_PM)
      end if

      ! ==================================================================
      ! COO capacity estimation and block insertion
      ! ==================================================================
      if (gmode_dir == 3) then
        nnz_est = 8*blk_PZ%nnz + 6*blk_S%nnz + 6*blk_SC%nnz
        coo_capacity = nnz_est + nnz_est / 5

        allocate(coo_rows(coo_capacity))
        allocate(coo_cols(coo_capacity))
        allocate(coo_vals(coo_capacity))
        coo_idx = 0

        call insert_g3_blocks(coo_rows, coo_cols, coo_vals, coo_capacity, &
          coo_idx, blk_S, blk_SC, blk_PZ, N)

      else
        ! ==================================================================
        ! Exact COO capacity: sum nnz of every block insertion
        ! ==================================================================
        nnz_est = 2*blk_Q%nnz + 2*blk_T%nnz + 6*blk_S%nnz + 6*blk_SC%nnz
        nnz_est = nnz_est + 5*blk_R%nnz + 3*blk_RC%nnz + 8*blk_PZ%nnz
        nnz_est = nnz_est + 6*blk_PP%nnz + 5*blk_PM%nnz + 2*blk_A%nnz
        nnz_est = nnz_est + 4*(blk_Q%nnz + blk_T%nnz)
        nnz_est = nnz_est + 2*(blk_Q%nnz + blk_T%nnz)
        nnz_est = nnz_est + (8 + 64) * N
        if (allocated(cfg%strain_blocks%delta_Ec)) then
          nnz_est = nnz_est + 32 * N
        end if
        coo_capacity = nnz_est + nnz_est / 5

        allocate(coo_rows(coo_capacity))
        allocate(coo_cols(coo_capacity))
        allocate(coo_vals(coo_capacity))
        coo_idx = 0

        ! ==================================================================
        ! Insert 8x8 blocks into COO arrays
        ! ==================================================================

        ! Pre-compute blk_diff = Q - T and blk_temp = 0.5*(Q + T)
        ! (slow path: full CSR build via the centralized descriptor helper)
        call build_kp_derived_csr_blocks(blk_Q, blk_T, blk_diff, blk_temp)

        ! Insert the main 8x8 blocks
        call insert_main_blocks(coo_rows, coo_cols, coo_vals, coo_capacity, &
          coo_idx, blk_Q, blk_T, blk_S, blk_SC, blk_R, blk_RC, blk_PZ, &
          blk_PP, blk_PM, blk_A, blk_diff, blk_temp, N)

        ! ==================================================================
        ! Add band-offset profile to diagonal blocks
        ! ==================================================================
        call insert_profile_diagonal(coo_rows, coo_cols, coo_vals, coo_capacity, &
          coo_idx, profile_2d, N)

        ! ==================================================================
        ! Add Bir-Pikus strain corrections
        ! ==================================================================
        if (allocated(cfg%strain_blocks%delta_Ec)) then
          call insert_strain_coo(coo_rows, coo_cols, coo_vals, coo_capacity, &
            coo_idx, cfg%strain_blocks, N)
        end if

        ! ==================================================================
        ! Add full signed Zeeman block
        ! ==================================================================
        call insert_zeeman_coo(coo_rows, coo_cols, coo_vals, coo_capacity, &
          coo_idx, cfg%bdg%B_vec, cfg%bdg%g_factor, cfg%grid, N)

      end if

      ! ==================================================================
      ! Build final CSR from COO, or update values if cache is available
      ! ==================================================================
      call apply_wire_basis_gauge(coo_rows, coo_cols, coo_vals, coo_idx, N)
      call finalize_coo_to_csr(HT_csr, Ntot, coo_rows, coo_cols, coo_vals, &
        coo_idx, ws=ws, coo_cache=coo_cache)

      ! ==================================================================
      ! Workspace initialization (before cleanup)
      ! ==================================================================
      if (present(ws)) then
        call csr_clone_structure(blk_Q, ws%blk_Q)
        call csr_clone_structure(blk_T, ws%blk_T)
        call csr_clone_structure(blk_S, ws%blk_S)
        call csr_clone_structure(blk_SC, ws%blk_SC)
        call csr_clone_structure(blk_R, ws%blk_R)
        call csr_clone_structure(blk_RC, ws%blk_RC)
        call csr_clone_structure(blk_PZ, ws%blk_PZ)
        call csr_clone_structure(blk_PP, ws%blk_PP)
        call csr_clone_structure(blk_PM, ws%blk_PM)
        call csr_clone_structure(blk_A, ws%blk_A)
        call csr_clone_structure(blk_diff, ws%blk_diff)
        call csr_clone_structure(blk_temp, ws%blk_temp)

        ! Pre-compute diagonal position mapping from blk_Q CSR
        allocate(ws%diag_pos(N))
        call csr_find_diag_positions(ws%blk_Q, ws%diag_pos)

        ! Diagonal positions for blk_A (different sparsity from Q)
        allocate(ws%diag_pos_A(N))
        call csr_find_diag_positions(ws%blk_A, ws%diag_pos_A)

        ! Build scatter maps: kpterm -> union-structure block position
        call build_scatter_map(kpterms_2d(14), ws%blk_S, ws%scatter_S_14)
        call build_scatter_map(kpterms_2d(15), ws%blk_S, ws%scatter_S_15)
        call build_scatter_map(kpterms_2d(12), ws%blk_PP, ws%scatter_PP_12)
        call build_scatter_map(kpterms_2d(13), ws%blk_PP, ws%scatter_PP_13)
        call build_scatter_map(kpterms_2d(16), ws%blk_R, ws%scatter_R_16)
        call build_scatter_map(kpterms_2d(11), ws%blk_R, ws%scatter_R_11)

        ws%coo_capacity = coo_capacity
        if (ws%initialized) then
          print *, 'ERROR: workspace already initialized in slow path'
          error stop 'wire_workspace: already initialized in slow path (double-init)'
        end if
        ws%initialized = .true.
      end if

      ! ==================================================================
      ! Cleanup: transfer COO arrays to workspace, or deallocate
      ! ==================================================================
      if (present(ws)) then
        call move_alloc(coo_rows, ws%coo_rows)
        call move_alloc(coo_cols, ws%coo_cols)
        call move_alloc(coo_vals, ws%coo_vals)
      else
        deallocate(coo_rows, coo_cols, coo_vals)
      end if
      call csr_free(blk_Q)
      call csr_free(blk_T)
      call csr_free(blk_R)
      call csr_free(blk_RC)
      call csr_free(blk_PZ)
      call csr_free(blk_A)
      call csr_free(blk_diff)
      call csr_free(blk_temp)
      call csr_free(blk_S)
      call csr_free(blk_SC)
      call csr_free(blk_PP)
      call csr_free(blk_PM)

    end subroutine zb8_generalized_slow
    subroutine build_velocity_matrices_2d(H_csr, grid, vel_x, vel_y)
      type(csr_matrix), intent(in)    :: H_csr
      type(spatial_grid), intent(in)  :: grid
      type(csr_matrix), intent(out)   :: vel_x
      type(csr_matrix), intent(out)   :: vel_y

      integer :: k, row, col, sp_row, sp_col, Ngrid
      real(kind=dp) :: dx_diff, dy_diff

      Ngrid = grid%npoints()

      ! Clone sparsity pattern from H (same rowptr, colind; values zeroed)
      call csr_clone_structure(H_csr, vel_x)
      call csr_clone_structure(H_csr, vel_y)

      ! Loop over all nonzero entries via CSR structure.  The scalar
      ! temporaries below are shared procedure variables, so use an ordinary
      ! do loop rather than requiring F2018 locality specifications.
      do row = 1, H_csr%nrows
        do k = H_csr%rowptr(row), H_csr%rowptr(row + 1) - 1
          col = H_csr%colind(k)

          ! Extract spatial grid index from the 8*Ntot basis index.
          ! Basis ordering: band 1 spatial(1..N), band 2 spatial(1..N), ...
          ! so spatial_idx = mod(basis_idx - 1, Ngrid) + 1
          sp_row = mod(row - 1, Ngrid) + 1
          sp_col = mod(col - 1, Ngrid) + 1

          ! Position difference between spatial points
          dx_diff = grid%coords(1, sp_row) - grid%coords(1, sp_col)
          dy_diff = grid%coords(2, sp_row) - grid%coords(2, sp_col)

          ! vel_alpha = -i * (r_alpha_i - r_alpha_j) * H(i,j)
          vel_x%values(k) = cmplx(0.0_dp, -dx_diff, kind=dp) * H_csr%values(k)
          vel_y%values(k) = cmplx(0.0_dp, -dy_diff, kind=dp) * H_csr%values(k)
        end do
      end do

    end subroutine build_velocity_matrices_2d

    ! ==================================================================
    ! Build commutator-based velocity matrices for QW (1D confinement).
    !
    ! v_alpha = -i * [r_alpha, H],  computed element-wise on CSR as
    !   vel_alpha(i,j) = -i * (r_alpha_i - r_alpha_j) * H(i,j).
    !
    ! For QW (ndim=1), only z-confinement exists:
    !   vel(3) has non-zero off-diagonal entries where z-positions differ.
    !   vel(1) and vel(2) are identically zero (no x/y spatial grid).
    !
    ! Grid uses grid%z(:) with grid%ny points.  Basis ordering is
    ! band-major: idx = (band-1)*Ngrid + z_idx, so the spatial index
    ! for a given CSR row/col is sp = mod(idx-1, Ngrid) + 1.
    ! ==================================================================
    subroutine build_velocity_matrices_1d(H_csr, grid, vel)
      type(csr_matrix), intent(in)    :: H_csr
      type(spatial_grid), intent(in)  :: grid
      type(csr_matrix), intent(out)   :: vel(3)

      integer :: k, row, col, sp_row, sp_col, Ngrid
      real(kind=dp) :: z_diff

      Ngrid = grid%ny

      ! Clone sparsity pattern from H (same rowptr, colind; values zeroed)
      call csr_clone_structure(H_csr, vel(1))
      call csr_clone_structure(H_csr, vel(2))
      call csr_clone_structure(H_csr, vel(3))

      ! vel(1) and vel(2) remain zero (no x/y spatial grid in QW)

      ! Fill vel(3) using z-position differences.  The scalar temporaries
      ! below are shared procedure variables, so use an ordinary do loop.
      do row = 1, H_csr%nrows
        do k = H_csr%rowptr(row), H_csr%rowptr(row + 1) - 1
          col = H_csr%colind(k)

          ! Extract spatial grid index from the band-major basis index
          sp_row = mod(row - 1, Ngrid) + 1
          sp_col = mod(col - 1, Ngrid) + 1

          z_diff = grid%z(sp_row) - grid%z(sp_col)

          ! vel_z = -i * (z_i - z_j) * H(i,j)
          vel(3)%values(k) = cmplx(0.0_dp, -z_diff, kind=dp) * H_csr%values(k)
        end do
      end do

    end subroutine build_velocity_matrices_1d
    subroutine build_kp_term_Q(kz2, kpterms_2d, blk, ws)
      real(kind=dp), intent(in) :: kz2
      type(csr_matrix), intent(in), contiguous :: kpterms_2d(:)
      type(csr_matrix), intent(inout) :: blk
      type(wire_workspace), intent(inout), optional :: ws

      if (ws_initialized(ws)) then
        ! Fast path: kp7 and kp8 have operator sparsity (= result sparsity)
        blk%values = cmplx(0.25_dp, 0.0_dp, kind=dp) * kpterms_2d(7)%values &
                   + cmplx(0.75_dp, 0.0_dp, kind=dp) * kpterms_2d(8)%values
        ! Add diagonal contributions (kp1, kp2) at diagonal positions
        block
          integer :: k
          do k = 1, kpterms_2d(1)%nnz
            blk%values(ws%diag_pos(k)) = blk%values(ws%diag_pos(k)) &
              + cmplx(kz2, 0.0_dp, kind=dp) * kpterms_2d(1)%values(k) &
              + cmplx(-2.0_dp * kz2, 0.0_dp, kind=dp) * kpterms_2d(2)%values(k)
          end do
        end block
        ! Apply negation
        blk%values = -blk%values
      else
        ! Original slow path
        block
          type(csr_matrix) :: qxy, kz_diag

          call csr_add(kpterms_2d(7), kpterms_2d(8), qxy, &
            cmplx(0.25_dp, 0.0_dp, kind=dp), cmplx(0.75_dp, 0.0_dp, kind=dp))

          call csr_add(kpterms_2d(1), kpterms_2d(2), kz_diag, &
            cmplx(kz2, 0.0_dp, kind=dp), cmplx(-2.0_dp * kz2, 0.0_dp, kind=dp))

          call csr_add(qxy, kz_diag, blk, UM, UM)
          call csr_free(qxy)
          call csr_free(kz_diag)
          blk%values = -blk%values
        end block
      end if
    end subroutine build_kp_term_Q

    ! ==================================================================
    ! Helper: Build kp-term T for wire
    ! Bulk zinc-blende:
    !   T = -[(gamma1 - gamma2)*(kx^2 + ky^2) + (gamma1 + 2*gamma2)*kz^2]
    !
    ! Required transverse combination:
    !   -(gamma1 - gamma2) * Laplacian_xy
    !     = 3/4 * kpterms_2d(7) + 1/4 * kpterms_2d(8)
    ! ==================================================================
    subroutine build_kp_term_T(kz2, kpterms_2d, blk, ws)
      real(kind=dp), intent(in) :: kz2
      type(csr_matrix), intent(in), contiguous :: kpterms_2d(:)
      type(csr_matrix), intent(inout) :: blk
      type(wire_workspace), intent(inout), optional :: ws

      if (ws_initialized(ws)) then
        ! Fast path: kp7 and kp8 have operator sparsity (= result sparsity)
        blk%values = cmplx(0.75_dp, 0.0_dp, kind=dp) * kpterms_2d(7)%values &
                   + cmplx(0.25_dp, 0.0_dp, kind=dp) * kpterms_2d(8)%values
        ! Add diagonal contributions (kp1, kp2) at diagonal positions
        block
          integer :: k
          do k = 1, kpterms_2d(1)%nnz
            blk%values(ws%diag_pos(k)) = blk%values(ws%diag_pos(k)) &
              + cmplx(kz2, 0.0_dp, kind=dp) * kpterms_2d(1)%values(k) &
              + cmplx(2.0_dp * kz2, 0.0_dp, kind=dp) * kpterms_2d(2)%values(k)
          end do
        end block
        blk%values = -blk%values
      else
        ! Original slow path
        block
          type(csr_matrix) :: txy, kz_diag

          call csr_add(kpterms_2d(7), kpterms_2d(8), txy, &
            cmplx(0.75_dp, 0.0_dp, kind=dp), cmplx(0.25_dp, 0.0_dp, kind=dp))

          call csr_add(kpterms_2d(1), kpterms_2d(2), kz_diag, &
            cmplx(kz2, 0.0_dp, kind=dp), cmplx(2.0_dp * kz2, 0.0_dp, kind=dp))

          call csr_add(txy, kz_diag, blk, UM, UM)
          call csr_free(txy)
          call csr_free(kz_diag)
          blk%values = -blk%values
        end block
      end if
    end subroutine build_kp_term_T

    ! ==================================================================
    ! Helper: Build kp-term S for wire
    ! S = 2*sqrt(3)*kz*gamma3*(d/dx - i*d/dy)
    !   = 2*sqrt(3)*kz*(kpterms_2d(14) - i*kpterms_2d(15))
    ! where kpterms_2d(14) = -gamma3*d/dx, kpterms_2d(15) = -gamma3*d/dy
    ! so S = 2*sqrt(3)*kz*(-gamma3*d/dx + i*gamma3*d/dy)
    !      = -2*sqrt(3)*kz*(gamma3*d/dx - i*gamma3*d/dy)
    !
    ! In the 1D QW: S = 2*sqrt(3)*kminus*kpterms(9) with kminus = kx-i*ky
    ! and kpterms(9) = -gamma3*d/dz.  The wire replaces kx-i*ky by spatial
    ! operators d/dx - i*d/dy and the 1D spatial derivative by kz (scalar).
    ! ==================================================================
    subroutine build_kp_term_S(kz, kpterms_2d, blk, ws)
      real(kind=dp), intent(in) :: kz
      type(csr_matrix), intent(in), contiguous :: kpterms_2d(:)
      type(csr_matrix), intent(inout) :: blk
      type(wire_workspace), intent(inout), optional :: ws

      if (ws_initialized(ws)) then
        ! Fast path: scatter kp14 and kp15 into union-structure block
        blk%values = cmplx(0.0_dp, 0.0_dp, kind=dp)
        blk%values(ws%scatter_S_14) = cmplx(-2.0_dp*SQR3*kz, 0.0_dp, kind=dp) &
          * kpterms_2d(14)%values
        blk%values(ws%scatter_S_15) = blk%values(ws%scatter_S_15) &
          + cmplx(0.0_dp, 2.0_dp*SQR3*kz, kind=dp) * kpterms_2d(15)%values
      else
        ! Original slow path
        block
          type(csr_matrix) :: grad_y_scaled
          ! blk = -2*sqrt(3)*kz * kpterms_2d(14) = 2*sqrt(3)*kz*gamma3*d/dx
          call csr_scale(kpterms_2d(14), blk, &
            cmplx(-2.0_dp * SQR3 * kz, 0.0_dp, kind=dp))
          ! grad_y_scaled = +2*sqrt(3)*kz*i * kpterms_2d(15)
          !                = +2*sqrt(3)*kz*i*(-gamma3*d/dy)
          !                = -2*sqrt(3)*kz*i*gamma3*d/dy
          call csr_scale(kpterms_2d(15), grad_y_scaled, &
            cmplx(0.0_dp, 2.0_dp * SQR3 * kz, kind=dp))
          ! S = blk + grad_y_scaled = 2*sqrt(3)*kz*gamma3*(d/dx - i*d/dy)
          block
            type(csr_matrix) :: tmp
            call csr_add(blk, grad_y_scaled, tmp)
            call csr_free(blk)
            call csr_clone_structure(tmp, blk)
            blk%values = tmp%values
            call csr_free(tmp)
          end block
          call csr_free(grad_y_scaled)
        end block
      end if
    end subroutine build_kp_term_S

    ! ==================================================================
    ! Helper: Build kp-term SC for wire
    ! SC is the Hermitian conjugate of S, matching the 1D QW convention
    ! where SC(jj,ii) = 2*sqrt(3)*kplus*kpterms(ii,jj,9).
    !
    ! In 1D QW: SC = 2*sqrt(3)*kplus*gamma3*d/dz  (after accounting for
    ! the transpose trick and kpterms(9) = -gamma3*d/dz antisymmetry).
    ! Wire mapping: kplus -> (d/dx + i*d/dy), d/dz -> kz:
    !   SC = 2*sqrt(3)*kz*gamma3*(d/dx + i*d/dy)
    !      = -2*sqrt(3)*kz*(-gamma3*(d/dx + i*d/dy))
    !      = -2*sqrt(3)*kz*(kpterms_2d(14) + i*kpterms_2d(15))
    !
    ! The sign differs from S because kpterms_2d(14) = -gamma3*d/dx
    ! includes a negative sign that cancels differently for SC.
    ! ==================================================================
    subroutine build_kp_term_SC(kz, kpterms_2d, blk, ws)
      real(kind=dp), intent(in) :: kz
      type(csr_matrix), intent(in), contiguous :: kpterms_2d(:)
      type(csr_matrix), intent(inout) :: blk
      type(wire_workspace), intent(inout), optional :: ws

      if (ws_initialized(ws)) then
        ! Fast path: conjugate transpose the already-built blk_S
        call csr_conjugate_transpose_to_preallocated(ws%blk_S, blk)
      else
        ! Original slow path
        block
          type(csr_matrix) :: blk_s

          call build_kp_term_S(kz, kpterms_2d, blk_s)
          call csr_conjugate_transpose(blk_s, blk)
          call csr_free(blk_s)
        end block
      end if
    end subroutine build_kp_term_SC

    ! ==================================================================
    ! Helper: Build kp-term R for wire
    ! R has transverse quadratic terms only, as in ZB8bandBulk.
    !   = -sqrt(3) * [kpterms_2d(16) - 2i*kpterms_2d(11)]
    ! where kpterms_2d(16) = gamma2*(d^2/dx^2 - d^2/dy^2)
    !       kpterms_2d(11) = gamma3*d^2/dxdy
    ! ==================================================================
    subroutine build_kp_term_R(kpterms_2d, blk, ws)
      type(csr_matrix), intent(in), contiguous :: kpterms_2d(:)
      type(csr_matrix), intent(inout) :: blk
      type(wire_workspace), intent(inout), optional :: ws

      if (ws_initialized(ws)) then
        ! Fast path: scatter kp16 and kp11 into union-structure block
        blk%values = cmplx(0.0_dp, 0.0_dp, kind=dp)
        blk%values(ws%scatter_R_16) = cmplx(-SQR3, 0.0_dp, kind=dp) &
          * kpterms_2d(16)%values
        blk%values(ws%scatter_R_11) = blk%values(ws%scatter_R_11) &
          + cmplx(0.0_dp, 2.0_dp*SQR3, kind=dp) * kpterms_2d(11)%values
      else
        ! Original slow path
        block
          type(csr_matrix) :: cross_scaled, tmp1

          ! cross_scaled = -sqrt(3) * (-2i) * kpterms_2d(11)
          !              = 2i*sqrt(3) * gamma3 * d^2/dxdy
          call csr_scale(kpterms_2d(11), cross_scaled, &
            cmplx(0.0_dp, 2.0_dp * SQR3, kind=dp))

          ! Spatial derivative part: -sqrt(3) * kpterms_2d(16)
          call csr_scale(kpterms_2d(16), tmp1, &
            cmplx(-SQR3, 0.0_dp, kind=dp))

          call csr_add(tmp1, cross_scaled, blk)
          call csr_free(tmp1)
          call csr_free(cross_scaled)
        end block
      end if
    end subroutine build_kp_term_R

    ! ==================================================================
    ! Helper: Build kp-term RC for wire
    ! RC is the adjoint of the transverse-only R block.
    !    = R^H: flips sign of the imaginary part (cross-derivative term).
    ! ==================================================================
    subroutine build_kp_term_RC(kpterms_2d, blk, ws)
      type(csr_matrix), intent(in), contiguous :: kpterms_2d(:)
      type(csr_matrix), intent(inout) :: blk
      type(wire_workspace), intent(inout), optional :: ws

      if (ws_initialized(ws)) then
        ! Fast path: conjugate transpose the already-built blk_R
        call csr_conjugate_transpose_to_preallocated(ws%blk_R, blk)
      else
        ! Original slow path
        block
          type(csr_matrix) :: blk_r

          call build_kp_term_R(kpterms_2d, blk_r)
          call csr_conjugate_transpose(blk_r, blk)
          call csr_free(blk_r)
        end block
      end if
    end subroutine build_kp_term_RC

    ! ==================================================================
    ! Helper: Build kp-term PZ for wire
    ! PZ = P * kz  (diagonal term, z is the free direction)
    ! kpterms_2d(4) = P (diagonal)
    ! ==================================================================
    subroutine build_kp_term_PZ(kz, kpterms_2d, blk, ws)
      real(kind=dp), intent(in) :: kz
      type(csr_matrix), intent(in), contiguous :: kpterms_2d(:)
      type(csr_matrix), intent(inout) :: blk
      type(wire_workspace), intent(inout), optional :: ws

      if (ws_initialized(ws)) then
        ! Fast path: kp4 is diagonal, result is diagonal
        blk%values = cmplx(kz, 0.0_dp, kind=dp) * kpterms_2d(4)%values
      else
        ! Original slow path
        block
          call csr_scale(kpterms_2d(4), blk, cmplx(kz, 0.0_dp, kind=dp))
        end block
      end if
    end subroutine build_kp_term_PZ

    ! ==================================================================
    ! Helper: Build kp-term PP for wire
    ! PP = P * (kx + i ky) / sqrt(2)
    !    = P * (-i d/dx + d/dy) / sqrt(2)
    ! using kpterms_2d(12) = P*d/dx and kpterms_2d(13) = P*d/dy
    ! ==================================================================
    subroutine build_kp_term_PP(kz, kpterms_2d, blk, ws)
      real(kind=dp), intent(in) :: kz
      type(csr_matrix), intent(in), contiguous :: kpterms_2d(:)
      type(csr_matrix), intent(inout) :: blk
      type(wire_workspace), intent(inout), optional :: ws

      if (ws_initialized(ws)) then
        ! Fast path: scatter kp12 and kp13 into union-structure block
        blk%values = cmplx(0.0_dp, 0.0_dp, kind=dp)
        blk%values(ws%scatter_PP_12) = cmplx(0.0_dp, RQS2, kind=dp) &
          * kpterms_2d(12)%values
        blk%values(ws%scatter_PP_13) = blk%values(ws%scatter_PP_13) &
          + cmplx(-RQS2, 0.0_dp, kind=dp) * kpterms_2d(13)%values
      else
        ! Original slow path
        block
          type(csr_matrix) :: grad_x_scaled, grad_y_scaled

          ! kpterms_2d(12:13) already include the minus sign from
          ! csr_apply_variable_coeff, i.e. kpterms_2d(12) = -P*d/dx and
          ! kpterms_2d(13) = -P*d/dy. Therefore:
          !   PP = P * (-i*d/dx + d/dy) / sqrt(2)
          !      = +i * kpterms_2d(12) / sqrt(2) - kpterms_2d(13) / sqrt(2)
          call csr_scale(kpterms_2d(12), grad_x_scaled, cmplx(0.0_dp, RQS2, kind=dp))
          call csr_scale(kpterms_2d(13), grad_y_scaled, cmplx(-RQS2, 0.0_dp, kind=dp))
          call csr_add(grad_x_scaled, grad_y_scaled, blk)
          call csr_free(grad_x_scaled)
          call csr_free(grad_y_scaled)
        end block
      end if
    end subroutine build_kp_term_PP

    ! ==================================================================
    ! Helper: Build kp-term PM for wire
    ! PM = P * (kx - i ky) / sqrt(2)
    !    = P * (-i d/dx - d/dy) / sqrt(2)
    ! using kpterms_2d(12) = P*d/dx and kpterms_2d(13) = P*d/dy
    ! ==================================================================
    subroutine build_kp_term_PM(kz, kpterms_2d, blk, ws)
      real(kind=dp), intent(in) :: kz
      type(csr_matrix), intent(in), contiguous :: kpterms_2d(:)
      type(csr_matrix), intent(inout) :: blk
      type(wire_workspace), intent(inout), optional :: ws

      if (ws_initialized(ws)) then
        ! Fast path: conjugate transpose the already-built blk_PP
        call csr_conjugate_transpose_to_preallocated(ws%blk_PP, blk)
      else
        ! Original slow path
        block
          type(csr_matrix) :: blk_pp

          call build_kp_term_PP(kz, kpterms_2d, blk_pp)
          call csr_conjugate_transpose(blk_pp, blk)
          call csr_free(blk_pp)
        end block
      end if
    end subroutine build_kp_term_PM

    ! ==================================================================
    ! Helper: Build kp-term A for wire
    ! A = kpterms_2d(5) + kz^2 * kpterms_2d(10)
    ! kpterms_2d(5) = -A*Laplacian
    ! kpterms_2d(10) = A diagonal
    ! ==================================================================
    subroutine build_kp_term_A(kz2, kpterms_2d, blk, ws)
      real(kind=dp), intent(in) :: kz2
      type(csr_matrix), intent(in), contiguous :: kpterms_2d(:)
      type(csr_matrix), intent(inout) :: blk
      type(wire_workspace), intent(inout), optional :: ws

      if (ws_initialized(ws)) then
        ! Fast path: kp5 has operator sparsity (= result sparsity)
        blk%values = kpterms_2d(5)%values
        ! Add diagonal contribution (kp10) at diagonal positions
        block
          integer :: k
          do k = 1, kpterms_2d(10)%nnz
            blk%values(ws%diag_pos_A(k)) = blk%values(ws%diag_pos_A(k)) &
              + cmplx(kz2, 0.0_dp, kind=dp) * kpterms_2d(10)%values(k)
          end do
        end block
      else
        ! Original slow path
        block
          call csr_add(kpterms_2d(5), kpterms_2d(10), blk, &
            UM, cmplx(kz2, 0.0_dp, kind=dp))
        end block
      end if
    end subroutine build_kp_term_A

    ! ==================================================================
    ! Helper: Insert CSR block with complex scalar multiplier
    ! ==================================================================
    subroutine insert_csr_block_scaled(coo_r, coo_c, coo_v, coo_cap, coo_idx, &
        alpha_off, beta_off, blk, N, scale)
      integer, intent(inout), contiguous :: coo_r(:), coo_c(:)
      complex(kind=dp), intent(inout), contiguous :: coo_v(:)
      integer, intent(in) :: coo_cap
      integer, intent(inout) :: coo_idx
      integer, intent(in) :: alpha_off, beta_off, N
      type(csr_matrix), intent(in) :: blk
      complex(kind=dp), intent(in) :: scale

      integer :: row, k, g_row, g_col

      do row = 1, blk%nrows
        do k = blk%rowptr(row), blk%rowptr(row + 1) - 1
          coo_idx = coo_idx + 1
          if (coo_idx > coo_cap) then
            print *, "ERROR: COO capacity exceeded in insert_csr_block_scaled"
            error stop "hamiltonian_wire: COO capacity exceeded while inserting scaled CSR block"
          end if
          g_row = alpha_off * N + row
          g_col = beta_off * N + blk%colind(k)
          coo_r(coo_idx) = g_row
          coo_c(coo_idx) = g_col
          coo_v(coo_idx) = scale * blk%values(k)
        end do
      end do
    end subroutine insert_csr_block_scaled

    ! ==================================================================
    ! Helper: Insert g3-mode blocks (dH/dkz) into COO arrays
    ! Shared between zb8_generalized_fast and zb8_generalized_slow
    !
    ! Uses the k.p block table filtered to kz-linear terms only (S, SC, PZ).
    ! At kz=0, the derivative dH/dkz picks up only terms linear in kz.
    ! ==================================================================
    subroutine insert_g3_blocks(coo_r, coo_c, coo_v, coo_cap, coo_idx, &
        blk_S, blk_SC, blk_PZ, N)
      integer, intent(inout), contiguous :: coo_r(:), coo_c(:)
      complex(kind=dp), intent(inout), contiguous :: coo_v(:)
      integer, intent(in) :: coo_cap
      integer, intent(inout) :: coo_idx
      type(csr_matrix), intent(in), target :: blk_S, blk_SC, blk_PZ
      integer, intent(in) :: N

      type(csr_matrix_ref) :: blks(12)
      type(kp_entry) :: table(52)
      type(csr_matrix), pointer :: blk
      integer :: e

      ! Map only kz-linear kp_term blocks; others remain uninitialized (unused)
      blks(KP_S)%p  => blk_S
      blks(KP_SC)%p => blk_SC
      blks(KP_PZ)%p => blk_PZ

      table = get_kp_block_table()

      do e = 1, size(table)
        ! Filter: only kz-linear terms contribute to dH/dkz at kz=0
        select case (table(e)%kp_term)
        case (KP_S, KP_SC, KP_PZ)
          blk => kp_block_ptr(blks, table(e)%kp_term)
          call insert_csr_block_scaled(coo_r, coo_c, coo_v, coo_cap, coo_idx, &
            table(e)%row_band, table(e)%col_band, blk, N, table(e)%prefactor)
        end select
      end do

    end subroutine insert_g3_blocks

    ! ==================================================================
    ! Helper: Return pointer to the CSR block for a given kp_term constant,
    ! given an array of pointer wrappers indexed by kp_term.
    ! ==================================================================
    function kp_block_ptr(blks, kp_term) result(ptr)
      type(csr_matrix_ref), intent(in) :: blks(12)
      integer, intent(in) :: kp_term
      type(csr_matrix), pointer :: ptr

      select case (kp_term)
      case (KP_Q);        ptr => blks(KP_Q)%p
      case (KP_T);        ptr => blks(KP_T)%p
      case (KP_S);        ptr => blks(KP_S)%p
      case (KP_SC);       ptr => blks(KP_SC)%p
      case (KP_R);        ptr => blks(KP_R)%p
      case (KP_RC);       ptr => blks(KP_RC)%p
      case (KP_PP);       ptr => blks(KP_PP)%p
      case (KP_PM);       ptr => blks(KP_PM)%p
      case (KP_PZ);       ptr => blks(KP_PZ)%p
      case (KP_A);        ptr => blks(KP_A)%p
      case (KP_DIFF);     ptr => blks(KP_DIFF)%p
      case (KP_HALF_SUM); ptr => blks(KP_HALF_SUM)%p
      case default
        nullify(ptr)
      end select
    end function kp_block_ptr

    ! ==================================================================
    ! Build the two DERIVED CSR blocks (KP_DIFF, KP_HALF_SUM) from the
    ! base Q and T CSR blocks. Used by every CSR Hamiltonian builder
    ! (wire zb8_generalized_fast/_slow, QW ZB8bandQW_csr) so the
    ! Q - T / 0.5*(Q + T) formulas live in ONE place, driven by the
    ! centralized block-formula descriptor (resolve_kp_term).
    !
    ! Full-structure build via csr_add (sparsifies the union of the Q
    ! and T patterns). blk_diff and blk_temp are intent(out): they are
    ! (re)allocated by csr_add; any prior structure is lost. For the
    ! fast-path value-only update, call update_kp_derived_csr_values
    ! instead (preserves structure, updates only %values).
    ! ==================================================================
    subroutine build_kp_derived_csr_blocks(blk_Q, blk_T, blk_diff, blk_temp)
      type(csr_matrix), intent(in), target  :: blk_Q, blk_T
      type(csr_matrix), intent(out), target :: blk_diff, blk_temp

      type(kp_term_descriptor) :: desc_diff, desc_half

      ! Resolve descriptors to pin the SSOT interpretation: KP_DIFF and
      ! KP_HALF_SUM both read (KP_Q, KP_T). If the table topology ever
      ! changes which tags these derive from, the formulas below track
      ! automatically via the descriptor.
      desc_diff = resolve_kp_term(KP_DIFF)
      desc_half = resolve_kp_term(KP_HALF_SUM)

      ! KP_DIFF = blk_Q - blk_T  (operands from descriptor: (KP_Q, KP_T))
      call csr_add(blk_Q, blk_T, blk_diff, UM, cmplx(-1.0_dp, 0.0_dp, kind=dp))
      ! KP_HALF_SUM = 0.5*(blk_Q + blk_T)
      call csr_add(blk_Q, blk_T, blk_temp, &
                   cmplx(0.5_dp, 0.0_dp, kind=dp), &
                   cmplx(0.5_dp, 0.0_dp, kind=dp))
    end subroutine build_kp_derived_csr_blocks

    ! ==================================================================
    ! Fast-path values-only update of the two derived CSR blocks.
    ! blk_diff and blk_temp must already have structure matching the
    ! union of blk_Q and blk_T sparsity (set up at workspace init via
    ! csr_clone_structure of a build_kp_derived_csr_blocks result).
    ! Updates only %values; no reallocation.
    !
    ! Same SSOT formulas as build_kp_derived_csr_blocks, driven by the
    ! centralized descriptor. Inlined element-wise (no csr_add allocs)
    ! to keep the fast path allocation-free.
    ! ==================================================================
    subroutine update_kp_derived_csr_values(blk_Q, blk_T, blk_diff, blk_temp)
      type(csr_matrix), intent(in)    :: blk_Q, blk_T
      type(csr_matrix), intent(inout) :: blk_diff, blk_temp

      blk_diff%values = blk_Q%values - blk_T%values
      blk_temp%values = cmplx(0.5_dp, 0.0_dp, kind=dp) * &
                        (blk_Q%values + blk_T%values)
    end subroutine update_kp_derived_csr_values

    ! ==================================================================
    ! Helper: Insert the main 8x8 blocks into COO arrays
    ! Reads the 52-entry k.p block table from hamiltonian_blocks and
    ! inserts each entry with its prefactor into the COO arrays.
    ! ==================================================================
    subroutine apply_wire_basis_gauge(rows, cols, values, nnz, ngrid)
      integer, intent(in) :: rows(:), cols(:), nnz, ngrid
      complex(dp), intent(inout) :: values(:)
      integer :: i, row_band, col_band

      ! Complete wire assembly (including strain, Zeeman and g3) is in
      ! the bulk table gauge. Express it in the declared wire spin/TR basis.
      ! Apply once, before COO merging or cached values update.
      do i=1,nnz
        row_band=(rows(i)-1)/ngrid+1
        col_band=(cols(i)-1)/ngrid+1
        values(i)=wire_spin_phase(row_band)*values(i)*conjg(wire_spin_phase(col_band))
      end do
    end subroutine apply_wire_basis_gauge

    subroutine insert_main_blocks(coo_r, coo_c, coo_v, coo_cap, coo_idx, &
        blk_Q, blk_T, blk_S, blk_SC, blk_R, blk_RC, blk_PZ, blk_PP, &
        blk_PM, blk_A, blk_diff, blk_temp, N)
      integer, intent(inout), contiguous :: coo_r(:), coo_c(:)
      complex(kind=dp), intent(inout), contiguous :: coo_v(:)
      integer, intent(in) :: coo_cap
      integer, intent(inout) :: coo_idx
      type(csr_matrix), intent(in), target :: blk_Q, blk_T, blk_S, blk_SC
      type(csr_matrix), intent(in), target :: blk_R, blk_RC, blk_PZ, blk_PP
      type(csr_matrix), intent(in), target :: blk_PM, blk_A, blk_diff, blk_temp
      integer, intent(in) :: N

      type(csr_matrix_ref) :: blks(12)
      type(kp_entry) :: table(52)
      type(csr_matrix), pointer :: blk
      integer :: e

      ! Map kp_term constants to CSR blocks
      blks(KP_Q)%p        => blk_Q
      blks(KP_T)%p        => blk_T
      blks(KP_S)%p        => blk_S
      blks(KP_SC)%p       => blk_SC
      blks(KP_R)%p        => blk_R
      blks(KP_RC)%p       => blk_RC
      blks(KP_PP)%p       => blk_PP
      blks(KP_PM)%p       => blk_PM
      blks(KP_PZ)%p       => blk_PZ
      blks(KP_A)%p        => blk_A
      blks(KP_DIFF)%p     => blk_diff
      blks(KP_HALF_SUM)%p => blk_temp

      table = get_kp_block_table()

      do e = 1, size(table)
        blk => kp_block_ptr(blks, table(e)%kp_term)
        call insert_csr_block_scaled(coo_r, coo_c, coo_v, coo_cap, coo_idx, &
          table(e)%row_band, table(e)%col_band, blk, N, table(e)%prefactor)
      end do

    end subroutine insert_main_blocks

    ! ==================================================================
    ! Helper: Insert profile diagonal into COO arrays
    ! Bands 1-4 get profile(:,1)=EV, bands 5-6 get profile(:,2)=EV-DeltaSO,
    ! bands 7-8 get profile(:,3)=EC.
    ! ==================================================================
    subroutine insert_profile_diagonal(coo_r, coo_c, coo_v, coo_cap, &
        coo_idx, profile_2d, N)
      integer, intent(inout), contiguous :: coo_r(:), coo_c(:)
      complex(kind=dp), intent(inout), contiguous :: coo_v(:)
      integer, intent(in) :: coo_cap
      integer, intent(inout) :: coo_idx
      real(kind=dp), intent(in), contiguous :: profile_2d(:,:)
      integer, intent(in) :: N

      integer :: ii, band
      integer :: band_profile_col(8)

      ! Map bands to profile columns
      band_profile_col(1:4) = 1  ! EV
      band_profile_col(5:6) = 2  ! EV - DeltaSO
      band_profile_col(7:8) = 3  ! EC

      do band = 1, 8
        do ii = 1, N
          coo_idx = coo_idx + 1
          if (coo_idx > coo_cap) then
            print *, "ERROR: COO capacity exceeded in insert_profile_diagonal"
            error stop "hamiltonian_wire: COO capacity exceeded while inserting profile diagonal"
          end if
          coo_r(coo_idx) = (band - 1) * N + ii
          coo_c(coo_idx) = (band - 1) * N + ii
          coo_v(coo_idx) = cmplx(profile_2d(ii, band_profile_col(band)), &
            0.0_dp, kind=dp)
        end do
      end do
    end subroutine insert_profile_diagonal
    subroutine insert_strain_coo(coo_r, coo_c, coo_v, coo_cap, &
        coo_idx, bp, N)
      integer, intent(inout), contiguous :: coo_r(:), coo_c(:)
      complex(kind=dp), intent(inout), contiguous :: coo_v(:)
      integer, intent(in) :: coo_cap
      integer, intent(inout) :: coo_idx
      type(bir_pikus_blocks), intent(in) :: bp
      integer, intent(in) :: N

      type(strain_entry) :: table(32)
      integer :: ii, e, g_row, g_col
      complex(kind=dp) :: field_val

      table = get_strain_table()

      do ii = 1, N
        do e = 1, 32
          coo_idx = coo_idx + 1
          if (coo_idx > coo_cap) then
            print *, "ERROR: COO capacity exceeded in insert_strain_coo"
            error stop "hamiltonian_wire: COO capacity exceeded while inserting strain blocks"
          end if

          g_row = table(e)%row_band * N + ii
          g_col = table(e)%col_band * N + ii

          field_val = lookup_bp_field(bp, table(e)%field_id, ii)

          if (table(e)%use_conjg) field_val = conjg(field_val)

          coo_r(coo_idx) = g_row
          coo_c(coo_idx) = g_col
          coo_v(coo_idx) = table(e)%prefactor * field_val
        end do
      end do
    end subroutine insert_strain_coo

    ! ==================================================================
    ! Insert the full signed bare-spin block; reserve 64 entries per grid point.
    ! ==================================================================
    subroutine insert_zeeman_coo(coo_r, coo_c, coo_v, coo_cap, &
        coo_idx, B_vec, g_factor, grid, N, apply_spin_gauge)
      integer, intent(inout), contiguous :: coo_r(:), coo_c(:)
      complex(kind=dp), intent(inout), contiguous :: coo_v(:)
      integer, intent(in) :: coo_cap
      integer, intent(inout) :: coo_idx
      real(kind=dp), intent(in) :: B_vec(3), g_factor
      type(spatial_grid), intent(in) :: grid
      integer, intent(in) :: N
      logical, intent(in), optional :: apply_spin_gauge

      integer :: i, row_band, col_band
      complex(dp) :: H_z(8,8)

      if (grid%npoints() /= N) error stop 'Zeeman COO grid size mismatch'
      call compute_zeeman_block_8band(B_vec(1), B_vec(2), B_vec(3), g_factor, H_z)
      if (present(apply_spin_gauge)) then
        if (apply_spin_gauge) then
          do col_band=1,8
            do row_band=1,8
              H_z(row_band,col_band)=wire_spin_phase(row_band)*H_z(row_band,col_band)* &
                conjg(wire_spin_phase(col_band))
            end do
          end do
        end if
      end if
      ! Fixed structure includes zero entries so direction changes preserve mapping.
      do i = 1, N
        do col_band = 1, 8
          do row_band = 1, 8
            coo_idx = coo_idx + 1
            if (coo_idx > coo_cap) error stop 'Zeeman COO capacity exceeded'
            coo_r(coo_idx) = (row_band-1)*N + i
            coo_c(coo_idx) = (col_band-1)*N + i
            coo_v(coo_idx) = H_z(row_band,col_band)
          end do
        end do
      end do
    end subroutine insert_zeeman_coo

    ! ==================================================================
    ! Finalize COO assembly into CSR, dispatching to the appropriate path:
    !   1) workspace cache (ws present)   — fast-path or slow-path with ws
    !   2) standalone COO cache           — SC loop without ws
    !   3) bare build from scratch        — first call, no caching
    !
    ! When a cache is valid and the CSR already has nonzero entries
    ! (HT_csr%nnz > 0), only values are updated in O(NNZ) time.
    ! Otherwise a full COO-to-CSR conversion is performed and the cache
    ! mapping is populated for subsequent calls.
    ! ==================================================================
    subroutine finalize_coo_to_csr(HT_csr, Ntot, coo_rows, coo_cols, coo_vals, &
        coo_idx, ws, coo_cache)
      type(csr_matrix), intent(inout) :: HT_csr
      integer, intent(in) :: Ntot, coo_idx
      integer, intent(in), contiguous :: coo_rows(:), coo_cols(:)
      complex(kind=dp), intent(in), contiguous :: coo_vals(:)
      type(wire_workspace), intent(inout), optional :: ws
      type(wire_coo_cache), intent(inout), optional :: coo_cache

      if (present(ws)) then
        if (ws%coo_cache_valid .and. HT_csr%nnz > 0) then
          call csr_set_values_from_coo(HT_csr, coo_idx, &
            ws%coo_to_csr(1:coo_idx), coo_vals(1:coo_idx))
        else
          call csr_build_from_coo_cached(HT_csr, Ntot, Ntot, coo_idx, &
            coo_rows(1:coo_idx), coo_cols(1:coo_idx), coo_vals(1:coo_idx), &
            ws%coo_to_csr)
          ws%coo_nnz_in = coo_idx
          ws%coo_cache_valid = .true.
        end if
      else if (present(coo_cache)) then
        if (coo_cache%initialized) then
          call csr_set_values_from_coo(HT_csr, coo_idx, &
            coo_cache%coo_to_csr(1:coo_idx), coo_vals(1:coo_idx))
        else
          call csr_build_from_coo_cached(HT_csr, Ntot, Ntot, coo_idx, &
            coo_rows(1:coo_idx), coo_cols(1:coo_idx), coo_vals(1:coo_idx), &
            coo_cache%coo_to_csr)
          coo_cache%coo_nnz_in = coo_idx
          coo_cache%initialized = .true.
        end if
      else
        if (coo_idx > 0) then
          call csr_build_from_coo(HT_csr, Ntot, Ntot, coo_idx, &
            coo_rows(1:coo_idx), coo_cols(1:coo_idx), coo_vals(1:coo_idx))
        else
          call csr_init(HT_csr, Ntot, Ntot)
        end if
      end if
    end subroutine finalize_coo_to_csr

    ! ==================================================================
    ! Finalizer: automatically called when a wire_workspace goes out of scope.
    ! Delegates to wire_workspace_free so existing manual frees remain valid.
    ! ==================================================================
    subroutine wire_workspace_finalize(ws)
      type(wire_workspace), intent(inout) :: ws
      call wire_workspace_free(ws)
    end subroutine wire_workspace_finalize

    ! ==================================================================
    ! Free the wire workspace: all CSR blocks and COO buffers.
    ! ==================================================================
    subroutine wire_workspace_free(ws)
      type(wire_workspace), intent(inout) :: ws

      call csr_free(ws%blk_Q)
      call csr_free(ws%blk_T)
      call csr_free(ws%blk_S)
      call csr_free(ws%blk_SC)
      call csr_free(ws%blk_R)
      call csr_free(ws%blk_RC)
      call csr_free(ws%blk_PZ)
      call csr_free(ws%blk_PP)
      call csr_free(ws%blk_PM)
      call csr_free(ws%blk_A)
      call csr_free(ws%blk_diff)
      call csr_free(ws%blk_temp)
      if (allocated(ws%coo_rows)) deallocate(ws%coo_rows)
      if (allocated(ws%coo_cols)) deallocate(ws%coo_cols)
      if (allocated(ws%coo_vals)) deallocate(ws%coo_vals)
      if (allocated(ws%diag_pos)) deallocate(ws%diag_pos)
      if (allocated(ws%diag_pos_A)) deallocate(ws%diag_pos_A)
      if (allocated(ws%scatter_S_14))  deallocate(ws%scatter_S_14)
      if (allocated(ws%scatter_S_15))  deallocate(ws%scatter_S_15)
      if (allocated(ws%scatter_PP_12)) deallocate(ws%scatter_PP_12)
      if (allocated(ws%scatter_PP_13)) deallocate(ws%scatter_PP_13)
      if (allocated(ws%scatter_R_16))  deallocate(ws%scatter_R_16)
      if (allocated(ws%scatter_R_11))  deallocate(ws%scatter_R_11)
      if (allocated(ws%coo_to_csr)) deallocate(ws%coo_to_csr)
      ws%coo_nnz_in = 0
      ws%coo_cache_valid = .false.
      ws%coo_capacity = 0
      ws%initialized = .false.
    end subroutine wire_workspace_free

    ! ==================================================================
    ! Finalizer: automatically called when a wire_coo_cache goes out of scope.
    ! Delegates to wire_coo_cache_free so existing manual frees remain valid.
    ! ==================================================================
    subroutine wire_coo_cache_finalize(cache)
      type(wire_coo_cache), intent(inout) :: cache
      call wire_coo_cache_free(cache)
    end subroutine wire_coo_cache_finalize

    ! ==================================================================
    ! Free the COO cache for symbolic assembly reuse.
    ! ==================================================================
    subroutine wire_coo_cache_free(cache)
      type(wire_coo_cache), intent(inout) :: cache

      if (allocated(cache%coo_to_csr)) deallocate(cache%coo_to_csr)
      cache%coo_nnz_in = 0
      cache%initialized = .false.
    end subroutine wire_coo_cache_free

end module hamiltonian_wire
