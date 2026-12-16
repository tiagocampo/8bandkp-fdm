module sparse_matrices

  ! ==============================================================================
  ! CSR sparse matrix type and utility routines for complex-valued sparse
  ! matrices.  Used for 2D quantum-wire Hamiltonian assembly (Phase 0b) and
  ! Kronecker product construction (Phase 0c).
  !
  ! Build strategy: caller collects COO triplets externally, then passes them
  ! to csr_build_from_coo which sorts, merges duplicates, and produces CSR.
  !
  ! All routines are library code -- no I/O.
  ! ==============================================================================

  use definitions, only: dp, iknd
  use, intrinsic :: iso_c_binding, only: c_associated, c_loc, c_ptr

  implicit none

  private
  public :: csr_matrix
  public :: csr_init, csr_free, csr_clone_structure, csr_build_from_coo
  public :: kron_dense_dense, kron_dense_eye, kron_eye_dense, kron_dense_dense_1d
  public :: csr_set_values_from_coo, csr_build_from_coo_cached
  public :: csr_add, csr_scale, csr_apply_variable_coeff
  public :: csr_find_diag_positions
  public :: csr_spmv
  public :: csr_conjugate_transpose, csr_conjugate_transpose_to_preallocated
  public :: csr_to_dense_work
  public :: extract_block_csr
  public :: dense_to_csr

  ! ------------------------------------------------------------------
  ! Compressed Sparse Row (CSR) matrix type for complex-valued
  ! sparse matrices.  1-based indexing throughout (compatible with
  ! MKL and LAPACK conventions used in this codebase).
  !
  ! rowptr(i) .. rowptr(i+1)-1  gives the range of entries in
  ! colind(:) and values(:) that belong to row i.
  ! ------------------------------------------------------------------
  type :: csr_matrix
    integer :: nrows = 0
    integer :: ncols = 0
    integer :: nnz   = 0
    complex(kind=dp), allocatable :: values(:)   ! (nnz)
    integer, allocatable          :: colind(:)   ! (nnz)
    integer, allocatable          :: rowptr(:)   ! (nrows+1)
    logical                       :: was_freed = .false.
  contains
    procedure :: free => csr_matrix_free_bound
    procedure :: clone_structure => csr_matrix_clone_structure_bound
    final :: csr_finalize
  end type csr_matrix

contains

  ! ==================================================================
  ! CSR basic utilities (Phase 0b)
  ! ==================================================================

  ! ------------------------------------------------------------------
  ! Initialize an empty CSR matrix with the given dimensions.
  ! Allocates rowptr(nrows+1) set to 1 (no entries), and zero-length
  ! values/colind arrays.
  ! ------------------------------------------------------------------
  subroutine csr_init(mat, nrows, ncols)
    type(csr_matrix), intent(out) :: mat
    integer, intent(in) :: nrows, ncols

    mat%nrows = nrows
    mat%ncols = ncols
    mat%nnz   = 0

    allocate(mat%rowptr(nrows + 1))
    mat%rowptr = 1   ! empty: all rows start at index 1

    allocate(mat%values(0))
    allocate(mat%colind(0))
  end subroutine csr_init

  ! ------------------------------------------------------------------
  ! Clone the sparsity structure (rowptr, colind) from src to dst.
  ! dst%values is allocated with the same size but set to zero.
  ! dst%nnz, nrows, ncols are copied from src.
  ! ------------------------------------------------------------------
  subroutine csr_clone_structure(src, dst)
    type(csr_matrix), intent(in)  :: src
    type(csr_matrix), intent(out) :: dst

    dst%nrows = src%nrows
    dst%ncols = src%ncols
    dst%nnz   = src%nnz

    allocate(dst%rowptr(size(src%rowptr)))
    dst%rowptr = src%rowptr

    allocate(dst%colind(src%nnz))
    dst%colind = src%colind

    allocate(dst%values(src%nnz))
    dst%values = cmplx(0.0_dp, 0.0_dp, kind=dp)
  end subroutine csr_clone_structure

  ! ------------------------------------------------------------------
  ! Type-bound wrapper: free all arrays in a CSR matrix.
  ! Delegates to the module-level csr_free subroutine.
  ! ------------------------------------------------------------------
  subroutine csr_matrix_free_bound(this)
    class(csr_matrix), intent(inout) :: this
    call csr_free(this)
  end subroutine csr_matrix_free_bound

  ! ------------------------------------------------------------------
  ! Type-bound wrapper: clone the sparsity structure (rowptr, colind)
  ! from this into dst.  dst%values is allocated but zeroed.
  ! Delegates to the module-level csr_clone_structure subroutine.
  ! ------------------------------------------------------------------
  subroutine csr_matrix_clone_structure_bound(this, dst)
    class(csr_matrix), intent(in)  :: this
    type(csr_matrix), intent(out)  :: dst
    call csr_clone_structure(this, dst)
  end subroutine csr_matrix_clone_structure_bound

  ! ------------------------------------------------------------------
  ! Finalizer: automatically called when a csr_matrix goes out of scope.
  ! Delegates to csr_free so existing manual frees remain valid.
  ! ------------------------------------------------------------------
  subroutine csr_finalize(mat)
    type(csr_matrix), intent(inout) :: mat
    call csr_free(mat)
  end subroutine csr_finalize

  ! ------------------------------------------------------------------
  ! Deallocate all arrays in a CSR matrix.
  ! ------------------------------------------------------------------
  subroutine csr_free(mat)
    type(csr_matrix), intent(inout) :: mat

    if (mat%was_freed) return
    mat%was_freed = .true.
    if (allocated(mat%values))  deallocate(mat%values)
    if (allocated(mat%colind))  deallocate(mat%colind)
    if (allocated(mat%rowptr))  deallocate(mat%rowptr)
    mat%nrows = 0
    mat%ncols = 0
    mat%nnz   = 0
  end subroutine csr_free

  ! ------------------------------------------------------------------
  ! Build a CSR matrix from COO (coordinate) triplets.
  !
  ! Input:
  !   nrows, ncols  -- matrix dimensions
  !   nnz_in        -- number of COO triplets supplied
  !   rows(1:nnz_in), cols(1:nnz_in) -- 1-based row/col indices
  !   vals(1:nnz_in)                  -- complex values
  !
  ! Output:
  !   mat -- CSR matrix with entries sorted by (row, col) and
  !          duplicate entries merged by summation.
  !
  ! Uses bottom-up merge sort O(N log N) to sort COO triplets by
  ! (row, col), then merges duplicates by summation.
  ! ------------------------------------------------------------------
  subroutine csr_build_from_coo(mat, nrows, ncols, nnz_in, rows, cols, vals)
    type(csr_matrix), intent(out) :: mat
    integer, intent(in) :: nrows, ncols, nnz_in
    integer, intent(in) :: rows(nnz_in), cols(nnz_in)
    complex(kind=dp), intent(in) :: vals(nnz_in)

    integer, allocatable :: idx(:), r_sorted(:), c_sorted(:)
    complex(kind=dp), allocatable :: v_sorted(:)
    integer :: i, nnz_final, row

    mat%nrows = nrows
    mat%ncols = ncols

    if (nnz_in == 0) then
      mat%nnz = 0
      allocate(mat%rowptr(nrows + 1))
      mat%rowptr = 1
      allocate(mat%values(0))
      allocate(mat%colind(0))
      return
    end if

      ! Build index array and sort by (row, col)
    allocate(idx(nnz_in))
    do i = 1, nnz_in
      idx(i) = i
    end do

    ! Merge sort of idx by (rows(idx), cols(idx))
    call merge_sort_coo(nnz_in, idx, rows, cols)

    ! Apply permutation and merge duplicates
    allocate(v_sorted(nnz_in))
    allocate(r_sorted(nnz_in))
    allocate(c_sorted(nnz_in))

    v_sorted(1) = vals(idx(1))
    r_sorted(1) = rows(idx(1))
    c_sorted(1) = cols(idx(1))
    nnz_final = 1

    do i = 2, nnz_in
      if (r_sorted(nnz_final) == rows(idx(i)) .and. &
          c_sorted(nnz_final) == cols(idx(i))) then
        ! Merge duplicate
        v_sorted(nnz_final) = v_sorted(nnz_final) + vals(idx(i))
      else
        nnz_final = nnz_final + 1
        r_sorted(nnz_final) = rows(idx(i))
        c_sorted(nnz_final) = cols(idx(i))
        v_sorted(nnz_final) = vals(idx(i))
      end if
    end do

    ! Build CSR arrays
    mat%nnz = nnz_final
    allocate(mat%values(nnz_final))
    allocate(mat%colind(nnz_final))
    allocate(mat%rowptr(nrows + 1))

    mat%values(1:nnz_final) = v_sorted(1:nnz_final)
    mat%colind(1:nnz_final) = c_sorted(1:nnz_final)

    ! Build rowptr: scan sorted row indices
    mat%rowptr = nnz_final + 1  ! sentinel
    do i = 1, nnz_final
      row = r_sorted(i)
      if (mat%rowptr(row) > i) mat%rowptr(row) = i
    end do
    mat%rowptr(nrows + 1) = nnz_final + 1

    ! Fill any empty rows: rowptr(row) should equal rowptr(row+1)
    do row = nrows, 1, -1
      if (mat%rowptr(row) == nnz_final + 1) then
        mat%rowptr(row) = mat%rowptr(row + 1)
      end if
    end do

    deallocate(idx, v_sorted, r_sorted, c_sorted)
  end subroutine csr_build_from_coo

  ! ------------------------------------------------------------------
  ! Build a CSR matrix from COO triplets AND save the COO-to-CSR
  ! mapping for subsequent fast value updates.
  !
  ! Same as csr_build_from_coo but additionally produces coo_to_csr
  ! array: for each input COO index i (1..nnz_in), coo_to_csr(i) gives
  ! the final CSR position after sort and duplicate merging.  Multiple
  ! COO entries that merge into the same CSR position share the same
  ! mapping value.
  !
  ! Use the saved mapping with csr_set_values_from_coo for O(NNZ) value
  ! updates on subsequent k-points (no sort needed).
  ! ------------------------------------------------------------------
  subroutine csr_build_from_coo_cached(mat, nrows, ncols, nnz_in, rows, cols, &
      vals, coo_to_csr)
    type(csr_matrix), intent(out) :: mat
    integer, intent(in) :: nrows, ncols, nnz_in
    integer, intent(in) :: rows(nnz_in), cols(nnz_in)
    complex(kind=dp), intent(in) :: vals(nnz_in)
    integer, intent(out), allocatable :: coo_to_csr(:)

    integer, allocatable :: idx(:), r_sorted(:), c_sorted(:)
    complex(kind=dp), allocatable :: v_sorted(:)
    integer :: i, nnz_final, row

    mat%nrows = nrows
    mat%ncols = ncols

    if (nnz_in == 0) then
      mat%nnz = 0
      allocate(mat%rowptr(nrows + 1))
      mat%rowptr = 1
      allocate(mat%values(0))
      allocate(mat%colind(0))
      allocate(coo_to_csr(0))
      return
    end if

    ! Build index array and sort by (row, col)
    allocate(idx(nnz_in))
    do i = 1, nnz_in
      idx(i) = i
    end do
    call merge_sort_coo(nnz_in, idx, rows, cols)

    ! Apply permutation and merge duplicates, tracking the mapping
    allocate(v_sorted(nnz_in))
    allocate(r_sorted(nnz_in))
    allocate(c_sorted(nnz_in))
    allocate(coo_to_csr(nnz_in))

    v_sorted(1) = vals(idx(1))
    r_sorted(1) = rows(idx(1))
    c_sorted(1) = cols(idx(1))
    coo_to_csr(idx(1)) = 1
    nnz_final = 1

    do i = 2, nnz_in
      if (r_sorted(nnz_final) == rows(idx(i)) .and. &
          c_sorted(nnz_final) == cols(idx(i))) then
        ! Merge duplicate -- map to same CSR position
        v_sorted(nnz_final) = v_sorted(nnz_final) + vals(idx(i))
        coo_to_csr(idx(i)) = nnz_final
      else
        nnz_final = nnz_final + 1
        r_sorted(nnz_final) = rows(idx(i))
        c_sorted(nnz_final) = cols(idx(i))
        v_sorted(nnz_final) = vals(idx(i))
        coo_to_csr(idx(i)) = nnz_final
      end if
    end do

    ! Build CSR arrays
    mat%nnz = nnz_final
    allocate(mat%values(nnz_final))
    allocate(mat%colind(nnz_final))
    allocate(mat%rowptr(nrows + 1))

    mat%values(1:nnz_final) = v_sorted(1:nnz_final)
    mat%colind(1:nnz_final) = c_sorted(1:nnz_final)

    ! Build rowptr
    mat%rowptr = nnz_final + 1  ! sentinel
    do i = 1, nnz_final
      row = r_sorted(i)
      if (mat%rowptr(row) > i) mat%rowptr(row) = i
    end do
    mat%rowptr(nrows + 1) = nnz_final + 1

    ! Fill any empty rows
    do row = nrows, 1, -1
      if (mat%rowptr(row) == nnz_final + 1) then
        mat%rowptr(row) = mat%rowptr(row + 1)
      end if
    end do

    deallocate(idx, v_sorted, r_sorted, c_sorted)
  end subroutine csr_build_from_coo_cached

  ! ------------------------------------------------------------------
  ! Fast value update of an existing CSR matrix using a cached mapping.
  !
  ! Given new COO values and the coo_to_csr mapping saved by
  ! csr_build_from_coo_cached, this routine accumulates values into
  ! mat%values in O(NNZ_in) time with no sorting.
  !
  ! The CSR structure (rowptr, colind) is NOT modified.  The caller
  ! must ensure the same COO sparsity pattern as the original build.
  ! ------------------------------------------------------------------
  subroutine csr_set_values_from_coo(mat, nnz_in, coo_to_csr, vals)
    type(csr_matrix), intent(inout) :: mat
    integer, intent(in) :: nnz_in
    integer, intent(in) :: coo_to_csr(nnz_in)
    complex(kind=dp), intent(in) :: vals(nnz_in)

    integer :: i, csr_pos

    ! Zero out all values first (they will be re-accumulated)
    mat%values = cmplx(0.0_dp, 0.0_dp, kind=dp)

    ! Accumulate each COO entry into its mapped CSR position
    do i = 1, nnz_in
      csr_pos = coo_to_csr(i)
      if (csr_pos >= 1 .and. csr_pos <= mat%nnz) then
        mat%values(csr_pos) = mat%values(csr_pos) + vals(i)
      else
        print *, 'ERROR: csr_set_values_from_coo: csr_pos out of range:', csr_pos, &
          ' (nnz=', mat%nnz, ', coo index=', i, ')'
        error stop 'csr_set_values_from_coo: COO->CSR index mapping fell out of valid range'
      end if
    end do
  end subroutine csr_set_values_from_coo

  ! ==================================================================
  ! Private sort helper
  ! ==================================================================

  ! ------------------------------------------------------------------
  ! Bottom-up merge sort of index array idx by key (rows(idx), cols(idx)).
  !
  ! Stable sort: equal keys preserve their original relative order,
  ! which is required for correct duplicate merging afterwards.
  !
  ! Uses a workspace array of the same size as idx for the merge step.
  ! Complexity: O(N log N) where N = nnz.
  ! ------------------------------------------------------------------
  subroutine merge_sort_coo(nnz, idx, rows, cols)
    integer, intent(in)    :: nnz
    integer, intent(inout) :: idx(nnz)
    integer, intent(in)    :: rows(nnz)
    integer, intent(in)    :: cols(nnz)

    integer, allocatable :: work(:)
    integer :: width, start, mid, finish, i, j, k

    if (nnz <= 1) return

    allocate(work(nnz))

    ! Bottom-up merge sort: merge sub-arrays of doubling width
    width = 1
    do while (width < nnz)
      ! Merge pairs of adjacent runs [start:mid] and [mid+1:finish]
      start = 1
      do while (start <= nnz)
        mid = min(start + width - 1, nnz)
        finish = min(start + 2*width - 1, nnz)

        if (mid < finish) then
          ! Merge idx(start:mid) and idx(mid+1:finish) into work
          i = start
          j = mid + 1
          k = start
          do while (i <= mid .and. j <= finish)
            if (rows(idx(i)) < rows(idx(j))) then
              work(k) = idx(i); i = i + 1
            else if (rows(idx(i)) > rows(idx(j))) then
              work(k) = idx(j); j = j + 1
            else
              ! Same row -- compare columns
              if (cols(idx(i)) <= cols(idx(j))) then
                work(k) = idx(i); i = i + 1
              else
                work(k) = idx(j); j = j + 1
              end if
            end if
            k = k + 1
          end do

          ! Copy remaining elements from left run
          do while (i <= mid)
            work(k) = idx(i); i = i + 1; k = k + 1
          end do

          ! Copy remaining elements from right run
          do while (j <= finish)
            work(k) = idx(j); j = j + 1; k = k + 1
          end do

          ! Copy back from work to idx
          idx(start:finish) = work(start:finish)
        end if

        start = start + 2*width
      end do

      width = width * 2
    end do

    deallocate(work)
  end subroutine merge_sort_coo

  ! ==================================================================
  ! Kronecker product routines (Phase 0c)
  ! ==================================================================

  ! ------------------------------------------------------------------
  ! Kronecker product of two dense complex matrices, result in CSR.
  !
  ! C = A (x) B   where A is (na1 x na2) and B is (nb1 x nb2).
  !
  ! Result C is (na1*nb1 x na2*nb2).  Only entries with |value| >=
  ! tol are stored.  Memory is allocated in a single pass after
  ! counting nonzeros.
  !
  ! Algorithm: for each (i,j) in A and (k,l) in B, the output entry
  !   C((i-1)*nb1+k, (j-1)*nb2+l) = A(i,j) * B(k,l)
  ! is stored if |A(i,j) * B(k,l)| >= tol.
  ! ------------------------------------------------------------------
  subroutine kron_dense_dense(A, na1, na2, B, nb1, nb2, C, tol)
    integer, intent(in) :: na1, na2
    complex(kind=dp), intent(in) :: A(na1, na2)
    integer, intent(in) :: nb1, nb2
    complex(kind=dp), intent(in) :: B(nb1, nb2)
    type(csr_matrix), intent(out) :: C
    real(kind=dp), intent(in), optional :: tol

    real(kind=dp) :: threshold
    integer :: nc1, nc2, i, j, k, l, nnz_est, idx_c
    integer :: row_c, col_c
    complex(kind=dp) :: val_prod
    real(kind=dp) :: abs_prod

    integer, allocatable :: rows_coo(:), cols_coo(:)
    complex(kind=dp), allocatable :: vals_coo(:)

    threshold = 1.0e-15_dp
    if (present(tol)) threshold = tol

    nc1 = na1 * nb1
    nc2 = na2 * nb2

    ! First pass: count nonzeros to allocate exactly
    nnz_est = 0
    do j = 1, na2
      do i = 1, na1
        if (abs(A(i, j)) < threshold) cycle
        do l = 1, nb2
          do k = 1, nb1
            if (abs(B(k, l)) < threshold) cycle
            abs_prod = abs(A(i, j)) * abs(B(k, l))
            if (abs_prod >= threshold) nnz_est = nnz_est + 1
          end do
        end do
      end do
    end do

    if (nnz_est == 0) then
      call csr_init(C, nc1, nc2)
      return
    end if

    ! Allocate COO arrays
    allocate(rows_coo(nnz_est))
    allocate(cols_coo(nnz_est))
    allocate(vals_coo(nnz_est))

    ! Second pass: fill COO triplets
    idx_c = 0
    do j = 1, na2
      do i = 1, na1
        if (abs(A(i, j)) < threshold) cycle
        do l = 1, nb2
          do k = 1, nb1
            if (abs(B(k, l)) < threshold) cycle
            val_prod = A(i, j) * B(k, l)
            if (abs(val_prod) < threshold) cycle
            idx_c = idx_c + 1
            row_c = (i - 1) * nb1 + k
            col_c = (j - 1) * nb2 + l
            rows_coo(idx_c) = row_c
            cols_coo(idx_c) = col_c
            vals_coo(idx_c) = val_prod
          end do
        end do
      end do
    end do

    ! Build CSR from COO (sorts and merges duplicates)
    call csr_build_from_coo(C, nc1, nc2, idx_c, rows_coo(1:idx_c), &
                            cols_coo(1:idx_c), vals_coo(1:idx_c))

    deallocate(rows_coo, cols_coo, vals_coo)
  end subroutine kron_dense_dense

  ! ------------------------------------------------------------------
  ! Kronecker product A (x) I_n  where I_n is the n x n identity.
  !
  ! A is a dense (na x na) matrix.  Result C is (na*n x na*n) in CSR.
  !
  ! This is efficient: only nnz(A) blocks of size (n x n) are produced,
  ! but since I_n is diagonal, each block contributes exactly one entry
  ! per A nonzero per identity row.  Total nnz = nnz(A) * n_eye
  ! (entries above threshold).
  !
  ! C((i-1)*n+k, (j-1)*n+k) = A(i,j)  for k = 1..n
  ! ------------------------------------------------------------------
  subroutine kron_dense_eye(A, na, n_eye, C, tol)
    integer, intent(in) :: na, n_eye
    complex(kind=dp), intent(in) :: A(na, na)
    type(csr_matrix), intent(out) :: C
    real(kind=dp), intent(in), optional :: tol

    real(kind=dp) :: threshold
    integer :: nc, i, j, k, idx_c
    integer :: row_c, col_c

    integer, allocatable :: rows_coo(:), cols_coo(:)
    complex(kind=dp), allocatable :: vals_coo(:)

    threshold = 1.0e-15_dp
    if (present(tol)) threshold = tol

    nc = na * n_eye

    ! Count nonzeros
    idx_c = 0
    do j = 1, na
      do i = 1, na
        if (abs(A(i, j)) >= threshold) then
          idx_c = idx_c + n_eye
        end if
      end do
    end do

    if (idx_c == 0) then
      call csr_init(C, nc, nc)
      return
    end if

    ! Fill COO
    allocate(rows_coo(idx_c))
    allocate(cols_coo(idx_c))
    allocate(vals_coo(idx_c))

    idx_c = 0
    do j = 1, na
      do i = 1, na
        if (abs(A(i, j)) < threshold) cycle
        do k = 1, n_eye
          idx_c = idx_c + 1
          row_c = (i - 1) * n_eye + k
          col_c = (j - 1) * n_eye + k
          rows_coo(idx_c) = row_c
          cols_coo(idx_c) = col_c
          vals_coo(idx_c) = A(i, j)
        end do
      end do
    end do

    call csr_build_from_coo(C, nc, nc, idx_c, rows_coo, cols_coo, vals_coo)

    deallocate(rows_coo, cols_coo, vals_coo)
  end subroutine kron_dense_eye

  ! ------------------------------------------------------------------
  ! Kronecker product I_n (x) B  where I_n is the n x n identity.
  !
  ! B is a dense (nb1 x nb2) matrix.  Result C is (n*nb1 x n*nb2) in CSR.
  !
  ! This places a copy of B at each diagonal block:
  !   C((s-1)*nb1+i, (s-1)*nb2+j) = B(i,j)  for s = 1..n
  !
  ! Total nnz = n * nnz(B) (entries above threshold).
  ! ------------------------------------------------------------------
  subroutine kron_eye_dense(n_eye, B, nb1, nb2, C, tol)
    integer, intent(in) :: n_eye, nb1, nb2
    complex(kind=dp), intent(in) :: B(nb1, nb2)
    type(csr_matrix), intent(out) :: C
    real(kind=dp), intent(in), optional :: tol

    real(kind=dp) :: threshold
    integer :: nc1, nc2, i, j, s, idx_c, nnz_B
    integer :: row_c, col_c

    integer, allocatable :: rows_coo(:), cols_coo(:)
    complex(kind=dp), allocatable :: vals_coo(:)

    threshold = 1.0e-15_dp
    if (present(tol)) threshold = tol

    nc1 = n_eye * nb1
    nc2 = n_eye * nb2

    ! Count nonzeros in B first
    nnz_B = 0
    do j = 1, nb2
      do i = 1, nb1
        if (abs(B(i, j)) >= threshold) nnz_B = nnz_B + 1
      end do
    end do

    idx_c = n_eye * nnz_B

    if (idx_c == 0) then
      call csr_init(C, nc1, nc2)
      return
    end if

    ! Fill COO: for each diagonal block s, copy nonzeros of B
    allocate(rows_coo(idx_c))
    allocate(cols_coo(idx_c))
    allocate(vals_coo(idx_c))

    idx_c = 0
    do s = 1, n_eye
      do j = 1, nb2
        do i = 1, nb1
          if (abs(B(i, j)) < threshold) cycle
          idx_c = idx_c + 1
          row_c = (s - 1) * nb1 + i
          col_c = (s - 1) * nb2 + j
          rows_coo(idx_c) = row_c
          cols_coo(idx_c) = col_c
          vals_coo(idx_c) = B(i, j)
        end do
      end do
    end do

    call csr_build_from_coo(C, nc1, nc2, idx_c, rows_coo, cols_coo, vals_coo)

    deallocate(rows_coo, cols_coo, vals_coo)
  end subroutine kron_eye_dense

  ! ------------------------------------------------------------------
  ! Kronecker product of two 1D dense arrays (treated as vectors)
  ! producing a 2D CSR matrix.
  !
  ! A is a complex array of length na, B is a complex array of length nb.
  ! The result C is (na x nb) where C(i, j) = A(i) * B(j), stored in
  ! CSR format.  Used for building outer products from 1D FD operators.
  !
  ! This is the outer product: C = A * B^T  (rank-1 Kronecker).
  ! ------------------------------------------------------------------
  subroutine kron_dense_dense_1d(A, na, B, nb, C, tol)
    integer, intent(in) :: na
    complex(kind=dp), intent(in) :: A(na)
    integer, intent(in) :: nb
    complex(kind=dp), intent(in) :: B(nb)
    type(csr_matrix), intent(out) :: C
    real(kind=dp), intent(in), optional :: tol

    real(kind=dp) :: threshold
    integer :: i, j, idx_c
    complex(kind=dp) :: val_prod

    integer, allocatable :: rows_coo(:), cols_coo(:)
    complex(kind=dp), allocatable :: vals_coo(:)

    threshold = 1.0e-15_dp
    if (present(tol)) threshold = tol

    ! Count nonzeros
    idx_c = 0
    do j = 1, nb
      if (abs(B(j)) < threshold) cycle
      do i = 1, na
        if (abs(A(i)) < threshold) cycle
        val_prod = A(i) * B(j)
        if (abs(val_prod) >= threshold) idx_c = idx_c + 1
      end do
    end do

    if (idx_c == 0) then
      call csr_init(C, na, nb)
      return
    end if

    ! Fill COO
    allocate(rows_coo(idx_c))
    allocate(cols_coo(idx_c))
    allocate(vals_coo(idx_c))

    idx_c = 0
    do j = 1, nb
      if (abs(B(j)) < threshold) cycle
      do i = 1, na
        if (abs(A(i)) < threshold) cycle
        val_prod = A(i) * B(j)
        if (abs(val_prod) < threshold) cycle
        idx_c = idx_c + 1
        rows_coo(idx_c) = i
        cols_coo(idx_c) = j
        vals_coo(idx_c) = val_prod
      end do
    end do

    call csr_build_from_coo(C, na, nb, idx_c, rows_coo(1:idx_c), &
                            cols_coo(1:idx_c), vals_coo(1:idx_c))

    deallocate(rows_coo, cols_coo, vals_coo)
  end subroutine kron_dense_dense_1d

  ! ==================================================================
  ! CSR arithmetic routines (Phase 1b)
  ! ==================================================================

  ! ------------------------------------------------------------------
  ! Add two CSR matrices: C = alpha*A + beta*B.
  ! A and B must have the same dimensions.  C is newly allocated.
  ! Uses COO accumulation: sparsifies union of sparsity patterns.
  ! ------------------------------------------------------------------
  subroutine csr_add(A, B, C, alpha, beta)
    type(csr_matrix), intent(in), target  :: A, B
    type(csr_matrix), intent(out), target :: C
    complex(kind=dp), intent(in), optional :: alpha, beta
    complex(kind=dp) :: sa, sb

    integer :: nnz_est, idx_c, i, row, k
    integer, allocatable :: rows_coo(:), cols_coo(:)
    complex(kind=dp), allocatable :: vals_coo(:)

    ! Guard against self-aliasing: C must not be the same as A or B
    if (transfer(c_loc(C), 0_iknd) == transfer(c_loc(A), 0_iknd) .or. &
        transfer(c_loc(C), 0_iknd) == transfer(c_loc(B), 0_iknd)) then
      print *, 'ERROR: csr_add self-aliasing detected'
      error stop 'csr_add: self-aliasing detected (output C cannot alias input A or B)'
    end if

    sa = cmplx(1.0_dp, 0.0_dp, kind=dp)
    sb = cmplx(1.0_dp, 0.0_dp, kind=dp)
    if (present(alpha)) sa = alpha
    if (present(beta))  sb = beta

    nnz_est = A%nnz + B%nnz

    if (nnz_est == 0) then
      call csr_init(C, A%nrows, A%ncols)
      return
    end if

    allocate(rows_coo(nnz_est))
    allocate(cols_coo(nnz_est))
    allocate(vals_coo(nnz_est))

    idx_c = 0

    ! Entries from A
    do row = 1, A%nrows
      do k = A%rowptr(row), A%rowptr(row + 1) - 1
        idx_c = idx_c + 1
        rows_coo(idx_c) = row
        cols_coo(idx_c) = A%colind(k)
        vals_coo(idx_c) = sa * A%values(k)
      end do
    end do

    ! Entries from B
    do row = 1, B%nrows
      do k = B%rowptr(row), B%rowptr(row + 1) - 1
        idx_c = idx_c + 1
        rows_coo(idx_c) = row
        cols_coo(idx_c) = B%colind(k)
        vals_coo(idx_c) = sb * B%values(k)
      end do
    end do

    call csr_build_from_coo(C, A%nrows, A%ncols, idx_c, &
      rows_coo(1:idx_c), cols_coo(1:idx_c), vals_coo(1:idx_c))

    deallocate(rows_coo, cols_coo, vals_coo)
  end subroutine csr_add

  ! ------------------------------------------------------------------
  ! Scale a CSR matrix by a complex scalar: result = scale * A.
  ! Copies A's structure and multiplies all values by scale.
  ! ------------------------------------------------------------------
  subroutine csr_scale(A, result_mat, scale)
    type(csr_matrix), intent(in)  :: A
    type(csr_matrix), intent(out) :: result_mat
    complex(kind=dp), intent(in)  :: scale

    result_mat%nrows = A%nrows
    result_mat%ncols = A%ncols
    result_mat%nnz   = A%nnz

    allocate(result_mat%rowptr(A%nrows + 1))
    allocate(result_mat%colind(A%nnz))
    allocate(result_mat%values(A%nnz))

    result_mat%rowptr = A%rowptr
    result_mat%colind = A%colind
    result_mat%values = A%values * scale
  end subroutine csr_scale

  ! ------------------------------------------------------------------
  ! Find diagonal entry positions in a CSR matrix.
  !
  ! For each row i, scans colind(rowptr(i)..rowptr(i+1)-1) to find the
  ! column index equal to i (the diagonal entry).  Returns diag_pos(i)
  ! = the CSR index k such that colind(k) == i.
  !
  ! Stops with an error if any row lacks a diagonal entry.
  ! ------------------------------------------------------------------
  subroutine csr_find_diag_positions(mat, diag_pos)
    type(csr_matrix), intent(in)  :: mat
    integer, intent(out) :: diag_pos(mat%nrows)

    integer :: i, k

    diag_pos = 0
    do i = 1, mat%nrows
      do k = mat%rowptr(i), mat%rowptr(i + 1) - 1
        if (mat%colind(k) == i) then
          diag_pos(i) = k
          exit
        end if
      end do
    end do
    if (any(diag_pos == 0)) then
      print *, 'ERROR: csr_find_diag_positions: no diagonal entry for some rows'
      error stop 'csr_find_diag_positions: CSR matrix has no structural diagonal in at least one row'
    end if
  end subroutine csr_find_diag_positions

  ! ------------------------------------------------------------------
  ! Apply variable coefficient (element-wise row scaling) to a CSR
  ! matrix: result(i,j) = -profile(i) * w(i,j) * A(i,j).
  !
  ! The profile array has length A%nrows.  Each row i of A is scaled
  ! by -profile(i).  The negative sign follows the convention in the
  ! 1D applyVariableCoeff (kpterms = -profile * FD).
  !
  ! Optional cell_volume: each row is additionally scaled by
  ! cell_volume(i), giving the box-integration weight for a 2D
  ! Laplacian with cut cells.  Zero-volume rows produce zero entries.
  !
  ! Optional face fractions (face_frac_x, face_frac_y, grid_nx):
  ! When all three are present, each nonzero is further scaled by the
  ! face fraction corresponding to its connection direction.  This
  ! implements the cut-cell box-integration weighting from the design
  ! doc (section 3.4):
  !
  !   For a 2D grid with column-major flat index ij = (iy-1)*nx + ix:
  ! FD2 uses both traces of the same interface (positive face of the
  ! lower index and negative face of the higher index). Wider stencils
  ! retain the directional row average. With faces active the diagonal
  ! balances the off-diagonal entries, including at the boundary.
  ! ------------------------------------------------------------------
  subroutine csr_apply_variable_coeff(A, profile, result_mat, cell_volume, &
      face_frac_x, face_frac_y, grid_nx, fd_order)
    type(csr_matrix), intent(in)  :: A
    real(kind=dp), intent(in)     :: profile(:)     ! (A%nrows)
    type(csr_matrix), intent(out) :: result_mat
    real(kind=dp), intent(in), optional :: cell_volume(:)  ! (A%nrows)
    real(kind=dp), intent(in), optional :: face_frac_x(:,:)  ! (ngrid, 2)
    real(kind=dp), intent(in), optional :: face_frac_y(:,:)  ! (ngrid, 2)
    integer, intent(in), optional :: grid_nx, fd_order

    integer :: i, k, row, col, nnz_out, nx_grid
    integer :: col_offset, abs_offset, row_band, col_band
    real(kind=dp) :: scale, ff_scale, coeff
    logical :: use_face_frac, shared_face
    integer, allocatable :: rows_coo(:), cols_coo(:)
    complex(kind=dp), allocatable :: vals_coo(:)

    shared_face = .false.
    if (present(fd_order)) shared_face = fd_order == 2
    nnz_out = A%nnz

    if (nnz_out == 0) then
      call csr_init(result_mat, A%nrows, A%ncols)
      return
    end if

    ! Determine whether to apply face fraction weighting
    use_face_frac = present(face_frac_x) .and. present(face_frac_y) .and. &
                    present(grid_nx)
    if (use_face_frac) then
      nx_grid = grid_nx
    end if

    allocate(rows_coo(nnz_out))
    allocate(cols_coo(nnz_out))
    allocate(vals_coo(nnz_out))

    ! Two-pass approach when face fractions are active:
    !   Pass 1: compute weighted off-diagonal entries, track diagonal position
    !           and accumulate the negative sum for row-sum = 0.
    !   Pass 2: set diagonal as negative sum of off-diagonals.
    !
    ! Without face fractions (or for interior cells where all ff = 1), the
    ! result is identical to the original formula.  For boundary cells with
    ! fractional face areas, the two-pass approach guarantees exact row-sum
    ! conservation, which is required for box-integration accuracy.

    k = 0
    do row = 1, A%nrows
      scale = -profile(row)
      if (present(cell_volume)) then
        if (cell_volume(row) > 0.0_dp) then
          scale = scale * cell_volume(row)
        else
          scale = 0.0_dp
        end if
      end if

      ! A zero local profile can still have a nonzero bond average. Both
      ! ends of an FD2 bond must apply the same aperture, even when closed.
      if (use_face_frac .and. (shared_face .or. scale /= 0.0_dp)) then
        ! --- Two-pass: first off-diagonals, then diagonal from row-sum ---
        block
          real(kind=dp) :: diag_sum
          integer :: diag_k

          diag_sum = 0.0_dp
          diag_k = 0

          ! Pass 1: off-diagonal entries
          do i = A%rowptr(row), A%rowptr(row + 1) - 1
            col = A%colind(i)
            col_offset = col - row

            if (col_offset == 0) then
              ! Save diagonal position, skip for now
              diag_k = k + 1
              cycle
            end if

            abs_offset = abs(col_offset)
            ff_scale = 1.0_dp
            row_band = (row - 1) / nx_grid   ! 0-based y-index
            col_band = (col - 1) / nx_grid
            if (shared_face .and. row_band == col_band .and. abs_offset == 1) then
              ff_scale = 0.5_dp * (face_frac_x(min(row,col),2) + face_frac_x(max(row,col),1))
            else if (shared_face .and. abs_offset == nx_grid) then
              ff_scale = 0.5_dp * (face_frac_y(min(row,col),2) + face_frac_y(max(row,col),1))
            else if (row_band == col_band) then
              ! Same y-band: x-direction connection
              ff_scale = (face_frac_x(row, 1) + face_frac_x(row, 2)) * 0.5_dp
            else if (abs_offset == nx_grid .or. &
                     mod(abs_offset, nx_grid) == 0) then
              ! Different y-band: y-direction connection
              ff_scale = (face_frac_y(row, 1) + face_frac_y(row, 2)) * 0.5_dp
            end if

            coeff = 0.5_dp * (profile(row) + profile(col))
            if (present(cell_volume)) coeff = coeff * cell_volume(row)
            k = k + 1
            rows_coo(k) = row
            cols_coo(k) = col
            vals_coo(k) = -coeff * ff_scale * A%values(i)
            diag_sum = diag_sum + real(vals_coo(k), kind=dp)
          end do

          ! Pass 2: set diagonal as negative sum of off-diagonals (row-sum = 0)
          if (diag_k > 0) then
            k = k + 1
            rows_coo(k) = row
            cols_coo(k) = row
            vals_coo(k) = cmplx(-diag_sum, 0.0_dp, kind=dp)
          end if
        end block
      else
        ! --- No face fractions: preserve hard-wall diagonals and average
        ! material coefficients on off-diagonal connections.  The averaging
        ! keeps heterogeneous derivative operators compatible with Hermitian
        ! eigensolvers that read only one matrix triangle.
        do i = A%rowptr(row), A%rowptr(row + 1) - 1
          col = A%colind(i)
          if (col == row) then
            coeff = profile(row)
          else
            coeff = 0.5_dp * (profile(row) + profile(col))
          end if
          if (present(cell_volume)) coeff = coeff * cell_volume(row)
          k = k + 1
          rows_coo(k) = row
          cols_coo(k) = col
          vals_coo(k) = -coeff * A%values(i)
        end do
      end if
    end do

    call csr_build_from_coo(result_mat, A%nrows, A%ncols, k, &
      rows_coo(1:k), cols_coo(1:k), vals_coo(1:k))

    deallocate(rows_coo, cols_coo, vals_coo)
  end subroutine csr_apply_variable_coeff

  ! ==================================================================
  ! CSR SpMV: y = alpha*A*x + beta*y
  ! ==================================================================

  ! ------------------------------------------------------------------
  ! Sparse matrix-vector multiply: y = alpha * A * x + beta * y
  !
  ! A is a csr_matrix, x is a vector of length A%ncols, y is a vector
  ! of length A%nrows.  Computes the standard CSR SpMV with optional
  ! alpha/beta scaling.  OpenMP-parallelized over rows.
  ! ------------------------------------------------------------------
  subroutine csr_spmv(A, x, y, alpha, beta)
    type(csr_matrix), intent(in)    :: A
    complex(kind=dp), intent(in)    :: x(:)
    complex(kind=dp), intent(inout) :: y(:)
    complex(kind=dp), intent(in)    :: alpha, beta

    integer :: row, k
    complex(kind=dp) :: dot

    !$omp parallel do private(row, k, dot) schedule(static)
    do row = 1, A%nrows
      dot = cmplx(0.0_dp, 0.0_dp, kind=dp)
      do k = A%rowptr(row), A%rowptr(row + 1) - 1
        dot = dot + A%values(k) * x(A%colind(k))
      end do
      if (beta == cmplx(0.0_dp, 0.0_dp, kind=dp)) then
        y(row) = alpha * dot
      else
        y(row) = alpha * dot + beta * y(row)
      end if
    end do
    !$omp end parallel do

  end subroutine csr_spmv

  ! ==================================================================
  ! CSR conjugate transpose utilities
  ! ==================================================================

  ! ------------------------------------------------------------------
  ! Compute the conjugate transpose AH = A^H of a CSR matrix.
  !
  ! Swaps rows and columns and conjugates the values.  The result is
  ! built via COO to ensure a valid sorted CSR structure.
  ! ------------------------------------------------------------------
  subroutine csr_conjugate_transpose(A, AH)
    type(csr_matrix), intent(in)  :: A
    type(csr_matrix), intent(out) :: AH

    integer :: row, k
    integer, allocatable :: rows_coo(:), cols_coo(:)
    complex(kind=dp), allocatable :: vals_coo(:)

    if (A%nnz == 0) then
      call csr_init(AH, A%ncols, A%nrows)
      return
    end if

    allocate(rows_coo(A%nnz), cols_coo(A%nnz), vals_coo(A%nnz))
    do row = 1, A%nrows
      do k = A%rowptr(row), A%rowptr(row + 1) - 1
        rows_coo(k) = A%colind(k)
        cols_coo(k) = row
        vals_coo(k) = conjg(A%values(k))
      end do
    end do

    call csr_build_from_coo(AH, A%ncols, A%nrows, A%nnz, rows_coo, cols_coo, vals_coo)
    deallocate(rows_coo, cols_coo, vals_coo)
  end subroutine csr_conjugate_transpose

  ! ------------------------------------------------------------------
  ! Write conjugate transpose of A into a pre-allocated AH.
  !
  ! AH must already have the correct sparsity structure (rowptr, colind,
  ! nnz) matching A^H.  Uses binary search to locate each transposed
  ! entry in AH's sorted CSR structure.
  ! ------------------------------------------------------------------
  subroutine csr_conjugate_transpose_to_preallocated(A, AH)
    type(csr_matrix), intent(in)    :: A
    type(csr_matrix), intent(inout) :: AH

    integer :: row, k, col, lo, hi, mid

    AH%values = cmplx(0.0_dp, 0.0_dp, kind=dp)
    do row = 1, A%nrows
      do k = A%rowptr(row), A%rowptr(row + 1) - 1
        col = A%colind(k)
        ! Binary search for (col, row) in AH's sorted CSR structure
        lo = AH%rowptr(col)
        hi = AH%rowptr(col + 1) - 1
        do while (lo <= hi)
          mid = (lo + hi) / 2
          if (AH%colind(mid) == row) then
            AH%values(mid) = conjg(A%values(k))
            exit
          else if (AH%colind(mid) < row) then
            lo = mid + 1
          else
            hi = mid - 1
          end if
        end do
      end do
    end do
  end subroutine csr_conjugate_transpose_to_preallocated

  ! ==================================================================
  ! CSR -> dense extraction (utility; lives with CSR helpers per DRY).
  ! Moved from spectral_bdg_wire.f90 and eigensolver.f90 in Task 3.2.
  ! ==================================================================
  subroutine csr_to_dense_work(H_csr, A, N)
    ! CSR -> dense extraction (utility; lives with CSR helpers per DRY).
    ! Moved from spectral_bdg_wire.f90 and eigensolver.f90 in Task 3.2.
    !
    ! Pointer caching per MEMORY `codebase-doc-drift-prevention`:
    ! gfortran -O3 may emit array temporaries for derived-type component
    ! access in tight CSR-traversal inner loops. Declaring H_csr as `target`
    ! makes its allocatable components target-accessible; pointer association
    ! then reads the storage directly without temporaries.
    type(csr_matrix), target, intent(in) :: H_csr
    integer, intent(in) :: N
    complex(kind=dp), intent(out) :: A(N, N)
    integer, pointer :: rowptr_(:) => null(), colind_(:) => null()
    complex(kind=dp), pointer :: vals_(:) => null()
    integer :: row, k

    rowptr_ => H_csr%rowptr
    colind_ => H_csr%colind
    vals_ => H_csr%values

    A = cmplx(0.0_dp, 0.0_dp, kind=dp)
    do row = 1, N
      do k = rowptr_(row), rowptr_(row + 1) - 1
        A(row, colind_(k)) = vals_(k)
      end do
    end do
  end subroutine csr_to_dense_work

  ! ==================================================================
  ! Extract a diagonal block from a CSR matrix into a smaller CSR.
  ! Moved from spectral_bdg_wire.f90 (Task 3.2 follow-up, ADR 0008 DRY).
  !
  ! Re-indexes the block (r0..r1, r0..r1) into a (r1-r0+1) x (r1-r0+1)
  ! matrix. Assumes the block has a structural diagonal at every row
  ! (matches the BdG CSR property required by compute_ldos_csr).
  ! ==================================================================
  subroutine extract_block_csr(H_in, r0, r1, H_out)
    type(csr_matrix), intent(in) :: H_in
    integer, intent(in) :: r0, r1
    type(csr_matrix), intent(out) :: H_out

    integer :: Nr, max_nnz, nnz, i, r_out, c_out, idx, col_local
    integer, allocatable :: rows_out(:), colind_out(:)
    complex(kind=dp), allocatable :: values_out(:)

    Nr = r1 - r0 + 1
    max_nnz = H_in%nnz
    allocate(rows_out(max_nnz))
    allocate(colind_out(max_nnz), values_out(max_nnz))

    nnz = 0
    do r_out = 1, Nr
      idx = r0 + r_out - 1
      do i = H_in%rowptr(idx), H_in%rowptr(idx + 1) - 1
        col_local = H_in%colind(i)
        if (col_local >= r0 .and. col_local <= r1) then
          nnz = nnz + 1
          c_out = col_local - r0 + 1
          rows_out(nnz) = r_out
          colind_out(nnz) = c_out
          values_out(nnz) = H_in%values(i)
        end if
      end do
    end do

    if (nnz == 0) then
      call csr_build_from_coo(H_out, Nr, Nr, 0, [integer::], [integer::], &
         & [complex(kind=dp)::])
    else
      call csr_build_from_coo(H_out, Nr, Nr, nnz, &
         & rows_out(1:nnz), colind_out(1:nnz), values_out(1:nnz))
    end if
    deallocate(rows_out, colind_out, values_out)
  end subroutine extract_block_csr

  ! ==================================================================
  ! dense_to_csr — public dense->CSR converter.
  !
  ! Inverse of csr_to_dense_work. Counts exact nonzeros, then fills fresh CSR
  ! storage directly in row-major order. The caller owns the returned
  ! csr_matrix and must call csr_free on it.
  !
  ! Used by U13 T3 dispatch (eval_wire_bdg_gap_bloch converts Bloch slice 1
  ! back to CSR for FEAST) and by bdg_observables.f90's
  ! eval_bdg_pfaffian_witness_product_csr (S2 reference-slice conversion).
  !
  ! Shape contract: dense is N x N, square. Returns csr with nrows = ncols = N.
  ! ==================================================================
  subroutine dense_to_csr(csr, dense)
    type(csr_matrix), intent(out) :: csr
    complex(kind=dp), intent(in), contiguous :: dense(:,:)
    integer :: i, j, n, nnz, pos

    n = size(dense, 1)
    if (n /= size(dense, 2)) then
      print *, 'ERROR: dense_to_csr: shape mismatch (', size(dense,1), 'x', size(dense,2), ')'
      error stop 'dense_to_csr: dense matrix must be square'
    end if

    nnz = 0
    do i = 1, n
      do j = 1, n
        if (abs(dense(i, j)) > 0.0_dp) nnz = nnz + 1
      end do
    end do

    csr%nrows = n
    csr%ncols = n
    csr%nnz = nnz
    allocate(csr%rowptr(n + 1))
    allocate(csr%colind(nnz), csr%values(nnz))

    pos = 1
    csr%rowptr(1) = pos
    do i = 1, n
      do j = 1, n
        if (abs(dense(i, j)) > 0.0_dp) then
          csr%colind(pos) = j
          csr%values(pos) = dense(i, j)
          pos = pos + 1
        end if
      end do
      csr%rowptr(i + 1) = pos
    end do
  end subroutine dense_to_csr

end module sparse_matrices
