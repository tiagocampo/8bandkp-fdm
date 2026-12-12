module velocity_observables

  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use definitions, only: dp, to_upper_trim
  use sparse_matrices, only: csr_matrix, csr_clone_structure, csr_free, csr_spmv

  implicit none

  private

  integer, parameter, public :: VELOCITY_DENSE = 1
  integer, parameter, public :: VELOCITY_CSR = 2
  character(len=*), parameter, public :: VELOCITY_RAW_UNITS = 'eV Angstrom'

  type, public :: velocity_operator
    character(len=1)   :: axis = '?'
    character(len=8)   :: confinement = ''
    character(len=24)  :: source_adapter = ''
    character(len=16)  :: units = VELOCITY_RAW_UNITS
    integer            :: representation = 0
    integer            :: nrows = 0
    integer            :: ncols = 0
    logical            :: available = .true.
    logical            :: validated = .false.
    logical            :: all_finite = .false.
    logical            :: was_freed = .false.
    real(kind=dp)      :: hermitian_residual = huge(1.0_dp)
    real(kind=dp)      :: max_abs = 0.0_dp
    character(len=256) :: diagnostic = ''
    complex(kind=dp), allocatable :: dense(:,:)
    type(csr_matrix), allocatable :: csr
  contains
    final :: velocity_operator_finalize
  end type velocity_operator

  public :: velocity_operator_from_dense
  public :: velocity_operator_from_csr
  public :: velocity_operator_to_dense
  public :: project_velocity_on_states
  public :: velocity_operator_apply
  public :: validate_velocity_operator
  public :: require_valid_velocity_operator
  public :: compare_velocity_operators
  public :: velocity_operator_zero
  public :: velocity_operator_free
  public :: velocity_adapter_name

contains

  elemental pure function velocity_adapter_name(confinement, axis) result(adapter)
    character(len=*), intent(in) :: confinement, axis
    character(len=24) :: adapter

    adapter = ''
    select case (to_upper_trim(confinement))
    case ('BULK')
      if (to_upper_trim(axis) == 'X' .or. to_upper_trim(axis) == 'Y' .or. &
          to_upper_trim(axis) == 'Z') then
        adapter = 'k-derivative'
      end if
    case ('QW')
      select case (to_upper_trim(axis))
      case ('X', 'Y', 'Z')
        adapter = 'k-derivative'
      end select
    case ('WIRE')
      select case (to_upper_trim(axis))
      case ('X', 'Y')
        adapter = 'commutator'
      case ('Z')
        ! Provenance category for the wire's free-z k derivative.  The g3
        ! label names the builder route/topology; it does not imply kz=0.
        ! Finite-k optical central differences therefore use this category.
        adapter = 'k-derivative-g3'
      end select
    end select
  end function velocity_adapter_name

  subroutine velocity_operator_from_dense(op, matrix, axis, source_adapter, confinement)
    type(velocity_operator), intent(inout) :: op
    complex(kind=dp), intent(in), contiguous :: matrix(:,:)
    character(len=*), intent(in) :: axis, source_adapter, confinement

    call velocity_operator_free(op)
    op%was_freed = .false.
    op%axis = '?'
    if (len_trim(axis) > 0) op%axis = adjustl(axis)
    op%source_adapter = source_adapter
    op%confinement = confinement
    op%representation = VELOCITY_DENSE
    op%nrows = size(matrix, 1)
    op%ncols = size(matrix, 2)
    allocate(op%dense(op%nrows, op%ncols))
    op%dense = matrix
    call validate_velocity_operator(op, op%validated, op%diagnostic)
  end subroutine velocity_operator_from_dense

  subroutine velocity_operator_from_csr(op, matrix, axis, source_adapter, confinement)
    type(velocity_operator), intent(inout) :: op
    type(csr_matrix), intent(in) :: matrix
    character(len=*), intent(in) :: axis, source_adapter, confinement

    call velocity_operator_free(op)
    op%was_freed = .false.
    op%axis = '?'
    if (len_trim(axis) > 0) op%axis = adjustl(axis)
    op%source_adapter = source_adapter
    op%confinement = confinement
    op%representation = VELOCITY_CSR
    op%nrows = matrix%nrows
    op%ncols = matrix%ncols
    allocate(op%csr)
    call csr_clone_structure(matrix, op%csr)
    op%csr%was_freed = .false.
    if (matrix%nnz > 0) op%csr%values = matrix%values
    call validate_velocity_operator(op, op%validated, op%diagnostic)
  end subroutine velocity_operator_from_csr

  subroutine velocity_operator_zero(op, axis, confinement, reason, nrows)
    type(velocity_operator), intent(inout) :: op
    character(len=*), intent(in) :: axis, confinement, reason
    integer, intent(in) :: nrows

    call velocity_operator_free(op)
    op%was_freed = .false.
    op%axis = '?'
    if (len_trim(axis) > 0) op%axis = adjustl(axis)
    op%source_adapter = 'zero-unavailable'
    op%confinement = confinement
    op%representation = VELOCITY_DENSE
    op%nrows = nrows
    op%ncols = nrows
    op%available = .false.
    allocate(op%dense(nrows, nrows))
    op%dense = cmplx(0.0_dp, 0.0_dp, kind=dp)
    call validate_velocity_operator(op, op%validated, op%diagnostic)
    if (op%validated) op%diagnostic = trim(reason)
  end subroutine velocity_operator_zero

  subroutine velocity_operator_to_dense(op, matrix)
    type(velocity_operator), intent(in) :: op
    complex(kind=dp), allocatable, intent(out) :: matrix(:,:)
    integer :: row, k

    if (op%representation == VELOCITY_DENSE) then
      if (.not. allocated(op%dense)) then
        error stop 'velocity_operator_to_dense: dense payload is not allocated'
      end if
      allocate(matrix(op%nrows, op%ncols))
      matrix = op%dense
      return
    end if

    if (op%representation /= VELOCITY_CSR) then
      error stop 'velocity_operator_to_dense: operator representation is invalid'
    end if
    if (.not. allocated(op%csr)) then
      error stop 'velocity_operator_to_dense: CSR payload is not allocated'
    end if
    if (.not. allocated(op%csr%rowptr)) then
      error stop 'velocity_operator_to_dense: CSR payload is not allocated'
    end if

    allocate(matrix(op%nrows, op%ncols))
    matrix = cmplx(0.0_dp, 0.0_dp, kind=dp)
    do row = 1, op%csr%nrows
      do k = op%csr%rowptr(row), op%csr%rowptr(row + 1) - 1
        matrix(row, op%csr%colind(k)) = op%csr%values(k)
      end do
    end do
  end subroutine velocity_operator_to_dense

  subroutine velocity_operator_apply(op, vector, result)
    type(velocity_operator), intent(in) :: op
    complex(kind=dp), intent(in), contiguous :: vector(:)
    complex(kind=dp), intent(out), contiguous :: result(:)

    if (size(vector) /= op%ncols .or. size(result) /= op%nrows) then
      error stop 'velocity_operator_apply: vector dimensions do not match operator'
    end if
    if (.not. op%validated) then
      error stop 'velocity_operator_apply: operator has not passed validation'
    end if

    select case (op%representation)
    case (VELOCITY_DENSE)
      result = matmul(op%dense, vector)
    case (VELOCITY_CSR)
      result = cmplx(0.0_dp, 0.0_dp, kind=dp)
      call csr_spmv(op%csr, vector, result, cmplx(1.0_dp, 0.0_dp, kind=dp), &
        cmplx(0.0_dp, 0.0_dp, kind=dp))
    case default
      error stop 'velocity_operator_apply: operator representation is invalid'
    end select
  end subroutine velocity_operator_apply

  pure logical function finite_complex(value)
    complex(dp), intent(in) :: value

    finite_complex = ieee_is_finite(real(value, kind=dp)) .and. ieee_is_finite(aimag(value))
  end function finite_complex

  subroutine velocity_csr_metrics(matrix, finite, maximum, residual)
    type(csr_matrix), intent(in) :: matrix
    logical, intent(out) :: finite
    real(dp), intent(out) :: maximum, residual

    integer, allocatable :: seen_at_row(:)
    logical, allocatable :: sorted(:)
    integer :: row, col, entry
    complex(dp) :: value, counterpart

    allocate(seen_at_row(matrix%ncols), source=0)
    allocate(sorted(matrix%nrows))
    do row = 1, matrix%nrows
      sorted(row) = .true.
      do entry = matrix%rowptr(row) + 1, matrix%rowptr(row+1) - 1
        if (matrix%colind(entry) < matrix%colind(entry-1)) then
          sorted(row) = .false.
          exit
        end if
      end do
    end do
    finite = .false.
    maximum = 0.0_dp
    residual = 0.0_dp
    do row = 1, matrix%nrows
      ! The dense readout stores the last value for a duplicated column.
      do entry = matrix%rowptr(row+1)-1, matrix%rowptr(row), -1
        col = matrix%colind(entry)
        if (seen_at_row(col) == row) cycle
        seen_at_row(col) = row
        value = matrix%values(entry)
        if (.not. finite_complex(value)) return

        counterpart = last_csr_entry(matrix, col, row, sorted(col))
        if (.not. finite_complex(counterpart)) return
        maximum = max(maximum, abs(value))
        residual = max(residual, abs(value - conjg(counterpart)))
      end do
    end do
    finite = .true.
  end subroutine velocity_csr_metrics

  function last_csr_entry(matrix, row, col, sorted) result(value)
    type(csr_matrix), intent(in) :: matrix
    integer, intent(in) :: row, col
    logical, intent(in) :: sorted
    complex(dp) :: value
    integer :: first, limit, middle, entry

    value = (0.0_dp, 0.0_dp)
    first = matrix%rowptr(row)
    limit = matrix%rowptr(row+1)
    if (sorted) then
      ! Upper-bound search to resolve duplicate columns as last-write wins.
      do while (first < limit)
        middle = first + (limit - first)/2
        if (matrix%colind(middle) <= col) then
          first = middle + 1
        else
          limit = middle
        end if
      end do
      entry = first - 1
      if (entry < matrix%rowptr(row)) return
      if (matrix%colind(entry) == col) value = matrix%values(entry)
      return
    end if

    do entry = limit - 1, first, -1
      if (matrix%colind(entry) == col) then
        value = matrix%values(entry)
        return
      end if
    end do
  end function last_csr_entry

  subroutine validate_velocity_operator(op, ok, diagnostic, hermitian_tol)
    type(velocity_operator), intent(inout) :: op
    logical, intent(out) :: ok
    character(len=*), intent(out) :: diagnostic
    real(kind=dp), intent(in), optional :: hermitian_tol

    real(kind=dp) :: tolerance, scale, residual, max_abs
    logical :: finite
    integer :: i, j
    character(len=24) :: expected_adapter

    tolerance = 1.0e-12_dp
    if (present(hermitian_tol)) tolerance = hermitian_tol
    ok = .false.
    diagnostic = ''
    op%validated = .false.
    op%all_finite = .false.
    op%hermitian_residual = huge(1.0_dp)
    op%max_abs = 0.0_dp

    if (op%axis /= 'x' .and. op%axis /= 'y' .and. op%axis /= 'z') then
      diagnostic = 'axis must be x, y, or z'
      call velocity_set_failure(op, diagnostic)
      return
    end if
    if (len_trim(op%source_adapter) == 0) then
      diagnostic = 'source adapter is missing'
      call velocity_set_failure(op, diagnostic)
      return
    end if
    expected_adapter = velocity_adapter_name(op%confinement, op%axis)
    if (op%available) then
      if (len_trim(expected_adapter) == 0) then
        diagnostic = 'confinement/axis has no supported velocity adapter'
        call velocity_set_failure(op, diagnostic)
        return
      end if
      if (trim(op%source_adapter) /= trim(expected_adapter) .and. &
          .not. (to_upper_trim(op%confinement) == 'QW' .and. op%axis == 'z' .and. &
          trim(op%source_adapter) == 'commutator')) then
        diagnostic = 'source adapter does not match confinement/axis'
        call velocity_set_failure(op, diagnostic)
        return
      end if
    else if (trim(op%source_adapter) /= 'zero-unavailable') then
      diagnostic = 'unavailable operator must use zero-unavailable adapter'
      call velocity_set_failure(op, diagnostic)
      return
    end if
    if (trim(op%units) /= VELOCITY_RAW_UNITS) then
      diagnostic = 'operator units must be eV Angstrom'
      call velocity_set_failure(op, diagnostic)
      return
    end if
    if (op%nrows <= 0 .or. op%ncols <= 0 .or. op%nrows /= op%ncols) then
      diagnostic = 'operator dimensions must be a non-empty square matrix'
      call velocity_set_failure(op, diagnostic)
      return
    end if

    select case (op%representation)
    case (VELOCITY_DENSE)
      if (.not. allocated(op%dense)) then
        diagnostic = 'dense payload is not allocated'
        call velocity_set_failure(op, diagnostic)
        return
      end if
      if (any(shape(op%dense) /= [op%nrows, op%ncols])) then
        diagnostic = 'dense payload dimensions do not match metadata'
        call velocity_set_failure(op, diagnostic)
        return
      end if
    case (VELOCITY_CSR)
      if (.not. allocated(op%csr)) then
        diagnostic = 'CSR payload is not allocated'
        call velocity_set_failure(op, diagnostic)
        return
      end if
      if (.not. allocated(op%csr%rowptr) .or. .not. allocated(op%csr%values) .or. &
          .not. allocated(op%csr%colind)) then
        diagnostic = 'CSR payload is not allocated'
        call velocity_set_failure(op, diagnostic)
        return
      end if
      if (op%csr%nnz <= 0) then
        diagnostic = 'CSR payload is empty'
        call velocity_set_failure(op, diagnostic)
        return
      end if
      if (op%csr%nrows /= op%nrows .or. op%csr%ncols /= op%ncols) then
        diagnostic = 'CSR payload dimensions do not match metadata'
        call velocity_set_failure(op, diagnostic)
        return
      end if
      if (size(op%csr%rowptr) /= op%nrows + 1 .or. &
          size(op%csr%values) /= op%csr%nnz .or. &
          size(op%csr%colind) /= op%csr%nnz) then
        diagnostic = 'CSR payload array dimensions are inconsistent'
        call velocity_set_failure(op, diagnostic)
        return
      end if
      if (op%csr%rowptr(1) /= 1 .or. &
          op%csr%rowptr(op%nrows + 1) /= op%csr%nnz + 1 .or. &
          any(op%csr%rowptr < 1) .or. &
          any(op%csr%rowptr > op%csr%nnz + 1) .or. &
          any(op%csr%rowptr(2:) < op%csr%rowptr(:op%nrows))) then
        diagnostic = 'CSR row-pointer structure is invalid'
        call velocity_set_failure(op, diagnostic)
        return
      end if
      if (any(op%csr%colind < 1) .or. any(op%csr%colind > op%ncols)) then
        diagnostic = 'CSR column indices are out of range'
        call velocity_set_failure(op, diagnostic)
        return
      end if
    case default
      diagnostic = 'operator representation must be dense or CSR'
      call velocity_set_failure(op, diagnostic)
      return
    end select

    if (op%representation == VELOCITY_DENSE) then
      finite = .true.
      do j = 1, op%ncols
        do i = 1, op%nrows
          finite = finite .and. finite_complex(op%dense(i,j))
        end do
      end do
      if (finite) then
        max_abs = 0.0_dp
        residual = 0.0_dp
        do j = 1, op%ncols
          do i = 1, op%nrows
            max_abs = max(max_abs, abs(op%dense(i,j)))
            residual = max(residual, abs(op%dense(i,j) - conjg(op%dense(j,i))))
          end do
        end do
      end if
    else
      call velocity_csr_metrics(op%csr, finite, max_abs, residual)
    end if
    if (.not. finite) then
      diagnostic = 'operator contains a non-finite entry'
      call velocity_set_failure(op, diagnostic)
      return
    end if
    op%all_finite = .true.
    op%max_abs = max_abs
    scale = max(1.0_dp, max_abs)
    op%hermitian_residual = residual / scale

    if (op%hermitian_residual > tolerance) then
      write(diagnostic, '(A,ES12.5,A,ES12.5)') &
        'Hermiticity residual ', op%hermitian_residual, ' exceeds ', tolerance
      call velocity_set_failure(op, diagnostic)
      return
    end if

    op%validated = .true.
    ok = .true.
    op%diagnostic = ''
    diagnostic = ''
  end subroutine validate_velocity_operator

  subroutine require_valid_velocity_operator(op, context)
    type(velocity_operator), intent(inout) :: op
    character(len=*), intent(in) :: context
    logical :: ok
    character(len=256) :: diagnostic
    character(len=512) :: message

    call validate_velocity_operator(op, ok, diagnostic)
    if (.not. ok) then
      call velocity_failure_message(op, context, diagnostic, message)
      error stop trim(message)
    end if
    if (.not. op%available) then
      call velocity_failure_message(op, context, 'operator is unavailable', message)
      error stop trim(message)
    end if
  end subroutine require_valid_velocity_operator

  subroutine compare_velocity_operators(lhs, rhs, equivalent, residual, diagnostic, tolerance)
    type(velocity_operator), intent(inout) :: lhs, rhs
    logical, intent(out) :: equivalent
    real(kind=dp), intent(out) :: residual
    character(len=*), intent(out) :: diagnostic
    real(kind=dp), intent(in), optional :: tolerance

    complex(kind=dp), allocatable :: left_matrix(:,:), right_matrix(:,:)
    real(kind=dp) :: threshold, scale
    integer :: i, j
    logical :: lhs_ok, rhs_ok
    character(len=256) :: lhs_diag, rhs_diag

    threshold = 1.0e-12_dp
    if (present(tolerance)) threshold = tolerance
    equivalent = .false.
    residual = huge(1.0_dp)
    diagnostic = ''

    call validate_velocity_operator(lhs, lhs_ok, lhs_diag)
    call validate_velocity_operator(rhs, rhs_ok, rhs_diag)
    if (.not. lhs_ok) then
      diagnostic = 'left operator invalid: ' // trim(lhs_diag)
      return
    end if
    if (.not. rhs_ok) then
      diagnostic = 'right operator invalid: ' // trim(rhs_diag)
      return
    end if
    if (lhs%axis /= rhs%axis) then
      diagnostic = 'operator axes do not match'
      return
    end if
    if (trim(lhs%units) /= trim(rhs%units)) then
      diagnostic = 'operator units do not match'
      return
    end if
    if (lhs%nrows /= rhs%nrows .or. lhs%ncols /= rhs%ncols) then
      diagnostic = 'operator dimensions do not match'
      return
    end if
    if (lhs%available .neqv. rhs%available) then
      diagnostic = 'operator availability does not match'
      return
    end if

    call velocity_operator_to_dense(lhs, left_matrix)
    call velocity_operator_to_dense(rhs, right_matrix)
    scale = max(1.0_dp, maxval(abs(left_matrix)), maxval(abs(right_matrix)))
    residual = 0.0_dp
    do j = 1, lhs%ncols
      do i = 1, lhs%nrows
        residual = max(residual, abs(left_matrix(i,j) - right_matrix(i,j)))
      end do
    end do
    residual = residual / scale
    deallocate(left_matrix, right_matrix)

    equivalent = residual <= threshold
    if (.not. equivalent) then
      write(diagnostic, '(A,ES12.5,A,ES12.5)') &
        'operator residual ', residual, ' exceeds ', threshold
    end if
  end subroutine compare_velocity_operators

  subroutine velocity_operator_free(op)
    type(velocity_operator), intent(inout) :: op

    if (op%was_freed) return
    op%was_freed = .true.
    if (allocated(op%dense)) deallocate(op%dense)
    if (allocated(op%csr)) then
      call csr_free(op%csr)
      deallocate(op%csr)
    end if
    op%axis = '?'
    op%confinement = ''
    op%source_adapter = ''
    op%units = VELOCITY_RAW_UNITS
    op%representation = 0
    op%nrows = 0
    op%ncols = 0
    op%available = .true.
    op%validated = .false.
    op%all_finite = .false.
    op%hermitian_residual = huge(1.0_dp)
    op%max_abs = 0.0_dp
    op%diagnostic = ''
  end subroutine velocity_operator_free

  subroutine velocity_operator_finalize(op)
    type(velocity_operator), intent(inout) :: op
    call velocity_operator_free(op)
  end subroutine velocity_operator_finalize

  subroutine velocity_set_failure(op, diagnostic)
    type(velocity_operator), intent(inout) :: op
    character(len=*), intent(in) :: diagnostic
    op%validated = .false.
    op%diagnostic = diagnostic
  end subroutine velocity_set_failure

  subroutine velocity_failure_message(op, context, detail, message)
    type(velocity_operator), intent(in) :: op
    character(len=*), intent(in) :: context, detail
    character(len=*), intent(out) :: message

    write(message, '(A,A,A,A,A,A,A,A,A,A,A,I0,A,I0,A,I0,A,ES12.5,A,A)') &
      'velocity_operator: ', trim(context), ': axis=', trim(op%axis), &
      ', confinement=', trim(op%confinement), ', adapter=', trim(op%source_adapter), &
      ', units=', trim(op%units), ', representation=', op%representation, &
      ', dimensions=', op%nrows, 'x', op%ncols, ', residual=', &
      op%hermitian_residual, ': ', trim(detail)
  end subroutine velocity_failure_message

subroutine project_velocity_on_states(op,states,projected,status)
! Project validated existing observable, without rebuilding its physical operator.
type(velocity_operator),intent(in)::op
complex(dp),intent(in)::states(:,:)
complex(dp),allocatable,intent(out)::projected(:,:)
integer,intent(out)::status
complex(dp),allocatable::answer(:,:),work(:)
integer::j
status=1
if(.not.op%validated.or.op%nrows/=op%ncols.or.size(states,1)/=op%ncols)return
if(.not.all(ieee_is_finite(real(states,dp))).or..not.all(ieee_is_finite(aimag(states))))return
allocate(answer(size(states,2),size(states,2)),work(op%nrows))
do j=1,size(states,2)
call velocity_operator_apply(op,states(:,j),work)
answer(:,j)=matmul(conjg(transpose(states)),work)
enddo
if(.not.all(ieee_is_finite(real(answer,dp))).or..not.all(ieee_is_finite(aimag(answer))))return
call move_alloc(answer,projected);status=0
end subroutine

end module velocity_observables
