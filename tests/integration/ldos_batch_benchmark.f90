! Bounded synthetic square-grid benchmark; not a nanowire physics certificate.
program ldos_batch_benchmark
  use definitions, only: dp
  use sparse_matrices, only: csr_matrix, csr_build_from_coo, csr_free
  use green_functions, only: compute_ldos_csr
  implicit none
  integer, parameter :: side=32, n=side*side
  integer :: rows(5*n), cols(5*n), i, x, y, nz, width, ios
  integer :: start, finish, rate
  complex(dp) :: vals(5*n)
  real(dp) :: ldos(n)
  character(len=32) :: arg
  type(csr_matrix) :: matrix
  call get_command_argument(1, arg)
  read(arg, *, iostat=ios) width
  if (ios /= 0 .or. width < 1 .or. width > 16) error stop 'expected RHS batch in [1,16]'
  nz = 0
  do y = 1, side
    do x = 1, side
      i = x + (y-1)*side
      call add(i, i, cmplx(4.0_dp,0.0_dp,dp))
      if (x > 1) call add(i, i-1, cmplx(-1.0_dp,0.0_dp,dp))
      if (x < side) call add(i, i+1, cmplx(-1.0_dp,0.0_dp,dp))
      if (y > 1) call add(i, i-side, cmplx(-1.0_dp,0.0_dp,dp))
      if (y < side) call add(i, i+side, cmplx(-1.0_dp,0.0_dp,dp))
    end do
  end do
  call csr_build_from_coo(matrix, n, n, nz, rows(:nz), cols(:nz), vals(:nz))
  call system_clock(start, rate)
  call compute_ldos_csr(matrix, 2.0_dp, 0.05_dp, ldos, rhs_batch=width)
  call system_clock(finish)
  write(*,'(A,F12.6)') 'seconds=', real(finish-start,dp)/real(rate,dp)
  do i = 1, n
    write(*,'(ES25.17)') ldos(i)
  end do
  call csr_free(matrix)
contains
  subroutine add(row, col, value)
    integer, intent(in) :: row, col
    complex(dp), intent(in) :: value
    nz = nz + 1
    rows(nz) = row
    cols(nz) = col
    vals(nz) = value
  end subroutine
end program
