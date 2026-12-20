! Local invertibility of the quadratic through three stored matrices.
! Assembly roundoff and other cells are outside this check.
program qw_center_residual
  use definitions, only: dp, simulation_config, validate_semantic, external_field_config
  use input_parser, only: read_config
  use simulation_setup_mod, only: simulation_setup, simulation_setup_init, simulation_setup_free
  use bdg_hamiltonian, only: build_bdg_hamiltonian_qw
  use linalg, only: zheev
  use outward_intervals, only: interval => real_interval_t, interval_complex_dot_bounded, &
      interval_sqrt, interval_success, interval_subtract, interval_divide, interval_multiply, interval_add
  implicit none
  integer, parameter :: n = 128
  type(interval), parameter :: zero = interval(0._dp, 0._dp)
  real(dp), parameter :: center = 3.5e-5_dp, radius = 1.667e-6_dp
  type(simulation_config) :: cfg
  type(simulation_setup) :: setup
  complex(dp), allocatable :: h(:,:), left(:,:), right(:,:)
  complex(dp) :: w(n,n), work(64*n)
  real(dp) :: eig(n), rw(3*n)
  integer :: i, j, st
  type(interval) :: wr(n,n), wi(n,n), wc(n,n), hr(n,n), hi(n,n)
  type(interval) :: residual, slope, linear, ratio, scale, curvature, partial, bound

  call read_config(cfg)
  cfg%external_field = external_field_config(.true., 'EF', 0.0001_dp)
  cfg%bdg%mu = cfg%bdg%mu - 30._dp * cfg%external_field%value
  cfg%bdg%B_vec = [3.883_dp, 0._dp, 0._dp]
  call validate_semantic(cfg, 'topologicalAnalysis')
  call simulation_setup_init(cfg, setup, skip_sc=.true.)
  call assemble(center,h)
  call assemble(0._dp,left)
  call assemble(2*center,right)
  call simulation_setup_free(setup)
  w = h
  call zheev('V','U',n,w,n,eig,work,size(work),rw,st)
  if (st /= 0) error stop 'QW eigensolver failed'
  if (minval(abs(eig)) <= 0._dp) error stop 'Singular QW center'
  do j = 1,n
    w(:,j) = w(:,j) / sqrt(abs(eig(j)))
  end do

  ! Treat the rounded transform as a fixed matrix.
  wr%lo = real(w,dp); wr%hi = wr%lo
  wi%lo = aimag(w); wi%hi = wi%lo
  wc%lo = -wi%lo; wc%hi = wc%lo
  hr%lo = real(h,dp); hr%hi = hr%lo
  hi%lo = aimag(h); hi%hi = hi%lo
  call weighted_norm(hr,hi,.true.,residual)
  print *, 'QW center residual upper bound', residual%hi
  if (residual%hi >= 0.416_dp) error stop 'Center residual exceeds remaining budget'

  ! For a quadratic the centered difference is its exact derivative at m.
  ! Enclose the subtraction and division before applying the weights.
  do j = 1,n
    do i = 1,n
      hr(i,j) = derivative(real(left(i,j),dp),real(right(i,j),dp))
      hi(i,j) = derivative(aimag(left(i,j)),aimag(right(i,j)))
    end do
  end do
  call weighted_norm(hr,hi,.false.,slope)
  call interval_multiply(interval(radius,radius),slope,linear,st)
  if (st /= interval_success) error stop 'Linear scaling failed'
  print *, 'QW linear variation upper bound', linear%hi
  ! The entire estimated variation budget includes curvature (see HANDOFF).
  if (linear%hi >= 0.584_dp) error stop 'Linear term exhausted variation budget'

  ! Scale the second difference by (radius/center)^2 / 2 before weighting.
  call interval_divide(interval(radius,radius),interval(center,center),ratio,st)
  if (st /= interval_success) error stop 'Radius ratio failed'
  call interval_multiply(ratio,ratio,scale,st)
  if (st /= interval_success) error stop 'Squared radius ratio failed'
  do j = 1,n
    do i = 1,n
      hr(i,j) = quadratic(real(left(i,j),dp),real(h(i,j),dp),real(right(i,j),dp))
      hi(i,j) = quadratic(aimag(left(i,j)),aimag(h(i,j)),aimag(right(i,j)))
    end do
  end do
  call weighted_norm(hr,hi,.false.,curvature)
  call interval_add(residual,linear,partial,st)
  if (st /= interval_success) error stop 'Partial bound failed'
  call interval_add(partial,curvature,bound,st)
  if (st /= interval_success) error stop 'Total bound failed'
  print *, 'QW quadratic and total upper bounds', curvature%hi, bound%hi
  if (bound%hi >= 1._dp) error stop 'QW interpolant invertibility unresolved'

contains
  function quadratic(a,b,c) result(value)
    real(dp), intent(in) :: a,b,c
    type(interval) :: value,ends,mean,delta
    integer :: st
    call interval_add(interval(a,a),interval(c,c),ends,st)
    if (st /= interval_success) error stop 'Endpoint sum failed'
    call interval_multiply(ends,interval(0.5_dp,0.5_dp),mean,st)
    if (st /= interval_success) error stop 'Endpoint mean failed'
    call interval_subtract(mean,interval(b,b),delta,st)
    if (st /= interval_success) error stop 'Quadratic difference failed'
    call interval_multiply(delta,scale,value,st)
    if (st /= interval_success) error stop 'Quadratic scaling failed'
  end function

  subroutine assemble(k,matrix)
    real(dp), intent(in) :: k
    complex(dp), allocatable, intent(out) :: matrix(:,:)
    call build_bdg_hamiltonian_qw(matrix, cfg, setup%profile, setup%kpterms, &
        k, cfg%bdg%mu, cfg%bdg%delta_0, cfg%bdg%B_vec, cfg%bdg%g_factor)
    if (any(shape(matrix) /= n)) error stop 'Unexpected QW dimension'
  end subroutine

  function derivative(lo,hi_value) result(value)
    real(dp), intent(in) :: lo,hi_value
    type(interval) :: value,difference
    integer :: st
    call interval_subtract(interval(hi_value,hi_value),interval(lo,lo),difference,st)
    if (st /= interval_success) error stop 'Difference failed'
    call interval_divide(difference,interval(2*center,2*center),value,st)
    if (st /= interval_success) error stop 'Derivative failed'
  end function

  subroutine weighted_norm(xr,xi,subtract_sign,root)
    type(interval), intent(in) :: xr(n,n),xi(n,n)
    logical, intent(in) :: subtract_sign
    type(interval), intent(out) :: root
    type(interval) :: tr(n),ti(n),acc,re,im,total,unused,tmp
    real(dp) :: offset
    integer :: i,j,st
    ! Enclose W^dagger X W one column at a time.
    total = zero
    do j = 1,n
      do i = 1,n
        call interval_complex_dot_bounded(xr(i,:),xi(i,:),wr(:,j),wi(:,j),zero,zero,tr(i),ti(i),st)
        if (st /= interval_success) error stop 'XW enclosure failed'
      end do
      do i = 1,n
        offset = merge(-sign(1._dp,eig(j)), 0._dp, subtract_sign .and. i == j)
        acc = interval(offset,offset)
        call interval_complex_dot_bounded(wr(:,i),wc(:,i),tr,ti,acc,zero,re,im,st)
        if (st /= interval_success) error stop 'Weighted product enclosure failed'
        ! Accumulate z * conjg(z) for the squared Frobenius norm.
        call interval_complex_dot_bounded([re],[im],[re],[interval(-im%hi,-im%lo)],total,zero,tmp,unused,st)
        if (st /= interval_success) error stop 'Squared norm enclosure failed'
        total = tmp
      end do
    end do
    call interval_sqrt(interval(0._dp,total%hi),root,st)
    if (st /= interval_success) error stop 'Norm enclosure failed'
  end subroutine
end program qw_center_residual
