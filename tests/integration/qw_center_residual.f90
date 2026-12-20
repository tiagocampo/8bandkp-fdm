! Check the center term only, for the represented H and rounded transform W.
! No bound on coefficient reconstruction or variation away from this point.
program qw_center_residual
  use definitions, only: dp, simulation_config, validate_semantic, external_field_config
  use input_parser, only: read_config
  use simulation_setup_mod, only: simulation_setup, simulation_setup_init, simulation_setup_free
  use bdg_hamiltonian, only: build_bdg_hamiltonian_qw
  use linalg, only: zheev
  use outward_intervals, only: interval => real_interval_t, interval_complex_dot_bounded, &
      interval_sqrt, interval_success
  implicit none
  integer, parameter :: n = 128
  type(interval), parameter :: zero = interval(0._dp, 0._dp)
  type(simulation_config) :: cfg
  type(simulation_setup) :: setup
  complex(dp), allocatable :: h(:,:)
  complex(dp) :: w(n,n), work(64*n)
  real(dp) :: eig(n), rw(3*n), offset
  integer :: i, j, st
  type(interval) :: wr(n,n), wi(n,n), wc(n,n), hr(n,n), hi(n,n), tr(n,n), ti(n,n)
  type(interval) :: acc, re, im, total, unused, tmp, root

  call read_config(cfg)
  cfg%external_field = external_field_config(.true., 'EF', 0.0001_dp)
  cfg%bdg%mu = cfg%bdg%mu - 30._dp * cfg%external_field%value
  cfg%bdg%B_vec = [3.883_dp, 0._dp, 0._dp]
  call validate_semantic(cfg, 'topologicalAnalysis')
  call simulation_setup_init(cfg, setup, skip_sc=.true.)
  call build_bdg_hamiltonian_qw(h, cfg, setup%profile, setup%kpterms, &
      3.5e-5_dp, cfg%bdg%mu, cfg%bdg%delta_0, cfg%bdg%B_vec, cfg%bdg%g_factor)
  call simulation_setup_free(setup)
  if (any(shape(h) /= n)) error stop 'Unexpected QW dimension'
  w = h
  call zheev('V','U',n,w,n,eig,work,size(work),rw,st)
  if (st /= 0) error stop 'QW eigensolver failed'
  if (minval(abs(eig)) <= 0._dp) error stop 'Singular QW center'
  do j = 1,n
    w(:,j) = w(:,j) / sqrt(abs(eig(j)))
  end do

  ! Enclose T = HW, then W^dagger T - sign(D), without rounding T to points.
  wr%lo = real(w,dp); wr%hi = wr%lo
  wi%lo = aimag(w); wi%hi = wi%lo
  wc%lo = -wi%lo; wc%hi = wc%lo
  hr%lo = real(h,dp); hr%hi = hr%lo
  hi%lo = aimag(h); hi%hi = hi%lo
  total = zero
  do j = 1,n
    do i = 1,n
      call interval_complex_dot_bounded(hr(i,:),hi(i,:),wr(:,j),wi(:,j),zero,zero,tr(i,j),ti(i,j),st)
      if (st /= interval_success) error stop 'HW enclosure failed'
    end do
    do i = 1,n
      offset = merge(-sign(1._dp,eig(j)), 0._dp, i == j)
      acc = interval(offset,offset)
      call interval_complex_dot_bounded(wr(:,i),wc(:,i),tr(:,j),ti(:,j),acc,zero,re,im,st)
      if (st /= interval_success) error stop 'Center residual enclosure failed'
      ! Accumulate z * conjg(z) for the squared Frobenius norm.
      call interval_complex_dot_bounded([re],[im],[re],[interval(-im%hi,-im%lo)],total,zero,tmp,unused,st)
      if (st /= interval_success) error stop 'Squared norm enclosure failed'
      total = tmp
    end do
  end do
  call interval_sqrt(interval(0._dp,total%hi),root,st)
  if (st /= interval_success) error stop 'Norm enclosure failed'
  print *, 'QW center residual upper bound', root%hi
  ! The estimated variation costs 0.584 of the unit budget (see HANDOFF).
  if (root%hi >= 0.416_dp) error stop 'Center residual exceeds remaining budget'
end program qw_center_residual
