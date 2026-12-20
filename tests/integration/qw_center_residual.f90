! Local invertibility of the quadratic through three stored matrices.
! The perturbation budget is conditional. Actual assembly errors are unknown.
program qw_center_residual
  use definitions, only: dp, mu_B, simulation_config, validate_semantic, external_field_config
  use input_parser, only: read_config
  use simulation_setup_mod, only: simulation_setup, simulation_setup_init, simulation_setup_free
  use bdg_hamiltonian, only: build_bdg_hamiltonian_qw
  use linalg, only: zheev
  use outward_intervals, only: interval => real_interval_t, interval_complex_dot_bounded, &
      interval_sqrt, interval_success, interval_subtract, interval_divide, interval_multiply, interval_add
  implicit none
  integer, parameter :: n = 128
  real(dp), parameter :: entry_budget = 1.e-11_dp
  type(interval), parameter :: zero = interval(0._dp, 0._dp)
  real(dp), parameter :: center = 3.5e-5_dp, radius = 1.667e-6_dp
  type(simulation_config) :: cfg
  type(simulation_setup) :: setup
  complex(dp), allocatable :: h(:,:), left(:,:), right(:,:)
  complex(dp) :: w(n,n), work(64*n)
  real(dp) :: eig(n), rw(3*n)
  integer :: i, j, st, shift
  character(len=5) :: field
  type(interval) :: wr(n,n), wi(n,n), wc(n,n), hr(n,n), hi(n,n)
  type(interval) :: lr(n,n), li(n,n), qr(n,n), qi(n,n)
  type(interval) :: residual, linear, ratio, scale, curvature, partial, bound

  if (command_argument_count() /= 1) error stop 'Expected one QW field in tesla'
  call get_command_argument(1,field,status=st)
  if (st /= 0 .or. (field /= '3.879' .and. field /= '3.883')) error stop 'Expected 3.879 or 3.883 T'

  call read_config(cfg)
  cfg%external_field = external_field_config(.true., 'EF', 0.0001_dp)
  cfg%bdg%mu = cfg%bdg%mu - 30._dp * cfg%external_field%value
  cfg%bdg%B_vec = 0._dp
  read(field,*) cfg%bdg%B_vec(1)
  print *, 'QW Bx (T)', cfg%bdg%B_vec(1)
  call validate_semantic(cfg, 'topologicalAnalysis')
  call simulation_setup_init(cfg, setup, skip_sc=.true.)
  call assemble(center,h)
  call assemble(0._dp,left)
  call assemble(2*center,right)
  call simulation_setup_free(setup)

  ! Use t = (k-center)/radius. The closed cells in t touch at -1 and +1.
  call interval_divide(interval(radius,radius),interval(center,center),ratio,st)
  if (st /= interval_success) error stop 'Radius ratio failed'
  call interval_multiply(ratio,ratio,scale,st)
  if (st /= interval_success) error stop 'Squared radius ratio failed'
  if (3*radius > center) error stop 'Cells outside interpolation nodes'
  do shift = -2,2,2
    print *, 'QW cell offset in radii', shift
    do j = 1,n
      do i = 1,n
        call translate(real(left(i,j),dp),real(h(i,j),dp),real(right(i,j),dp), &
                       shift,hr(i,j),lr(i,j),qr(i,j))
        call translate(aimag(left(i,j)),aimag(h(i,j)),aimag(right(i,j)), &
                       shift,hi(i,j),li(i,j),qi(i,j))
      end do
    end do
    ! The midpoint only selects W. All three norms use interval inputs.
    w = cmplx((hr%lo+hr%hi)/2, (hi%lo+hi%hi)/2, dp)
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
    call weighted_norm(hr,hi,.true.,residual)
    print *, 'QW center residual upper bound', residual%hi
    if (residual%hi >= 0.416_dp) error stop 'Center residual exceeds remaining budget'

    call weighted_norm(lr,li,.false.,linear)
    print *, 'QW linear variation upper bound', linear%hi
    if (linear%hi >= 0.584_dp) error stop 'Linear term exhausted variation budget'
    call weighted_norm(qr,qi,.false.,curvature)
    call interval_add(residual,linear,partial,st)
    if (st /= interval_success) error stop 'Partial bound failed'
    call interval_add(partial,curvature,bound,st)
    if (st /= interval_success) error stop 'Total bound failed'
    print *, 'QW quadratic and total upper bounds', curvature%hi, bound%hi
    if (bound%hi >= 1._dp) error stop 'QW interpolant invertibility unresolved'
    call check_node_budget(bound)
  end do

contains
  subroutine check_node_budget(total)
    type(interval), intent(in) :: total
    type(interval) :: norm_sq, tmp, unused, margin, penalty, budget
    integer :: j, st

    ! Sum squared column norms of the fixed, rounded W with outward rounding.
    norm_sq = zero
    do j = 1,n
      call interval_complex_dot_bounded(wr(:,j),wc(:,j),wr(:,j),wi(:,j),norm_sq,zero,tmp,unused,st)
      if (st /= interval_success) error stop 'Transform norm enclosure failed'
      norm_sq = tmp
    end do
    ! For x=(k-center)/center in [-1,1], the absolute Lagrange weights
    ! sum to 1+abs(x)-x^2 <= 5/4. Entrywise errors <= e give
    ! ||W^dagger deltaH W||_F <= ||W||_F^2 * n * (5/4) * e.
    call interval_multiply(interval(1.25_dp*n,1.25_dp*n),norm_sq,penalty,st)
    if (st /= interval_success) error stop 'Node error amplification failed'
    call interval_subtract(interval(1._dp,1._dp),total,margin,st)
    if (st /= interval_success) error stop 'Node error margin failed'
    call interval_divide(margin,penalty,budget,st)
    if (st /= interval_success) error stop 'Node error budget failed'
    print *, 'QW strict node error budget (eV per complex entry)', budget%lo
    if (budget%lo <= entry_budget) error stop 'Insufficient node error margin'
  end subroutine

  subroutine translate(a,b,c,offset,constant,slope,curve)
    real(dp), intent(in) :: a,b,c
    integer, intent(in) :: offset
    type(interval), intent(out) :: constant,slope,curve
    type(interval) :: ends,mean,delta,difference,half_difference,first,tmp
    integer :: st
    call interval_add(interval(a,a),interval(c,c),ends,st)
    if (st /= interval_success) error stop 'Endpoint sum failed'
    call interval_multiply(ends,interval(0.5_dp,0.5_dp),mean,st)
    if (st /= interval_success) error stop 'Endpoint mean failed'
    call interval_subtract(mean,interval(b,b),delta,st)
    if (st /= interval_success) error stop 'Quadratic difference failed'
    call interval_multiply(delta,scale,curve,st)
    if (st /= interval_success) error stop 'Quadratic scaling failed'
    call interval_subtract(interval(c,c),interval(a,a),difference,st)
    if (st /= interval_success) error stop 'Difference failed'
    call interval_multiply(difference,interval(0.5_dp,0.5_dp),half_difference,st)
    if (st /= interval_success) error stop 'Half difference failed'
    call interval_multiply(half_difference,ratio,first,st)
    if (st /= interval_success) error stop 'Linear scaling failed'

    ! b + first*t + curve*t^2 at t = offset + u, |u| <= 1.
    tmp = shifted_sum(first,curve,offset)
    constant = shifted_sum(interval(b,b),tmp,offset)
    slope = shifted_sum(first,curve,2*offset)
  end subroutine

  function shifted_sum(base,coefficient,factor) result(value)
    type(interval), intent(in) :: base,coefficient
    integer, intent(in) :: factor
    type(interval) :: value,product
    integer :: st
    call interval_multiply(coefficient,interval(real(factor,dp),real(factor,dp)),product,st)
    if (st /= interval_success) error stop 'Translation scaling failed'
    call interval_add(base,product,value,st)
    if (st /= interval_success) error stop 'Translation sum failed'
  end function

  subroutine assemble(k,matrix)
    real(dp), intent(in) :: k
    complex(dp), allocatable, intent(out) :: matrix(:,:)
    call build_bdg_hamiltonian_qw(matrix, cfg, setup%profile, setup%kpterms, &
        k, cfg%bdg%mu, cfg%bdg%delta_0, cfg%bdg%B_vec, cfg%bdg%g_factor)
    if (any(shape(matrix) /= n)) error stop 'Unexpected QW dimension'
    call check_conduction(k,matrix)
    call check_conduction_spin(matrix)
    call check_interband(k,matrix)
    call check_pairing(matrix)
  end subroutine

  ! ADR 0008 section 2. Construct the antisymmetric tensor from four
  ! oriented pairs independently of the builder's partner and sign tables.
  subroutine check_pairing(matrix)
    complex(dp), intent(in) :: matrix(n,n)
    integer, parameter :: sites = n/16, half = n/2
    integer, parameter :: pairs(2,4) = reshape([1,4, 2,3, 5,6, 7,8], [2,4])
    real(dp) :: delta(half,half)
    integer :: pair, site, a, b

    delta = 0._dp
    do pair = 1,size(pairs,2)
      do site = 1,sites
        a = (pairs(1,pair)-1)*sites + site
        b = (pairs(2,pair)-1)*sites + site
        delta(a,b) = cfg%bdg%delta_0
        delta(b,a) = -cfg%bdg%delta_0
      end do
    end do
    ! Only copies and sign flips are required, so zeros and phases are exact.
    if (any(matrix(:half,half+1:) /= delta)) error stop 'QW pairing block (1,2) mismatch'
    if (any(matrix(half+1:,:half) /= transpose(delta))) error stop 'QW pairing block (2,1) mismatch'
  end subroutine

  ! Both conduction bands in each Nambu sector. For pure Bx the Zeeman
  ! term vanishes within each band. Treat profile, kpterms and mu as fixed.
  subroutine check_conduction(k,matrix)
    real(dp), intent(in) :: k
    complex(dp), intent(in) :: matrix(n,n)
    integer, parameter :: sites = n/16
    integer :: row,col,band,base,st
    type(interval) :: k2,kinetic,expected,tmp
    real(dp) :: worst

    if (allocated(cfg%strain_blocks%delta_Ec) .or. any(cfg%bdg%B_vec(2:3) /= 0._dp)) &
        error stop 'Expected unstrained QW with field along x'
    call interval_multiply(point(k),point(k),k2,st)
    if (st /= interval_success) error stop 'Squared momentum failed'
    worst = 0._dp
    do col = 1,sites
      do row = 1,sites
        call interval_multiply(k2,point(setup%kpterms(row,col,10)),kinetic,st)
        if (st /= interval_success) error stop 'Conduction dispersion failed'
        call interval_add(point(setup%kpterms(row,col,5)),kinetic,expected,st)
        if (st /= interval_success) error stop 'Conduction kinetic term failed'
        if (row == col) then
          call interval_add(expected,point(setup%profile(row,3)),tmp,st)
          if (st /= interval_success) error stop 'Conduction profile failed'
          call interval_subtract(tmp,point(cfg%bdg%mu),expected,st)
          if (st /= interval_success) error stop 'Conduction chemical potential failed'
        end if
        do band = 6,7
          base = band*sites
          call compare_real_entry(matrix(base+row,base+col),expected,worst)
          base = base + n/2
          call compare_real_entry(-matrix(base+row,base+col),expected,worst)
        end do
      end do
    end do
    print *, 'QW kx and conduction assembly error bound (eV)', k, worst
    if (worst >= entry_budget) error stop 'Conduction assembly exceeds node budget'
  end subroutine

  ! Bands 7 and 8 have the same QW phase, so the two sigma_x entries
  ! remain +1. The real Zeeman term changes sign in the hole block.
  subroutine check_conduction_spin(matrix)
    complex(dp), intent(in) :: matrix(n,n)
    integer, parameter :: sites = n/16
    integer :: row,col,band,a,b,st
    type(interval) :: magnetic,zeeman
    real(dp) :: worst

    call interval_multiply(point(mu_B),point(cfg%bdg%B_vec(1)),magnetic,st)
    if (st /= interval_success) error stop 'Magnetic energy enclosure failed'
    call interval_multiply(point(-0.5_dp*cfg%bdg%g_factor),magnetic,zeeman,st)
    if (st /= interval_success) error stop 'Zeeman enclosure failed'
    worst = 0._dp
    do band = 6,7
      do col = 1,sites
        do row = 1,sites
          a = band*sites + row
          b = (13-band)*sites + col
          if (row == col) then
            call compare_real_entry(matrix(a,b),zeeman,worst)
            call compare_real_entry(-matrix(n/2+a,n/2+b),zeeman,worst)
          else if (matrix(a,b) /= 0._dp .or. matrix(n/2+a,n/2+b) /= 0._dp) then
            error stop 'Unexpected off-site conduction spin mixing'
          end if
        end do
      end do
    end do
    print *, 'QW conduction spin error bound (eV)', worst
    if (worst >= entry_budget) error stop 'Conduction spin mixing exceeds node budget'
  end subroutine

  ! At ky=0 the in-plane terms coincide. Reduce the Kane coefficients
  ! independently to phases times sqrt(weight/6), including the -i in PZ.
  subroutine check_interband(k,matrix)
    real(dp), intent(in) :: k
    complex(dp), intent(in) :: matrix(n,n)
    integer, parameter :: sites = n/16, half = n/2
    complex(dp), parameter :: iu = (0._dp,1._dp)
    integer, parameter :: weight(6,2) = reshape([3,4,1,0,2,2, 0,1,4,3,2,2],[6,2])
    complex(dp), parameter :: phase(6,2) = reshape([complex(dp) :: iu,-iu,iu,1._dp,1._dp,1._dp, &
        1._dp,-1._dp,1._dp,-1._dp,iu,iu],[6,2])
    integer :: v,c,row,col,a,b,st
    logical :: transverse
    real(dp) :: worst,parity
    type(interval) :: ratio_sq,factor,term,expected
    complex(dp) :: undo

    worst = 0._dp
    do c = 1,2
      do v = 1,6
        transverse = (c == 1 .and. (v == 2 .or. v == 5)) .or. (c == 2 .and. (v == 3 .or. v == 6))
        parity = merge(1._dp,-1._dp,transverse)
        undo = conjg(phase(v,c))
        call interval_divide(point(real(weight(v,c),dp)),point(6._dp),ratio_sq,st)
        if (st /= interval_success) error stop 'Kane weight failed'
        call interval_sqrt(ratio_sq,factor,st)
        if (st /= interval_success) error stop 'Kane coefficient failed'
        do col = 1,sites
          do row = 1,sites
            a = (v-1)*sites + row
            b = (5+c)*sites + col
            term = zero
            if (transverse) then
              term = point(setup%kpterms(row,col,6))
            else if (row == col) then
              call interval_multiply(point(k),point(setup%kpterms(row,col,4)),term,st)
              if (st /= interval_success) error stop 'In-plane Kane term failed'
            end if
            call interval_multiply(factor,term,expected,st)
            if (st /= interval_success) error stop 'Kane product failed'
            ! Hermitian transpose for the reverse direction, -conjg(H(-k)) for holes.
            call compare_real_entry(undo*matrix(a,b),expected,worst)
            call compare_real_entry(undo*conjg(matrix(b,a)),expected,worst)
            call compare_real_entry(-parity*undo*conjg(matrix(half+a,half+b)),expected,worst)
            call compare_real_entry(-parity*undo*matrix(half+b,half+a),expected,worst)
          end do
        end do
      end do
    end do
    print *, 'QW interband error bound (eV)', worst
    if (worst >= entry_budget) error stop 'Interband assembly exceeds node budget'
  end subroutine

  function point(x) result(value)
    real(dp), intent(in) :: x
    type(interval) :: value
    value = interval(x,x)
  end function

  subroutine compare_real_entry(actual,expected,worst)
    complex(dp), intent(in) :: actual
    type(interval), intent(in) :: expected
    real(dp), intent(inout) :: worst
    type(interval) :: error
    integer :: st
    if (aimag(actual) /= 0._dp) error stop 'Unexpected imaginary conduction term'
    call interval_subtract(point(real(actual,dp)),expected,error,st)
    if (st /= interval_success) error stop 'Conduction error enclosure failed'
    worst = max(worst,abs(error%lo),abs(error%hi))
  end subroutine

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
