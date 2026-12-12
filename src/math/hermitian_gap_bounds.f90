! Complete-basis singular-value enclosure from approximate eigenpairs.
module hermitian_gap_bounds
  use, intrinsic :: iso_fortran_env, only: real64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_next_after,ieee_value, &
      ieee_negative_inf,ieee_positive_inf
  use definitions, only: dp
  use omp_lib, only: omp_get_max_threads, omp_in_parallel
  use linalg, only: zheev, dgemm, zgemm
  use outward_intervals, only: real_interval_t, make_interval, interval_ok, &
      interval_add, interval_subtract, interval_multiply, interval_divide, interval_sqrt, &
      interval_sincos, interval_complex_dot_bounded, interval_success, interval_invalid
  implicit none
  private
  integer, parameter, public :: gap_success=0, gap_invalid=1, gap_arithmetic=2, gap_unresolved=3
  public :: enclose_minimum_singular_value, enclose_bloch_point_gap, enclose_bloch_lipschitz_bound
  public :: enclose_bloch_global_gap, export_bloch_gap_cache, restore_bloch_gap_cache
  public :: export_bloch_gap_cells,restore_bloch_gap_cells_conditional
  public :: enclose_block_contact_residual
  public :: enclose_lorentzian_point_cover
  public :: enclose_lorentzian_sample_cover
  public :: enclose_block_contact_ldos
  ! Last fully evaluated cell only; diagnostic, never a global-gap certificate.
  type,public :: bloch_gap_cell_t
    logical::valid=.false.,trig_valid=.false.
    real(dp)::left=0,right=0,endpoint_lower=0,linear_penalty=0,trig_penalty=0
    real(dp)::penalty=0,lower=0,p_norm=0,q_norm=0
  end type
  ! Opaque, process-local cache: only this module can install certified samples.
  ! Exact matrix snapshots bind entries to their operator; no external import.
  type,public :: bloch_gap_cache_t
    private
    complex(dp),allocatable::a(:,:),t(:,:)
    real(dp),allocatable::theta(:)
    type(real_interval_t),allocatable::values(:)
    logical::norms_ready=.false.
    type(real_interval_t)::norm_p,norm_q
    integer::used=0
    type(bloch_gap_cell_t),allocatable::cells(:)
    complex(dp),allocatable::cell_inverse(:,:)
    integer::cell_used=0
  end type
  type :: cinterval
    type(real_interval_t) :: re, im
  end type
  type :: relative_bloch_t
    type(cinterval),allocatable::constant(:,:),cosine(:,:),sine(:,:)
    type(real_interval_t)::rnorm
    logical::ready=.false.
  end type
contains
  ! One certified sample also covers a domain containing its energy. This can
  ! give a coarse continuous enclosure without many costly contact solves.
  subroutine enclose_lorentzian_point_cover(energy,sample,domain,eta,cover,status)
    real(dp),intent(in)::energy,eta
    type(real_interval_t),intent(in)::sample,domain
    type(real_interval_t),intent(out)::cover
    integer,intent(out)::status
    type(real_interval_t)::left_distance,right_distance
    integer::st
    cover=real_interval_t();status=gap_invalid
    if(.not.interval_ok(domain) .or. .not.interval_ok(sample)) return
    if(.not.ieee_is_finite(energy) .or. .not.ieee_is_finite(eta)) return
    if(sample%lo<0.0_dp .or. eta<=0.0_dp) return
    if(energy<domain%lo .or. energy>domain%hi) return
    status=gap_arithmetic
    call interval_subtract(real_interval_t(energy,energy), &
      real_interval_t(domain%lo,domain%lo),left_distance,st)
    if(st/=interval_success) return
    call interval_subtract(real_interval_t(domain%hi,domain%hi), &
      real_interval_t(energy,energy),right_distance,st)
    if(st/=interval_success) return
    call enclose_lorentzian_distance_cover([sample], &
      max(left_distance%hi,right_distance%hi),eta,cover,status)
  end subroutine
  ! Conditional cover for one positive Lorentzian spectral measure at fixed eta.
  ! Caller supplies certified samples of the SAME observable/Hermitian model.
  ! Exact endpoints and ordered samples cover the domain; this routine does not
  ! certify sample provenance or turn numerical samples into enclosures.
  subroutine enclose_lorentzian_sample_cover(energies,samples,domain,eta,cover,status)
    real(dp),intent(in)::energies(:),eta
    type(real_interval_t),intent(in)::samples(:),domain
    type(real_interval_t),intent(out)::cover
    integer,intent(out)::status
    type(real_interval_t)::step,half_step,probe
    real(dp)::distance
    integer::i,st,n
    cover=real_interval_t();status=gap_invalid
    n=size(energies)
    if(n<2 .or. size(samples)/=n) return
    if(.not.interval_ok(domain) .or. .not.ieee_is_finite(eta)) return
    if(eta<=0.0_dp .or. domain%lo>=domain%hi) return
    if(any(.not.ieee_is_finite(energies))) return
    if(energies(1)/=domain%lo .or. energies(n)/=domain%hi) return
    do i=1,n
      if(.not.interval_ok(samples(i))) return
      if(samples(i)%lo<0.0_dp) return
      if(i>1) then
        if(energies(i)<=energies(i-1)) return
      endif
    enddo
    status=gap_arithmetic
    call make_interval(0.0_dp,0.0_dp,probe,st)
    if(st/=interval_success) return
    distance=0.0_dp
    do i=2,n
      call interval_subtract(real_interval_t(energies(i),energies(i)), &
        real_interval_t(energies(i-1),energies(i-1)),step,st)
      if(st/=interval_success) return
      call interval_multiply(step,real_interval_t(0.5_dp,0.5_dp),half_step,st)
      if(st/=interval_success) return
      distance=max(distance,half_step%hi)
    enddo
    call enclose_lorentzian_distance_cover(samples,distance,eta,cover,status)
  end subroutine
  ! Inputs were checked by the public point/grid adapters. Always guard IEEE
  ! before an identity, including an exactly zero sample or distance.
  subroutine enclose_lorentzian_distance_cover(samples,distance,eta,cover,status)
    type(real_interval_t),intent(in)::samples(:)
    real(dp),intent(in)::distance,eta
    type(real_interval_t),intent(out)::cover
    integer,intent(out)::status
    type(real_interval_t)::ratio,half_ratio,square,root,base,factor,lower,upper,probe
    real(dp)::min_sample,max_sample
    integer::st
    cover=real_interval_t();status=gap_arithmetic
    call make_interval(0.0_dp,0.0_dp,probe,st)
    if(st/=interval_success) return
    ! Optimal uniform ratio of two Lorentzians separated by t=distance/eta:
    ! K=(sqrt(1+(t/2)^2)+t/2)^2. For K>=1, (K-1)^2=K*t^2 makes
    ! K*((x+t)^2+1)-(x^2+1) a nonnegative quadratic for every real x.
    ! Reversing the shift gives 1/K as the lower ratio. Positive spectral
    ! weights preserve both inequalities on summation, for the SAME measure.
    call interval_divide(real_interval_t(distance,distance),real_interval_t(eta,eta),ratio,st)
    if(st/=interval_success) return
    call interval_multiply(ratio,real_interval_t(0.5_dp,0.5_dp),half_ratio,st)
    if(st/=interval_success) return
    call interval_multiply(half_ratio,half_ratio,square,st)
    if(st/=interval_success) return
    call interval_add(real_interval_t(1.0_dp,1.0_dp),square,base,st)
    if(st/=interval_success) return
    call interval_sqrt(base,root,st)
    if(st/=interval_success) return
    call interval_add(root,half_ratio,base,st)
    if(st/=interval_success) return
    call interval_multiply(base,base,factor,st)
    if(st/=interval_success) return
    min_sample=minval(samples%lo);max_sample=maxval(samples%hi)
    call interval_divide(real_interval_t(min_sample,min_sample), &
      real_interval_t(factor%hi,factor%hi),lower,st)
    if(st/=interval_success) return
    call interval_multiply(real_interval_t(max_sample,max_sample), &
      real_interval_t(factor%hi,factor%hi),upper,st)
    if(st/=interval_success) return
    call make_interval(max(0.0_dp,lower%lo),upper%hi,cover,st)
    if(st/=interval_success) then
      cover=real_interval_t();return
    endif
    status=gap_success
  end subroutine

  ! Bound ||B - ((E+i eta)I-H)X||_F for block-tridiagonal H with onsite A,
  ! upper block T and lower block T^H. X is approximate; this routine makes
  ! no Hermitian or LDOS acceptance claim. Componentwise complex L1 bounds and
  ! sqrt(number of residual entries) give a conservative Frobenius enclosure.
  subroutine enclose_block_contact_residual(a,t,energy,eta,selector_rows,x,residual_norm,status)
    complex(dp), intent(in) :: a(:,:),t(:,:),x(:,:,:)
    real(dp), intent(in) :: energy,eta
    integer, intent(in) :: selector_rows(:)
    type(real_interval_t), intent(out) :: residual_norm
    integer, intent(out) :: status
    type(cinterval), allocatable :: an(:,:),tn(:,:),xn(:,:,:)
    type(cinterval) :: z
    type(real_interval_t) :: sm_i,sx_i,scale_product,component,zero,one,count_d,count_s,count_r
    type(real_interval_t) :: count_tmp,count_root,q_i,total
    real(dp) :: sm,sx,qmax,column_q
    logical :: arithmetic_failed
    integer :: d,nsites,r,n,i,j,k,st,ast,workers

    residual_norm=real_interval_t(); status=gap_invalid
    d=size(a,1); nsites=size(x,2); r=size(selector_rows)
    if(d<1.or.size(a,2)/=d.or.size(t,1)/=d.or.size(t,2)/=d) return
    if(d>huge(n)/3) return
    if(nsites<1.or.r<1.or.size(x,1)/=d.or.size(x,3)/=r) return
    if(.not.ieee_is_finite(energy).or..not.ieee_is_finite(eta).or.eta<=0.0_dp) return
    if(nsites>huge(n)/d) return
    n=d*nsites
    do i=1,r
      if(selector_rows(i)<1.or.selector_rows(i)>n) return
      if(i>1)then
        if(any(selector_rows(1:i-1)==selector_rows(i)))return
      end if
    end do
    sm=max(abs(energy),abs(eta)); sx=0.0_dp
    do j=1,d
      do i=1,d
        if(.not.finite_complex(a(i,j)).or..not.finite_complex(t(i,j)))return
        sm=max(sm,abs(real(a(i,j),dp)),abs(aimag(a(i,j))),abs(real(t(i,j),dp)),abs(aimag(t(i,j))))
      end do
    end do
    do j=1,r
      do i=1,nsites
        do k=1,d
          if(.not.finite_complex(x(k,i,j)))return
          sx=max(sx,abs(real(x(k,i,j),dp)),abs(aimag(x(k,i,j))))
        end do
      end do
    end do
    if(sx==0.0_dp)then
      call make_interval(real(r,dp),real(r,dp),count_r,st); if(st/=interval_success)goto 900
      call interval_sqrt(count_r,count_root,st); if(st/=interval_success)goto 900
      call make_interval(0.0_dp,count_root%hi,residual_norm,st); if(st/=interval_success)goto 900
      status=gap_success; return
    end if
    call make_interval(sm,sm,sm_i,st); if(st/=interval_success)goto 900
    call make_interval(sx,sx,sx_i,st); if(st/=interval_success)goto 900
    call interval_multiply(sm_i,sx_i,scale_product,st); if(st/=interval_success)goto 900
    call make_interval(0.0_dp,0.0_dp,zero,st); if(st/=interval_success)goto 900
    call make_interval(1.0_dp,1.0_dp,one,st); if(st/=interval_success)goto 900
    allocate(an(d,d),tn(d,d),xn(d,nsites,r),stat=ast)
    if(ast/=0)goto 900
    do j=1,d
      do i=1,d
        call normalized_complex(a(i,j),sm_i,an(i,j),st); if(st/=interval_success)goto 900
        call normalized_complex(t(i,j),sm_i,tn(i,j),st); if(st/=interval_success)goto 900
      end do
    end do
    do j=1,r
      do i=1,nsites
        do k=1,d
          call normalized_complex(x(k,i,j),sx_i,xn(k,i,j),st); if(st/=interval_success)goto 900
        end do
      end do
    end do
    z%re=zero; z%im=zero
    call make_interval(energy,energy,component,st); if(st/=interval_success)goto 900
    call interval_divide(component,sm_i,z%re,st); if(st/=interval_success)goto 900
    call make_interval(eta,eta,component,st); if(st/=interval_success)goto 900
    call interval_divide(component,sm_i,z%im,st); if(st/=interval_success)goto 900
    qmax=0.0_dp; arithmetic_failed=.false.
    workers=min(2,omp_get_max_threads(),r)
    if(omp_in_parallel())workers=1
    !$omp parallel do default(none) num_threads(workers) if(workers>1) schedule(static) &
    !$omp shared(r,selector_rows,an,tn,xn,z,zero,one,scale_product,workers) &
    !$omp private(j,column_q,st) reduction(max:qmax) reduction(.or.:arithmetic_failed)
    do j=1,r
      call contact_residual_column(an,tn,xn(:,:,j),z,zero,one,scale_product,selector_rows(j),column_q,st)
      if(st/=interval_success)then
        arithmetic_failed=.true.
      else
        qmax=max(qmax,column_q)
      endif
    enddo
    !$omp end parallel do
    if(arithmetic_failed)goto 900
    call make_interval(real(d,dp),real(d,dp),count_d,st); if(st/=interval_success)goto 900
    call make_interval(real(nsites,dp),real(nsites,dp),count_s,st); if(st/=interval_success)goto 900
    call make_interval(real(r,dp),real(r,dp),count_r,st); if(st/=interval_success)goto 900
    call interval_multiply(count_d,count_s,count_tmp,st); if(st/=interval_success)goto 900
    call interval_multiply(count_tmp,count_r,total,st); if(st/=interval_success)goto 900
    call interval_sqrt(total,count_root,st); if(st/=interval_success)goto 900
    call make_interval(qmax,qmax,q_i,st); if(st/=interval_success)goto 900
    call interval_multiply(count_root,q_i,total,st); if(st/=interval_success)goto 900
    call make_interval(0.0_dp,total%hi,residual_norm,st); if(st/=interval_success)goto 900
    status=gap_success; return
900 residual_norm=real_interval_t(); status=gap_arithmetic
  end subroutine enclose_block_contact_residual

  ! Each selector column uses the same bounded endpoint dot; only finite
  ! maxima are reduced across columns. Every worker
  ! retains the public IEEE checks, including its own rounding/underflow state.
  subroutine contact_residual_column(an,tn,xn,z,zero,one,scale_product,selector_row,qmax,status)
    type(cinterval),intent(in)::an(:,:),tn(:,:),xn(:,:),z
    type(real_interval_t),intent(in)::zero,one,scale_product
    integer,intent(in)::selector_row
    real(dp),intent(out)::qmax
    integer,intent(out)::status
    type(cinterval)::entry,term,acc,actual,bval,resid
    type(real_interval_t),allocatable::dot_x_re(:),dot_x_im(:),dot_y_re(:),dot_y_im(:)
    integer::d,nsites,row,site,orbital,i,k,l,ndot,st,ast
    real(dp)::q
    qmax=0.0_dp; status=interval_success
    d=size(an,1); nsites=size(xn,2)
    allocate(dot_x_re(3*d),dot_x_im(3*d),dot_y_re(3*d),dot_y_im(3*d),stat=ast)
    if(ast/=0)goto 900
    row=selector_row; site=(row-1)/d+1; orbital=mod(row-1,d)+1
    do i=1,nsites
      do k=1,d
        acc%re=zero; acc%im=zero; ndot=0
        do l=1,d
          entry=an(k,l)
          if(k==l)then
            call complex_add(z,negative_of(an(k,l)),term,st); if(st/=interval_success)goto 900
            entry=term
          else
            entry=negative_of(entry)
          end if
          if(.not.exact_zero_complex_interval(entry))then
            ndot=ndot+1
            dot_x_re(ndot)=entry%re; dot_x_im(ndot)=entry%im
            dot_y_re(ndot)=xn(l,i)%re; dot_y_im(ndot)=xn(l,i)%im
          end if
          if(i<nsites)then
            entry=negative_of(tn(k,l))
            if(.not.exact_zero_complex_interval(entry))then
              ndot=ndot+1
              dot_x_re(ndot)=entry%re; dot_x_im(ndot)=entry%im
              dot_y_re(ndot)=xn(l,i+1)%re; dot_y_im(ndot)=xn(l,i+1)%im
            end if
          end if
          if(i>1)then
            entry=negative_of(conjugate(tn(l,k)))
            if(.not.exact_zero_complex_interval(entry))then
              ndot=ndot+1
              dot_x_re(ndot)=entry%re; dot_x_im(ndot)=entry%im
              dot_y_re(ndot)=xn(l,i-1)%re; dot_y_im(ndot)=xn(l,i-1)%im
            end if
          end if
        end do
        call interval_complex_dot_bounded(dot_x_re(1:ndot),dot_x_im(1:ndot), &
            dot_y_re(1:ndot),dot_y_im(1:ndot),acc%re,acc%im,actual%re,actual%im,st)
        if(st/=interval_success)goto 900
        acc=actual
        call complex_scale(acc,scale_product,actual,st); if(st/=interval_success)goto 900
        bval%re=zero; bval%im=zero
        if(i==site.and.k==orbital)bval%re=one
        call complex_subtract(bval,actual,resid,st); if(st/=interval_success)goto 900
        call complex_l1_upper(resid,q,st); if(st/=interval_success)goto 900
        qmax=max(qmax,q)
      end do
    end do
    return
900 status=gap_arithmetic; qmax=0.0_dp
  end subroutine contact_residual_column


  pure logical function exact_zero_complex_interval(x)
    type(cinterval),intent(in)::x
    exact_zero_complex_interval = x%re%lo==0.0_real64 .and. x%re%hi==0.0_real64 .and. &
                                  x%im%lo==0.0_real64 .and. x%im%hi==0.0_real64
  end function

  function negative_of(x) result(y)
    type(cinterval),intent(in)::x
    type(cinterval)::y
    y%re%lo=-x%re%hi; y%re%hi=-x%re%lo
    y%im%lo=-x%im%hi; y%im%hi=-x%im%lo
  end function

  ! Uniformly enclose ||dH/dtheta||_2 for H=A+T exp(i theta)+T^H exp(-i theta).
  ! Since dH/dtheta=iT exp(i theta)-iT^H exp(-i theta), its spectral norm
  ! is at most 2||T||_2 <= 2||T||_F. Normalize every real component by one
  ! common maximum component before squaring, so neither component squares nor
  ! their sum can overflow. Outward interval arithmetic encloses the normalized
  ! Frobenius norm; the final outward multiplications restore scale and factor 2.
  subroutine enclose_bloch_lipschitz_bound(t,bound,status)
    complex(dp), intent(in) :: t(:,:)
    type(real_interval_t), intent(out) :: bound
    integer, intent(out) :: status
    type(real_interval_t) :: scale_i,zero,component,normalized,square,total,root,two,tmp,scaled
    real(dp) :: scale,count,terms,maximum,point_sum
    real(dp),allocatable::qr(:,:),qi(:,:)
    type(real_interval_t)::u,eta,one,den,ki,ni,mq,division_error,gamma
    type(real_interval_t)::p,q,r,error,normalization,arithmetic
    integer :: n,i,j,st
    bound=real_interval_t(); status=gap_invalid
    n=size(t,1)
    if(n<1 .or. size(t,2)/=n)return
    scale=0.0_dp
    do j=1,n
      do i=1,n
        if(.not.finite_complex(t(i,j)))return
        scale=max(scale,abs(real(t(i,j),dp)),abs(aimag(t(i,j))))
      end do
    end do
    if(scale==0.0_dp)then
      call make_interval(0.0_dp,0.0_dp,bound,status)
      if(status/=interval_success)status=gap_arithmetic
      return
    end if
    call make_interval(scale,scale,scale_i,st); if(st/=interval_success)goto 900
    call make_interval(0.0_dp,0.0_dp,zero,st); if(st/=interval_success)goto 900
    count=4._dp*real(n,dp)*real(n,dp)+2._dp
    terms=2._dp*real(n,dp)*real(n,dp)
    if(count>2._dp**51)goto 900
    allocate(qr(n,n),qi(n,n),stat=st)
    if(st/=0)goto 900
    qr=real(t,dp)/scale;qi=aimag(t)/scale
    if(any(.not.ieee_is_finite(qr)).or.any(.not.ieee_is_finite(qi)))goto 900
    maximum=max(maxval(abs(qr)),maxval(abs(qi)))
    point_sum=sum(qr*qr)+sum(qi*qi)
    if(.not.ieee_is_finite(point_sum).or.point_sum<0._dp)goto 900
    call make_interval(epsilon(1._dp)/2,epsilon(1._dp)/2,u,st);if(st/=interval_success)goto 900
    call make_interval(ieee_next_after(0._dp,1._dp),ieee_next_after(0._dp,1._dp),eta,st)
    if(st/=interval_success)goto 900
    call make_interval(1._dp,1._dp,one,st);if(st/=interval_success)goto 900
    call make_interval(maximum,maximum,mq,st);if(st/=interval_success)goto 900
    call interval_multiply(u,mq,p,st);if(st/=interval_success)goto 900
    call interval_add(p,eta,q,st);if(st/=interval_success)goto 900
    call interval_subtract(one,u,den,st);if(st/=interval_success)goto 900
    call interval_divide(q,den,division_error,st);if(st/=interval_success)goto 900
    ! Normalization: sum |exact_q^2-q^2| <= terms*(2*MQ*d+d^2).
    call make_interval(terms,terms,ni,st);if(st/=interval_success)goto 900
    call interval_multiply(mq,division_error,p,st);if(st/=interval_success)goto 900
    call scale_interval(p,2._dp,q,st);if(st/=interval_success)goto 900
    call interval_multiply(division_error,division_error,r,st);if(st/=interval_success)goto 900
    call interval_add(q,r,p,st);if(st/=interval_success)goto 900
    call interval_multiply(ni,p,normalization,st);if(st/=interval_success)goto 900
    ! Products and positive summation: <=count roundings in any classical order.
    call make_interval(count,count,ki,st);if(st/=interval_success)goto 900
    call interval_multiply(ki,u,p,st);if(st/=interval_success)goto 900
    call interval_subtract(one,p,den,st);if(st/=interval_success)goto 900
    if(den%lo<=0._dp)goto 900
    call interval_divide(p,den,gamma,st);if(st/=interval_success)goto 900
    call interval_multiply(mq,mq,p,st);if(st/=interval_success)goto 900
    call interval_multiply(ni,p,q,st);if(st/=interval_success)goto 900
    call interval_multiply(gamma,q,p,st);if(st/=interval_success)goto 900
    call interval_multiply(ki,eta,q,st);if(st/=interval_success)goto 900
    call interval_divide(q,den,r,st);if(st/=interval_success)goto 900
    call interval_add(p,r,arithmetic,st);if(st/=interval_success)goto 900
    call interval_add(normalization,arithmetic,error,st);if(st/=interval_success)goto 900
    call make_interval(point_sum,point_sum,p,st);if(st/=interval_success)goto 900
    call interval_add(p,error,q,st);if(st/=interval_success)goto 900
    total=real_interval_t(0._dp,q%hi)
    call interval_sqrt(total,root,st); if(st/=interval_success)goto 900
    call make_interval(2.0_dp,2.0_dp,two,st); if(st/=interval_success)goto 900
    call interval_multiply(root,two,tmp,st); if(st/=interval_success)goto 900
    call interval_multiply(tmp,scale_i,scaled,st); if(st/=interval_success)goto 900
    if(.not.interval_ok(scaled) .or. scaled%hi<0.0_dp)goto 900
    call make_interval(0.0_dp,scaled%hi,bound,st); if(st/=interval_success)goto 900
    status=gap_success; return
900 bound=real_interval_t(); status=gap_arithmetic
  end subroutine

  ! Enclose the normalized selected LDOS from approximate contact solutions.
  ! Selectors are generic unique basis rows; physical callers must provide the
  ! complete per-site Nambu selectors and matching validated A,T blocks.
  subroutine enclose_block_contact_ldos(a,t,energy,eta,selector_rows,x,n_region,ldos,status)
    complex(dp), intent(in) :: a(:,:),t(:,:),x(:,:,:)
    real(dp), intent(in) :: energy,eta
    integer, intent(in) :: selector_rows(:),n_region
    type(real_interval_t), intent(out) :: ldos
    integer, intent(out) :: status
    real(dp), parameter :: pi_lower=3.141592653589793_dp, pi_upper=3.141592653589794_dp
    type(real_interval_t) :: residual,trace,component,pi_i,eta_i,region_i,denom,normalized
    type(real_interval_t) :: count_i,root_count,radius,negative_radius,lo_i,hi_i,norm_ldos
    integer :: d,nsites,r,i,row,orbital,site,st

    ldos=real_interval_t(); status=gap_invalid
    d=size(a,1); nsites=size(x,2); r=size(selector_rows)
    if(n_region<1.or.n_region>nsites)return
    if(d<1.or.size(a,2)/=d)return
    do i=1,d
      do row=1,d
        if(a(row,i)/=conjg(a(i,row)))return
      end do
    end do
    call enclose_block_contact_residual(a,t,energy,eta,selector_rows,x,residual,st)
    if(st/=gap_success)then
      status=st; return
    end if
    call make_interval(0.0_dp,0.0_dp,trace,st); if(st/=interval_success)goto 900
    do i=1,r
      row=selector_rows(i); orbital=mod(row-1,d)+1; site=(row-1)/d+1
      call make_interval(-aimag(x(orbital,site,i)),-aimag(x(orbital,site,i)),component,st)
      if(st/=interval_success)goto 900
      call interval_add(trace,component,normalized,st); if(st/=interval_success)goto 900
      trace=normalized
    end do
    call make_interval(pi_lower,pi_upper,pi_i,st); if(st/=interval_success)goto 900
    call make_interval(real(n_region,dp),real(n_region,dp),region_i,st); if(st/=interval_success)goto 900
    call interval_multiply(pi_i,region_i,denom,st); if(st/=interval_success)goto 900
    call interval_divide(trace,denom,normalized,st); if(st/=interval_success)goto 900

    call make_interval(real(r,dp),real(r,dp),count_i,st); if(st/=interval_success)goto 900
    call interval_sqrt(count_i,root_count,st); if(st/=interval_success)goto 900
    call make_interval(eta,eta,eta_i,st); if(st/=interval_success)goto 900
    call interval_multiply(pi_i,eta_i,denom,st); if(st/=interval_success)goto 900
    call interval_multiply(denom,region_i,component,st); if(st/=interval_success)goto 900
    call interval_multiply(root_count,residual,lo_i,st); if(st/=interval_success)goto 900
    call interval_divide(lo_i,component,radius,st); if(st/=interval_success)goto 900
    if(.not.interval_ok(radius))goto 900
    radius%lo=max(0.0_dp,radius%lo)
    call make_interval(-radius%hi,-radius%lo,negative_radius,st); if(st/=interval_success)goto 900
    call interval_add(normalized,negative_radius,lo_i,st); if(st/=interval_success)goto 900
    call interval_add(normalized,radius,hi_i,st); if(st/=interval_success)goto 900
    if(.not.interval_ok(lo_i).or..not.interval_ok(hi_i).or.hi_i%hi<0.0_dp)goto 900
    call make_interval(max(0.0_dp,lo_i%lo),hi_i%hi,ldos,st); if(st/=interval_success)goto 900
    ! For Hermitian H, -Im G = eta*G^dagger*G. Use the SAME full-chain
    ! residual to enclose eta*||G B||_F**2/(pi*n_region), then intersect.
    ! If the optional norm arithmetic cannot represent its range, retain
    ! the already valid trace bound. An empty intersection fails closed.
    call interval_multiply(pi_i,region_i,denom,st); if(st/=interval_success)goto 900
    call contact_norm_ldos(x,residual,eta_i,denom,norm_ldos,st)
    if(st==interval_success)then
      call make_interval(max(ldos%lo,norm_ldos%lo),min(ldos%hi,norm_ldos%hi),component,st)
      if(st/=interval_success)goto 900
      ldos=component
    end if
    status=gap_success; return
900 ldos=real_interval_t(); status=gap_arithmetic
  end subroutine

  ! Private enhancement: scaled solution norm, with the existing bounded-dot
  ! gamma and additive subnormal error model. Only O(d*nsites) scratch space.
  subroutine contact_norm_ldos(x,residual,eta_i,denom,ldos,status)
    complex(dp), intent(in) :: x(:,:,:)
    type(real_interval_t), intent(in) :: residual,eta_i,denom
    type(real_interval_t), intent(out) :: ldos
    integer, intent(out) :: status
    type(real_interval_t), allocatable :: xr(:),xi(:),minus_xi(:)
    type(real_interval_t) :: zero,scale_i,q,part,imag_part,tmp,norm,delta, &
        lower,upper,square,weighted,low_value,high_value
    real(dp) :: scale,negative_infinity,positive_infinity,value
    integer :: d,nsites,r,i,j,k,n,st,ast
    ldos=real_interval_t();status=1
    d=size(x,1);nsites=size(x,2);r=size(x,3)
    if(d<1.or.nsites<1.or.r<1)return
    if(nsites>huge(n)/d)return
    n=d*nsites
    ! The caller has validated all x components and the residual contract.
    scale=max(maxval(abs(real(x,dp))),maxval(abs(aimag(x))))
    call make_interval(0.0_dp,0.0_dp,zero,st);if(st/=interval_success)return
    norm=zero
    if(scale>0.0_dp)then
      allocate(xr(n),xi(n),minus_xi(n),stat=ast);if(ast/=0)return
      call make_interval(scale,scale,scale_i,st);if(st/=interval_success)return
      negative_infinity=ieee_value(scale,ieee_negative_inf)
      positive_infinity=ieee_value(scale,ieee_positive_inf)
      q=zero
      do j=1,r
        n=0
        do i=1,nsites
          do k=1,d
            n=n+1
            ! Finite components and the IEEE/gradual-underflow contract have
            ! already been checked. One division, widened one ULP each way,
            ! encloses the exact scaled point, even when it underflows to zero.
            ! |component/scale| <= 1 prevents overflow. Preserve exact zeros.
            xr(n)=zero;xi(n)=zero
            if(real(x(k,i,j),dp)/=0.0_dp)then
              value=real(x(k,i,j),dp)/scale
              xr(n)%lo=ieee_next_after(value,negative_infinity)
              xr(n)%hi=ieee_next_after(value,positive_infinity)
            end if
            if(aimag(x(k,i,j))/=0.0_dp)then
              value=aimag(x(k,i,j))/scale
              xi(n)%lo=ieee_next_after(value,negative_infinity)
              xi(n)%hi=ieee_next_after(value,positive_infinity)
            end if
            minus_xi(n)%lo=-xi(n)%hi;minus_xi(n)%hi=-xi(n)%lo
          end do
        end do
        call interval_complex_dot_bounded(xr,xi,xr,minus_xi,zero,zero,part,imag_part,st)
        if(st/=interval_success)return
        call interval_add(q,part,tmp,st);if(st/=interval_success)return
        q=tmp
      end do
      ! The exact squared norm is nonnegative, despite outward roundoff.
      q%lo=max(0.0_dp,q%lo)
      call interval_sqrt(q,tmp,st);if(st/=interval_success)return
      call interval_multiply(tmp,scale_i,norm,st);if(st/=interval_success)return
      norm%lo=max(0.0_dp,norm%lo)
    end if
    call interval_divide(residual,eta_i,delta,st);if(st/=interval_success)return
    call interval_subtract(norm,delta,lower,st);if(st/=interval_success)return
    lower%lo=max(0.0_dp,lower%lo);lower%hi=max(0.0_dp,lower%hi)
    call interval_add(norm,delta,upper,st);if(st/=interval_success)return
    call interval_multiply(lower,lower,square,st);if(st/=interval_success)return
    square%lo=max(0.0_dp,square%lo)
    call interval_multiply(eta_i,square,weighted,st);if(st/=interval_success)return
    call interval_divide(weighted,denom,low_value,st);if(st/=interval_success)return
    call interval_multiply(upper,upper,square,st);if(st/=interval_success)return
    call interval_multiply(eta_i,square,weighted,st);if(st/=interval_success)return
    call interval_divide(weighted,denom,high_value,st);if(st/=interval_success)return
    call make_interval(max(0.0_dp,low_value%lo),high_value%hi,ldos,status)
  end subroutine

  ! Norms of the exact algebraic coefficients P=T+T^H, Q=i(T-T^H).
  ! Normalize BEFORE adding; batched bounds retain construction rounding
  ! and every component. These are bounds, never replacement physical blocks.
  subroutine bloch_trigonometric_norms(t,np,nq,status)
    complex(dp),intent(in)::t(:,:)
    type(real_interval_t),intent(out)::np,nq
    integer,intent(out)::status
    real(dp),allocatable::tr(:,:),ti(:,:)
    complex(dp),allocatable::p(:,:),q(:,:)
    type(real_interval_t)::u,eta,den,mq,x,y,d,rounding,radius,error,bp,bq,tmp,induced
    real(dp)::scale,maximum
    integer::n,st
    np=real_interval_t();nq=real_interval_t();status=gap_arithmetic
    n=size(t,1)
    if(n<1.or.size(t,2)/=n)return
    if(any(.not.ieee_is_finite(real(t,dp))).or.any(.not.ieee_is_finite(aimag(t))))return
    scale=max(maxval(abs(real(t,dp))),maxval(abs(aimag(t))))
    if(scale==0._dp)then
      np=real_interval_t(0._dp,0._dp);nq=np;status=gap_success;return
    endif
    allocate(tr(n,n),ti(n,n),p(n,n),q(n,n),stat=st);if(st/=0)return
    tr=real(t,dp)/scale;ti=aimag(t)/scale
    if(any(.not.ieee_is_finite(tr)).or.any(.not.ieee_is_finite(ti)))return
    maximum=max(maxval(abs(tr)),maxval(abs(ti)))
    ! Each normalized component differs from its point quotient by at most d.
    call make_interval(epsilon(1._dp)/2,epsilon(1._dp)/2,u,st);if(st/=interval_success)return
    call make_interval(ieee_next_after(0._dp,1._dp),ieee_next_after(0._dp,1._dp),eta,st)
    if(st/=interval_success)return
    call interval_subtract(real_interval_t(1._dp,1._dp),u,den,st);if(st/=interval_success)return
    mq=real_interval_t(maximum,maximum)
    call interval_multiply(u,mq,x,st);if(st/=interval_success)return
    call interval_add(x,eta,y,st);if(st/=interval_success)return
    call interval_divide(y,den,d,st);if(st/=interval_success)return
    p=cmplx(tr+transpose(tr),ti-transpose(ti),dp)
    ! Multiplication of T-Tdagger by i preserves its Frobenius norm.
    q=cmplx(tr-transpose(tr),ti+transpose(ti),dp)
    maximum=max(maxval(abs(real(p,dp))),maxval(abs(aimag(p))), &
      maxval(abs(real(q,dp))),maxval(abs(aimag(q))))
    if(.not.ieee_is_finite(maximum))return
    mq=real_interval_t(maximum,maximum)
    ! For each addition/subtraction, |exact-fl| <= (u*|fl|+eta)/(1-u).
    ! Include BOTH input quotient errors; no cancellation is discarded.
    call interval_multiply(u,mq,x,st);if(st/=interval_success)return
    call interval_add(x,eta,y,st);if(st/=interval_success)return
    call interval_divide(y,den,rounding,st);if(st/=interval_success)return
    call scale_interval(d,2._dp,x,st);if(st/=interval_success)return
    call interval_add(x,rounding,radius,st);if(st/=interval_success)return
    ! Matrix spectral error <= Frobenius error <= 2*n*component_radius.
    call scale_interval(radius,2._dp*real(n,dp),error,st);if(st/=interval_success)return
    call enclose_bloch_lipschitz_bound(p,bp,st);if(st/=gap_success)return
    call enclose_bloch_lipschitz_bound(q,bq,st);if(st/=gap_success)return
    call scale_interval(bp,.5_dp,x,st);if(st/=interval_success)return
    call gram_induced_norm(p,induced,st,2)
    if(st==interval_success)x%hi=min(x%hi,induced%hi)
    call point_induced_norm(p,induced,st)
    if(st==interval_success)x%hi=min(x%hi,induced%hi)
    call interval_add(x,error,tmp,st);if(st/=interval_success)return
    call scale_interval(tmp,scale,np,st);if(st/=interval_success)return
    call scale_interval(bq,.5_dp,x,st);if(st/=interval_success)return
    call gram_induced_norm(q,induced,st,2)
    if(st==interval_success)x%hi=min(x%hi,induced%hi)
    call point_induced_norm(q,induced,st)
    if(st==interval_success)x%hi=min(x%hi,induced%hi)
    call interval_add(x,error,tmp,st);if(st/=interval_success)return
    call scale_interval(tmp,scale,nq,st);if(st/=interval_success)return
    status=gap_success
  end subroutine

  ! ||B||2^2=||B^H B||2. Three classical real DGEMMs, with a full
  ! component error bound; no eigenvectors/bands/entries are discarded.
  recursive subroutine gram_induced_norm(b,bound,status,levels)
    complex(dp),intent(in)::b(:,:)
    type(real_interval_t),intent(out)::bound
    integer,intent(out)::status
    integer,intent(in)::levels
    real(dp),allocatable::r(:,:),im(:,:),rr(:,:),ii(:,:),ri(:,:)
    complex(dp),allocatable::g(:,:)
    type(real_interval_t)::u,eta,ki,den,ku,gamma,mm,p,q,e,rounding,radius,upper,tmp,tighter
    real(dp)::maximum,k
    integer::n,st
    bound=real_interval_t();status=interval_invalid
    n=size(b,1)
    if(n<1.or.size(b,2)/=n)return
    if(levels<1.or.levels>2)return
    k=2._dp*real(n,dp)+2._dp
    if(k>2._dp**51)return
    allocate(r(n,n),im(n,n),rr(n,n),ii(n,n),ri(n,n),g(n,n),stat=st)
    if(st/=0)return
    r=real(b,dp);im=aimag(b)
    maximum=max(maxval(abs(r)),maxval(abs(im)))
    if(.not.ieee_is_finite(maximum))return
    u=real_interval_t(epsilon(1._dp)/2,epsilon(1._dp)/2)
    eta=real_interval_t(ieee_next_after(0._dp,1._dp),ieee_next_after(0._dp,1._dp))
    ki=real_interval_t(k,k);mm=real_interval_t(maximum,maximum)
    call interval_multiply(ki,u,ku,st);if(st/=interval_success)return
    call interval_subtract(real_interval_t(1._dp,1._dp),ku,den,st)
    if(st/=interval_success)return
    if(den%lo<=0._dp)return
    call interval_divide(ku,den,gamma,st);if(st/=interval_success)return
    call interval_multiply(mm,mm,p,st);if(st/=interval_success)return
    call scale_interval(p,real(n,dp),q,st);if(st/=interval_success)return
    call interval_multiply(gamma,q,p,st);if(st/=interval_success)return
    call interval_multiply(ki,eta,q,st);if(st/=interval_success)return
    call interval_divide(q,den,tmp,st);if(st/=interval_success)return
    call interval_add(p,tmp,e,st);if(st/=interval_success)return
    call dgemm('T','N',n,n,n,1._dp,r,n,r,n,0._dp,rr,n)
    call dgemm('T','N',n,n,n,1._dp,im,n,im,n,0._dp,ii,n)
    call dgemm('T','N',n,n,n,1._dp,r,n,im,n,0._dp,ri,n)
    g=cmplx(rr+ii,ri-transpose(ri),dp)
    if(any(.not.ieee_is_finite(real(g,dp))).or.any(.not.ieee_is_finite(aimag(g))))return
    maximum=max(maxval(abs(real(g,dp))),maxval(abs(aimag(g))))
    call interval_multiply(u,real_interval_t(maximum,maximum),p,st)
    if(st/=interval_success)return
    call interval_add(p,eta,q,st);if(st/=interval_success)return
    call interval_subtract(real_interval_t(1._dp,1._dp),u,den,st)
    if(st/=interval_success)return
    call interval_divide(q,den,rounding,st);if(st/=interval_success)return
    call scale_interval(e,2._dp,p,st);if(st/=interval_success)return
    call interval_add(p,rounding,radius,st);if(st/=interval_success)return
    call point_induced_norm(g,upper,st);if(st/=interval_success)return
    if(levels>1)then
      ! Bound the exact point Gram center recursively; its own product error
      ! is enclosed there. Keep this level's original assembly error below.
      call gram_induced_norm(g,tighter,st,levels-1)
      if(st==interval_success)upper%hi=min(upper%hi,tighter%hi)
    endif
    ! Per-real/imag radius gives ||error||2 <= ||error||F <= 2*n*radius.
    call scale_interval(radius,2._dp*real(n,dp),p,st);if(st/=interval_success)return
    call interval_add(upper,p,tmp,st);if(st/=interval_success)return
    tmp%lo=max(0._dp,tmp%lo)
    call interval_sqrt(tmp,bound,status)
  end subroutine

  ! Full complex point matrix: ||B||2 <= max(||B||1,||B||inf).
  ! Component L1 majorizes magnitude. Nonnegative sums use classical IEEE
  ! additions; k bounds every path and accumulated absolute underflow errors.
  ! fl_sum >= (1-k*u)*exact_sum-k*eta, hence exact_sum <= (fl_sum+k*eta)/(1-k*u).
  ! Construction/normalization error is added separately by the caller.
  subroutine point_induced_norm(b,bound,status)
    complex(dp),intent(in)::b(:,:)
    type(real_interval_t),intent(out)::bound
    integer,intent(out)::status
    real(dp),allocatable::rows(:),cols(:)
    real(dp)::entry
    integer::n,i,j
    bound=real_interval_t();status=interval_invalid
    n=size(b,1)
    if(n<1.or.size(b,2)/=n)return
    allocate(rows(n),cols(n),stat=status)
    if(status/=0)return
    rows=0._dp;cols=0._dp
    do j=1,n
      do i=1,n
        entry=abs(real(b(i,j),dp))+abs(aimag(b(i,j)))
        rows(i)=rows(i)+entry;cols(j)=cols(j)+entry
      enddo
    enddo
    call bound_induced_norm_sums(rows,cols,bound,status)
  end subroutine

  ! Rows and columns are classical sums of nonnegative L1 entry bounds.
  subroutine bound_induced_norm_sums(rows,cols,bound,status)
    real(dp),intent(in)::rows(:),cols(:)
    type(real_interval_t),intent(out)::bound
    integer,intent(out)::status
    type(real_interval_t)::ki,u,eta,ku,den,extra,numerator,tmp
    real(dp)::maximum,k
    bound=real_interval_t();status=interval_invalid
    if(size(rows)<1.or.size(cols)/=size(rows))return
    k=4._dp*real(size(rows),dp)+4._dp
    if(k>2._dp**51)return
    if(any(.not.ieee_is_finite(rows)).or.any(.not.ieee_is_finite(cols)))return
    maximum=max(maxval(rows),maxval(cols))
    ki=real_interval_t(k,k)
    u=real_interval_t(epsilon(1._dp)/2,epsilon(1._dp)/2)
    eta=real_interval_t(ieee_next_after(0._dp,1._dp),ieee_next_after(0._dp,1._dp))
    call interval_multiply(ki,u,ku,status);if(status/=interval_success)return
    call interval_subtract(real_interval_t(1._dp,1._dp),ku,den,status)
    if(status/=interval_success)return
    if(den%lo<=0._dp)then
      status=interval_invalid;return
    endif
    call interval_multiply(ki,eta,extra,status);if(status/=interval_success)return
    call interval_add(real_interval_t(maximum,maximum),extra,numerator,status)
    if(status/=interval_success)return
    call interval_divide(numerator,den,tmp,status);if(status/=interval_success)return
    bound=real_interval_t(0._dp,tmp%hi)
  end subroutine

  ! Cover an entire half-cell relative to its sampled endpoint. Clipping the
  ! Taylor range to [-1,1] is exact; failed enhancements leave the old bound.
  subroutine bloch_trigonometric_variation(l,r,theta,np,nq,penalty,status)
    real(dp),intent(in)::l,r,theta
    type(real_interval_t),intent(in)::np,nq
    type(real_interval_t),intent(out)::penalty
    integer,intent(out)::status
    type(real_interval_t)::ss,cc,s0,c0,ds,dc,p,q,angle,delta,cm1,x,y
    penalty=real_interval_t();status=gap_arithmetic
    angle=real_interval_t(theta,theta)
    call interval_subtract(real_interval_t(l,r),angle,delta,status)
    if(status/=interval_success)return
    call interval_sincos(delta,ss,cc,status)
    if(status/=interval_success)return
    ss%lo=max(-1._dp,ss%lo);ss%hi=min(1._dp,ss%hi)
    cc%lo=max(-1._dp,cc%lo);cc%hi=min(1._dp,cc%hi)
    call interval_sincos(angle,s0,c0,status)
    if(status/=interval_success)return
    ! Shift by the sampled endpoint, avoiding Taylor dependency near pi:
    ! dc=c0*(cos(delta)-1)-s0*sin(delta), ds=s0*(cos(delta)-1)+c0*sin(delta).
    call interval_subtract(cc,real_interval_t(1._dp,1._dp),cm1,status)
    if(status/=interval_success)return
    call interval_multiply(c0,cm1,x,status);if(status/=interval_success)return
    call interval_multiply(s0,ss,y,status);if(status/=interval_success)return
    call interval_subtract(x,y,dc,status);if(status/=interval_success)return
    call interval_multiply(s0,cm1,x,status);if(status/=interval_success)return
    call interval_multiply(c0,ss,y,status);if(status/=interval_success)return
    call interval_add(x,y,ds,status);if(status/=interval_success)return
    call scale_interval(np,max(abs(dc%lo),abs(dc%hi)),p,status)
    if(status/=interval_success)return
    call scale_interval(nq,max(abs(ds%lo),abs(ds%hi)),q,status)
    if(status/=interval_success)return
    call interval_add(p,q,penalty,status)
  end subroutine

  ! Read-only snapshot, without IO or an import/certification path. All arrays
  ! are independent exact-binary copies; only used entries are exported.
  ! Caller must bind persistence to code/config/operator provenance before any
  ! future reuse. Export itself does not authenticate a file or prove coverage.
  subroutine export_bloch_gap_cache(cache,a,t,theta,values,status)
    type(bloch_gap_cache_t),intent(in)::cache
    complex(dp),allocatable,intent(out)::a(:,:),t(:,:)
    real(dp),allocatable,intent(out)::theta(:)
    type(real_interval_t),allocatable,intent(out)::values(:)
    integer,intent(out)::status
    complex(dp),allocatable::aa(:,:),tt(:,:)
    real(dp),allocatable::angles(:)
    type(real_interval_t),allocatable::bounds(:)
    integer::st
    status=gap_invalid
    if(.not.allocated(cache%a).or..not.allocated(cache%t))return
    if(.not.allocated(cache%theta).or..not.allocated(cache%values))return
    if(cache%used<0.or.cache%used>size(cache%theta).or.cache%used>size(cache%values))return
    status=gap_arithmetic
    allocate(aa(size(cache%a,1),size(cache%a,2)),tt(size(cache%t,1),size(cache%t,2)), &
      angles(cache%used),bounds(cache%used),stat=st)
    if(st/=0)return
    aa=cache%a;tt=cache%t
    angles=cache%theta(1:cache%used);bounds=cache%values(1:cache%used)
    call move_alloc(aa,a);call move_alloc(tt,t)
    call move_alloc(angles,theta);call move_alloc(bounds,values)
    status=gap_success
  end subroutine

  ! Owned snapshot for later authenticated persistence, never an import or
  ! global coverage claim. Optional inverse key remains unallocated if absent.
  ! Outputs commit together; any failure leaves every output unallocated.
  subroutine export_bloch_gap_cells(cache,a,t,cells,inverse,status)
    type(bloch_gap_cache_t),intent(in)::cache
    complex(dp),allocatable,intent(out)::a(:,:),t(:,:),inverse(:,:)
    type(bloch_gap_cell_t),allocatable,intent(out)::cells(:)
    integer,intent(out)::status
    complex(dp),allocatable::aa(:,:),tt(:,:),rr(:,:)
    type(bloch_gap_cell_t),allocatable::records(:)
    real(dp),allocatable::angles(:)
    type(real_interval_t),allocatable::values(:)
    integer::st
    status=gap_invalid
    if(cache%cell_used<0.or.cache%cell_used>100000)return
    if(cache%cell_used>0)then
      if(.not.allocated(cache%cells))return
      if(cache%cell_used>size(cache%cells))return
    endif
    call export_bloch_gap_cache(cache,aa,tt,angles,values,status)
    if(status/=gap_success)return
    status=gap_arithmetic
    allocate(records(cache%cell_used),stat=st);if(st/=0)return
    if(cache%cell_used>0)records=cache%cells(1:cache%cell_used)
    if(allocated(cache%cell_inverse))then
      allocate(rr,source=cache%cell_inverse,stat=st);if(st/=0)return
    endif
    call move_alloc(aa,a);call move_alloc(tt,t);call move_alloc(records,cells)
    if(allocated(rr))call move_alloc(rr,inverse)
    status=gap_success
  end subroutine

  ! CONDITIONAL installation: caller MUST authenticate the reviewed producer,
  ! context, exact A/T, cell lower bounds and inverse key before calling. These
  ! structural checks cannot certify arbitrary numeric records. The owning
  ! reader coalesces duplicate journal rows; duplicates add no coverage.
  ! Point cache must already be installed. No IO, implicit trust, or solves.
  subroutine restore_bloch_gap_cells_conditional(cache,a,t,cells,status,inverse)
    type(bloch_gap_cache_t),intent(inout)::cache
    complex(dp),intent(in)::a(:,:),t(:,:)
    type(bloch_gap_cell_t),intent(in)::cells(:)
    integer,intent(out)::status
    complex(dp),optional,intent(in)::inverse(:,:)
    type(bloch_gap_cell_t),allocatable::records(:)
    complex(dp),allocatable::rr(:,:)
    real(dp)::fields(9)
    integer::j,st
    status=gap_invalid
    if(.not.allocated(cache%a).or..not.allocated(cache%t))return
    if(any(shape(cache%a)/=shape(a)).or.any(shape(cache%t)/=shape(t)))return
    if(any(cache%a/=a).or.any(cache%t/=t))return
    if(size(cells)>100000)return
    if(present(inverse))then
      if(any(shape(inverse)/=shape(a)))return
      if(any(.not.ieee_is_finite(real(inverse,dp))).or.any(.not.ieee_is_finite(aimag(inverse))))return
    endif
    do j=1,size(cells)
      if(.not.cells(j)%valid)return
      fields=[cells(j)%left,cells(j)%right,cells(j)%endpoint_lower,cells(j)%linear_penalty, &
        cells(j)%trig_penalty,cells(j)%penalty,cells(j)%lower,cells(j)%p_norm,cells(j)%q_norm]
      if(any(.not.ieee_is_finite(fields)))return
      if(fields(1)< -4._dp.or.fields(2)>4._dp.or.fields(1)>=fields(2))return
      if(any(fields(3:9)<0._dp))return
    enddo
    status=gap_arithmetic
    allocate(records(size(cells)),stat=st);if(st/=0)return
    records=cells
    if(present(inverse))then
      allocate(rr,source=inverse,stat=st);if(st/=0)return
    endif
    call clear_bloch_cell_cache(cache)
    call move_alloc(records,cache%cells)
    if(allocated(rr))call move_alloc(rr,cache%cell_inverse)
    cache%cell_used=size(cells);status=gap_success
  end subroutine

  ! CONDITIONAL restore: caller MUST independently establish that values are
  ! certified samples for these EXACT A/T, with trusted producer provenance.
  ! Validation below cannot prove that fact. Never pass unchecked external data.
  ! Existing cache is unchanged on failure; no eigenproblem is solved here.
  subroutine restore_bloch_gap_cache(cache,a,t,theta,values,status)
    type(bloch_gap_cache_t),intent(inout)::cache
    complex(dp),intent(in)::a(:,:),t(:,:)
    real(dp),intent(in)::theta(:)
    type(real_interval_t),intent(in)::values(:)
    integer,intent(out)::status
    type(bloch_gap_cache_t)::fresh
    integer::j,st,n
    status=gap_invalid;n=size(a,1)
    if(n<1.or.size(a,2)/=n.or.any(shape(t)/=shape(a)))return
    if(any(.not.ieee_is_finite(real(a,dp))).or.any(.not.ieee_is_finite(aimag(a))))return
    if(any(.not.ieee_is_finite(real(t,dp))).or.any(.not.ieee_is_finite(aimag(t))))return
    if(size(theta)/=size(values).or.size(theta)>100000)return
    if(any(.not.ieee_is_finite(theta)).or.any(abs(theta)>4._dp))return
    do j=1,size(theta)
      if(.not.interval_ok(values(j)))return
      if(values(j)%lo<0._dp)return
      if(any(theta(1:j-1)==theta(j)))return
    enddo
    call prepare_bloch_cache(fresh,a,t,max(3,size(theta)),st)
    if(st/=gap_success)then
      status=st;return
    endif
    fresh%used=size(theta)
    fresh%theta(1:fresh%used)=theta;fresh%values(1:fresh%used)=values
    call move_alloc(fresh%a,cache%a);call move_alloc(fresh%t,cache%t)
    call move_alloc(fresh%theta,cache%theta);call move_alloc(fresh%values,cache%values)
    call clear_bloch_cell_cache(cache)
    cache%used=fresh%used;cache%norms_ready=.false.;status=gap_success
  end subroutine

  subroutine prepare_bloch_cache(cache,a,t,capacity,status)
    type(bloch_gap_cache_t),intent(inout)::cache
    complex(dp),intent(in)::a(:,:),t(:,:)
    integer,intent(in)::capacity
    integer,intent(out)::status
    type(bloch_gap_cache_t)::fresh
    real(dp),allocatable::angles(:)
    type(real_interval_t),allocatable::values(:)
    logical::same
    integer::st
    status=gap_arithmetic;same=.false.
    if(allocated(cache%a))then
      if(all(shape(cache%a)==shape(a)))then
        same=all(cache%a==a).and.all(cache%t==t)
      endif
    endif
    if(same)then
      if(size(cache%theta)>=capacity)then
        status=gap_success;return
      endif
      allocate(angles(capacity),values(capacity),stat=st);if(st/=0)return
      angles(1:cache%used)=cache%theta(1:cache%used)
      values(1:cache%used)=cache%values(1:cache%used)
      call move_alloc(angles,cache%theta);call move_alloc(values,cache%values)
    else
      allocate(fresh%a(size(a,1),size(a,2)),fresh%t(size(t,1),size(t,2)), &
        fresh%theta(capacity),fresh%values(capacity),stat=st)
      if(st/=0)return
      fresh%a=a;fresh%t=t
      call move_alloc(fresh%a,cache%a);call move_alloc(fresh%t,cache%t)
      call move_alloc(fresh%theta,cache%theta);call move_alloc(fresh%values,cache%values)
      call clear_bloch_cell_cache(cache)
      cache%used=0;cache%norms_ready=.false.
    endif
    status=gap_success
  end subroutine

  subroutine clear_bloch_cell_cache(cache)
    type(bloch_gap_cache_t),intent(inout)::cache
    if(allocated(cache%cells))deallocate(cache%cells)
    if(allocated(cache%cell_inverse))deallocate(cache%cell_inverse)
    cache%cell_used=0
  end subroutine

  ! Optional bounded acceleration; allocation failure retains the old cover.
  ! Point snapshot restore clears these process-local records. No cell import.
  subroutine prepare_bloch_cell_cache(cache,capacity,inverse)
    type(bloch_gap_cache_t),intent(inout)::cache
    integer,intent(in)::capacity
    complex(dp),optional,intent(in)::inverse(:,:)
    type(bloch_gap_cell_t),allocatable::grown(:)
    integer::count,st
    logical::same
    same=present(inverse).eqv.allocated(cache%cell_inverse)
    if(present(inverse))then
      if(any(shape(inverse)/=shape(cache%a)))then
        call clear_bloch_cell_cache(cache);return
      endif
      if(any(.not.ieee_is_finite(real(inverse,dp))).or.any(.not.ieee_is_finite(aimag(inverse))))then
        call clear_bloch_cell_cache(cache);return
      endif
      if(same)same=all(inverse==cache%cell_inverse)
    endif
    if(.not.same)call clear_bloch_cell_cache(cache)
    if(present(inverse).and..not.allocated(cache%cell_inverse))then
      allocate(cache%cell_inverse,source=inverse,stat=st)
      if(st/=0)return
    endif
    count=min(100000,max(16,capacity))
    if(allocated(cache%cells))then
      if(size(cache%cells)>=count)return
    endif
    allocate(grown(count),stat=st);if(st/=0)return
    if(cache%cell_used>0)grown(1:cache%cell_used)=cache%cells(1:cache%cell_used)
    call move_alloc(grown,cache%cells)
  end subroutine

  ! Inward-rounded neighborhoods of authenticated points on one target cell.
  ! ||H'|| <= P*min(1,max(|l|,|r|))+Q, since |sin x| <= min(1,|x|).
  subroutine replay_neighborhood_lower(l,r,angles,bounds,np,nq,lower)
    real(dp),intent(in)::l,r,angles(:)
    type(real_interval_t),intent(in)::bounds(:),np,nq
    real(dp),intent(out)::lower
    type(real_interval_t)::scaled,slope,margin,gap,budget,radius,edge,surplus
    real(dp),allocatable::starts(:),ends(:),floors(:)
    real(dp)::covered,next_edge,minimum
    integer::j,n,st,chosen
    lower=0._dp
    call scale_interval(np,min(1._dp,max(abs(l),abs(r))),scaled,st)
    if(st/=interval_success)return
    call interval_add(scaled,nq,slope,st)
    if(st/=interval_success.or.slope%hi<=0._dp)return
    slope=real_interval_t(slope%hi,slope%hi)
    call interval_divide(real_interval_t(99._dp,99._dp),real_interval_t(100._dp,100._dp),margin,st)
    if(st/=interval_success)return
    n=size(angles)
    allocate(starts(n),ends(n),floors(n),stat=st)
    if(st/=0)return
    n=0
    do j=1,size(angles)
      if(.not.ieee_is_finite(angles(j)).or.angles(j)<l.or.angles(j)>r)cycle
      if(.not.interval_ok(bounds(j)).or.bounds(j)%lo<=0._dp)cycle
      gap=real_interval_t(bounds(j)%lo,bounds(j)%lo)
      call interval_multiply(gap,margin,budget,st)
      if(st/=interval_success)cycle
      call interval_subtract(gap,budget,surplus,st)
      if(st/=interval_success.or.surplus%lo<=0._dp)cycle
      call interval_divide(budget,slope,radius,st)
      if(st/=interval_success.or.radius%lo<=0._dp)cycle
      radius=real_interval_t(radius%lo,radius%lo)
      call interval_subtract(real_interval_t(angles(j),angles(j)),radius,edge,st)
      if(st/=interval_success)cycle
      starts(n+1)=max(l,edge%hi)
      call interval_add(real_interval_t(angles(j),angles(j)),radius,edge,st)
      if(st/=interval_success)cycle
      ends(n+1)=min(r,edge%lo)
      if(starts(n+1)>ends(n+1))cycle
      floors(n+1)=surplus%lo
      n=n+1
    enddo
    covered=l;minimum=huge(1._dp)
    do while(covered<r)
      next_edge=covered;chosen=0
      do j=1,n
        if(starts(j)>covered.or.ends(j)<=next_edge)cycle
        next_edge=ends(j);chosen=j
      enddo
      if(chosen==0)return
      minimum=min(minimum,floors(chosen))
      covered=next_edge
    enddo
    lower=minimum
  end subroutine

  ! Certify the least singular value over one Bloch period by covering [-4,4].
  ! Exact 2*pi periodicity means every overcoverage point has an identical
  ! representative in the true zone, for arbitrary A and T.
  subroutine enclose_bloch_global_gap(a,t,max_evaluations,gap,evaluations,status,sample_progress,cache,cache_hits, &
      max_new_evaluations,new_evaluations,last_cell,inverse_candidate,relative_progress,cell_progress,cell_cache_hits,allowed_new_theta, &
      replay_angles,replay_bounds,replay_cells,missing_phase,missing_cell)
    complex(dp), intent(in) :: a(:,:),t(:,:)
    integer, intent(in) :: max_evaluations
    type(real_interval_t), intent(out) :: gap
    integer, intent(out) :: evaluations,status
    ! Successful point enclosures only; partial samples do not certify a cover.
    interface
      subroutine sample_progress(theta,point_gap,evaluation)
        import dp,real_interval_t
        real(dp),intent(in)::theta
        type(real_interval_t),intent(in)::point_gap
        integer,intent(in)::evaluation
      end subroutine
    end interface
    interface
      subroutine relative_progress(stage,left,right)
        import dp
        integer,intent(in)::stage
        real(dp),intent(in)::left,right
      end subroutine
    end interface
    ! Completed cell records only. They may cover just a prefix; consumers
    ! must bind persisted records to trusted producer and exact A/T before reuse.
    interface
      subroutine cell_progress(cell)
        import bloch_gap_cell_t
        type(bloch_gap_cell_t),intent(in)::cell
      end subroutine
    end interface
    optional::cell_progress
    optional::relative_progress
    optional::sample_progress
    type(bloch_gap_cache_t),optional,intent(inout)::cache
    integer,optional,intent(out)::cache_hits,new_evaluations,cell_cache_hits
    real(dp),optional,intent(in)::allowed_new_theta
    integer,optional,intent(in)::max_new_evaluations
    type(bloch_gap_cell_t),optional,intent(out)::last_cell
    complex(dp),optional,intent(in)::inverse_candidate(:,:)
    ! Conditional replay requires independently authenticated exact A/T and
    ! inverse-key provenance. It visits no new phases. Missing cells may be
    ! closed using authenticated global trigonometric norms.
    real(dp),optional,intent(in)::replay_angles(:)
    type(real_interval_t),optional,intent(in)::replay_bounds(:)
    type(bloch_gap_cell_t),optional,intent(in)::replay_cells(:)
    real(dp),optional,allocatable,intent(out)::missing_phase
    logical,optional,intent(out)::missing_cell
    logical::replay
    type(relative_bloch_t)::relative
    logical::relative_attempted
    type(real_interval_t)::relative_lower
    type(bloch_gap_cell_t)::cell
    ! Evaluation budget counts all visited points, including hits; callbacks
    ! report the same traversal on replay. cache_hits counts saved solves.
    real(dp), allocatable :: left(:),right(:)
    type(real_interval_t), allocatable :: gl(:),gr(:)
    type(real_interval_t) :: lipschitz,gminus,gzero,gplus,gmid,width,halfwidth,penalty, &
        candidate,lower_bound,tmp,np,nq,pleft,pright
    logical :: trig_ready,constant_operator
    real(dp) :: mid,minimum_lower,minimum_upper,lcur,rcur,leaf_lower
    type(real_interval_t) :: glcur,grcur
    integer :: n,st,ast,top,new_count,new_limit,cell_index

    gap=real_interval_t(); evaluations=0; status=gap_invalid
    if(present(cell_cache_hits))cell_cache_hits=0
    if(present(last_cell))last_cell=bloch_gap_cell_t()
    if(present(cache_hits))cache_hits=0
    if(present(new_evaluations))new_evaluations=0
    relative_attempted=.false.
    new_count=0;new_limit=max_evaluations
    if(present(max_new_evaluations))then
      if(max_new_evaluations<0)return
      new_limit=max_new_evaluations
    endif
    if(present(allowed_new_theta))then
      if(.not.ieee_is_finite(allowed_new_theta))return
      if(abs(allowed_new_theta)>4._dp)return
    endif
    if(present(missing_cell))missing_cell=.false.
    replay=present(replay_angles)
    if(replay.neqv.present(replay_bounds))return
    if(replay.neqv.present(replay_cells))return
    if(replay)then
      if(new_limit/=0.or.present(cache).or..not.present(inverse_candidate))return
      if(size(replay_angles)/=size(replay_bounds))return
    endif
    n=size(a,1)
    if(n<1 .or. size(a,2)/=n .or. size(t,1)/=n .or. size(t,2)/=n)return
    if(max_evaluations<3)return
    if(present(cache))then
      if(any(.not.ieee_is_finite(real(a,dp))).or.any(.not.ieee_is_finite(aimag(a))))return
      if(any(.not.ieee_is_finite(real(t,dp))).or.any(.not.ieee_is_finite(aimag(t))))return
      call prepare_bloch_cache(cache,a,t,max_evaluations,st)
      if(st/=gap_success)then
        status=st;return
      endif
      ! Refinement stores parent and child cells; point count alone is too small.
      ! Clamp before doubling to retain the 100000-record cap without overflow.
      call prepare_bloch_cell_cache(cache,2*min(max_evaluations,50000),inverse_candidate)
    endif
    if(replay)then
      constant_operator=all(t==cmplx(0._dp,0._dp,dp))
    else
      call enclose_bloch_lipschitz_bound(t,lipschitz,st)
      if(st/=gap_success)then
        status=st;return
      endif
      constant_operator=lipschitz%hi==0._dp
    endif
    if(constant_operator)then
      call get_point(0.0_dp,gap,status)
      evaluations=1
      if(status==gap_success.and.present(sample_progress))then
        call sample_progress(0._dp,gap,evaluations)
      endif
      return
    end if
    trig_ready=.false.
    if(replay)then
      ! Global norms belong to the same authenticated operator, independent
      ! of the source cell. Take the largest upper bounds if they vary.
      np=real_interval_t(0._dp,0._dp);nq=np
      do cell_index=1,size(replay_cells)
        if(.not.replay_cells(cell_index)%valid.or..not.replay_cells(cell_index)%trig_valid)cycle
        if(.not.ieee_is_finite(replay_cells(cell_index)%p_norm).or. &
           .not.ieee_is_finite(replay_cells(cell_index)%q_norm))return
        if(min(replay_cells(cell_index)%p_norm,replay_cells(cell_index)%q_norm)<0._dp)return
        np%hi=max(np%hi,replay_cells(cell_index)%p_norm)
        nq%hi=max(nq%hi,replay_cells(cell_index)%q_norm)
        trig_ready=.true.
      enddo
    endif
    if(present(cache))then
      if(cache%norms_ready)then
        np=cache%norm_p;nq=cache%norm_q;trig_ready=.true.
      endif
    endif
    if(.not.trig_ready.and..not.replay)then
      call bloch_trigonometric_norms(t,np,nq,st)
      trig_ready=(st==gap_success)
      if(present(cache).and.trig_ready)then
        cache%norm_p=np;cache%norm_q=nq;cache%norms_ready=.true.
      endif
    endif
    allocate(left(max_evaluations),right(max_evaluations), &
        gl(max_evaluations),gr(max_evaluations),stat=ast)
    if(ast/=0)then
      status=gap_arithmetic; return
    end if
    call get_point(-4.0_dp,gminus,st); evaluations=1
    if(st/=gap_success)then
      status=st; return
    end if
    if(present(sample_progress))call sample_progress(-4._dp,gminus,evaluations)
    call get_point(0.0_dp,gzero,st); evaluations=2
    if(st/=gap_success)then
      status=st; return
    end if
    if(present(sample_progress))call sample_progress(0._dp,gzero,evaluations)
    call get_point(4.0_dp,gplus,st); evaluations=3
    if(st/=gap_success)then
      status=st; return
    end if
    if(present(sample_progress))call sample_progress(4._dp,gplus,evaluations)
    minimum_upper=min(gminus%hi,gzero%hi,gplus%hi)
    minimum_lower=huge(1.0_dp)
    top=2
    left(1)=-4.0_dp; right(1)=0.0_dp; gl(1)=gminus; gr(1)=gzero
    left(2)=0.0_dp; right(2)=4.0_dp; gl(2)=gzero; gr(2)=gplus
    do while(top>0)
      lcur=left(top); rcur=right(top); glcur=gl(top); grcur=gr(top)
      top=top-1
      if(present(cache))then
        do cell_index=1,cache%cell_used
          if(cache%cells(cell_index)%left/=lcur.or.cache%cells(cell_index)%right/=rcur)cycle
          cell=cache%cells(cell_index);leaf_lower=cell%lower
          if(present(cell_cache_hits))cell_cache_hits=cell_cache_hits+1
          if(present(last_cell))last_cell=cell
          if(present(cell_progress))call cell_progress(cell)
          goto 710
        enddo
      endif
      if(replay)then
        do cell_index=1,size(replay_cells)
          if(replay_cells(cell_index)%left/=lcur.or.replay_cells(cell_index)%right/=rcur)cycle
          cell=replay_cells(cell_index);leaf_lower=cell%lower
          if(present(cell_cache_hits))cell_cache_hits=cell_cache_hits+1
          if(present(last_cell))last_cell=cell
          if(present(cell_progress))call cell_progress(cell)
          goto 710
        enddo
        ! Evaluate only the scalar trigonometric bound at cached endpoints.
        ! Failure or a nonpositive result must not enter new phase/relative work.
        mid=lcur/2._dp+rcur/2._dp
        if(trig_ready.and.lcur<mid.and.mid<rcur)then
          call bloch_trigonometric_variation(lcur,mid,lcur,np,nq,pleft,st)
          if(st==interval_success)then
            call bloch_trigonometric_variation(mid,rcur,rcur,np,nq,pright,st)
          endif
          if(st==interval_success)then
            penalty=real_interval_t(0._dp,max(pleft%hi,pright%hi))
            candidate=real_interval_t(min(glcur%lo,grcur%lo),min(glcur%lo,grcur%lo))
            call interval_subtract(candidate,penalty,lower_bound,st)
            if(st==interval_success.and.lower_bound%lo>0._dp)then
              leaf_lower=lower_bound%lo
              if(present(relative_progress))call relative_progress(10,lcur,rcur)
              goto 710
            endif
          endif
        endif
        if(trig_ready)then
          call replay_neighborhood_lower(lcur,rcur,replay_angles,replay_bounds,np,nq,leaf_lower)
          if(leaf_lower>0._dp)then
            if(present(relative_progress))call relative_progress(11,lcur,rcur)
            goto 710
          endif
        endif
        if(present(missing_cell))missing_cell=.true.
        if(present(relative_progress))call relative_progress(9,lcur,rcur)
        status=gap_unresolved
        return
      endif
      call make_interval(rcur,rcur,width,st); if(st/=interval_success)goto 900
      call make_interval(lcur,lcur,candidate,st); if(st/=interval_success)goto 900
      call interval_subtract(width,candidate,tmp,st); if(st/=interval_success)goto 900
      width=tmp
      call make_interval(0.5_dp,0.5_dp,halfwidth,st); if(st/=interval_success)goto 900
      call interval_multiply(width,halfwidth,tmp,st); if(st/=interval_success)goto 900
      width=tmp
      call interval_multiply(lipschitz,width,penalty,st); if(st/=interval_success)goto 900
      cell=bloch_gap_cell_t()
      cell%left=lcur;cell%right=rcur;cell%linear_penalty=penalty%hi
      mid=lcur/2._dp+rcur/2._dp
      if(trig_ready .and. lcur<mid .and. mid<rcur)then
        call bloch_trigonometric_variation(lcur,mid,lcur,np,nq,pleft,st)
        if(st==interval_success)then
          call bloch_trigonometric_variation(mid,rcur,rcur,np,nq,pright,st)
          if(st==interval_success)then
            cell%trig_valid=.true.;cell%p_norm=np%hi;cell%q_norm=nq%hi
            cell%trig_penalty=max(pleft%hi,pright%hi)
            penalty=real_interval_t(0._dp,min(penalty%hi,cell%trig_penalty))
          endif
        endif
      endif
      call make_interval(min(glcur%lo,grcur%lo),min(glcur%lo,grcur%lo),candidate,st)
      if(st/=interval_success)goto 900
      call interval_subtract(candidate,penalty,lower_bound,st); if(st/=interval_success)goto 900
      leaf_lower=max(0.0_dp,lower_bound%lo)
      if(present(inverse_candidate).and.leaf_lower<=0._dp)then
        if(.not.relative_attempted)then
          if(present(relative_progress))call relative_progress(1,lcur,rcur)
          call prepare_relative_bloch(a,t,inverse_candidate,relative,prepare_progress)
          if(present(relative_progress))call relative_progress(2,lcur,rcur)
          relative_attempted=.true.
        endif
        if(relative%ready)then
          if(present(relative_progress))call relative_progress(3,lcur,rcur)
          call relative_bloch_cell_lower(relative,real_interval_t(lcur,rcur),relative_lower,st)
          if(present(relative_progress))call relative_progress(4,lcur,rcur)
          if(st==gap_success)leaf_lower=max(leaf_lower,relative_lower%lo)
        endif
      endif
      cell%endpoint_lower=candidate%lo;cell%penalty=penalty%hi;cell%lower=leaf_lower
      cell%valid=.true.
      if(present(last_cell))last_cell=cell
      if(present(cell_progress))call cell_progress(cell)
      if(present(cache))then
        if(allocated(cache%cells))then
          if(cache%cell_used<size(cache%cells))then
            cache%cell_used=cache%cell_used+1;cache%cells(cache%cell_used)=cell
          endif
        endif
      endif
710   if(leaf_lower>0.0_dp)then
        minimum_lower=min(minimum_lower,leaf_lower)
        cycle
      end if
      if(evaluations>=max_evaluations)then
        status=gap_unresolved; return
      end if
      mid=lcur/2.0_dp+rcur/2.0_dp
      if(.not.(lcur<mid .and. mid<rcur))then
        status=gap_unresolved; return
      end if
      call get_point(mid,gmid,st); evaluations=evaluations+1
      if(st/=gap_success)then
        status=st; return
      end if
      if(present(sample_progress))call sample_progress(mid,gmid,evaluations)
      minimum_upper=min(minimum_upper,gmid%hi)
      if(top+2>max_evaluations)then
        status=gap_unresolved; return
      end if
      top=top+1
      left(top)=mid; right(top)=rcur; gl(top)=gmid; gr(top)=grcur
      top=top+1
      left(top)=lcur; right(top)=mid; gl(top)=glcur; gr(top)=gmid
    end do
    gap%lo=minimum_lower; gap%hi=minimum_upper
    if(.not.interval_ok(gap))goto 900
    status=gap_success; return
900 gap=real_interval_t(); status=gap_arithmetic
  contains
    subroutine get_point(theta,value,point_status)
      real(dp),intent(in)::theta
      type(real_interval_t),intent(out)::value
      integer,intent(out)::point_status
      integer::j
      if(present(cache))then
        do j=1,cache%used
          if(cache%theta(j)==theta)then
            value=cache%values(j);point_status=gap_success
            if(present(cache_hits))cache_hits=cache_hits+1
            return
          endif
        enddo
      endif
      if(replay)then
        do j=1,size(replay_angles)
          if(replay_angles(j)/=theta)cycle
          value=replay_bounds(j);point_status=gap_success
          if(present(cache_hits))cache_hits=cache_hits+1
          return
        enddo
        if(present(missing_phase))allocate(missing_phase,source=theta)
      endif
      ! Cache lookup precedes this HARD cap; zero never enters a point solver.
      if(new_count>=new_limit)then
        value=real_interval_t();point_status=gap_unresolved;return
      endif
      ! A planned NEW phase is checked after cache reuse and the hard budget,
      ! but before counting or entering any point eigensolve. No IO/physics here.
      if(present(allowed_new_theta))then
        if(theta/=allowed_new_theta)then
          value=real_interval_t();point_status=gap_invalid;return
        endif
      endif
      new_count=new_count+1
      if(present(new_evaluations))new_evaluations=new_count
      call enclose_bloch_point_gap(a,t,theta,value,point_status)
      if(point_status/=gap_success)return
      if(present(cache))then
        ! Saturation never weakens correctness; later points simply recompute.
        if(cache%used<size(cache%theta))then
          cache%used=cache%used+1
          cache%theta(cache%used)=theta;cache%values(cache%used)=value
        endif
      endif
    end subroutine
    ! Caller owns timing/IO: 5/6/7 mark product-call returns (not success),
    ! 8 marks completed fast assembly. Reference fallback returns via stage 2.
    subroutine prepare_progress(stage)
      integer,intent(in)::stage
      if(present(relative_progress))call relative_progress(stage,lcur,rcur)
    end subroutine
  end subroutine

  ! Enclose the least singular value at one exact binary64 phase point.
  ! Prepare full residual coefficients once per cover invocation, independent
  ! of theta. Reference interval products retain all construction uncertainty.
  ! Preparation remains O(n^3); leaf evaluation is O(n^2), with no solves.
  subroutine prepare_relative_bloch(a,t,r,prepared,progress)
    complex(dp),intent(in)::a(:,:),t(:,:),r(:,:)
    type(relative_bloch_t),intent(out)::prepared
    interface
      subroutine progress(stage)
        integer,intent(in)::stage
      end subroutine
    end interface
    optional::progress
    type(cinterval),allocatable::ra(:,:),rt(:,:),rd(:,:)
    type(real_interval_t)::zero
    integer::n,i,j,st
    logical::assembly_failed
    n=size(a,1)
    if(n<1.or.size(a,2)/=n)return
    if(any(shape(t)/=shape(a)).or.any(shape(r)/=shape(a)))return
    call point_induced_norm(r,prepared%rnorm,st);if(st/=interval_success)return
    if(prepared%rnorm%hi<=0._dp)return
    call complex_product_box(r,a,ra,st)
    if(present(progress))call progress(5)
    if(st==interval_success)then
      call complex_product_box(r,t,rt,st)
      if(present(progress))call progress(6)
    endif
    if(st==interval_success)then
      call complex_product_box(r,conjg(transpose(t)),rd,st)
      if(present(progress))call progress(7)
    endif
    if(st/=interval_success)then
      ! Scalar fallback is bounded in size; never silently start a large loop.
      if(n<=16)call prepare_relative_bloch_reference(a,t,r,prepared)
      return
    endif
    call make_interval(0._dp,0._dp,zero,st);if(st/=interval_success)return
    allocate(prepared%constant(n,n),prepared%cosine(n,n),prepared%sine(n,n),stat=st)
    if(st/=0)return
    ! Each entry has an identical ordered scalar computation on every thread.
    ! Reduce failures after joining; never return from an OpenMP worker.
    assembly_failed=.false.
    !$omp parallel do default(shared) private(i,j,st) reduction(.or.:assembly_failed) schedule(static)
    do j=1,n
      do i=1,n
        call relative_coefficient_kernel(ra(i,j),rt(i,j),rd(i,j),i==j, &
          prepared%constant(i,j),prepared%cosine(i,j),prepared%sine(i,j),st)
        if(st/=interval_success)assembly_failed=.true.
      enddo
    enddo
    !$omp end parallel do
    if(assembly_failed)return
    prepared%ready=.true.
    if(present(progress))call progress(8)
  end subroutine

  ! IEEE contract checked once before the assembly loop. All product boxes
  ! are already validated. Each add/subtract is widened separately; signs and
  ! the imaginary rotation remain those of I-RA, R(T+T^H), iR(T-T^H).
  subroutine relative_coefficient_kernel(ra,rt,rd,diagonal,c0,cp,cq,status)
    type(cinterval),intent(in)::ra,rt,rd
    logical,intent(in)::diagonal
    type(cinterval),intent(out)::c0,cp,cq
    integer,intent(out)::status
    real(dp)::d,ninf,pinf
    status=interval_invalid;d=0._dp
    if(diagonal)d=1._dp
    ninf=ieee_value(0._dp,ieee_negative_inf);pinf=ieee_value(0._dp,ieee_positive_inf)
    c0%re=real_interval_t(ieee_next_after(d-ra%re%hi,ninf),ieee_next_after(d-ra%re%lo,pinf))
    c0%im=real_interval_t(-ra%im%hi,-ra%im%lo)
    cp%re=real_interval_t(ieee_next_after(rt%re%lo+rd%re%lo,ninf),ieee_next_after(rt%re%hi+rd%re%hi,pinf))
    cp%im=real_interval_t(ieee_next_after(rt%im%lo+rd%im%lo,ninf),ieee_next_after(rt%im%hi+rd%im%hi,pinf))
    cq%re=real_interval_t(ieee_next_after(rd%im%lo-rt%im%hi,ninf),ieee_next_after(rd%im%hi-rt%im%lo,pinf))
    cq%im=real_interval_t(ieee_next_after(rt%re%lo-rd%re%hi,ninf),ieee_next_after(rt%re%hi-rd%re%lo,pinf))
    if(.not.interval_ok(c0%re).or..not.interval_ok(c0%im))return
    if(.not.interval_ok(cp%re).or..not.interval_ok(cp%im))return
    if(.not.interval_ok(cq%re).or..not.interval_ok(cq%im))return
    status=interval_success
  end subroutine

  ! Exact finite point inputs; classical real DGEMM dot-product model.
  ! Each real product error <= gamma_k*n*ML*MR+k*eta/(1-k*u).
  ! Combining two products adds 2E and a rounded-addition allowance.
  subroutine complex_product_box(left,right,boxed,status)
    complex(dp),intent(in)::left(:,:),right(:,:)
    type(cinterval),allocatable,intent(out)::boxed(:,:)
    integer,intent(out)::status
    real(dp),allocatable::lr(:,:),li(:,:),rr(:,:),ri(:,:),x(:,:),y(:,:),z(:,:),w(:,:)
    type(real_interval_t)::u,eta,ki,ku,den,gamma,p,q,tmp,error,rounding,radius
    real(dp)::ml,mr,maximum,k,e,ninf,pinf
    integer::rows,inner,columns,i,j,st
    logical::boxing_failed
    status=interval_invalid
    rows=size(left,1);inner=size(left,2);columns=size(right,2)
    if(min(rows,inner,columns)<1.or.size(right,1)/=inner)return
    if(any(.not.ieee_is_finite(real(left,dp))).or.any(.not.ieee_is_finite(aimag(left))))return
    if(any(.not.ieee_is_finite(real(right,dp))).or.any(.not.ieee_is_finite(aimag(right))))return
    ! Dot products retain every inner term even when both output axes are tiled.
    k=2._dp*real(inner,dp)+2._dp;if(k>2._dp**51)return
    allocate(lr(rows,inner),li(rows,inner),rr(inner,columns),ri(inner,columns), &
      x(rows,columns),y(rows,columns),z(rows,columns),w(rows,columns),boxed(rows,columns),stat=st)
    if(st/=0)return
    lr=real(left,dp);li=aimag(left);rr=real(right,dp);ri=aimag(right)
    ml=max(maxval(abs(lr)),maxval(abs(li)));mr=max(maxval(abs(rr)),maxval(abs(ri)))
    u=real_interval_t(epsilon(1._dp)/2,epsilon(1._dp)/2)
    eta=real_interval_t(ieee_next_after(0._dp,1._dp),ieee_next_after(0._dp,1._dp))
    ki=real_interval_t(k,k)
    call interval_multiply(ki,u,ku,st);if(st/=interval_success)return
    call interval_subtract(real_interval_t(1._dp,1._dp),ku,den,st)
    if(st/=interval_success)return
    if(den%lo<=0._dp)return
    call interval_divide(ku,den,gamma,st);if(st/=interval_success)return
    call interval_multiply(real_interval_t(ml,ml),real_interval_t(mr,mr),p,st)
    if(st/=interval_success)return
    call scale_interval(p,real(inner,dp),q,st);if(st/=interval_success)return
    call interval_multiply(gamma,q,p,st);if(st/=interval_success)return
    call interval_multiply(ki,eta,q,st);if(st/=interval_success)return
    call interval_divide(q,den,tmp,st);if(st/=interval_success)return
    call interval_add(p,tmp,error,st);if(st/=interval_success)return
    call dgemm('N','N',rows,columns,inner,1._dp,lr,rows,rr,inner,0._dp,x,rows)
    call dgemm('N','N',rows,columns,inner,1._dp,li,rows,ri,inner,0._dp,y,rows)
    call dgemm('N','N',rows,columns,inner,1._dp,lr,rows,ri,inner,0._dp,z,rows)
    call dgemm('N','N',rows,columns,inner,1._dp,li,rows,rr,inner,0._dp,w,rows)
    x=x-y;z=z+w
    if(any(.not.ieee_is_finite(x)).or.any(.not.ieee_is_finite(z)))return
    maximum=max(maxval(abs(x)),maxval(abs(z)))
    call interval_multiply(u,real_interval_t(maximum,maximum),p,st)
    if(st/=interval_success)return
    call interval_add(p,eta,q,st);if(st/=interval_success)return
    call interval_subtract(real_interval_t(1._dp,1._dp),u,den,st)
    if(st/=interval_success)return
    call interval_divide(q,den,rounding,st);if(st/=interval_success)return
    call scale_interval(error,2._dp,p,st);if(st/=interval_success)return
    call interval_add(p,rounding,radius,st);if(st/=interval_success)return
    e=radius%hi;ninf=ieee_value(0._dp,ieee_negative_inf);pinf=ieee_value(0._dp,ieee_positive_inf)
    ! BLAS/error bounds are complete; entries can be widened independently.
    boxing_failed=.false.
    !$omp parallel do default(shared) private(i,j) reduction(.or.:boxing_failed) schedule(static)
    do j=1,columns
      do i=1,rows
        boxed(i,j)%re=real_interval_t(ieee_next_after(x(i,j)-e,ninf),ieee_next_after(x(i,j)+e,pinf))
        boxed(i,j)%im=real_interval_t(ieee_next_after(z(i,j)-e,ninf),ieee_next_after(z(i,j)+e,pinf))
        if(.not.interval_ok(boxed(i,j)%re).or..not.interval_ok(boxed(i,j)%im))boxing_failed=.true.
      enddo
    enddo
    !$omp end parallel do
    if(boxing_failed)return
    status=interval_success
  end subroutine

  subroutine prepare_relative_bloch_reference(a,t,r,prepared)
    complex(dp),intent(in)::a(:,:),t(:,:),r(:,:)
    type(relative_bloch_t),intent(out)::prepared
    type(cinterval)::totals(3),point,entry,product,tmp,identity,difference
    type(real_interval_t)::zero
    integer::n,i,j,k,c,st
    n=size(a,1)
    if(n<1.or.size(a,2)/=n)return
    if(any(shape(t)/=shape(a)).or.any(shape(r)/=shape(a)))return
    if(any(.not.ieee_is_finite(real(r,dp))).or.any(.not.ieee_is_finite(aimag(r))))return
    call point_induced_norm(r,prepared%rnorm,st);if(st/=interval_success)return
    if(prepared%rnorm%hi<=0._dp)return
    call make_interval(0._dp,0._dp,zero,st);if(st/=interval_success)return
    allocate(prepared%constant(n,n),prepared%cosine(n,n),prepared%sine(n,n),stat=st)
    if(st/=0)return
    do j=1,n
      do i=1,n
        totals=czero(zero)
        do k=1,n
          call point_complex(r(i,k),point,st);if(st/=interval_success)return
          do c=1,3
            select case(c)
            case(1);call point_complex(a(k,j),entry,st)
            case(2);call point_complex(t(k,j),entry,st)
            case(3);call point_complex(conjg(t(j,k)),entry,st)
            end select
            if(st/=interval_success)return
            call complex_multiply(point,entry,product,st);if(st/=interval_success)return
            call complex_add(totals(c),product,tmp,st);if(st/=interval_success)return
            totals(c)=tmp
          enddo
        enddo
        identity=czero(zero)
        if(i==j)identity%re=real_interval_t(1._dp,1._dp)
        call complex_subtract(identity,totals(1),prepared%constant(i,j),st)
        if(st/=interval_success)return
        call complex_add(totals(2),totals(3),prepared%cosine(i,j),st)
        if(st/=interval_success)return
        call complex_subtract(totals(2),totals(3),difference,st)
        if(st/=interval_success)return
        prepared%sine(i,j)%re=real_interval_t(-difference%im%hi,-difference%im%lo)
        prepared%sine(i,j)%im=difference%re
      enddo
    enddo
    prepared%ready=.true.
  end subroutine

  ! For every original H(theta): residual=C0-CP*cos(theta)-CQ*sin(theta).
  ! If ||I-RH||2 <= rho < 1, sigma_min(H) >= (1-rho)/||R||2.
  subroutine relative_bloch_cell_lower(prepared,domain,lower,status)
    type(relative_bloch_t),intent(in)::prepared
    type(real_interval_t),intent(in)::domain
    type(real_interval_t),intent(out)::lower
    integer,intent(out)::status
    type(cinterval)::residual
    complex(dp),allocatable::entry_bounds(:,:)
    type(real_interval_t)::sine,cosine,rho,numerator,quotient,induced
    real(dp)::maximum,q,pinf,envelope
    integer::n,i,j,st
    logical::entry_failed
    lower=real_interval_t();status=gap_invalid
    if(.not.prepared%ready.or..not.interval_ok(domain))return
    if(domain%lo< -4._dp.or.domain%hi>4._dp)return
    n=size(prepared%constant,1)
    call interval_sincos(domain,sine,cosine,st);if(st/=interval_success)return
    sine%lo=max(-1._dp,sine%lo);sine%hi=min(1._dp,sine%hi)
    cosine%lo=max(-1._dp,cosine%lo);cosine%hi=min(1._dp,cosine%hi)
    ! Optional majorant storage: allocation failure preserves the old norm.
    allocate(entry_bounds(n,n),stat=st)
    maximum=0._dp;pinf=ieee_value(0._dp,ieee_positive_inf)
    ! MAX of finite bounds preserves each entry's scalar rounding order.
    ! Reject any failed entry after joining, regardless of the partial maximum.
    entry_failed=.false.
    !$omp parallel do default(shared) private(i,j,st,residual,q,envelope) &
    !$omp reduction(max:maximum) reduction(.or.:entry_failed) schedule(static)
    do j=1,n
      do i=1,n
        ! All coefficient intervals were validated during preparation. With
        ! B=max(tiny, all endpoint magnitudes) and |sin|,|cos|<=1, each
        ! widened product is <=2B in magnitude; the two widened differences
        ! are <=4B then <=8B. Their rounded complex L1 sum is <32B.
        ! Scaling by 32 is exact when finite; otherwise use the full kernel.
        ! A thread-local maximum is sufficient: skipped entries cannot raise it.
        envelope=max(tiny(1._dp), &
          abs(prepared%constant(i,j)%re%lo),abs(prepared%constant(i,j)%re%hi), &
          abs(prepared%constant(i,j)%im%lo),abs(prepared%constant(i,j)%im%hi), &
          abs(prepared%cosine(i,j)%re%lo),abs(prepared%cosine(i,j)%re%hi), &
          abs(prepared%cosine(i,j)%im%lo),abs(prepared%cosine(i,j)%im%hi), &
          abs(prepared%sine(i,j)%re%lo),abs(prepared%sine(i,j)%re%hi), &
          abs(prepared%sine(i,j)%im%lo),abs(prepared%sine(i,j)%im%hi))
        if(envelope<=huge(1._dp)/32._dp)then
          envelope=32._dp*envelope
          if(envelope<=maximum)then
            if(allocated(entry_bounds))entry_bounds(i,j)=cmplx(envelope,0._dp,dp)
            cycle
          endif
        endif
        call relative_component_kernel(prepared%constant(i,j)%re,prepared%cosine(i,j)%re, &
          prepared%sine(i,j)%re,cosine,sine,residual%re,st)
        if(st/=interval_success)then
          entry_failed=.true.;cycle
        endif
        call relative_component_kernel(prepared%constant(i,j)%im,prepared%cosine(i,j)%im, &
          prepared%sine(i,j)%im,cosine,sine,residual%im,st)
        if(st/=interval_success)then
          entry_failed=.true.;cycle
        endif
        q=ieee_next_after(max(abs(residual%re%lo),abs(residual%re%hi))+ &
          max(abs(residual%im%lo),abs(residual%im%hi)),pinf)
        if(.not.ieee_is_finite(q))then
          entry_failed=.true.;cycle
        endif
        if(allocated(entry_bounds))entry_bounds(i,j)=cmplx(q,0._dp,dp)
        maximum=max(maximum,q)
      enddo
    enddo
    !$omp end parallel do
    if(entry_failed)return
    call scale_interval(real_interval_t(0._dp,maximum),real(n,dp),rho,st)
    if(st/=interval_success)return
    ! Componentwise nonnegative majorant bounds the spectral norm by its
    ! induced row/column norms. Skipped entries retain their full envelope.
    ! Reuse the existing positive-sum rounding/underflow enclosure; failure
    ! leaves n*maximum unchanged. Only refine otherwise inconclusive cells.
    if(rho%hi>=1._dp.and.allocated(entry_bounds))then
      call point_induced_norm(entry_bounds,induced,st)
      if(st==interval_success)rho%hi=min(rho%hi,induced%hi)
    endif
    lower=real_interval_t(0._dp,0._dp);status=gap_success
    if(rho%hi>=1._dp)return
    call interval_subtract(real_interval_t(1._dp,1._dp),rho,numerator,st)
    if(st/=interval_success)goto 900
    call interval_divide(numerator,real_interval_t(prepared%rnorm%hi,prepared%rnorm%hi),quotient,st)
    if(st/=interval_success)goto 900
    lower=real_interval_t(max(0._dp,quotient%lo),max(0._dp,quotient%lo))
    return
900 lower=real_interval_t();status=gap_arithmetic
  end subroutine

  ! Internal kernel after interval_sincos has checked the IEEE contract once
  ! for this cell. Enclose all four rounded product corners, then BOTH
  ! subtractions separately; no midpoint approximation or dropped uncertainty.
  subroutine relative_component_kernel(a,p,q,c,s,result,status)
    type(real_interval_t),intent(in)::a,p,q,c,s
    type(real_interval_t),intent(out)::result
    integer,intent(out)::status
    real(dp)::pc(4),qs(4),plo,phi,qlo,qhi,lo,hi,ninf,pinf
    result=real_interval_t();status=interval_invalid
    ninf=ieee_value(0._dp,ieee_negative_inf);pinf=ieee_value(0._dp,ieee_positive_inf)
    pc=[p%lo*c%lo,p%lo*c%hi,p%hi*c%lo,p%hi*c%hi]
    qs=[q%lo*s%lo,q%lo*s%hi,q%hi*s%lo,q%hi*s%hi]
    if(any(.not.ieee_is_finite(pc)).or.any(.not.ieee_is_finite(qs)))return
    plo=ieee_next_after(minval(pc),ninf);phi=ieee_next_after(maxval(pc),pinf)
    qlo=ieee_next_after(minval(qs),ninf);qhi=ieee_next_after(maxval(qs),pinf)
    lo=ieee_next_after(a%lo-phi,ninf);hi=ieee_next_after(a%hi-plo,pinf)
    result%lo=ieee_next_after(lo-qhi,ninf);result%hi=ieee_next_after(hi-qlo,pinf)
    if(.not.interval_ok(result))return
    status=interval_success
  end subroutine

  subroutine enclose_bloch_point_gap(a,t,theta,gap,status,progress,inverse_candidate)
    complex(dp), intent(in) :: a(:,:),t(:,:)
    real(dp), intent(in) :: theta
    type(real_interval_t), intent(out) :: gap
    integer, intent(out) :: status
    interface
      subroutine progress(stage)
        integer,intent(in)::stage
      end subroutine
    end interface
    optional::progress
    ! Uncertified full-center inverse candidate only. Caller MUST bound its
    ! residual against the original operator before using it for a certificate.
    ! Failure leaves it unallocated and preserves the point-gap result.
    complex(dp),optional,allocatable,intent(out)::inverse_candidate(:,:)
    complex(dp),allocatable::trial_inverse(:,:)
    type(real_interval_t) :: scale_i,x,sine,cosine,err_i,err_norm,center_gap,lo_i,hi_i,tmp
    complex(dp), allocatable :: center(:,:),original(:,:),work(:)
    complex(dp)::query(1)
    real(dp), allocatable :: eig(:),rwork(:)
    real(dp) :: scale
    integer :: n,i,j,info,st,lwork
    gap=real_interval_t(); status=gap_invalid
    n=size(a,1)
    if(n<1 .or. size(a,2)/=n .or. size(t,1)/=n .or. size(t,2)/=n)return
    if(n>huge(n)/3)return
    if(.not.ieee_is_finite(theta) .or. theta< -4.0_dp .or. theta>4.0_dp)return
    scale=0.0_dp
    do j=1,n
      do i=1,n
        if(.not.finite_complex(a(i,j)) .or. .not.finite_complex(t(i,j)))return
        scale=max(scale,abs(real(a(i,j),dp)),abs(aimag(a(i,j))), &
            abs(real(t(i,j),dp)),abs(aimag(t(i,j))))
      end do
    end do
    if(scale==0.0_dp)then
      call make_interval(0.0_dp,0.0_dp,gap,status); return
    end if
    call make_interval(scale,scale,scale_i,st); if(st/=interval_success)goto 900
    call make_interval(theta,theta,x,st); if(st/=interval_success)goto 900
    call interval_sincos(x,sine,cosine,st); if(st/=interval_success)goto 900
    allocate(center(n,n),eig(n),rwork(max(1,3*n-2)),stat=st)
    if(st/=0)goto 900
    call bloch_matrix_center(a,t,scale,sine,cosine,center,err_i,st)
    if(st/=interval_success)goto 900
    call scale_interval(err_i,real(n,dp),err_norm,st); if(st/=interval_success)goto 900
    allocate(original,source=center,stat=st)
    if(st/=0)goto 900
    if(present(progress))call progress(1)
    ! Query optimal workspace, preserving the same complete Hermitian solve.
    call zheev('V','U',n,center,n,eig,query,-1,rwork,info)
    if(info/=0)goto 900
    if(.not.ieee_is_finite(real(query(1),dp)))goto 900
    if(real(query(1),dp)<1._dp.or.real(query(1),dp)>=real(huge(lwork),dp))goto 900
    lwork=max(1,2*n-1,int(real(query(1),dp)))
    allocate(work(lwork),stat=st)
    if(st/=0)goto 900
    call zheev('V','U',n,center,n,eig,work,lwork,rwork,info)
    if(info/=0)goto 900
    if(present(progress))call progress(2)
    call enclose_minimum_singular_value(original,eig,center,center_gap,st)
    if(st/=gap_success)goto 900
    if(present(progress))call progress(3)
    call interval_subtract(center_gap,err_norm,lo_i,st); if(st/=0)goto 900
    call interval_add(center_gap,err_norm,hi_i,st); if(st/=0)goto 900
    lo_i%lo=max(0.0_dp,lo_i%lo)
    call interval_multiply(lo_i,scale_i,tmp,st); if(st/=0)goto 900
    lo_i=tmp
    call interval_multiply(hi_i,scale_i,tmp,st); if(st/=0)goto 900
    gap%lo=lo_i%lo; gap%hi=tmp%hi
    if(.not.interval_ok(gap))goto 900
    status=gap_success
    if(present(inverse_candidate))then
      if(gap%lo<=0._dp.or.any(eig==0._dp))return
      ! Reuse EVERY eigenpair from the existing normalized complete solve.
      ! Divide before restoring scale to avoid an overflowing eig*scale.
      do j=1,n
        original(:,j)=(center(:,j)/eig(j))/scale
      enddo
      if(any(.not.ieee_is_finite(real(original,dp))).or.any(.not.ieee_is_finite(aimag(original))))return
      allocate(trial_inverse(n,n),stat=st)
      if(st/=0)return
      call zgemm('N','C',n,n,n,cmplx(1._dp,0._dp,dp),original,n,center,n, &
        cmplx(0._dp,0._dp,dp),trial_inverse,n)
      if(any(.not.ieee_is_finite(real(trial_inverse,dp))).or.any(.not.ieee_is_finite(aimag(trial_inverse))))return
      call move_alloc(trial_inverse,inverse_candidate)
    endif
    return
900 gap=real_interval_t(); status=gap_arithmetic
  end subroutine

  subroutine enclose_minimum_singular_value(h,lambda,v,gap,status)
    complex(dp), intent(in) :: h(:,:),v(:,:)
    real(dp), intent(in) :: lambda(:)
    type(real_interval_t), intent(out) :: gap
    integer, intent(out) :: status
    type(cinterval), allocatable :: vn(:,:), hn(:,:)
    type(real_interval_t), allocatable :: lambda_scaled(:)
    type(real_interval_t) :: scale_i, one, zero, a, b, c, s_bound, r_bound
    type(real_interval_t) :: rootarg, root, denom, delta, m_i, g_i, d_i, upper_i, lower_i
    type(real_interval_t) :: fast_component
    real(dp) :: scale, max_component, max_lambda, min_lambda, min_lambda_upper, q, row_max
    integer :: n,i,j,st,workers
    logical :: arithmetic_failed
    gap=real_interval_t(); status=gap_invalid
    n=size(lambda)
    if(n<1 .or. size(h,1)/=n .or. size(h,2)/=n .or. size(v,1)/=n .or. size(v,2)/=n)return
    do j=1,n
      if(.not.ieee_is_finite(lambda(j)))return
      do i=1,n
        if(.not.finite_complex(h(i,j)) .or. .not.finite_complex(v(i,j)))return
      end do
    end do
    scale=maxval(abs(lambda))
    do j=1,n
      do i=1,n
        scale=max(scale,abs(real(h(i,j),dp)),abs(aimag(h(i,j))))
      end do
    end do
    if(scale==0.0_dp)scale=1.0_dp
    call make_interval(scale,scale,scale_i,st); if(st/=interval_success)goto 900
    call make_interval(1.0_dp,1.0_dp,one,st); if(st/=interval_success)goto 900
    call make_interval(0.0_dp,0.0_dp,zero,st); if(st/=interval_success)goto 900
    allocate(lambda_scaled(n),stat=st)
    if(st/=0)goto 900
    max_component=0.0_dp; max_lambda=0.0_dp
    min_lambda=huge(1.0_dp); min_lambda_upper=huge(1.0_dp)
    do j=1,n
      call divide_scalar(lambda(j),scale_i,b,st); if(st/=interval_success)goto 900
      lambda_scaled(j)=b
      q=max(abs(b%lo),abs(b%hi)); max_lambda=max(max_lambda,q)
      min_lambda=min(min_lambda,abs_lower(b))
      min_lambda_upper=min(min_lambda_upper,q)
    end do
    call minimum_gap_orthogonality_gemm(v,fast_component,st)
    if(st==interval_success)then
      max_component=fast_component%hi
    else
      ! Overflow or a failed enclosure falls back to the original interval path.
      call ensure_vn(st);if(st/=0)goto 900
      max_component=0.0_dp; arithmetic_failed=.false.
      workers=min(2,omp_get_max_threads(),n)
      if(omp_in_parallel())workers=1
      !$omp parallel do default(none) num_threads(workers) if(workers>1) schedule(static) &
      !$omp shared(n,vn,zero,one,workers) private(j,row_max,st) &
      !$omp reduction(max:max_component) reduction(.or.:arithmetic_failed)
      do j=1,n
        call minimum_gap_orthogonality_column(vn,j,zero,one,row_max,st)
        if(st/=interval_success)then
          arithmetic_failed=.true.
        else
          max_component=max(max_component,row_max)
        endif
      enddo
      !$omp end parallel do
      if(arithmetic_failed)goto 900
    endif
    call make_interval(0.0_dp,max_component,s_bound,st); if(st/=interval_success)goto 900
    call scale_interval(s_bound,real(n,dp),c,st); if(st/=interval_success)goto 900
    s_bound=c
    if(s_bound%hi>=1.0_dp)goto 900
    call minimum_gap_orthogonality_gemm(v,fast_component,st,lambda_scaled,h,scale)
    if(st==interval_success)then
      max_component=fast_component%hi
    else
      allocate(hn(n,n),stat=st);if(st/=0)goto 900
      call normalized_matrix_box(h,scale,hn,st);if(st/=interval_success)goto 900
      call ensure_vn(st);if(st/=0)goto 900
      max_component=0.0_dp; arithmetic_failed=.false.
      workers=min(2,omp_get_max_threads(),n)
      if(omp_in_parallel())workers=1
      !$omp parallel do default(none) num_threads(workers) if(workers>1) schedule(static) &
      !$omp shared(n,vn,hn,lambda_scaled,zero,workers) private(i,row_max,st) &
      !$omp reduction(max:max_component) reduction(.or.:arithmetic_failed)
      do i=1,n
        call minimum_gap_reconstruction_row(vn,hn,lambda_scaled,i,zero,row_max,st)
        if(st/=interval_success)then
          arithmetic_failed=.true.
        else
          max_component=max(max_component,row_max)
        endif
      end do
      !$omp end parallel do
      if(arithmetic_failed)goto 900
    endif
    call make_interval(0.0_dp,max_component,r_bound,st); if(st/=interval_success)goto 900
    call scale_interval(r_bound,real(n,dp),c,st); if(st/=interval_success)goto 900
    r_bound=c
    call interval_subtract(one,s_bound,rootarg,st); if(st/=interval_success)goto 900
    call interval_sqrt(rootarg,root,st); if(st/=interval_success)goto 900
    call interval_add(one,root,denom,st); if(st/=interval_success)goto 900
    call interval_divide(s_bound,denom,delta,st); if(st/=interval_success)goto 900
    call interval_add(one,s_bound,rootarg,st); if(st/=interval_success)goto 900
    call interval_sqrt(rootarg,root,st); if(st/=interval_success)goto 900
    call interval_add(one,root,denom,st); if(st/=interval_success)goto 900
    call make_interval(max_lambda,max_lambda,m_i,st); if(st/=interval_success)goto 900
    call interval_multiply(delta,m_i,a,st); if(st/=interval_success)goto 900
    call interval_multiply(a,denom,b,st); if(st/=interval_success)goto 900
    call interval_add(r_bound,b,d_i,st); if(st/=interval_success)goto 900
    call make_interval(min_lambda,min_lambda_upper,g_i,st); if(st/=interval_success)goto 900
    call interval_subtract(g_i,d_i,lower_i,st); if(st/=interval_success)goto 900
    call interval_add(g_i,d_i,upper_i,st); if(st/=interval_success)goto 900
    call interval_multiply(lower_i,scale_i,c,st); if(st/=interval_success)goto 900
    lower_i=c
    call interval_multiply(upper_i,scale_i,c,st); if(st/=interval_success)goto 900
    upper_i=c
    gap%lo=max(0.0_dp,lower_i%lo); gap%hi=upper_i%hi
    if(.not.interval_ok(gap))goto 900
    status=gap_success; return
900 gap=real_interval_t(); status=gap_arithmetic
  contains
    subroutine ensure_vn(allocation_status)
      integer,intent(out)::allocation_status
      integer::ii,jj
      allocation_status=0
      if(allocated(vn))return
      allocate(vn(n,n),stat=allocation_status)
      if(allocation_status/=0)return
      do jj=1,n
        do ii=1,n
          ! Same exact point intervals; only needed by the scalar fallbacks.
          vn(ii,jj)%re=real_interval_t(real(v(ii,jj),dp),real(v(ii,jj),dp))
          vn(ii,jj)%im=real_interval_t(aimag(v(ii,jj)),aimag(v(ii,jj)))
        enddo
      enddo
    end subroutine
  end subroutine

  ! Uniform L1 entry distance from an exact binary point matrix to a box.
  ! Each endpoint subtraction and the final nonnegative sum are rounded.
  ! If Q is their computed maximum, true distance <= (Q+3*eta)/(1-u)^2.
  subroutine bound_box_center_distance(maximum,bound,status)
    real(dp),intent(in)::maximum
    type(real_interval_t),intent(out)::bound
    integer,intent(out)::status
    type(real_interval_t)::u,eta,one,den,square,p,three_eta,numerator,tmp
    bound=real_interval_t()
    call make_interval(epsilon(1._dp)/2,epsilon(1._dp)/2,u,status);if(status/=interval_success)return
    call make_interval(ieee_next_after(0._dp,1._dp),ieee_next_after(0._dp,1._dp),eta,status)
    if(status/=interval_success)return
    call make_interval(1._dp,1._dp,one,status);if(status/=interval_success)return
    call interval_subtract(one,u,den,status);if(status/=interval_success)return
    call interval_multiply(den,den,square,status);if(status/=interval_success)return
    call make_interval(maximum,maximum,p,status);if(status/=interval_success)return
    call scale_interval(eta,3._dp,three_eta,status);if(status/=interval_success)return
    call interval_add(p,three_eta,numerator,status);if(status/=interval_success)return
    call interval_divide(numerator,square,tmp,status);if(status/=interval_success)return
    bound=real_interval_t(0._dp,tmp%hi)
  end subroutine

  ! Same Bloch expression, boxed with one componentwise assembly radius.
  ! Each real/imaginary center is an explicit sum of four real products and A.
  subroutine bloch_matrix_center(a,t,scale,sine,cosine,center,bound,status)
    complex(dp),intent(in)::a(:,:),t(:,:)
    real(dp),intent(in)::scale
    type(real_interval_t),intent(in)::sine,cosine
    complex(dp),intent(out)::center(:,:)
    type(real_interval_t),intent(out)::bound
    integer,intent(out)::status
    type(cinterval)::an,tn,upper_box,lower_box
    type(real_interval_t)::u,eta,one,den,widtha,widtht,widthp,ma_i,mt_i,mp_i
    type(real_interval_t)::p,q,r,acc,tmp,gamma,amplitude,rounding,radius
    real(dp)::ma,mt,mp,wa,wt,c,ss,w,error,ninf,pinf,error_a,error_t,maximum
    integer::i,j,n
    n=size(a,1)
    call normalized_matrix_error(a,scale,error_a,status);if(status/=interval_success)return
    call normalized_matrix_error(t,scale,error_t,status);if(status/=interval_success)return
    c=cosine%lo;ss=sine%lo;mp=max(abs(c),abs(ss))
    ma=0;mt=0;wa=0;wt=0
    do j=1,n
      do i=1,n
        call normalized_matrix_entry(a(i,j),scale,error_a,an,status);if(status/=interval_success)return
        call normalized_matrix_entry(t(i,j),scale,error_t,tn,status);if(status/=interval_success)return
        ma=max(ma,abs(an%re%lo),abs(an%im%lo))
        mt=max(mt,abs(tn%re%lo),abs(tn%im%lo))
        w=max(an%re%hi-an%re%lo,an%im%hi-an%im%lo)
        if(.not.ieee_is_finite(w))then
          status=gap_arithmetic;return
        endif
        wa=max(wa,w)
        w=max(tn%re%hi-tn%re%lo,tn%im%hi-tn%im%lo)
        if(.not.ieee_is_finite(w))then
          status=gap_arithmetic;return
        endif
        wt=max(wt,w)
      enddo
    enddo
    call make_interval(epsilon(1._dp)/2,epsilon(1._dp)/2,u,status);if(status/=interval_success)return
    call make_interval(ieee_next_after(0._dp,1._dp),ieee_next_after(0._dp,1._dp),eta,status)
    if(status/=interval_success)return
    call make_interval(1._dp,1._dp,one,status);if(status/=interval_success)return
    call interval_subtract(one,u,den,status);if(status/=interval_success)return
    call make_interval(wa,wa,p,status);if(status/=interval_success)return
    call interval_add(p,eta,tmp,status);if(status/=interval_success)return
    call interval_divide(tmp,den,widtha,status);if(status/=interval_success)return
    call make_interval(wt,wt,p,status);if(status/=interval_success)return
    call interval_add(p,eta,tmp,status);if(status/=interval_success)return
    call interval_divide(tmp,den,widtht,status);if(status/=interval_success)return
    call interval_subtract(cosine,real_interval_t(c,c),p,status);if(status/=interval_success)return
    call interval_subtract(sine,real_interval_t(ss,ss),q,status);if(status/=interval_success)return
    w=max(abs(p%lo),abs(p%hi),abs(q%lo),abs(q%hi))
    call make_interval(w,w,widthp,status);if(status/=interval_success)return
    call make_interval(ma,ma,ma_i,status);if(status/=interval_success)return
    call make_interval(mt,mt,mt_i,status);if(status/=interval_success)return
    call make_interval(mp,mp,mp_i,status);if(status/=interval_success)return
    ! Input uncertainty: da + 4*(MT*dp + MP*dt + dt*dp).
    call interval_multiply(mt_i,widthp,p,status);if(status/=interval_success)return
    call interval_multiply(mp_i,widtht,q,status);if(status/=interval_success)return
    call interval_multiply(widtht,widthp,r,status);if(status/=interval_success)return
    call interval_add(p,q,tmp,status);if(status/=interval_success)return
    call interval_add(tmp,r,acc,status);if(status/=interval_success)return
    call scale_interval(acc,4._dp,tmp,status);if(status/=interval_success)return
    call interval_add(widtha,tmp,radius,status);if(status/=interval_success)return
    ! Classical explicit centers: <=16 roundings, B=MA+4*MT*MP.
    call interval_multiply(mt_i,mp_i,p,status);if(status/=interval_success)return
    call scale_interval(p,4._dp,tmp,status);if(status/=interval_success)return
    call interval_add(ma_i,tmp,amplitude,status);if(status/=interval_success)return
    call scale_interval(u,16._dp,p,status);if(status/=interval_success)return
    call interval_subtract(one,p,den,status);if(status/=interval_success)return
    call interval_divide(p,den,gamma,status);if(status/=interval_success)return
    call interval_multiply(gamma,amplitude,p,status);if(status/=interval_success)return
    call scale_interval(eta,16._dp,tmp,status);if(status/=interval_success)return
    call interval_divide(tmp,den,q,status);if(status/=interval_success)return
    call interval_add(p,q,rounding,status);if(status/=interval_success)return
    call interval_add(radius,rounding,tmp,status);if(status/=interval_success)return
    error=tmp%hi
    ninf=ieee_value(0._dp,ieee_negative_inf);pinf=ieee_value(0._dp,ieee_positive_inf)
    maximum=0._dp
    do j=1,n
      do i=1,j
        call entry_box(i,j,upper_box,status);if(status/=interval_success)return
        if(i==j)then
          center(i,j)=cmplx(midpoint(upper_box%re),0._dp,dp)
        else
          center(i,j)=cmplx(midpoint(upper_box%re),midpoint(upper_box%im),dp)
          center(j,i)=conjg(center(i,j))
          call entry_box(j,i,lower_box,status);if(status/=interval_success)return
          call accumulate_distance(lower_box,center(j,i),status);if(status/=interval_success)return
        endif
        call accumulate_distance(upper_box,center(i,j),status);if(status/=interval_success)return
      enddo
    enddo
    call bound_box_center_distance(maximum,bound,status)
  contains
    subroutine entry_box(row,column,box,entry_status)
      integer,intent(in)::row,column
      type(cinterval),intent(out)::box
      integer,intent(out)::entry_status
      type(cinterval)::a_entry,t_entry,t_transpose
      real(dp)::x,y
      call normalized_matrix_entry(a(row,column),scale,error_a,a_entry,entry_status)
      if(entry_status/=interval_success)return
      call normalized_matrix_entry(t(row,column),scale,error_t,t_entry,entry_status)
      if(entry_status/=interval_success)return
      call normalized_matrix_entry(t(column,row),scale,error_t,t_transpose,entry_status)
      if(entry_status/=interval_success)return
      x=a_entry%re%lo+t_entry%re%lo*c-t_entry%im%lo*ss &
        +t_transpose%re%lo*c-t_transpose%im%lo*ss
      y=a_entry%im%lo+t_entry%re%lo*ss+t_entry%im%lo*c &
        -t_transpose%re%lo*ss-t_transpose%im%lo*c
      box%re=real_interval_t(ieee_next_after(x-error,ninf),ieee_next_after(x+error,pinf))
      box%im=real_interval_t(ieee_next_after(y-error,ninf),ieee_next_after(y+error,pinf))
      if(.not.interval_ok(box%re).or..not.interval_ok(box%im))entry_status=gap_arithmetic
    end subroutine

    subroutine accumulate_distance(box,point,entry_status)
      type(cinterval),intent(in)::box
      complex(dp),intent(in)::point
      integer,intent(out)::entry_status
      real(dp)::dr,di,distance
      entry_status=gap_arithmetic
      if(.not.finite_complex(point))return
      dr=max(abs(box%re%lo-real(point,dp)),abs(box%re%hi-real(point,dp)))
      di=max(abs(box%im%lo-aimag(point)),abs(box%im%hi-aimag(point)))
      distance=dr+di
      if(.not.ieee_is_finite(distance))return
      maximum=max(maximum,distance)
      entry_status=interval_success
    end subroutine
  end subroutine

  ! One rounded-division radius for the entire exact-input matrix.
  ! |exact-fl| <= (u*|fl|+eta)/(1-u), including gradual underflow.
  subroutine normalized_matrix_error(h,scale,error,status)
    complex(dp),intent(in)::h(:,:)
    real(dp),intent(in)::scale
    real(dp),intent(out)::error
    integer,intent(out)::status
    type(real_interval_t)::u,eta,one,den,mq,product,numerator,radius
    real(dp)::qr,qi,maximum
    integer::i,j
    status=gap_invalid
    if(.not.ieee_is_finite(scale).or.scale<=0._dp)return
    maximum=0._dp
    do j=1,size(h,2)
      do i=1,size(h,1)
        qr=real(h(i,j),dp)/scale;qi=aimag(h(i,j))/scale
        if(.not.ieee_is_finite(qr).or..not.ieee_is_finite(qi))then
          status=gap_arithmetic;return
        endif
        maximum=max(maximum,abs(qr),abs(qi))
      enddo
    enddo
    call make_interval(epsilon(1.0_dp)/2,epsilon(1.0_dp)/2,u,status)
    if(status/=interval_success)return
    call make_interval(ieee_next_after(0.0_dp,1.0_dp),ieee_next_after(0.0_dp,1.0_dp),eta,status)
    if(status/=interval_success)return
    call make_interval(1.0_dp,1.0_dp,one,status);if(status/=interval_success)return
    call make_interval(maximum, &
      maximum,mq,status);if(status/=interval_success)return
    call interval_multiply(u,mq,product,status);if(status/=interval_success)return
    call interval_add(product,eta,numerator,status);if(status/=interval_success)return
    call interval_subtract(one,u,den,status);if(status/=interval_success)return
    call interval_divide(numerator,den,radius,status);if(status/=interval_success)return
    error=radius%hi
  end subroutine

  subroutine normalized_matrix_entry(z,scale,error,entry,status)
    complex(dp),intent(in)::z
    real(dp),intent(in)::scale,error
    type(cinterval),intent(out)::entry
    integer,intent(out)::status
    real(dp)::qr,qi,negative_infinity,positive_infinity
    status=gap_arithmetic
    qr=real(z,dp)/scale;qi=aimag(z)/scale
    if(.not.ieee_is_finite(qr).or..not.ieee_is_finite(qi))return
    negative_infinity=ieee_value(0._dp,ieee_negative_inf)
    positive_infinity=ieee_value(0._dp,ieee_positive_inf)
    entry%re=real_interval_t(ieee_next_after(qr-error,negative_infinity), &
      ieee_next_after(qr+error,positive_infinity))
    entry%im=real_interval_t(ieee_next_after(qi-error,negative_infinity), &
      ieee_next_after(qi+error,positive_infinity))
    if(.not.interval_ok(entry%re).or..not.interval_ok(entry%im))return
    status=interval_success
  end subroutine

  subroutine normalized_matrix_box(h,scale,box,status)
    complex(dp),intent(in)::h(:,:)
    real(dp),intent(in)::scale
    type(cinterval),intent(out)::box(:,:)
    integer,intent(out)::status
    real(dp)::error
    integer::i,j
    call normalized_matrix_error(h,scale,error,status)
    if(status/=interval_success)return
    do j=1,size(h,2)
      do i=1,size(h,1)
        call normalized_matrix_entry(h(i,j),scale,error,box(i,j),status)
        if(status/=interval_success)return
      enddo
    enddo
  end subroutine

  ! Bound V^H V, or H-V diag(weights) V^H with optional weights/target,
  ! using three classical real DGEMMs and input-weight uncertainty. The BLAS
  ! implementation is assumed to use classical products (in any order), not
  ! Strassen-like arithmetic; this is the standard dot-product model used in
  ! Rump (2015), eq. (2). A failed bound leaves the caller on interval dots.
  subroutine minimum_gap_orthogonality_gemm(v,max_entry,status,weights,target,target_scale)
    complex(dp),intent(in)::v(:,:)
    type(real_interval_t),intent(out)::max_entry
    integer,intent(out)::status
    type(real_interval_t),optional,intent(in)::weights(:)
    complex(dp),optional,intent(in)::target(:,:)
    real(dp),optional,intent(in)::target_scale
    real(dp),allocatable::left_re(:,:),left_im(:,:),right_re(:,:),right_im(:,:), &
      rr(:,:),ii(:,:),ri(:,:),irt(:,:),left_weight_re(:,:),left_weight_im(:,:),right_weight_re(:,:),weight_centers(:)
    type(cinterval)::target_entry
    type(real_interval_t)::ki,ui,eta_i,mi,one_i,ku,den,gamma,n_i,m2,term1,term2,e_i,p,tmp,mw_i,dw_i,weight_box,difference,extra
    real(dp)::normalization_radius,m,e,q,mw,dw,delta_lambda,center_weight,point_re,point_im,gmax,hmax,widthmax,w
    logical::weighted
    integer::n,i,j,ast,st,first_column,first_row,columns,rows,jj,ii_local,tile
    integer,parameter::tile_size=64
    max_entry=real_interval_t();status=interval_invalid
    n=size(v,1)
    if(n<1.or.size(v,2)/=n) return
    if(n>(huge(n)-2)/2) return
    weighted=present(weights)
    if(weighted.neqv.present(target))return
    if(weighted.neqv.present(target_scale))return
    if(weighted)then
      if(size(weights)/=n.or.size(target,1)/=n.or.size(target,2)/=n)return
      call normalized_matrix_error(target,target_scale,normalization_radius,st)
      if(st/=interval_success)return
    endif
    m=0.0_dp
    do j=1,n
      do i=1,n
        if(.not.finite_complex(v(i,j)))return
        m=max(m,abs(real(v(i,j),dp)),abs(aimag(v(i,j))))
      enddo
    enddo
    tile=min(n,tile_size)
    allocate(left_re(n,tile),left_im(n,tile),right_re(n,tile),right_im(n,tile), &
      rr(tile,tile),ii(tile,tile),ri(tile,tile),irt(tile,tile),stat=ast)
    if(ast/=0)return
    mw=m;dw=0.0_dp
    if(weighted)then
      allocate(left_weight_re(n,tile),left_weight_im(n,tile),right_weight_re(n,tile),weight_centers(n),stat=ast)
      if(ast/=0)return
      delta_lambda=0.0_dp;mw=0.0_dp
      do j=1,n
        if(.not.interval_ok(weights(j)))return
        center_weight=midpoint(weights(j))
        weight_centers(j)=center_weight
        call make_interval(center_weight,center_weight,p,st);if(st/=interval_success)return
        call interval_subtract(weights(j),p,difference,st);if(st/=interval_success)return
        delta_lambda=max(delta_lambda,abs(difference%lo),abs(difference%hi))
        do i=1,n
          point_re=real(v(i,j),dp)*center_weight
          point_im=aimag(v(i,j))*center_weight
          if(.not.ieee_is_finite(point_re).or..not.ieee_is_finite(point_im))return
          mw=max(mw,abs(point_re),abs(point_im))
        enddo
      enddo
    endif
    ! E = gamma_k*n*MW*M + k*eta/(1-k*u) + n*dw*M, k=2*n+2, u=epsilon/2.
    ! Every operation forming E is itself outward enclosed.
    call make_interval(real(2*n+2,dp),real(2*n+2,dp),ki,st); if(st/=interval_success)return
    call make_interval(epsilon(1.0_dp)*0.5_dp,epsilon(1.0_dp)*0.5_dp,ui,st); if(st/=interval_success)return
    call make_interval(ieee_next_after(0.0_dp,1.0_dp),ieee_next_after(0.0_dp,1.0_dp),eta_i,st)
    if(st/=interval_success)return
    call make_interval(m,m,mi,st); if(st/=interval_success)return
    call make_interval(1.0_dp,1.0_dp,one_i,st); if(st/=interval_success)return
    if(weighted)then
      ! |V*lambda-exact - fl(V*center)| <= M*delta_lambda
      !   + (u*MW+eta)/(1-u), including gradual-underflow products.
      call make_interval(delta_lambda,delta_lambda,p,st);if(st/=interval_success)return
      call interval_multiply(mi,p,weight_box,st);if(st/=interval_success)return
      call make_interval(mw,mw,mw_i,st);if(st/=interval_success)return
      call interval_multiply(ui,mw_i,tmp,st);if(st/=interval_success)return
      call interval_add(tmp,eta_i,p,st);if(st/=interval_success)return
      call interval_subtract(one_i,ui,den,st);if(st/=interval_success)return
      call interval_divide(p,den,tmp,st);if(st/=interval_success)return
      call interval_add(weight_box,tmp,dw_i,st);if(st/=interval_success)return
      dw=dw_i%hi
    endif
    call interval_multiply(ki,ui,ku,st); if(st/=interval_success)return
    call interval_subtract(one_i,ku,den,st); if(st/=interval_success)return
    if(den%lo<=0.0_dp)return
    call interval_divide(ku,den,gamma,st); if(st/=interval_success)return
    call make_interval(real(n,dp),real(n,dp),n_i,st); if(st/=interval_success)return
    call make_interval(mw,mw,mw_i,st);if(st/=interval_success)return
    call interval_multiply(mi,mw_i,m2,st); if(st/=interval_success)return
    call interval_multiply(gamma,n_i,term1,st); if(st/=interval_success)return
    call interval_multiply(term1,m2,tmp,st); if(st/=interval_success)return
    term1=tmp
    call interval_multiply(ki,eta_i,term2,st); if(st/=interval_success)return
    call interval_divide(term2,den,tmp,st); if(st/=interval_success)return
    term2=tmp
    call interval_add(term1,term2,e_i,st); if(st/=interval_success)return
    call make_interval(dw,dw,dw_i,st);if(st/=interval_success)return
    call interval_multiply(n_i,dw_i,extra,st);if(st/=interval_success)return
    call interval_multiply(extra,mi,tmp,st);if(st/=interval_success)return
    call interval_add(e_i,tmp,extra,st);if(st/=interval_success)return
    e=extra%hi
    if(.not.ieee_is_finite(e))return

    ! Pack complete vectors, so every classical DGEMM dot product keeps n terms.
    q=0.0_dp;hmax=0.0_dp;widthmax=0.0_dp;gmax=0.0_dp
    do first_column=1,n,tile
      columns=min(tile,n-first_column+1)
      call pack_vectors(first_column,columns,right_re,right_im)
      if(weighted)then
        do jj=1,columns
          right_weight_re(:,jj)=right_re(:,jj)*weight_centers
        enddo
      endif
      do first_row=1,n,tile
        rows=min(tile,n-first_row+1)
        call pack_vectors(first_row,rows,left_re,left_im)
        if(weighted)then
          do ii_local=1,rows
            left_weight_re(:,ii_local)=left_re(:,ii_local)*weight_centers
            left_weight_im(:,ii_local)=left_im(:,ii_local)*weight_centers
          enddo
          call dgemm('T','N',rows,columns,n,1.0_dp,left_weight_re,n,right_re,n,0.0_dp,rr,tile)
          call dgemm('T','N',rows,columns,n,1.0_dp,left_weight_im,n,right_im,n,0.0_dp,ii,tile)
          call dgemm('T','N',rows,columns,n,1.0_dp,left_weight_re,n,right_im,n,0.0_dp,ri,tile)
          call dgemm('T','N',rows,columns,n,1.0_dp,left_im,n,right_weight_re,n,0.0_dp,irt,tile)
        else
          call dgemm('T','N',rows,columns,n,1.0_dp,left_re,n,right_re,n,0.0_dp,rr,tile)
          call dgemm('T','N',rows,columns,n,1.0_dp,left_im,n,right_im,n,0.0_dp,ii,tile)
          call dgemm('T','N',rows,columns,n,1.0_dp,left_re,n,right_im,n,0.0_dp,ri,tile)
          call dgemm('T','N',rows,columns,n,1.0_dp,left_im,n,right_re,n,0.0_dp,irt,tile)
        endif
        do jj=1,columns
          j=first_column+jj-1
          do ii_local=1,rows
            i=first_row+ii_local-1
            if(.not.ieee_is_finite(rr(ii_local,jj)).or..not.ieee_is_finite(ii(ii_local,jj)).or. &
               .not.ieee_is_finite(ri(ii_local,jj)).or..not.ieee_is_finite(irt(ii_local,jj)))return
            gmax=max(gmax,abs(rr(ii_local,jj)),abs(ii(ii_local,jj)),abs(ri(ii_local,jj)),abs(irt(ii_local,jj)))
            point_re=rr(ii_local,jj)+ii(ii_local,jj)
            point_im=ri(ii_local,jj)-irt(ii_local,jj)
            if(weighted)then
              call normalized_matrix_entry(target(i,j),target_scale,normalization_radius,target_entry,st)
              if(st/=interval_success)return
              hmax=max(hmax,abs(target_entry%re%lo),abs(target_entry%im%lo))
              w=target_entry%re%hi-target_entry%re%lo
              if(.not.ieee_is_finite(w))return
              widthmax=max(widthmax,w)
              w=target_entry%im%hi-target_entry%im%lo
              if(.not.ieee_is_finite(w))return
              widthmax=max(widthmax,w)
              ! Exact weighted Gram imaginary part is RI^T-RI.
              point_re=target_entry%re%lo-point_re
              point_im=target_entry%im%lo+point_im
            else if(i==j)then
              point_re=point_re-1.0_dp
            endif
            w=abs(point_re)+abs(point_im)
            if(.not.ieee_is_finite(w))return
            q=max(q,w)
          enddo
        enddo
      enddo
    enddo
    ! B >= sum of absolute point terms: 4*max(G)+2*max(H)+1.
    call make_interval(gmax,gmax,p,st);if(st/=interval_success)return
    call scale_interval(p,4.0_dp,term1,st);if(st/=interval_success)return
    call make_interval(hmax,hmax,p,st);if(st/=interval_success)return
    call scale_interval(p,2.0_dp,term2,st);if(st/=interval_success)return
    call interval_add(term1,term2,tmp,st);if(st/=interval_success)return
    call interval_add(tmp,one_i,m2,st);if(st/=interval_success)return
    call scale_interval(ui,8.0_dp,ku,st);if(st/=interval_success)return
    call interval_subtract(one_i,ku,den,st);if(st/=interval_success)return
    if(den%lo<=0.0_dp)return
    call interval_divide(ku,den,gamma,st);if(st/=interval_success)return
    call interval_multiply(gamma,m2,term1,st);if(st/=interval_success)return
    call scale_interval(eta_i,8.0_dp,tmp,st);if(st/=interval_success)return
    call interval_divide(tmp,den,term2,st);if(st/=interval_success)return
    call interval_add(term1,term2,extra,st);if(st/=interval_success)return
    ! Four real product entry errors contribute to complex L1 residual.
    ! e_i excludes weighted-input uncertainty: include that part too.
    call make_interval(e,e,p,st);if(st/=interval_success)return
    call scale_interval(p,4.0_dp,term1,st);if(st/=interval_success)return
    call interval_add(extra,term1,tmp,st);if(st/=interval_success)return
    extra=tmp
    if(weighted)then
      ! A rounded nonnegative endpoint difference w bounds true width by
      ! (w+eta)/(1-u), including gradual underflow in the width subtraction.
      call make_interval(widthmax,widthmax,p,st);if(st/=interval_success)return
      call interval_add(p,eta_i,tmp,st);if(st/=interval_success)return
      call interval_subtract(one_i,ui,den,st);if(st/=interval_success)return
      call interval_divide(tmp,den,term1,st);if(st/=interval_success)return
      call scale_interval(term1,2.0_dp,term2,st);if(st/=interval_success)return
      call interval_add(extra,term2,tmp,st);if(st/=interval_success)return
      extra=tmp
    endif
    call make_interval(q,q,p,st);if(st/=interval_success)return
    call interval_add(p,extra,tmp,st);if(st/=interval_success)return
    max_entry=real_interval_t(0.0_dp,tmp%hi)
    if(.not.interval_ok(max_entry))return
    status=interval_success
  contains
    subroutine pack_vectors(first,count,packed_re,packed_im)
      integer,intent(in)::first,count
      real(dp),intent(out)::packed_re(:,:),packed_im(:,:)
      integer::vector,component,index
      do vector=1,count
        index=first+vector-1
        do component=1,n
          if(weighted)then
            packed_re(component,vector)=real(v(index,component),dp)
            packed_im(component,vector)=aimag(v(index,component))
          else
            packed_re(component,vector)=real(v(component,index),dp)
            packed_im(component,vector)=aimag(v(component,index))
          endif
        enddo
      enddo
    end subroutine
  end subroutine

  subroutine minimum_gap_orthogonality_column(vn,column,zero,one,qmax,status)
    type(cinterval),intent(in)::vn(:,:)
    integer,intent(in)::column
    type(real_interval_t),intent(in)::zero,one
    real(dp),intent(out)::qmax
    integer,intent(out)::status
    type(real_interval_t)::dot_x_re(size(vn,1)),dot_x_im(size(vn,1))
    type(real_interval_t)::dot_y_re(size(vn,1)),dot_y_im(size(vn,1))
    type(cinterval)::total,temp
    real(dp)::q
    integer::i,k,n
    n=size(vn,1);qmax=0.0_dp;status=interval_success
    do i=1,n
      do k=1,n
        dot_x_re(k)=vn(k,i)%re
        dot_x_im(k)=real_interval_t(-vn(k,i)%im%hi,-vn(k,i)%im%lo)
        dot_y_re(k)=vn(k,column)%re
        dot_y_im(k)=vn(k,column)%im
      enddo
      call interval_complex_dot_bounded(dot_x_re,dot_x_im,dot_y_re,dot_y_im, &
        zero,zero,total%re,total%im,status);if(status/=interval_success)return
      if(i==column)then
        call subtract_real(total,one,temp,status);if(status/=interval_success)return
        total=temp
      endif
      call complex_l1_upper(total,q,status);if(status/=interval_success)return
      qmax=max(qmax,q)
    enddo
  end subroutine

  subroutine minimum_gap_reconstruction_row(vn,hn,lambda_scaled,row,zero,qmax,status)
    type(cinterval),intent(in)::vn(:,:),hn(:,:)
    type(real_interval_t),intent(in)::lambda_scaled(:),zero
    integer,intent(in)::row
    real(dp),intent(out)::qmax
    integer,intent(out)::status
    type(real_interval_t)::dot_x_re(size(vn,1)),dot_x_im(size(vn,1))
    type(real_interval_t)::dot_y_re(size(vn,1)),dot_y_im(size(vn,1))
    type(cinterval)::total,cscaled,difference
    real(dp)::q
    integer::j,k,n
    n=size(vn,1);qmax=0.0_dp;status=interval_success
    ! Weight this row once; the exact intended sum is V diag(lambda/scale) V^H.
    do k=1,n
      call complex_scale(vn(row,k),lambda_scaled(k),cscaled,status)
      if(status/=interval_success)return
      dot_x_re(k)=cscaled%re;dot_x_im(k)=cscaled%im
    enddo
    do j=1,n
      do k=1,n
        dot_y_re(k)=vn(j,k)%re
        dot_y_im(k)=real_interval_t(-vn(j,k)%im%hi,-vn(j,k)%im%lo)
      enddo
      call interval_complex_dot_bounded(dot_x_re,dot_x_im,dot_y_re,dot_y_im, &
        zero,zero,total%re,total%im,status);if(status/=interval_success)return
      call complex_subtract(hn(row,j),total,difference,status);if(status/=interval_success)return
      call complex_l1_upper(difference,q,status);if(status/=interval_success)return
      qmax=max(qmax,q)
    enddo
  end subroutine

  logical function finite_complex(z)
    complex(dp),intent(in)::z
    finite_complex=ieee_is_finite(real(z,dp)).and.ieee_is_finite(aimag(z))
  end function
  real(dp) function midpoint(x)
    type(real_interval_t),intent(in)::x
    midpoint=x%lo*0.5_dp+x%hi*0.5_dp
  end function
  subroutine point_complex(z,result,status)
    complex(dp),intent(in)::z
    type(cinterval),intent(out)::result
    integer,intent(out)::status
    call make_interval(real(z,dp),real(z,dp),result%re,status); if(status/=interval_success)return
    call make_interval(aimag(z),aimag(z),result%im,status)
  end subroutine
  function czero(z) result(y)
    type(real_interval_t),intent(in)::z
    type(cinterval)::y
    y%re=z; y%im=z
  end function
  subroutine normalized_complex(z,den,result,status)
    complex(dp),intent(in)::z
    type(real_interval_t),intent(in)::den
    type(cinterval),intent(out)::result
    integer,intent(out)::status
    type(real_interval_t)::x
    call make_interval(real(z,dp),real(z,dp),x,status); if(status/=0)return
    call interval_divide(x,den,result%re,status); if(status/=0)return
    call make_interval(aimag(z),aimag(z),x,status); if(status/=0)return
    call interval_divide(x,den,result%im,status)
  end subroutine
  subroutine divide_scalar(x,den,result,status)
    real(dp),intent(in)::x
    type(real_interval_t),intent(in)::den
    type(real_interval_t),intent(out)::result
    integer,intent(out)::status
    type(real_interval_t)::a
    call make_interval(x,x,a,status); if(status/=0)return
    call interval_divide(a,den,result,status)
  end subroutine
  subroutine complex_multiply(x,y,z,status)
    type(cinterval),intent(in)::x,y
    type(cinterval),intent(out)::z
    integer,intent(out)::status
    type(real_interval_t)::a,b
    call interval_multiply(x%re,y%re,a,status); if(status/=0)return
    call interval_multiply(x%im,y%im,b,status); if(status/=0)return
    call interval_subtract(a,b,z%re,status); if(status/=0)return
    call interval_multiply(x%re,y%im,a,status); if(status/=0)return
    call interval_multiply(x%im,y%re,b,status); if(status/=0)return
    call interval_add(a,b,z%im,status)
  end subroutine
  function conjugate(x) result(y)
    type(cinterval),intent(in)::x
    type(cinterval)::y
    y%re=x%re; y%im%lo=-x%im%hi; y%im%hi=-x%im%lo
  end function
  subroutine complex_add(x,y,z,status)
    type(cinterval),intent(in)::x,y
    type(cinterval),intent(out)::z
    integer,intent(out)::status
    call interval_add(x%re,y%re,z%re,status); if(status/=0)return
    call interval_add(x%im,y%im,z%im,status)
  end subroutine
  subroutine complex_subtract(x,y,z,status)
    type(cinterval),intent(in)::x,y
    type(cinterval),intent(out)::z
    integer,intent(out)::status
    type(cinterval)::ny
    ny%re%lo=-y%re%hi; ny%re%hi=-y%re%lo
    ny%im%lo=-y%im%hi; ny%im%hi=-y%im%lo
    call complex_add(x,ny,z,status)
  end subroutine
  subroutine complex_scale(x,y,z,status)
    type(cinterval),intent(in)::x
    type(real_interval_t),intent(in)::y
    type(cinterval),intent(out)::z
    integer,intent(out)::status
    call interval_multiply(x%re,y,z%re,status); if(status/=0)return
    call interval_multiply(x%im,y,z%im,status)
  end subroutine
  subroutine subtract_real(x,y,z,status)
    type(cinterval),intent(in)::x
    type(real_interval_t),intent(in)::y
    type(cinterval),intent(out)::z
    integer,intent(out)::status
    call interval_subtract(x%re,y,z%re,status); if(status/=0)return
    z%im=x%im
  end subroutine
  subroutine scale_interval(x,factor,z,status)
    type(real_interval_t),intent(in)::x
    real(dp),intent(in)::factor
    type(real_interval_t),intent(out)::z
    integer,intent(out)::status
    type(real_interval_t)::f
    call make_interval(factor,factor,f,status); if(status/=0)return
    call interval_multiply(x,f,z,status)
  end subroutine
  real(dp) function abs_lower(x)
    type(real_interval_t),intent(in)::x
    if(x%lo<=0.0_dp.and.x%hi>=0.0_dp)then
      abs_lower=0.0_dp
    else
      abs_lower=min(abs(x%lo),abs(x%hi))
    end if
  end function
  subroutine complex_l1_upper(x,upper,status)
    type(cinterval),intent(in)::x
    real(dp),intent(out)::upper
    integer,intent(out)::status
    type(real_interval_t)::a,b,c
    call make_interval(0.0_dp,max(abs(x%re%lo),abs(x%re%hi)),a,status); if(status/=0)return
    call make_interval(0.0_dp,max(abs(x%im%lo),abs(x%im%hi)),b,status); if(status/=0)return
    call interval_add(a,b,c,status); if(status/=0)return
    upper=c%hi
  end subroutine
end module hermitian_gap_bounds
