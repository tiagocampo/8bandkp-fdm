module outward_intervals
  use, intrinsic :: iso_fortran_env, only: real64, int64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_next_after, ieee_value, &
      ieee_negative_inf, ieee_positive_inf, ieee_support_subnormal
  use, intrinsic :: ieee_arithmetic, only: ieee_support_rounding, ieee_nearest
  implicit none
  private
  integer, parameter, public :: interval_success=0, interval_invalid=1, &
      interval_unsupported=2, interval_domain=3, interval_range=4
  type, public :: real_interval_t
    real(real64) :: lo=1.0_real64, hi=0.0_real64
  end type
  public :: make_interval, interval_ok, interval_add, interval_subtract
  public :: interval_multiply, interval_divide, interval_sqrt, interval_sincos
  public :: interval_complex_dot_ordered, interval_complex_dot_bounded
contains
  logical function interval_ok(x)
    type(real_interval_t), intent(in) :: x
    interval_ok=ieee_is_finite(x%lo) .and. ieee_is_finite(x%hi) .and. x%lo<=x%hi
  end function

  logical function ieee_contract()
#ifdef OUTWARD_INTERVALS_UNVERIFIED
    ieee_contract=.false.
#else
    real(real64) :: sample, two_up, two_down, least_subnormal
    real(real64), volatile :: x, three_halves_ulp, probe_up, probe_down, subnormal, doubled
    sample=1.0_real64
    x=sample
    three_halves_ulp=epsilon(sample)+epsilon(sample)*0.5_real64
    probe_up=x+three_halves_ulp
    probe_down=-x-three_halves_ulp
    least_subnormal=ieee_next_after(0.0_real64,ieee_value(sample,ieee_positive_inf))
    subnormal=least_subnormal
    doubled=subnormal+subnormal
    two_up=ieee_next_after(ieee_next_after(sample,ieee_value(sample,ieee_positive_inf)), &
        ieee_value(sample,ieee_positive_inf))
    two_down=ieee_next_after(ieee_next_after(-sample,ieee_value(sample,ieee_negative_inf)), &
        ieee_value(sample,ieee_negative_inf))
    ieee_contract=storage_size(sample)==64 .and. radix(sample)==2 .and. &
        precision(sample)==15 .and. range(sample)==307 .and. &
        ieee_support_rounding(ieee_nearest,sample) .and. &
        ieee_support_subnormal(sample) .and. doubled>0.0_real64 .and. &
        doubled==ieee_next_after(least_subnormal, &
        ieee_value(sample,ieee_positive_inf)) .and. &
        probe_up==two_up .and. probe_down==two_down
#endif
  end function

  subroutine make_interval(lo,hi,result,status)
    real(real64), intent(in) :: lo,hi
    type(real_interval_t), intent(out) :: result
    integer, intent(out) :: status
    result=real_interval_t()
    status=interval_invalid
    if (.not.ieee_contract()) then
      status=interval_unsupported; return
    end if
    if (.not.ieee_is_finite(lo) .or. .not.ieee_is_finite(hi) .or. lo>hi) return
    result%lo=lo; result%hi=hi; status=interval_success
  end subroutine

  subroutine prepare(a,b,result,status)
    type(real_interval_t), intent(in) :: a
    type(real_interval_t), intent(in), optional :: b
    type(real_interval_t), intent(out) :: result
    integer, intent(out) :: status
    result=real_interval_t()
    status=interval_invalid
    if (.not.ieee_contract()) then
      status=interval_unsupported; return
    end if
    if (.not.interval_ok(a)) return
    if (present(b)) then
      if (.not.interval_ok(b)) return
    end if
    status=interval_success
  end subroutine

  subroutine outward(x,lower,y,status)
    real(real64), intent(in) :: x
    logical, intent(in) :: lower
    real(real64), intent(out) :: y
    integer, intent(out) :: status
    if (.not.ieee_is_finite(x)) then
      y=0.0_real64; status=interval_range; return
    end if
    if (lower) then
      y=ieee_next_after(x,ieee_value(x,ieee_negative_inf))
    else
      y=ieee_next_after(x,ieee_value(x,ieee_positive_inf))
    end if
    if (ieee_is_finite(y)) then
      status=interval_success
    else
      y=0.0_real64; status=interval_range
    end if
  end subroutine

  subroutine interval_add(a,b,result,status)
    type(real_interval_t), intent(in) :: a,b
    type(real_interval_t), intent(out) :: result
    integer, intent(out) :: status
    integer :: s
    call prepare(a,b,result,status); if(status/=interval_success)return
    call add_kernel(a,b,result,s); if(s/=interval_success)then; result=real_interval_t(); status=s; end if
  end subroutine

  subroutine interval_subtract(a,b,result,status)
    type(real_interval_t), intent(in) :: a,b
    type(real_interval_t), intent(out) :: result
    integer, intent(out) :: status
    integer :: s
    call prepare(a,b,result,status); if(status/=interval_success)return
    call subtract_kernel(a,b,result,s); if(s/=interval_success)then; result=real_interval_t(); status=s; end if
  end subroutine

  subroutine interval_multiply(a,b,result,status)
    type(real_interval_t), intent(in) :: a,b
    type(real_interval_t), intent(out) :: result
    integer, intent(out) :: status
    integer :: s
    call prepare(a,b,result,status); if(status/=interval_success)return
    call multiply_kernel(a,b,result,s); if(s/=interval_success)then; result=real_interval_t(); status=s; end if
  end subroutine

  subroutine add_kernel(a,b,result,status)
    type(real_interval_t), intent(in) :: a,b
    type(real_interval_t), intent(out) :: result
    integer, intent(out) :: status
    integer :: s
    result=real_interval_t(); status=interval_invalid
    if (a%lo==0.0_real64.and.a%hi==0.0_real64) then; result=b; status=interval_success; return; end if
    if (b%lo==0.0_real64.and.b%hi==0.0_real64) then; result=a; status=interval_success; return; end if
    call outward(a%lo+b%lo,.true.,result%lo,s); if(s/=interval_success)goto 900
    call outward(a%hi+b%hi,.false.,result%hi,s); if(s/=interval_success)goto 900
    status=interval_success; return
900 result=real_interval_t(); status=s
  end subroutine

  subroutine subtract_kernel(a,b,result,status)
    type(real_interval_t), intent(in) :: a,b
    type(real_interval_t), intent(out) :: result
    integer, intent(out) :: status
    integer :: s
    result=real_interval_t(); status=interval_invalid
    if (b%lo==0.0_real64.and.b%hi==0.0_real64) then; result=a; status=interval_success; return; end if
    if (a%lo==0.0_real64.and.a%hi==0.0_real64) then; result%lo=-b%hi; result%hi=-b%lo; status=interval_success; return; end if
    call outward(a%lo-b%hi,.true.,result%lo,s); if(s/=interval_success)goto 900
    call outward(a%hi-b%lo,.false.,result%hi,s); if(s/=interval_success)goto 900
    status=interval_success; return
900 result=real_interval_t(); status=s
  end subroutine

  subroutine multiply_kernel(a,b,result,status)
    type(real_interval_t), intent(in) :: a,b
    type(real_interval_t), intent(out) :: result
    integer, intent(out) :: status
    real(real64) :: products(4), lows(4), highs(4), product_lo,product_hi
    logical :: selected
    integer :: i,s
    result=real_interval_t(); status=interval_invalid
    if ((a%lo==0.0_real64.and.a%hi==0.0_real64).or.(b%lo==0.0_real64.and.b%hi==0.0_real64)) then
      result%lo=0.0_real64; result%hi=0.0_real64; status=interval_success; return
    end if
    selected=.true.
    if(a%lo>0.0_real64.and.b%lo>0.0_real64)then
      product_lo=a%lo*b%lo; product_hi=a%hi*b%hi
    else if(a%lo>0.0_real64.and.b%hi<0.0_real64)then
      product_lo=a%hi*b%lo; product_hi=a%lo*b%hi
    else if(a%hi<0.0_real64.and.b%lo>0.0_real64)then
      product_lo=a%lo*b%hi; product_hi=a%hi*b%lo
    else if(a%hi<0.0_real64.and.b%hi<0.0_real64)then
      product_lo=a%hi*b%hi; product_hi=a%lo*b%lo
    else
      selected=.false.
    end if
    if(selected)then
      if(ieee_is_finite(product_lo).and.ieee_is_finite(product_hi))then
        if(abs(product_lo)>=tiny(1.0_real64).and.abs(product_hi)>=tiny(1.0_real64).and. &
            abs(product_lo)<huge(1.0_real64).and.abs(product_hi)<huge(1.0_real64))then
          call outward(product_lo,.true.,result%lo,s); if(s/=interval_success)goto 900
          call outward(product_hi,.false.,result%hi,s); if(s/=interval_success)goto 900
          status=interval_success; return
        end if
      end if
    end if
    products=[a%lo*b%lo,a%lo*b%hi,a%hi*b%lo,a%hi*b%hi]
    do i=1,4
      call outward(products(i),.true.,lows(i),s); if(s/=interval_success)goto 900
      call outward(products(i),.false.,highs(i),s); if(s/=interval_success)goto 900
    end do
    result%lo=minval(lows); result%hi=maxval(highs); status=interval_success; return
900 result=real_interval_t(); status=s
  end subroutine

  subroutine interval_complex_dot_ordered(x_re,x_im,y_re,y_im,acc_re,acc_im,result_re,result_im,status)
    type(real_interval_t), intent(in) :: x_re(:),x_im(:),y_re(:),y_im(:),acc_re,acc_im
    type(real_interval_t), intent(out) :: result_re,result_im
    integer, intent(out) :: status
    type(real_interval_t) :: arbr,aibi,re_part,arbi,aibr,im_part,tmp_re,tmp_im,next_value
    integer :: i,s
    result_re=real_interval_t(); result_im=real_interval_t(); status=interval_invalid
    if (.not.ieee_contract()) then; status=interval_unsupported; return; end if
    if (size(x_re)/=size(x_im).or.size(x_re)/=size(y_re).or.size(x_re)/=size(y_im)) return
    if (.not.interval_ok(acc_re).or..not.interval_ok(acc_im)) return
    do i=1,size(x_re)
      if (.not.interval_ok(x_re(i)).or..not.interval_ok(x_im(i)).or. &
          .not.interval_ok(y_re(i)).or..not.interval_ok(y_im(i))) return
    end do
    tmp_re=acc_re; tmp_im=acc_im
    do i=1,size(x_re)
      call multiply_kernel(x_re(i),y_re(i),arbr,s); if(s/=interval_success)goto 900
      call multiply_kernel(x_im(i),y_im(i),aibi,s); if(s/=interval_success)goto 900
      call subtract_kernel(arbr,aibi,re_part,s); if(s/=interval_success)goto 900
      call multiply_kernel(x_re(i),y_im(i),arbi,s); if(s/=interval_success)goto 900
      call multiply_kernel(x_im(i),y_re(i),aibr,s); if(s/=interval_success)goto 900
      call add_kernel(arbi,aibr,im_part,s); if(s/=interval_success)goto 900
      call add_kernel(tmp_re,re_part,next_value,s); if(s/=interval_success)goto 900
      tmp_re=next_value
      call add_kernel(tmp_im,im_part,next_value,s); if(s/=interval_success)goto 900
      tmp_im=next_value
    end do
    result_re=tmp_re; result_im=tmp_im; status=interval_success; return
900 result_re=real_interval_t(); result_im=real_interval_t(); status=s
  end subroutine

  ! Rounded endpoint products with an explicit gamma/gradual-underflow radius.
  ! Proof and independent exact oracle: docs/recovery/2026-10-11-bounded-dot-design.md.
  ! The ordered primitive above retains its per-operation enclosure contract.
  subroutine interval_complex_dot_bounded(x_re,x_im,y_re,y_im,acc_re,acc_im,result_re,result_im,status)
    type(real_interval_t), intent(in) :: x_re(:),x_im(:),y_re(:),y_im(:),acc_re,acc_im
    type(real_interval_t), intent(out) :: result_re,result_im
    integer, intent(out) :: status
    integer :: i,s
    integer(int64) :: n
    real(real64) :: count
    result_re=real_interval_t(); result_im=real_interval_t(); status=interval_invalid
    if (.not.ieee_contract()) then; status=interval_unsupported; return; end if
    n=size(x_re,kind=int64)
    if (n/=size(x_im,kind=int64).or.n/=size(y_re,kind=int64).or.n/=size(y_im,kind=int64)) return
    if (n>int(huge(i),int64)) then; status=interval_range; return; end if
    if (.not.interval_ok(acc_re).or..not.interval_ok(acc_im)) return
    do i=1,size(x_re)
      if (.not.interval_ok(x_re(i)).or..not.interval_ok(x_im(i)).or. &
          .not.interval_ok(y_re(i)).or..not.interval_ok(y_im(i))) return
    end do
    count=2.0_real64*real(n,real64)
    ! At most 2**51 terms: count*u, count*eta and their denominators are exact.
    if (count>2.0_real64**51) then; status=interval_range; return; end if
    call bounded_component(x_re,y_re,x_im,y_im,.true.,acc_re,count,result_re,s)
    if (s/=interval_success) goto 900
    call bounded_component(x_re,y_im,x_im,y_re,.false.,acc_im,count,result_im,s)
    if (s/=interval_success) goto 900
    status=interval_success; return
900 result_re=real_interval_t(); result_im=real_interval_t(); status=s
  end subroutine

  subroutine rounded_product(a,b,lo,hi,magnitude,is_zero,status)
    type(real_interval_t), intent(in) :: a,b
    real(real64), intent(out) :: lo,hi,magnitude
    logical, intent(out) :: is_zero
    integer, intent(out) :: status
    real(real64) :: products(4)
    is_zero=(a%lo==0.0_real64.and.a%hi==0.0_real64).or. &
        (b%lo==0.0_real64.and.b%hi==0.0_real64)
    ! Singleton endpoints have four identical products. The caller still applies
    ! the same rounded-product/summation/gradual-underflow error radius.
    if(a%lo==a%hi.and.b%lo==b%hi)then
      lo=a%lo*b%lo;hi=lo;magnitude=abs(lo)
      status=interval_range
      if(.not.ieee_is_finite(lo))return
      status=interval_success;return
    endif
    products=[a%lo*b%lo,a%lo*b%hi,a%hi*b%lo,a%hi*b%hi]
    status=interval_range
    if (.not.all(ieee_is_finite(products))) return
    lo=minval(products); hi=maxval(products); magnitude=max(abs(lo),abs(hi))
    status=interval_success
  end subroutine

  subroutine bounded_component(a,b,c,d,subtract_second,acc,count,result,status)
    type(real_interval_t), intent(in) :: a(:),b(:),c(:),d(:),acc
    logical, intent(in) :: subtract_second
    real(real64), intent(in) :: count
    type(real_interval_t), intent(out) :: result
    integer, intent(out) :: status
    real(real64) :: lo,hi,mag,sum_lo,sum_hi,dfl,u,eta,mu,gamma,gamma1,delta,product_delta
    real(real64) :: denominator,numerator,dup,coefficient,radius,temporary
    integer :: i,s
    logical :: is_zero,all_zero
    result=real_interval_t(); status=interval_range
    sum_lo=acc%lo; sum_hi=acc%hi; dfl=max(abs(acc%lo),abs(acc%hi)); all_zero=.true.
    do i=1,size(a)
      call rounded_product(a(i),b(i),lo,hi,mag,is_zero,s)
      if(s/=interval_success)return
      all_zero=all_zero.and.is_zero
      sum_lo=sum_lo+lo; sum_hi=sum_hi+hi; dfl=dfl+mag
      call rounded_product(c(i),d(i),lo,hi,mag,is_zero,s)
      if(s/=interval_success)return
      all_zero=all_zero.and.is_zero
      if (subtract_second) then
        sum_lo=sum_lo-hi; sum_hi=sum_hi-lo
      else
        sum_lo=sum_lo+lo; sum_hi=sum_hi+hi
      end if
      dfl=dfl+mag
    end do
    if (.not.ieee_is_finite(sum_lo).or..not.ieee_is_finite(sum_hi).or..not.ieee_is_finite(dfl))return
    if (all_zero) then; result=acc; status=interval_success; return; end if
    u=epsilon(1.0_real64)*0.5_real64
    eta=ieee_next_after(0.0_real64,ieee_value(u,ieee_positive_inf)); mu=count*u
    call outward(mu/(1.0_real64-mu),.false.,gamma,s); if(s/=interval_success)return
    call outward(u/(1.0_real64-u),.false.,gamma1,s); if(s/=interval_success)return
    call outward((count*eta)/(1.0_real64-mu),.false.,delta,s); if(s/=interval_success)return
    call outward((count*eta)/(1.0_real64-u),.false.,product_delta,s); if(s/=interval_success)return
    call outward(1.0_real64-gamma,.true.,denominator,s); if(s/=interval_success)return
    if (denominator<=0.0_real64)return
    call outward(dfl+delta,.false.,numerator,s); if(s/=interval_success)return
    call outward(numerator/denominator,.false.,dup,s); if(s/=interval_success)return
    call outward(gamma1+gamma,.false.,coefficient,s); if(s/=interval_success)return
    call outward(coefficient*dup,.false.,radius,s); if(s/=interval_success)return
    call outward(radius+product_delta,.false.,temporary,s); if(s/=interval_success)return
    call outward(temporary+delta,.false.,radius,s); if(s/=interval_success)return
    call outward(sum_lo-radius,.true.,result%lo,s); if(s/=interval_success)goto 900
    call outward(sum_hi+radius,.false.,result%hi,s); if(s/=interval_success)goto 900
    status=interval_success; return
900 result=real_interval_t()
  end subroutine

  subroutine interval_divide(a,b,result,status)
    type(real_interval_t), intent(in) :: a,b
    type(real_interval_t), intent(out) :: result
    real(real64) :: quotients(4), lows(4), highs(4)
    integer, intent(out) :: status
    integer :: i,s
    call prepare(a,b,result,status); if(status/=interval_success)return
    if (b%lo<=0.0_real64 .and. b%hi>=0.0_real64) then
      status=interval_domain; return
    end if
    if (a%lo==0.0_real64.and.a%hi==0.0_real64) then
      result%lo=0.0_real64; result%hi=0.0_real64; return
    end if
    quotients=[a%lo/b%lo,a%lo/b%hi,a%hi/b%lo,a%hi/b%hi]
    do i=1,4
      call outward(quotients(i),.true.,lows(i),s); if(s/=interval_success)goto 900
      call outward(quotients(i),.false.,highs(i),s); if(s/=interval_success)goto 900
    end do
    result%lo=minval(lows); result%hi=maxval(highs)
    status=interval_success; return
900 result=real_interval_t(); status=s
  end subroutine

  subroutine interval_sqrt(a,result,status)
    type(real_interval_t), intent(in) :: a
    type(real_interval_t), intent(out) :: result
    integer, intent(out) :: status
    integer :: s
    call prepare(a,result=result,status=status); if(status/=interval_success)return
    if(a%lo<0.0_real64) then
      status=interval_domain; return
    end if
    if (a%lo==0.0_real64.and.a%hi==0.0_real64) then
      result%lo=0.0_real64; result%hi=0.0_real64; return
    end if
    call outward(sqrt(a%lo),.true.,result%lo,s); if(s/=interval_success)goto 900
    call outward(sqrt(a%hi),.false.,result%hi,s); if(s/=interval_success)goto 900
    status=interval_success; return
900 result=real_interval_t(); status=s
  end subroutine

  ! Taylor polynomials about zero through sin degree 31 and cos degree 30.
  ! Taylor's theorem bounds their tails by M**32/32! and M**31/31!,
  ! respectively, since every derivative of sin/cos has magnitude <= 1.
  subroutine interval_sincos(x,sine,cosine,status)
    type(real_interval_t), intent(in) :: x
    type(real_interval_t), intent(out) :: sine,cosine
    integer, intent(out) :: status
    type(real_interval_t) :: x2,term,st,ct,mag,one,tmp,rem_s,rem_c,tail_s,tail_c
    integer :: k,s
    sine=real_interval_t(); cosine=real_interval_t()
    call prepare(x,result=tmp,status=status); if(status/=interval_success)return
    if (x%lo < -4.0_real64 .or. x%hi > 4.0_real64) then
      status=interval_domain; return
    end if
    call make_interval(1.0_real64,1.0_real64,one,s); if(s/=interval_success)goto 900
    call interval_multiply(x,x,x2,s); if(s/=interval_success)goto 900
    st=x; ct=one
    term=x
    do k=1,15
      call interval_multiply(term,x2,tmp,s); if(s/=interval_success)goto 900
      call divide_by_integer(tmp,2*k,s); if(s/=interval_success)goto 900
      call divide_by_integer(tmp,2*k+1,s); if(s/=interval_success)goto 900
      term=tmp
      if (mod(k,2)==1) then
        call interval_subtract(st,term,tmp,s)
      else
        call interval_add(st,term,tmp,s)
      end if
      if(s/=interval_success)goto 900
      st=tmp
    end do
    term=one
    do k=1,15
      call interval_multiply(term,x2,tmp,s); if(s/=interval_success)goto 900
      call divide_by_integer(tmp,2*k-1,s); if(s/=interval_success)goto 900
      call divide_by_integer(tmp,2*k,s); if(s/=interval_success)goto 900
      term=tmp
      if (mod(k,2)==1) then
        call interval_subtract(ct,term,tmp,s)
      else
        call interval_add(ct,term,tmp,s)
      end if
      if(s/=interval_success)goto 900
      ct=tmp
    end do
    call make_interval(0.0_real64,max(abs(x%lo),abs(x%hi)),mag,s)
    if(s/=interval_success)goto 900
    rem_s=one
    do k=1,32
      call interval_multiply(rem_s,mag,tmp,s); if(s/=interval_success)goto 900
      call divide_by_integer(tmp,k,s); if(s/=interval_success)goto 900
      rem_s=tmp
    end do
    rem_c=one
    do k=1,31
      call interval_multiply(rem_c,mag,tmp,s); if(s/=interval_success)goto 900
      call divide_by_integer(tmp,k,s); if(s/=interval_success)goto 900
      rem_c=tmp
    end do
    call make_interval(-rem_s%hi,rem_s%hi,tail_s,s); if(s/=interval_success)goto 900
    call make_interval(-rem_c%hi,rem_c%hi,tail_c,s); if(s/=interval_success)goto 900
    call interval_add(st,tail_s,sine,s); if(s/=interval_success)goto 900
    call interval_add(ct,tail_c,cosine,s); if(s/=interval_success)goto 900
    status=interval_success; return
900 sine=real_interval_t(); cosine=real_interval_t(); status=s
  end subroutine

  subroutine divide_by_integer(value,n,status)
    type(real_interval_t), intent(inout) :: value
    integer, intent(in) :: n
    integer, intent(out) :: status
    type(real_interval_t) :: denominator,result
    call make_interval(real(n,real64),real(n,real64),denominator,status)
    if(status/=interval_success)return
    call interval_divide(value,denominator,result,status)
    if(status==interval_success)value=result
  end subroutine
end module
