module pfaffian_bounds
  ! Checked enclosures, separate from the legacy numerical Pfaffian dispatcher.
  ! Convention: Pf([[0,a],[-a,0]])=a. No silent skew-symmetrization of input.
  ! The lattice routine describes an explicitly defined canonical reference:
  ! Ac=(A-X*conjg(A)*X)/2, Tc=(T-X*conjg(T)*X)/2, with X swapping Nambu halves.
  ! It leaves input A/T untouched and bounds ||H(k)-Hc(k)|| uniformly by
  ! n/2*(max_component_L1(A+X*conjg(A)*X)+2*max_component_L1(T+X*conjg(T)*X)).
  ! A must be exactly Hermitian. The reference has exact canonical PHS;
  ! the original input need not. Status success means enclosure construction,
  ! never physical/topological acceptance. Pfaffian intervals touching zero
  ! are inconclusive. A same-input global gap bound must exceed the defect
  ! before asserting a positive reference gap. This does not bound projection
  ! or discretization error of a continuous physical model.
  ! All outputs remain canonically invalid on any failure. Dimensions above
  ! 12 are rejected; a larger certified reduction is not implemented.
  use iso_fortran_env, only: real64
  use ieee_arithmetic, only: ieee_is_finite
  use outward_intervals, only: real_interval_t, interval_invalid, interval_success, interval_domain, &
      make_interval, interval_ok, interval_add, interval_subtract, interval_multiply
  implicit none
  private
  integer, parameter :: maximum_dimension=12
  public :: enclose_skew_pfaffian, enclose_lattice_reference_endpoints
contains
  subroutine enclose_skew_pfaffian(a,result,status)
    type(real_interval_t),intent(in)::a(:,:)
    type(real_interval_t),intent(out)::result
    integer,intent(out)::status
    type(real_interval_t)::guard
    integer::n,i,j,st
    result=real_interval_t(); status=interval_invalid
    call make_interval(0.0_real64,0.0_real64,guard,st)
    if(st/=interval_success)then
      status=st; return
    end if
    n=size(a,1)
    if(size(a,2)/=n)return
    if(n>maximum_dimension)then
      status=interval_domain; return
    end if
    do j=1,n
      do i=1,n
        if(.not.interval_ok(a(i,j)))return
      end do
      if(a(j,j)%lo/=0.0_real64.or.a(j,j)%hi/=0.0_real64)return
      do i=1,j-1
        if(a(j,i)%lo/=-a(i,j)%hi.or.a(j,i)%hi/=-a(i,j)%lo)return
      end do
    end do
    if(mod(n,2)/=0)then
      result=real_interval_t(0.0_real64,0.0_real64); status=interval_success; return
    end if
    call expand(a,[(i,i=1,n)],result,status)
  end subroutine

  recursive subroutine expand(a,idx,result,status)
    type(real_interval_t),intent(in)::a(:,:)
    integer,intent(in)::idx(:)
    type(real_interval_t),intent(out)::result
    integer,intent(out)::status
    type(real_interval_t)::child,term,acc,next_acc,coefficient
    integer::m,j,i,k,sub_idx(max(0,size(idx)-2))
    result=real_interval_t(); status=interval_success
    m=size(idx)
    if(m==0)then
      result=real_interval_t(1.0_real64,1.0_real64); return
    end if
    if(m==2)then
      result=a(idx(1),idx(2)); return
    end if
    acc=real_interval_t(0.0_real64,0.0_real64)
    do j=2,m
      coefficient=a(idx(1),idx(j))
      ! Skip only an exact-zero coefficient, never a rounded-to-zero product.
      if(coefficient%lo==0.0_real64.and.coefficient%hi==0.0_real64)cycle
      k=0
      do i=2,m
        if(i==j)cycle
        k=k+1; sub_idx(k)=idx(i)
      end do
      call expand(a,sub_idx,child,status)
      if(status/=interval_success)return
      call interval_multiply(coefficient,child,term,status)
      if(status/=interval_success)return
      if(mod(j,2)==0)then
        call interval_add(acc,term,next_acc,status)
      else
        call interval_subtract(acc,term,next_acc,status)
      end if
      if(status/=interval_success)return
      acc=next_acc
    end do
    result=acc
  end subroutine

subroutine enclose_lattice_reference_endpoints(a,t,p0,ppi,defect,status)
complex(real64),intent(in)::a(:,:),t(:,:)
type(real_interval_t),intent(out)::p0,ppi,defect
integer,intent(out)::status
type(real_interval_t)::guard,q0,qp,bd
integer::n,i,j
p0=real_interval_t();ppi=real_interval_t();defect=real_interval_t()
call make_interval(0.0_real64,0.0_real64,guard,status)
if(status/=interval_success)return
status=interval_invalid;n=size(a,1)
if(size(a,2)/=n.or.size(t,1)/=n.or.size(t,2)/=n)return
if(n>maximum_dimension)then
 status=interval_domain;return
endif
if(n<2.or.mod(n,2)/=0)return
if(.not.all(ieee_is_finite(real(a,real64))).or..not.all(ieee_is_finite(aimag(a))).or. &
 .not.all(ieee_is_finite(real(t,real64))).or..not.all(ieee_is_finite(aimag(t))))return
! This exact Hermitian contract justifies S diagonal and lower reflection.
do j=1,n
 do i=1,n
  if(a(i,j)/=conjg(a(j,i)))return
 enddo
enddo
call defect_bound(a,t,bd,status);if(status/=interval_success)return
call endpoint(a,t,1,q0,status);if(status/=interval_success)return
call endpoint(a,t,-1,qp,status);if(status/=interval_success)return
p0=q0;ppi=qp;defect=bd
end subroutine

subroutine defect_bound(a,t,bound,status)
complex(real64),intent(in)::a(:,:),t(:,:)
type(real_interval_t),intent(out)::bound
integer,intent(out)::status
type(real_interval_t)::x,y,rr,im,mag,twot,total,scaled
real(real64)::maxa,maxt,v1,v2
integer::n,m,i,j,fi,fj,which
bound=real_interval_t();n=size(a,1);m=n/2;maxa=0;maxt=0
! DA=A+X conj(A) X and DT=T+X conj(T) X.
do which=1,2
 do j=1,n
  fj=mod(j-1+m,n)+1
  do i=1,n
   fi=mod(i-1+m,n)+1
   if(which==1)then
    v1=real(a(i,j),real64);v2=real(a(fi,fj),real64)
   else
    v1=real(t(i,j),real64);v2=real(t(fi,fj),real64)
   endif
   call defect_component(v1,v2,rr,status);if(status/=0)return
   if(which==1)then
    v1=aimag(a(i,j));v2=-aimag(a(fi,fj))
   else
    v1=aimag(t(i,j));v2=-aimag(t(fi,fj))
   endif
   call defect_component(v1,v2,im,status);if(status/=0)return
   x=real_interval_t(max(abs(rr%lo),abs(rr%hi)),max(abs(rr%lo),abs(rr%hi)))
   y=real_interval_t(max(abs(im%lo),abs(im%hi)),max(abs(im%lo),abs(im%hi)))
   call interval_add(x,y,mag,status);if(status/=0)return
   if(which==1)then
    maxa=max(maxa,mag%hi)
   else
    maxt=max(maxt,mag%hi)
   endif
  enddo
 enddo
enddo
x=real_interval_t(maxt,maxt);y=real_interval_t(2.0_real64,2.0_real64)
call interval_multiply(x,y,twot,status);if(status/=0)return
x=real_interval_t(maxa,maxa)
call interval_add(x,twot,total,status);if(status/=0)return
x=real_interval_t(real(n,real64)*0.5_real64,real(n,real64)*0.5_real64)
call interval_multiply(x,total,scaled,status);if(status/=0)return
bound=real_interval_t(0.0_real64,scaled%hi)
end subroutine

subroutine defect_component(v1,v2,r,status)
real(real64),intent(in)::v1,v2
type(real_interval_t),intent(out)::r
integer,intent(out)::status
! All inputs are validated and the public IEEE guard already ran.
! Opposite finite binary64 values sum to exactly zero over the reals.
if(v1==-v2)then
 r=real_interval_t(0.0_real64,0.0_real64);status=interval_success
else
 call interval_add(real_interval_t(v1,v1),real_interval_t(v2,v2),r,status)
endif
end subroutine

subroutine h_component(a,t,i,j,sign,imaginary,r,status)
complex(real64),intent(in)::a(:,:),t(:,:)
integer,intent(in)::i,j,sign
logical,intent(in)::imaginary
type(real_interval_t),intent(out)::r
integer,intent(out)::status
type(real_interval_t)::x,y,z,hop
real(real64)::av,tv,tadj
if(imaginary)then
 av=aimag(a(i,j));tv=aimag(t(i,j));tadj=-aimag(t(j,i))
else
 av=real(a(i,j),real64);tv=real(t(i,j),real64);tadj=real(t(j,i),real64)
endif
x=real_interval_t(tv,tv);y=real_interval_t(tadj,tadj)
call interval_add(x,y,hop,status);if(status/=0)then;r=real_interval_t();return;endif
if(sign<0)hop=real_interval_t(-hop%hi,-hop%lo)
z=real_interval_t(av,av)
call interval_add(z,hop,r,status)
end subroutine

subroutine endpoint(a,t,sign,pf,status)
complex(real64),intent(in)::a(:,:),t(:,:)
integer,intent(in)::sign
type(real_interval_t),intent(out)::pf
integer,intent(out)::status
type(real_interval_t)::s(size(a,1),size(a,1)),term,acc,next
integer::n,m,i,j,ii,jj,k,ri(4),cj(4),coeff(4)
logical::imaginary
pf=real_interval_t();n=size(a,1);m=n/2
s=real_interval_t(0.0_real64,0.0_real64)
do j=2,n
 do i=1,j-1
  ii=i;jj=j
  if(i<=m.and.j<=m)then
   coeff=[1,1,1,1];imaginary=.true.
  else if(i<=m)then
   jj=j-m;coeff=[1,-1,1,-1];imaginary=.false.
  else
   ii=i-m;jj=j-m;coeff=[1,-1,-1,1];imaginary=.true.
  endif
  ri=[ii,ii,ii+m,ii+m];cj=[jj,jj+m,jj,jj+m]
  acc=real_interval_t(0.0_real64,0.0_real64)
  do k=1,4
   call h_component(a,t,ri(k),cj(k),sign,imaginary,term,status);if(status/=0)return
   if(coeff(k)<0)term=real_interval_t(-term%hi,-term%lo)
   call interval_add(acc,term,next,status);if(status/=0)return
   acc=next
  enddo
  s(i,j)=acc;s(j,i)=real_interval_t(-acc%hi,-acc%lo)
 enddo
enddo
! S describes the explicitly declared canonical reference Hc, not exact PHS of H.
call enclose_skew_pfaffian(s,pf,status)
end subroutine
end module pfaffian_bounds
