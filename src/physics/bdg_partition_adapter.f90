module bdg_partition_adapter
use definitions,only:dp
use,intrinsic::ieee_arithmetic,only:ieee_is_finite
implicit none
private
public::partition_full_bdg
contains
subroutine partition_full_bdg(h,phi,uq,hpp,hqp,hqq,status)
! Representation only. Retain all pairing sectors of unchanged full BdG.
! P=(electron P,hole P); Q=(electron Q,hole Q), canonical hole conjugation.
complex(dp),intent(in)::h(:,:),phi(:,:),uq(:,:)
complex(dp),allocatable,intent(out)::hpp(:,:),hqp(:,:),hqq(:,:)
integer,intent(out)::status
complex(dp),allocatable::u(:,:),gram(:,:),wp(:,:),wq(:,:)
integer::n,m,q,j
status=1;n=size(phi,1);m=size(phi,2);q=size(uq,2)
if(n<1.or.m<1.or.q<1.or.m+q/=n.or.size(uq,1)/=n)return
if(any(shape(h)/=[2*n,2*n]))return
if(.not.finite(h).or..not.finite(phi).or..not.finite(uq))return
if(maxval(abs(h-conjg(transpose(h))))>1e-10_dp)return
allocate(u(n,n));u(:,:m)=phi;u(:,m+1:)=uq
gram=matmul(conjg(transpose(u)),u)
do j=1,n
gram(j,j)=gram(j,j)-1._dp
enddo
if(maxval(abs(gram))>1e-10_dp)return
allocate(wp(2*n,2*m),wq(2*n,2*q));wp=0;wq=0
wp(:n,:m)=phi;wp(n+1:,m+1:)=conjg(phi)
wq(:n,:q)=uq;wq(n+1:,q+1:)=conjg(uq)
hpp=matmul(conjg(transpose(wp)),matmul(h,wp))
hqp=matmul(conjg(transpose(wq)),matmul(h,wp))
hqq=matmul(conjg(transpose(wq)),matmul(h,wq))
if(.not.finite(hpp).or..not.finite(hqp).or..not.finite(hqq))then
deallocate(hpp,hqp,hqq);return
endif
status=0
end subroutine
logical function finite(a)
complex(dp),intent(in)::a(:,:)
finite=all(ieee_is_finite(real(a,dp))).and.all(ieee_is_finite(aimag(a)))
end function
end module
