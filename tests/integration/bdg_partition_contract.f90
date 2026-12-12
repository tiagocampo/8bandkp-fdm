program test_partition
use definitions,only:dp
use bdg_partition_adapter,only:partition_full_bdg
implicit none
complex(dp)::h(4,4),phi(2,1),uq(2,1),w(4,4),b(4,4)
complex(dp),allocatable::hpp(:,:),hqp(:,:),hqq(:,:)
integer::i,j,st
real(dp)::err
phi(:,1)=[cmplx(1._dp,0._dp,dp),cmplx(0._dp,1._dp,dp)]/sqrt(2._dp)
uq(:,1)=conjg(phi(:,1))
do i=1,4
do j=1,4
h(i,j)=cmplx(real(i+j,dp),real(i-j,dp),dp)*.01_dp
enddo
enddo
call partition_full_bdg(h,phi,uq,hpp,hqp,hqq,st)
if(st/=0)error stop 'valid partition rejected'
w=0;w(:2,1:1)=phi;w(3:,2:2)=conjg(phi)
w(:2,3:3)=uq;w(3:,4:4)=conjg(uq)
b(:2,:2)=hpp;b(3:,:2)=hqp;b(:2,3:)=conjg(transpose(hqp));b(3:,3:)=hqq
err=maxval(abs(matmul(w,matmul(b,conjg(transpose(w))))-h))
if(err>1e-14_dp)error stop 'complete BdG reconstruction mismatch'
uq=phi
call partition_full_bdg(h,phi,uq,hpp,hqp,hqq,st)
if(st==0.or.allocated(hpp).or.allocated(hqp).or.allocated(hqq))error stop 'invalid basis accepted'
print *, 'PASS complete BdG partition reconstruction, error=',err
end program
