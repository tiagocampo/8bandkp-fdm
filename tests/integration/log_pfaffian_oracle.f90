program log_pfaffian_oracle
use definitions,only:dp
use pfaffian,only:real_log_pfaffian
implicit none
real(dp)::a(4,4),b(4,4),temp(4),value,expected,large(20,20)
integer::sign,st,k
a=0;a(1,2)=2;a(1,3)=3;a(1,4)=5;a(2,3)=7;a(2,4)=11;a(3,4)=13
a=a-transpose(a)
expected=2._dp*13-3._dp*11+5._dp*7
call real_log_pfaffian(a,sign,value,st)
if(st/=0.or.sign/=1.or.abs(value-log(expected))>1e-12_dp)error stop 'Pf4 analytic mismatch'
b=a;temp=b(:,1);b(:,1)=b(:,3);b(:,3)=temp;temp=b(1,:);b(1,:)=b(3,:);b(3,:)=temp
call real_log_pfaffian(b,sign,value,st)
if(st/=0.or.sign/=-1.or.abs(value-log(expected))>1e-12_dp)error stop 'pivot/permutation sign mismatch'
do k=1,2
large=0
large(1,2)=merge(1e200_dp,1e-200_dp,k==1)
block
integer::j
do j=3,19,2
large(j,j+1)=large(1,2)
enddo
end block
large=large-transpose(large)
call real_log_pfaffian(large,sign,value,st)
if(st/=0.or.sign/=1.or.abs(value-10*log(abs(large(1,2))))>1e-10_dp)error stop 'log scale mismatch'
enddo
b=a;b(2,1)=0
call real_log_pfaffian(b,sign,value,st)
if(st==0.or.sign/=0)error stop 'nonskew input accepted'
b=0
call real_log_pfaffian(b,sign,value,st)
if(st==0.or.sign/=0)error stop 'singular input accepted'
print *, 'PASS checked logarithmic Pfaffian; analytic sign/permutation and extreme products'
end program
