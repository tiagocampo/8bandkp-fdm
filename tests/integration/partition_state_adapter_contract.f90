program partition_state_adapter_contract
use definitions,only:dp
use partition_state_adapter,only:expand_partition_states
use,intrinsic::ieee_arithmetic,only:ieee_value,ieee_quiet_nan
implicit none
complex(dp)::phi(3,2),uq(3,1),coeff(3,2),expected(3,2),phase_phi(3,2),phase_q(3,1),phase_c(3,2)
complex(dp)::d(2),e,basis(3,3),bad_phi(3,2),bad_c(3,2)
complex(dp),allocatable::full(:,:)
real(dp)::s
integer::status,j
s=1._dp/sqrt(2._dp);phi=0._dp;uq=0._dp;coeff=0._dp
phi(:,1)=[cmplx(s,0._dp,dp),cmplx(0._dp,s,dp),cmplx(0._dp,0._dp,dp)]
phi(3,2)=1._dp;uq(:,1)=[cmplx(s,0._dp,dp),cmplx(0._dp,-s,dp),cmplx(0._dp,0._dp,dp)]
coeff(:,1)=[cmplx(.6_dp,0._dp,dp),cmplx(0._dp,0._dp,dp),cmplx(.8_dp,0._dp,dp)]
coeff(2,2)=1._dp
expected=0._dp;expected(1,1)=1.4_dp*s;expected(2,1)=cmplx(0._dp,-.2_dp*s,dp);expected(3,2)=1._dp
call expand_partition_states(phi,uq,coeff,full,status)
if(status/=0)error stop 'known expansion failed'
if(maxval(abs(full-expected))>1e-12_dp)error stop 'complex expansion reference'
if(maxval(abs(matmul(conjg(transpose(full)),full)-reshape([1._dp,0._dp,0._dp,1._dp],[2,2]))) &
 >1e-12_dp)error stop 'expansion Gram matrix'
d=[exp(cmplx(0._dp,.31_dp,dp)),exp(cmplx(0._dp,.73_dp,dp))];e=exp(cmplx(0._dp,.19_dp,dp))
phase_phi=phi;phase_q=uq*e;phase_c=coeff
 do j=1,2
 phase_phi(:,j)=phi(:,j)*d(j);phase_c(j,:)=conjg(d(j))*coeff(j,:)
 enddo
phase_c(3,:)=conjg(e)*coeff(3,:)
call expand_partition_states(phase_phi,phase_q,phase_c,full,status)
if(status/=0)error stop 'phase expansion failed'
if(maxval(abs(full-expected))>1e-12_dp)error stop 'partition phase invariance'
call expand_partition_states(phi,uq(1:2,:),coeff,full,status)
call require_failure()
call expand_partition_states(phi,uq,coeff(1:2,:),full,status)
call require_failure()
bad_c=coeff;bad_c(1,1)=cmplx(ieee_value(0._dp,ieee_quiet_nan),0._dp,dp)
call expand_partition_states(phi,uq,bad_c,full,status)
call require_failure()
bad_phi=phi;bad_phi(1,1)=huge(1._dp);bad_c=coeff;bad_c(1,1)=2._dp
call expand_partition_states(bad_phi,uq,bad_c,full,status)
call require_failure()
basis(:,1:2)=phi;basis(:,3:3)=uq
call expand_partition_states(basis,reshape([complex(dp)::],[3,0]),coeff,full,status)
if(status/=0)error stop 'empty complement failed'
if(maxval(abs(full-expected))>1e-12_dp)error stop 'empty complement expansion'
print *, 'PASS partition expansion: complex reference, phase invariance, failures, emptyQ'
contains
subroutine require_failure()
if(status==0.or.allocated(full))error stop 'invalid expansion exposed output'
end subroutine
end program
