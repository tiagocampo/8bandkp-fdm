program velocity_state_projection_contract
use definitions,only:dp
use velocity_observables,only:velocity_operator,velocity_operator_from_dense, &
 velocity_operator_from_csr,project_velocity_on_states
use sparse_matrices,only:csr_matrix,dense_to_csr
use,intrinsic::ieee_arithmetic,only:ieee_value,ieee_quiet_nan
implicit none
type(velocity_operator)::dense,sparse,invalid
type(csr_matrix)::csr
complex(dp)::h(3,3),states(3,2),expected(2,2),d(2,2),rotated(3,2),bad(3,2)
complex(dp),allocatable::p(:,:),q(:,:)
real(dp)::s
integer::status
h=0._dp;h(1,1)=2._dp;h(2,2)=3._dp;h(3,3)=5._dp
h(1,2)=cmplx(0._dp,1._dp,dp);h(2,1)=conjg(h(1,2))
h(1,3)=cmplx(.4_dp,.2_dp,dp);h(3,1)=conjg(h(1,3))
h(2,3)=cmplx(.1_dp,-.3_dp,dp);h(3,2)=conjg(h(2,3))
s=1._dp/sqrt(2._dp);states=0._dp;states(1,1)=s;states(2,1)=cmplx(0._dp,s,dp);states(3,2)=1._dp
expected(1,1)=1.5_dp;expected(2,2)=5._dp;expected(1,2)=s*cmplx(.1_dp,.1_dp,dp);expected(2,1)=conjg(expected(1,2))
call velocity_operator_from_dense(dense,h,'z','k-derivative-g3','wire')
call dense_to_csr(csr,h)
call velocity_operator_from_csr(sparse,csr,'z','k-derivative-g3','wire')
call project_velocity_on_states(dense,states,p,status)
if(status/=0)error stop 'dense projection failed'
if(maxval(abs(p-expected))>1e-12_dp)error stop 'complex analytic reference'
call project_velocity_on_states(sparse,states,q,status)
if(status/=0)error stop 'CSR projection failed'
if(maxval(abs(p-q))>1e-12_dp)error stop 'dense/CSR projection mismatch'
d=0._dp;d(1,1)=exp(cmplx(0._dp,.31_dp,dp));d(2,2)=exp(cmplx(0._dp,.73_dp,dp))
rotated=matmul(states,d)
call project_velocity_on_states(sparse,rotated,q,status)
if(status/=0)error stop 'rotated projection failed'
if(maxval(abs(q-matmul(conjg(transpose(d)),matmul(p,d))))>1e-12_dp)error stop 'phase covariance'
call project_velocity_on_states(dense,states(1:2,:),q,status)
call require_failure()
call project_velocity_on_states(invalid,states,q,status)
call require_failure()
bad=states;bad(1,1)=cmplx(ieee_value(0._dp,ieee_quiet_nan),0._dp,dp)
call project_velocity_on_states(dense,bad,q,status)
call require_failure()
print *, 'PASS velocity-state projection: analytic, dense/CSR, covariance, rejection'
contains
subroutine require_failure()
if(status==0.or.allocated(q))error stop 'invalid projection exposed output'
end subroutine
end program
