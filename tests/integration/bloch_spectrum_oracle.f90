program bloch_spectrum_oracle
use definitions,only:dp
use finite_chain_selected_green,only:sample_chain_bloch_spectrum
implicit none
complex(dp)::a(2,2),t(2,2),bad_a(2,2)
real(dp)::theta(3),expected(2),diag1,diag2
complex(dp)::off
real(dp),allocatable::values(:,:)
integer::status,k

a=0
a(1,1)=cmplx(1.2_dp,0._dp,dp);a(2,2)=cmplx(-0.4_dp,0._dp,dp)
a(1,2)=cmplx(0.13_dp,-0.07_dp,dp);a(2,1)=conjg(a(1,2))
t(1,1)=cmplx(0.1_dp,0._dp,dp);t(2,2)=cmplx(-0.12_dp,0._dp,dp)
t(1,2)=cmplx(0.2_dp,0.1_dp,dp);t(2,1)=cmplx(0.05_dp,-0.08_dp,dp)
theta=[-0.37_dp,0._dp,0.37_dp]
call sample_chain_bloch_spectrum(a,t,theta,values,status)
if(status/=0.or..not.allocated(values))error stop 'valid Bloch spectrum rejected'
if(any(shape(values)/=[2,3]))error stop 'wrong Bloch spectrum shape'
do k=1,size(theta)
  diag1=real(a(1,1)+t(1,1)*cmplx(cos(theta(k)),sin(theta(k)),dp)+ &
      conjg(t(1,1))*cmplx(cos(theta(k)),-sin(theta(k)),dp),dp)
  diag2=real(a(2,2)+t(2,2)*cmplx(cos(theta(k)),sin(theta(k)),dp)+ &
      conjg(t(2,2))*cmplx(cos(theta(k)),-sin(theta(k)),dp),dp)
  off=a(1,2)+t(1,2)*cmplx(cos(theta(k)),sin(theta(k)),dp)+ &
      conjg(t(2,1))*cmplx(cos(theta(k)),-sin(theta(k)),dp)
  expected=[(diag1+diag2)/2-sqrt(((diag1-diag2)/2)**2+abs(off)**2), &
            (diag1+diag2)/2+sqrt(((diag1-diag2)/2)**2+abs(off)**2)]
  if(maxval(abs(values(:,k)-expected))>1e-12_dp)error stop 'analytic Bloch eigenvalues disagree'
enddo
bad_a=a;bad_a(1,2)=bad_a(1,2)+cmplx(1e-4_dp,0._dp,dp)
call sample_chain_bloch_spectrum(bad_a,t,theta,values,status)
if(status==0.or.allocated(values))error stop 'invalid onsite did not fail atomically'
end program
