! Approved vector Zeeman assembly regression; arithmetic tolerances, not physical convergence.
! Synthetic fixtures certify operator/route contracts, not a calibrated observable.
program test_qw_consumer
use definitions, only: dp,mu_B,wavevector,simulation_config
use hamiltonianConstructor, only: ZB8bandQW
use gfactorFunctions, only: get_spin_operators_qw
implicit none
complex(dp)::h0(16,16),hp(16,16),hm(16,16),expected(16,16),deriv0(16,16),derivB(16,16)
complex(dp),allocatable::spin(:,:,:)
real(dp)::profile(2,3),kp(2,2,10),fields(3,4),b(3),gap,target
type(wavevector)::k
type(simulation_config)::cfg
integer::i
profile(:,1)=-.1_dp;profile(:,2)=.3_dp;profile(:,3)=1.5_dp;kp=0._dp
k%kx=0._dp;k%ky=0._dp;k%kz=0._dp
cfg%bdg%g_factor=2._dp;cfg%bdg%B_vec=0._dp
call get_spin_operators_qw(spin,2)
call ZB8bandQW(h0,k,profile,kp,cfg)
call ZB8bandQW(deriv0,k,profile,kp,cfg,g='g')
fields(:,1)=[1._dp,0._dp,0._dp];fields(:,2)=[0._dp,1._dp,0._dp]
fields(:,3)=[0._dp,0._dp,1._dp];fields(:,4)=[1._dp,2._dp,-3._dp]
do i=1,4
 b=fields(:,i);cfg%bdg%B_vec=b;call ZB8bandQW(hp,k,profile,kp,cfg)
 call ZB8bandQW(derivB,k,profile,kp,cfg,g='g')
 cfg%bdg%B_vec=-b;call ZB8bandQW(hm,k,profile,kp,cfg)
 expected=-mu_B*(b(1)*spin(:,:,1)+b(2)*spin(:,:,2)+b(3)*spin(:,:,3))
 if(maxval(abs(hp-h0-expected))>1e-12_dp)error stop 'QW signed spin insertion mismatch'
 if(maxval(abs(hp+hm-2*h0))>1e-12_dp)error stop 'QW field reversal failed'
 if(maxval(abs(hp-transpose(conjg(hp))))>1e-12_dp)error stop 'QW Hermiticity failed'
 if(any(derivB/=deriv0))error stop 'QW velocity received Zeeman'
 gap=sqrt(real(hp(13,13)-hp(15,15),dp)**2+4*abs(hp(13,15))**2)
 target=2*mu_B*sqrt(sum(b*b))
 if(abs(gap-target)>1e-15_dp)error stop 'QW CB gap failed'
enddo
print *, 'PASS QW full matrix: signed axes/mixed, spatial identity/phase, Hermiticity, CB gap, velocity exclusion'
end program
