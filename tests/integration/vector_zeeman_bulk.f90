! Approved vector Zeeman assembly regression; arithmetic tolerances, not physical convergence.
! Synthetic fixtures certify operator/route contracts, not a calibrated observable.
program test_bulk_consumer
use definitions, only: dp,mu_B,paramStruct,wavevector,simulation_config
use parameters, only: paramDatabase
use hamiltonianConstructor, only: ZB8bandBulk
use magnetic_field, only: compute_zeeman_block_8band
implicit none
complex(dp) :: h0(8,8),hp(8,8),hm(8,8),z(8,8),delta(8,8)
type(paramStruct)::p(1)
type(wavevector)::k
type(simulation_config)::cfg
character(255)::material(1)
real(dp)::fields(3,4),b(3),gap,expected
integer::i
material='GaAs';call paramDatabase(material,1,p)
k%kx=0._dp;k%ky=0._dp;k%kz=0._dp
cfg%bdg%g_factor=2._dp;cfg%bdg%B_vec=0._dp
call ZB8bandBulk(h0,k,p,cfg)
fields(:,1)=[1._dp,0._dp,0._dp];fields(:,2)=[0._dp,1._dp,0._dp]
fields(:,3)=[0._dp,0._dp,1._dp];fields(:,4)=[1._dp,2._dp,-3._dp]
do i=1,4
 b=fields(:,i);cfg%bdg%B_vec=b;call ZB8bandBulk(hp,k,p,cfg)
 cfg%bdg%B_vec=-b;call ZB8bandBulk(hm,k,p,cfg)
 call compute_zeeman_block_8band(b(1),b(2),b(3),2._dp,z)
 delta=hp-h0
 if(maxval(abs(delta-z))>1e-12_dp)error stop 'bulk Zeeman insertion mismatch'
 if(maxval(abs(hp+hm-2*h0))>1e-12_dp)error stop 'bulk signed reversal failed'
 if(maxval(abs(hp-transpose(conjg(hp))))>1e-12_dp)error stop 'bulk Hermiticity failed'
 gap=sqrt(real(hp(7,7)-hp(8,8),dp)**2+4*abs(hp(7,8))**2)
 expected=2*mu_B*sqrt(sum(b*b))
 if(abs(gap-expected)>1e-15_dp)error stop 'full bulk CB gap failed'
enddo
print *, 'PASS full bulk Hamiltonian: axes/mixed signed block once, Hermiticity, CB gap'
end program
