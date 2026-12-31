program region_spectrum
use definitions,only:dp,simulation_config,validate_semantic
use input_parser,only:read_config
use full_wire_ldos_experimental,only:full_wire_nambu_ldos_spectrum
use controlled_majorana_wire,only:mode_projection_basis_t,set_mode_projection_basis,get_mode_projection_basis
use,intrinsic::ieee_arithmetic,only:ieee_value,ieee_quiet_nan
implicit none
type(simulation_config)::cfg
type(mode_projection_basis_t)::seed,snapshot
real(dp),allocatable::rho(:,:)
real(dp)::res,expected(3,2),energies(2)
integer::st,u,k,bounds(2,3)
logical::baseline_mismatch
call read_config(cfg);call validate_semantic(cfg,'topologicalAnalysis')
bounds=reshape([1,2,2,2,2,3],[2,3]);energies=[5e-5_dp,0._dp]
! Direct full-Nambu LU at 50 micro-eV and electron LU with PHS at zero (HANDOFF.md).
expected(:,1)=[0.68524796552173006_dp,0.84367563271877266_dp,0.68524796552172673_dp]
expected(:,2)=[0.26338784175955227_dp+0.4217971373522395_dp,2._dp*0.4217971373522395_dp, &
 0.4217971373522395_dp+0.26338784175953006_dp]
seed%num_modes=999;call set_mode_projection_basis(seed)
call full_wire_nambu_ldos_spectrum(cfg,.2_dp,100._dp,3,bounds,energies,1e-4_dp,rho,res,st)
if(st/=0)error stop 'spectrum rejected'
if(any(shape(rho)/=[3,2]))error stop 'spectrum dimensions'
baseline_mismatch=maxval(abs(rho-expected))>1e-10_dp.or.res>1e-10_dp
if(baseline_mismatch)then
  print *, 'historical baseline mismatch; current values:',rho
  print *, 'historical values:',expected
  print *, 'maximum inverse residual:',res
endif
if(baseline_mismatch)error stop 'spectrum baseline mismatch'
snapshot=get_mode_projection_basis()
if(snapshot%num_modes/=999)error stop 'spectrum cache mutation'
open(newunit=u,file='spectrum.dat',status='replace')
do k=1,2
write(u,*)energies(k),rho(:,k)
enddo
write(u,*)res;close(u)
energies(2)=ieee_value(0._dp,ieee_quiet_nan)
call full_wire_nambu_ldos_spectrum(cfg,.2_dp,100._dp,3,bounds,energies,1e-4_dp,rho,res,st)
if(st==0.or.allocated(rho))error stop 'invalid energy stale spectrum'
print *, 'PASS sampled regional spectrum; no continuous-gap certificate'
end program
