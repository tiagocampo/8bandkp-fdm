program region_spectrum_batch
use definitions,only:dp,simulation_config,validate_semantic
use input_parser,only:read_config
use full_wire_ldos_experimental,only:full_wire_nambu_ldos_spectrum
use finite_chain_selected_green,only:selected_region_means
implicit none
type(simulation_config)::cfg
real(dp),allocatable::rho(:,:)
real(dp),allocatable::same_blocks_rho(:)
complex(dp),allocatable::onsite(:,:),hopping(:,:)
real(dp)::res,block_res
real(dp),parameter::left_lu=0.26338784175955227_dp,center_lu=0.4217971373522395_dp, &
 right_lu=0.26338784175953006_dp
integer::st,bounds(2,3),j
call read_config(cfg);call validate_semantic(cfg,'topologicalAnalysis')
bounds=reshape([1,2,2,2,2,3],[2,3])
call full_wire_nambu_ldos_spectrum(cfg,.2_dp,100._dp,3,bounds,[0._dp],1e-4_dp,rho,res,st, &
  max_batch=0,onsite_out=onsite,hopping_out=hopping)
if(st==0.or.allocated(rho).or.allocated(onsite).or.allocated(hopping))error stop 'invalid batch stale output'
call full_wire_nambu_ldos_spectrum(cfg,.2_dp,100._dp,3,bounds,[0._dp],1e-4_dp,rho,res,st,onsite_out=onsite)
if(st==0.or.allocated(rho).or.allocated(onsite))error stop 'partial block request accepted'
call full_wire_nambu_ldos_spectrum(cfg,.2_dp,100._dp,3,bounds,[0._dp],1e-4_dp,rho,res,st, &
  max_batch=2,onsite_out=onsite,hopping_out=hopping)
if(st/=0.or..not.allocated(rho))error stop 'batched spectrum rejected'
if(.not.allocated(onsite).or..not.allocated(hopping))error stop 'same blocks absent'
if(any(shape(rho)/=[3,1]))error stop 'batched spectrum dimensions'
! Zero-energy PHS doubles the independently calculated electron LU traces.
if(maxval(abs(rho(:,1)-[left_lu+center_lu,2*center_lu,center_lu+right_lu]))>1e-10_dp &
 .or.res>1e-10_dp)error stop 'batched spectrum differs from independent LU and PHS'
call selected_region_means(onsite,hopping,3,bounds,0._dp,1e-4_dp, &
  [(j,j=1,size(onsite,1))],same_blocks_rho,block_res,st,max_batch=2)
if(st/=0.or..not.allocated(same_blocks_rho))error stop 'returned block spectrum rejected'
if(maxval(abs(same_blocks_rho-rho(:,1)))>1e-12_dp)error stop 'returned block spectrum mismatch'
print *, 'PASS batched sampled spectrum vs independent zero-energy LU; no Majorana certificate'
end program
