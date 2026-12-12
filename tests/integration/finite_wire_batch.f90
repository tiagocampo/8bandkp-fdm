program finite_wire_batch
use definitions,only:dp,pi_dp,simulation_config,validate_semantic
use input_parser,only:read_config
use full_wire_ldos_experimental,only:full_wire_electron_ldos_batch,full_wire_nambu_ldos_regions
use finite_chain_selected_green,only:selected_contact_traces,selected_cell_green
use controlled_majorana_wire,only:mode_projection_basis_t,set_mode_projection_basis,get_mode_projection_basis
implicit none
type(simulation_config)::cfg
type(mode_projection_basis_t)::seed,snapshot
complex(dp)::a(2,2),t(2,2)
complex(dp),allocatable::g(:,:)
real(dp),allocatable::rho(:)
real(dp)::res,oldres
real(dp),parameter::left_lu=.26338785025691996_dp,center_lu=.42179715249376393_dp, &
 right_lu=.26338785025692518_dp
integer::st,k,u,targets(4)
a=0;a(1,1)=.2_dp;a(2,2)=-.3_dp;a(1,2)=cmplx(.04_dp,.07_dp,dp);a(2,1)=conjg(a(1,2))
t=reshape([cmplx(.03_dp,.02_dp,dp),cmplx(.01_dp,-.04_dp,dp), &
 cmplx(-.02_dp,.01_dp,dp),cmplx(.05_dp,-.03_dp,dp)],[2,2]);targets=[3,1,2,2]
call selected_contact_traces(a,t,3,targets,.13_dp,.02_dp,[1],rho,res,st)
if(st/=0)error stop 'synthetic batch rejected'
do k=1,4
call selected_cell_green(a,t,3,targets(k),.13_dp,.02_dp,g,oldres,st)
if(st/=0.or.abs(rho(k)+aimag(g(1,1))/pi_dp)>1e-10_dp)error stop 'batch order/duplicate mismatch'
enddo
call read_config(cfg);call validate_semantic(cfg,'topologicalAnalysis')
seed%num_modes=999;call set_mode_projection_basis(seed)
call full_wire_electron_ldos_batch(cfg,.20_dp,100._dp,3,[2,3],0._dp,1e-4_dp,rho,res,st)
if(st/=0)error stop 'actual batch rejected'
! Independent full LU of the current blocks after the approved 2026-10-20
! canonical phase correction; the 2026-10-18 blocks use the previous phase.
! See docs/recovery/forensics/2026-10-31-full-wire-current-oracle/.
if(maxval(abs(rho-[center_lu,right_lu]))>1e-10_dp) then
 write(*,'(A,2(1X,ES25.16E3))') 'actual electron contact traces:',rho
 write(*,'(A,1X,ES25.16E3)') 'maximum local inverse residual:',res
 error stop 'actual batch differs from independent full-LU golden'
endif
snapshot=get_mode_projection_basis()
if(snapshot%num_modes/=999)error stop 'batch changed controlled cache'
open(newunit=u,file='finite-batch.dat',status='replace');write(u,*)rho,res;close(u)
call full_wire_electron_ldos_batch(cfg,.20_dp,100._dp,3,[4],0._dp,1e-4_dp,rho,res,st)
if(st==0.or.allocated(rho))error stop 'invalid target stale batch'
call full_wire_electron_ldos_batch(cfg,.20_dp,100._dp,3,[2],0._dp,0._dp,rho,res,st)
if(st==0.or.allocated(rho))error stop 'invalid eta stale batch'
! E=0 particle-hole symmetry makes the local full-Nambu trace twice the
! independently full-LU-checked electron trace. Overlapping explicit regions
! exercise averaging and duplicate contacts, without imposing a region policy.
! The left trace is independently checked in 2026-10-31-full-wire-left-oracle.
call full_wire_nambu_ldos_regions(cfg,.20_dp,100._dp,3,reshape([1,2,2,2,2,3],[2,3]), &
 0._dp,1e-4_dp,rho,res,st)
if(st/=0)error stop 'Nambu regions rejected'
if(maxval(abs(rho-[left_lu+center_lu,2*center_lu,center_lu+right_lu]))>1e-10_dp) &
 error stop 'Nambu region means differ from independent electron oracle and PHS'
snapshot=get_mode_projection_basis()
if(snapshot%num_modes/=999)error stop 'Nambu regions changed cache'
call full_wire_nambu_ldos_regions(cfg,.20_dp,100._dp,3,reshape([2,1,2,2,2,3],[2,3]), &
 0._dp,1e-4_dp,rho,res,st)
if(st==0.or.allocated(rho))error stop 'invalid region stale output'
print *, 'PASS full wire batch; no Majorana acceptance'
end program
