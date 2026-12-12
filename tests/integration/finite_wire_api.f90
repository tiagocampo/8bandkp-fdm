program finite_wire_api
use definitions,only:dp,simulation_config,validate_semantic
use input_parser,only:read_config
use full_wire_ldos_experimental,only:full_wire_electron_ldos
use full_wire_blocks_experimental,only:build_full_wire_blocks
use finite_chain_selected_green,only:selected_cell_green
use controlled_majorana_wire,only:mode_projection_basis_t,set_mode_projection_basis,get_mode_projection_basis, &
 controlled_wire_config_t,get_controlled_wire_config,build_mode_projection_basis
use linalg,only:zgetrf,zgetrs
implicit none
type(simulation_config)::cfg,cfg_basis
type(mode_projection_basis_t)::seed,snapshot,saved_cache,built_basis
type(controlled_wire_config_t)::cw_basis
complex(dp)::a(2,2),t(2,2),lu(6,6),rhs(6,2)
complex(dp),allocatable::g(:,:),za(:,:),zt(:,:)
integer::j,k,st,piv(6),u
real(dp)::res,ldos,field(3)
! Complex, noncommuting hopping pins left/right tail orientation against full LU.
a=0;a(1,1)=.2_dp;a(2,2)=-.3_dp;a(1,2)=cmplx(.04_dp,.07_dp,dp);a(2,1)=conjg(a(1,2))
t=reshape([cmplx(.03_dp,.02_dp,dp),cmplx(.01_dp,-.04_dp,dp), &
 cmplx(-.02_dp,.01_dp,dp),cmplx(.05_dp,-.03_dp,dp)],[2,2])
call selected_cell_green(a,t,3,2,.13_dp,.02_dp,g,res,st)
if(st/=0)error stop 'synthetic recursion rejected'
lu=0;rhs=0
do k=0,2
lu(2*k+1:2*k+2,2*k+1:2*k+2)=-a
if(k<2)then
lu(2*k+1:2*k+2,2*k+3:2*k+4)=-t
lu(2*k+3:2*k+4,2*k+1:2*k+2)=-conjg(transpose(t))
endif
enddo
do j=1,6
lu(j,j)=lu(j,j)+cmplx(.13_dp,.02_dp,dp)
enddo
rhs(3,1)=1;rhs(4,2)=1
call zgetrf(6,6,lu,6,piv,st)
if(st/=0)error stop 'synthetic reference factor failed'
call zgetrs('N',6,2,lu,6,piv,rhs,6,st)
if(st/=0.or.maxval(abs(g-rhs(3:4,:)))>1e-10_dp)error stop 'synthetic reference mismatch'
call selected_cell_green(a,t,3,4,.13_dp,.02_dp,g,res,st)
if(st==0.or.allocated(g))error stop 'invalid target atomicity'
call read_config(cfg);call validate_semantic(cfg,'topologicalAnalysis');field=cfg%bdg%B_vec
saved_cache=get_mode_projection_basis()
seed%num_modes=999;seed%e_cb1=12345._dp
allocate(seed%phi(1,1));seed%phi(1,1)=cmplx(2._dp,3._dp,dp)
call set_mode_projection_basis(seed)
call full_wire_electron_ldos(cfg,.20_dp,100._dp,2,1,0._dp,1e-4_dp,ldos,res,st)
snapshot=get_mode_projection_basis()
if(snapshot%num_modes/=999.or.snapshot%e_cb1/=12345._dp)error stop 'controlled cache changed'
if(.not.allocated(snapshot%phi))error stop 'controlled cache allocation changed'
if(any(shape(snapshot%phi)/=[1,1]))error stop 'controlled cache shape changed'
if(snapshot%phi(1,1)/=seed%phi(1,1))error stop 'controlled cache values changed'
! Omitting the new flag must preserve historical controlled publication.
cfg_basis=cfg;cfg_basis%bdg%B_vec=0._dp;cw_basis=get_controlled_wire_config()
call build_mode_projection_basis(cfg_basis,cw_basis,built_basis,st)
if(st/=0)error stop 'legacy default basis construction failed'
snapshot=get_mode_projection_basis()
if(snapshot%num_modes/=built_basis%num_modes.or.snapshot%e_cb1/=built_basis%e_cb1) &
 error stop 'legacy default cache publication changed'
if(.not.allocated(snapshot%phi))error stop 'legacy default cache not published'
if(any(shape(snapshot%phi)/=shape(built_basis%phi)))error stop 'legacy published shape changed'
if(any(snapshot%phi/=built_basis%phi))error stop 'legacy published values changed'
call set_mode_projection_basis(saved_cache)
if(st/=0.or.abs(ldos-.16655556902287141_dp)>1e-10_dp.or.res>1e-10_dp)error stop 'full physical fixture mismatch'
if(any(cfg%bdg%B_vec/=field))error stop 'caller field modified'
open(newunit=u,file='finite-api.dat',status='replace');write(u,*)ldos,res;close(u)
call full_wire_electron_ldos(cfg,.20_dp,100._dp,2,1,0._dp,0._dp,ldos,res,st)
if(st==0.or.ldos/=0.or.res/=huge(1._dp))error stop 'bad eta stale output'
call build_full_wire_blocks(cfg,0._dp,100._dp,za,zt,st)
if(st/=0.or..not.allocated(za).or..not.allocated(zt))error stop 'zero alpha failed'
call build_full_wire_blocks(cfg,0._dp,0._dp,za,zt,st)
if(st==0.or.allocated(za).or.allocated(zt))error stop 'bad pitch stale outputs'
print *, 'PASS experimental finite wire API; no Majorana certificate'
end program
