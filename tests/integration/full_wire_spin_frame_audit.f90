! Diagnostic of unchanged canonical frame/operators; no model repair or activation.
program full_wire_spin_frame_audit
use definitions,only:dp,simulation_config,validate_semantic
use input_parser,only:read_config
use controlled_majorana_wire,only:controlled_wire_config_t,get_controlled_wire_config,mode_projection_basis_t, &
 build_mode_projection_basis,compute_mode_rashba_hamiltonian,set_mode_projection_basis,get_mode_projection_basis
use magnetic_field,only:compute_zeeman_block_8band
use,intrinsic::ieee_arithmetic,only:ieee_is_finite
implicit none
type(simulation_config)::cfg,zero_cfg
type(controlled_wire_config_t)::cw
type(mode_projection_basis_t)::basis,seed,snapshot
complex(dp),allocatable::zphi(:,:),zp(:,:),rashba(:,:)
complex(dp)::z8(8,8),z(2,2),r(2,2),comm(2,2),cx,tr
real(dp)::alpha,nz,nr,cosine,comm_rel,herm
integer::ng,n,m,b,c,first,last,st,u,i,j
character(len=96)::arg
character(len=256)::message
if(command_argument_count()/=1)error stop 'expected explicit alpha_eVA'
call get_command_argument(1,arg,status=st)
if(st/=0.or.len_trim(arg)==0)error stop 'invalid alpha'
if(verify(trim(arg),'0123456789.eEdD+-')/=0)error stop 'invalid alpha token'
read(arg,*,iostat=st)alpha
if(st/=0)error stop 'invalid alpha value'
if(.not.ieee_is_finite(alpha).or.alpha<=0)error stop 'positive finite alpha required'
call read_config(cfg);call validate_semantic(cfg,'topologicalAnalysis')
zero_cfg=cfg;zero_cfg%bdg%B_vec=0
cw=get_controlled_wire_config();cw%num_modes=cfg%bands%num_cb/2;cw%alpha_rashba=alpha
seed%num_modes=999;call set_mode_projection_basis(seed)
call build_mode_projection_basis(zero_cfg,cw,basis,st,message,publish_cache=.false.)
if(st/=0)error stop 'canonical basis failed'
snapshot=get_mode_projection_basis()
if(snapshot%num_modes/=999)error stop 'audit changed cache'
n=size(basis%phi,1);m=size(basis%phi,2);ng=n/8
if(m<2.or.mod(n,8)/=0)error stop 'invalid frame dimensions'
allocate(zphi(n,m),rashba(m,m))
call compute_zeeman_block_8band(cfg%bdg%B_vec(1),cfg%bdg%B_vec(2),cfg%bdg%B_vec(3),cfg%bdg%g_factor,z8)
zphi=0
do b=1,8
first=(b-1)*ng+1;last=b*ng
do c=1,8
zphi(first:last,:)=zphi(first:last,:)+z8(b,c)*basis%phi((c-1)*ng+1:c*ng,:)
enddo
enddo
zp=matmul(conjg(transpose(basis%phi)),zphi)
call compute_mode_rashba_hamiltonian(basis,cw,cfg%bdg%kz,rashba)
z=zp(:2,:2);r=rashba(:2,:2)
tr=(z(1,1)+z(2,2))/2;z(1,1)=z(1,1)-tr;z(2,2)=z(2,2)-tr
tr=(r(1,1)+r(2,2))/2;r(1,1)=r(1,1)-tr;r(2,2)=r(2,2)-tr
nz=sqrt(sum(abs(z)**2));nr=sqrt(sum(abs(r)**2))
if(nz<=0.or.nr<=0)error stop 'undefined orientation for zero operator'
cosine=real(sum(conjg(z)*r),dp)/(nz*nr)
comm=matmul(z,r)-matmul(r,z);comm_rel=sqrt(sum(abs(comm)**2))/(nz*nr)
herm=max(maxval(abs(z-conjg(transpose(z)))),maxval(abs(r-conjg(transpose(r)))))
cx=dot_product(basis%phi(6*ng+1:7*ng,1),basis%phi(7*ng+1:8*ng,2))+ &
 dot_product(basis%phi(7*ng+1:8*ng,1),basis%phi(6*ng+1:7*ng,2))
if(.not.ieee_is_finite(cosine).or.herm>1e-10_dp)error stop 'invalid projected operators'
open(newunit=u,file='spin_frame_audit.dat',status='replace')
write(u,'(A)')'# Bx_T By_T Bz_T g_factor alpha_eVA kz_Ainv; reference Phi at B=0'
write(u,*)cfg%bdg%B_vec,cfg%bdg%g_factor,alpha,cfg%bdg%kz
write(u,'(A)')'# normalized_Pauli_inner_product normalized_commutator Hermiticity_eV CB_sigma_x_12_real imaginary'
write(u,*)cosine,comm_rel,herm,real(cx,dp),aimag(cx)
write(u,'(A)')'# row col projected_traceless_Zeeman_real imaginary Rashba_real imaginary; eV'
do j=1,2
do i=1,2
write(u,*)i,j,real(z(i,j),dp),aimag(z(i,j)),real(r(i,j),dp),aimag(r(i,j))
enddo
enddo
write(u,'(A)')'# unchanged operators; diagnostic only, no phase rotation, model repair or Majorana acceptance'
close(u)
end program
