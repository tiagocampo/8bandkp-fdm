program normal_schur_workflow
use definitions,only:dp,mu_B,simulation_config,wavevector
use input_parser,only:read_config
use simulation_setup_mod,only:simulation_setup,simulation_setup_init,setup_build_H, &
 setup_build_optical_velocity_matrices_at_k,simulation_setup_free
use sparse_matrices,only:csr_to_dense_work
use linalg,only:zheev
use controlled_majorana_wire,only:controlled_wire_config_t,get_controlled_wire_config
use normal_eliminated_kernel,only:solve_eliminated_normal_roots
use partition_state_adapter,only:expand_partition_states
use velocity_observables,only:project_velocity_on_states
implicit none
type(simulation_config)::cfg
type(simulation_setup)::setup
type(controlled_wire_config_t)::cw
type(wavevector)::kv
complex(dp),allocatable::hzero(:,:),h(:,:),evec(:,:),phi(:,:),uq(:,:),hpp(:,:),hqp(:,:),hqq(:,:), &
 partition_states(:,:),full(:,:),reference(:,:),p(:,:),pr(:,:),work(:),gram(:,:),residual(:,:)
real(dp),allocatable::evals(:),rw(:),roots(:),overlaps(:),gaps(:)
integer,allocatable::ret(:),excluded(:),iterations(:)
integer::n,m,q,j,k,axis,st,ik,u,v,bout
logical::used_dense
character(len=64)::field_arg
real(dp)::bx=0._dp,response_scale=0._dp
real(dp)::purity,error,strength,truth,gramerror,residualerror
call read_config(cfg);cw=get_controlled_wire_config()
! Optional diagnostic field in Tesla; existing approved normal builder, no BdG activation.
if(command_argument_count()>0)then
call get_command_argument(1,field_arg);read(field_arg,*,iostat=st)bx
if(st/=0)error stop 'invalid diagnostic Bx'
cfg%bdg%B_vec=[bx,0._dp,0._dp]
endif
if(bx/=0._dp)response_scale=1._dp/(mu_B*abs(bx))
call simulation_setup_init(cfg,setup)
n=8*cfg%grid%npoints();m=cfg%bands%num_cb;q=n-m
if(m/=4.or.2*cw%num_modes/=m.or.q<1)error stop 'diagnostic requires exactly two configured CB doublets'
allocate(h(n,n),evals(n),work(2*n-1),rw(3*n-2),ret(m),excluded(q))
kv%kx=0._dp;kv%ky=0._dp;kv%kz=0._dp
if(bx/=0._dp)then
cfg%bdg%B_vec=0._dp
call setup_build_H(setup,cfg,kv)
allocate(hzero(n,n));call csr_to_dense_work(setup%HT_csr_ptr,hzero,n)
cfg%bdg%B_vec=[bx,0._dp,0._dp]
endif
call setup_build_H(setup,cfg,kv)
call csr_to_dense_work(setup%HT_csr_ptr,h,n)
if(bx/=0._dp)then
print *, 'Bx_T, g_factor, max_abs_HB_minus_H0_eV:',bx,cfg%bdg%g_factor,maxval(abs(h-hzero))
if(maxval(abs(h-hzero))<1e-8_dp)error stop 'diagnostic field absent from Hamiltonian'
endif
call full_solve_and_select()
phi=evec(:,ret);k=0
do j=1,n
if(any(ret==j))cycle
k=k+1;excluded(k)=j
enddo
if(k/=q)error stop 'partition size mismatch'
uq=evec(:,excluded)
open(newunit=u,file='roots.dat',status='replace')
write(u,'(A)')'# k_A-1 max_root_error_eV Gram_error max_full_residual_eV dense_fallback_used'
open(newunit=v,file='transitions.dat',status='replace')
write(v,'(A)')'# k_A-1 axis raw_strength_eV2_A2 full_reference_eV2_A2 abs_error_eV2_A2'
open(newunit=bout,file='magnetic.dat',status='replace')
write(bout,'(A)')'# k_A-1 Bx_T pair Schur_splitting_eV full_splitting_eV splitting_magnitude_dimensionless'
do ik=-1,1,2
kv%kz=.015_dp*ik
call setup_build_H(setup,cfg,kv);call csr_to_dense_work(setup%HT_csr_ptr,h,n)
hpp=matmul(conjg(transpose(phi)),matmul(h,phi))
hqp=matmul(conjg(transpose(uq)),matmul(h,phi))
hqq=matmul(conjg(transpose(uq)),matmul(h,uq))
call solve_eliminated_normal_roots(hpp,hqp,hqq,roots,iterations,overlaps,gaps,st,states=partition_states,dense_fallback_used=used_dense)
if(st/=0)then
print *, 'Schur states status=',st
! Diagnose root-only success separately; never accept failed reconstructed states.
call solve_eliminated_normal_roots(hpp,hqp,hqq,roots,iterations,overlaps,gaps,st)
print *, 'Schur root-only status=',st
if(st==0)then
call full_solve_and_select()
print *, 'root-only full-reference error_eV=',maxval(abs(roots-evals(ret)))
endif
error stop 'normal root/state solve failed'
endif
call expand_partition_states(phi,uq,partition_states,full,st)
if(st/=0)error stop 'state expansion failed'
call full_solve_and_select();reference=evec(:,ret)
error=maxval(abs(roots-evals(ret)))
do j=1,m,2
write(bout,'(2(ES26.16E3,1X),I0,1X,3(ES26.16E3,1X))') &
 kv%kz,bx,(j+1)/2,roots(j+1)-roots(j),evals(ret(j+1))-evals(ret(j)),(evals(ret(j+1))-evals(ret(j)))*response_scale
enddo
gram=matmul(conjg(transpose(full)),full)
do j=1,m
gram(j,j)=gram(j,j)-1._dp
enddo
gramerror=maxval(abs(gram));residual=matmul(h,full)-full*spread(roots,1,n)
residualerror=maxval(sqrt(sum(abs(residual)**2,dim=1)))
if(error>1e-10_dp.or.gramerror>1e-10_dp.or.residualerror>1e-10_dp)error stop 'normal-state validation failed'
write(u,'(4(ES26.16E3,1X),I0)')kv%kz,error,gramerror,residualerror,merge(1,0,used_dense)
call setup_build_optical_velocity_matrices_at_k(setup,cfg,kv)
do axis=1,3
call project_velocity_on_states(setup%velocity(axis),full,p,st)
if(st/=0)error stop 'reduced-state observable failed'
call project_velocity_on_states(setup%velocity(axis),reference,pr,st)
if(st/=0)error stop 'full-reference observable failed'
! Compare common first/second energy-ordered doublets; raw units only.
strength=sum(abs(p(1:2,3:4))**2);truth=sum(abs(pr(1:2,3:4))**2)
! Roundoff floor in eV^2 A^2 plus relative projection agreement, including weak transitions.
if(abs(strength-truth)>1e-12_dp+1e-8_dp*abs(truth))error stop 'transition disagreement'
write(v,'(ES26.16E3,1X,I0,1X,3(ES26.16E3,1X))')kv%kz,axis,strength,truth,abs(strength-truth)
enddo
enddo
close(u);close(v);close(bout);call simulation_setup_free(setup)
print *, 'PASS experimental normal wire roots/states/raw transitions from TOML only'
contains
subroutine full_solve_and_select()
integer::info,count,jj
evec=h
call zheev('V','U',n,evec,n,evals,work,size(work),rw,info)
if(info/=0)error stop 'full reference eigensolve'
count=0
do jj=1,n
purity=sum(abs(evec(6*cfg%grid%npoints()+1:,jj))**2)
if(purity<cw%tolerance_purity)cycle
count=count+1;ret(count)=jj
if(count==m)exit
enddo
if(count/=m)error stop 'insufficient purity-qualified CB states'
end subroutine
end program
