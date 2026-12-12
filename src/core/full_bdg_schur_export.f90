module full_bdg_schur_export
use definitions,only:dp,simulation_config,wavevector
use simulation_setup_mod,only:simulation_setup,simulation_setup_init,setup_build_H,simulation_setup_free
use controlled_majorana_wire,only:controlled_wire_config_t,get_controlled_wire_config, &
 mode_projection_basis_t,build_mode_projection_basis,free_mode_projection_basis,compute_mode_rashba_hamiltonian
use sparse_matrices,only:csr_matrix,csr_to_dense_work,csr_free
use bdg_hamiltonian,only:build_bdg_hamiltonian_1d,build_bdg_hole_block
use,intrinsic::ieee_arithmetic,only:ieee_is_finite
use bdg_partition_adapter,only:partition_full_bdg
use linalg,only:zheev
use normal_eliminated_kernel,only:solve_eliminated_normal_roots
implicit none
private
public::export_full_bdg_schur
contains
subroutine export_full_bdg_schur(cfg,output_prefix,alpha_rashba)
type(simulation_config),intent(in)::cfg
character(len=*),intent(in)::output_prefix
real(dp),optional,intent(in)::alpha_rashba
type(mode_projection_basis_t)::canonical_basis
complex(dp),allocatable::hr(:,:),rp(:,:),rm(:,:),hole(:,:)
character(len=256)::message
real(dp)::alpha
type(simulation_config)::cfg_run
type(simulation_setup)::setup
type(controlled_wire_config_t)::cw
type(wavevector)::kv
type(csr_matrix)::csr
complex(dp),allocatable::h(:,:),vectors(:,:),phi(:,:),uq(:,:),hp(:,:),hm(:,:),work(:), &
 hpp(:,:),hqp(:,:),hqq(:,:),w(:,:)
complex(dp),allocatable::partition_states(:,:),full_states(:,:),gram(:,:),residual(:,:)
real(dp),allocatable::roots(:),overlaps(:),gaps(:)
integer,allocatable::iterations(:),matched(:)
logical,allocatable::available(:)
logical::used_dense
real(dp)::gram_error,residual_error
real(dp),allocatable::values(:),rw(:)
integer,allocatable::ret(:),excluded(:),swap(:)
integer::n,m,q,j,k,info,st,u
complex(dp),allocatable::positive_states(:,:)
complex(dp)::ovblock(2,2),pair_gram(2,2)
real(dp),allocatable::positive_roots(:)
real(dp)::partner_error,subspace_error,positive_residual,positive_gram
logical::positive_fallback,used_ritz,positive_ritz
real(dp)::mu,delta,phs,kz
if(trim(cfg%confinement)/="wire".or..not.cfg%bdg%enabled)error stop "full BdG Schur export requires BdG wire"
open(newunit=u,file=trim(output_prefix)//'scope.txt',status='replace')
write(u,'(A)')'INCOMPLETE experimental export; stale state files must not be used.'
close(u)
alpha=0._dp
if(present(alpha_rashba))alpha=alpha_rashba
if(.not.ieee_is_finite(alpha).or.alpha<0._dp)error stop 'Rashba alpha must be finite and nonnegative (eV Angstrom)'
cfg_run=cfg;cw=get_controlled_wire_config()
cfg_run%bdg%B_vec=0._dp
call simulation_setup_init(cfg_run,setup,skip_sc=.true.)
n=8*cfg%grid%npoints();m=cfg%bands%num_cb;q=n-m
if(m/=4.or.q<1)error stop 'requires four retained CB states'
allocate(h(n,n),values(n),work(2*n-1),rw(3*n-2),ret(m),excluded(q),swap(2*n))
kv%kx=0;kv%ky=0;kv%kz=0
call setup_build_H(setup,cfg_run,kv);call csr_to_dense_work(setup%HT_csr_ptr,h,n)
vectors=h
call zheev('V','U',n,vectors,n,values,work,size(work),rw,info)
if(info/=0)error stop 'Gamma basis solve failed'
k=0
do j=1,n
if(sum(abs(vectors(6*cfg%grid%npoints()+1:,j))**2)<cw%tolerance_purity)cycle
k=k+1;ret(k)=j
if(k==m)exit
enddo
if(k/=m)error stop 'insufficient CB states'
mu=cfg%bdg%mu
delta=cfg%bdg%delta_0
kz=abs(cfg%bdg%kz)
phi=vectors(:,ret);k=0
do j=1,n
if(any(ret==j))cycle
k=k+1;excluded(k)=j
enddo
uq=vectors(:,excluded)
! Physical Rashba frame is canonical; numerical P/Q frame above remains unchanged.
if(alpha>0._dp)then
cw%alpha_rashba=alpha
cw%num_modes=m/2
call build_mode_projection_basis(cfg_run,cw,canonical_basis,st,message)
if(st/=0)then
print *,trim(message)
error stop 'Rashba canonical Gamma frame rejected'
endif
! Both frames have m orthonormal columns: zero Q overlap certifies equal retained spans.
if(maxval(abs(matmul(conjg(transpose(uq)),canonical_basis%phi)))>1e-10_dp) &
 error stop 'Rashba canonical frame leaks into discarded Q subspace'
allocate(hr(m,m),hole(n,n))
call compute_mode_rashba_hamiltonian(canonical_basis,cw,kz,hr)
rp=matmul(canonical_basis%phi,matmul(hr,conjg(transpose(canonical_basis%phi))))
call compute_mode_rashba_hamiltonian(canonical_basis,cw,-kz,hr)
rm=matmul(canonical_basis%phi,matmul(hr,conjg(transpose(canonical_basis%phi))))
call free_mode_projection_basis(canonical_basis)
endif
cfg_run%bdg%B_vec=cfg%bdg%B_vec
call build_bdg_hamiltonian_1d(csr,cfg_run,setup%profile_2d,setup%kpterms_2d,kz,mu,delta, &
 setup%wire_ws_ptr,B_vec=cfg%bdg%B_vec,g_factor=cfg%bdg%g_factor)
allocate(hp(2*n,2*n),hm(2*n,2*n))
call csr_to_dense_work(csr,hp,2*n);call csr_free(csr)
call build_bdg_hamiltonian_1d(csr,cfg_run,setup%profile_2d,setup%kpterms_2d,-kz,mu,delta, &
 setup%wire_ws_ptr,B_vec=cfg%bdg%B_vec,g_factor=cfg%bdg%g_factor)
call csr_to_dense_work(csr,hm,2*n);call csr_free(csr)
! Proposed rank-P synthetic extension, zero on Q; all pairing blocks unchanged.
if(alpha>0._dp)then
hp(:n,:n)=hp(:n,:n)+rp;hm(:n,:n)=hm(:n,:n)+rm
call build_bdg_hole_block(rm,hole);hp(n+1:,n+1:)=hp(n+1:,n+1:)+hole
call build_bdg_hole_block(rp,hole);hm(n+1:,n+1:)=hm(n+1:,n+1:)+hole
endif
swap(:n)=[(n+j,j=1,n)];swap(n+1:)=[(j,j=1,n)]
phs=maxval(abs(hp+conjg(hm(swap,swap))))
if(phs>1e-10_dp)error stop 'actual full BdG PHS rejected'
call partition_full_bdg(hp,phi,uq,hpp,hqp,hqq,st)
if(st/=0)error stop 'actual BdG partition rejected'
allocate(w(2*n,2*n));w=0
w(:n,:m)=phi;w(n+1:,m+1:2*m)=conjg(phi)
w(:n,2*m+1:2*m+q)=uq;w(n+1:,2*m+q+1:)=conjg(uq)
call solve_eliminated_normal_roots(hpp,hqp,hqq,roots,iterations,overlaps,gaps,st, &
 states=partition_states,dense_fallback_used=used_dense,ritz_refinement_used=used_ritz)
open(newunit=u,file=trim(output_prefix)//'root-status.dat',status='replace')
write(u,*)st,used_dense
close(u)
if(st/=0)error stop 'Nambu root/state API rejected actual case'
full_states=matmul(w,partition_states)
residual=matmul(hp,full_states)-full_states*spread(roots,1,2*n)
residual_error=maxval(sqrt(sum(abs(residual)**2,dim=1)))
gram=matmul(conjg(transpose(full_states)),full_states)
do j=1,2*m
gram(j,j)=gram(j,j)-1._dp
enddo
gram_error=maxval(abs(gram))
if(residual_error>1e-10_dp.or.gram_error>1e-10_dp)error stop 'positive states invalid'
positive_states=full_states;positive_roots=roots
positive_residual=residual_error;positive_gram=gram_error;positive_fallback=used_dense;positive_ritz=used_ritz
call partition_full_bdg(hm,phi,uq,hpp,hqp,hqq,st)
if(st/=0)error stop 'negative partition rejected'
call solve_eliminated_normal_roots(hpp,hqp,hqq,roots,iterations,overlaps,gaps,st, &
 states=partition_states,dense_fallback_used=used_dense,ritz_refinement_used=used_ritz)
if(st/=0)error stop 'negative Nambu roots/states rejected'
full_states=matmul(w,partition_states)
residual=matmul(hm,full_states)-full_states*spread(roots,1,2*n)
residual_error=maxval(sqrt(sum(abs(residual)**2,dim=1)))
gram=matmul(conjg(transpose(full_states)),full_states)
do j=1,2*m
gram(j,j)=gram(j,j)-1._dp
enddo
gram_error=maxval(abs(gram))
allocate(matched(2*m),available(2*m));available=.true.;partner_error=0
 do j=1,2*m
 k=minloc(abs(roots+positive_roots(j)),dim=1,mask=available)
 if(k<1)error stop 'no distinct PH partner'
 matched(j)=k;available(k)=.false.
 partner_error=max(partner_error,abs(roots(k)+positive_roots(j)))
 enddo
! Compare doublet subspaces, never the arbitrary phase of an individual state.
subspace_error=0
 do j=1,2*m,2
 ovblock=matmul(conjg(transpose(full_states(:,matched(j:j+1)))),conjg(positive_states(swap,j:j+1)))
 pair_gram=matmul(conjg(transpose(ovblock)),ovblock)
 pair_gram(1,1)=pair_gram(1,1)-1._dp;pair_gram(2,2)=pair_gram(2,2)-1._dp
 subspace_error=max(subspace_error,maxval(abs(pair_gram)))
 enddo
if(residual_error>1e-10_dp.or.gram_error>1e-10_dp.or.partner_error>1e-10_dp.or.subspace_error>1e-10_dp) &
 error stop 'PH partner covariance rejected'
open(newunit=u,file=trim(output_prefix)//'phs-state-results.dat',status='replace')
write(u,*)positive_residual,positive_gram,residual_error,gram_error,partner_error,subspace_error, &
 positive_fallback,used_dense,positive_ritz,used_ritz
close(u)
! Compact native stream: int32 nrows,nstates; real64 roots; complex128 columns.
open(newunit=u,file=trim(output_prefix)//'positive-states.bin',access='stream',form='unformatted',status='replace')
write(u)2*n,2*m;write(u)positive_roots;write(u)positive_states;close(u)
open(newunit=u,file=trim(output_prefix)//'negative-states.bin',access='stream',form='unformatted',status='replace')
write(u)2*n,2*m;write(u)roots;write(u)full_states;close(u)
open(newunit=u,file=trim(output_prefix)//'parameters.dat',status='replace')
write(u,'(A)')'# mu_eV delta_eV abs_k_Ainv Bx_T By_T Bz_T g_factor'
write(u,*)mu,delta,kz,cfg%bdg%B_vec,cfg%bdg%g_factor
close(u)
open(newunit=u,file=trim(output_prefix)//'scope.txt',status='replace')
write(u,'(A)')'COMPLETE EXPERIMENTAL full eight-band wire BdG; Q spectral solver DENSE.'
if(alpha>0._dp)then
write(u,'(A,ES24.16)')'Rank-P synthetic Rashba, zero on Q; alpha_eVA=',alpha
write(u,'(A)')'Canonical Gamma spin frame; conventional full-builder g_factor, distinct from legacy g_star.'
write(u,'(A)')'No controlled chemical-potential offset.'
else
write(u,'(A)')'No controlled synthetic Rashba, no controlled chemical-potential offset.'
endif
write(u,'(A)')'No self-consistency, continuum certificate, Majorana or Tier2 acceptance.'
write(u,'(A)')'Only retained roots/states are exported; not a complete spectrum or LDOS.'
write(u,'(A)')'Native stream: int32 rows,columns; real64 roots(eV); complex128 column-major Nambu states.'
close(u)
call simulation_setup_free(setup)
print *, 'PASS actual Nambu partner states',partner_error,subspace_error,positive_fallback,used_dense
end subroutine
end module
