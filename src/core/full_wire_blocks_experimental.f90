module full_wire_blocks_experimental
use definitions,only:dp,simulation_config,wavevector
use simulation_setup_mod,only:simulation_setup,simulation_setup_init,setup_build_H,simulation_setup_free
use controlled_majorana_wire,only:controlled_wire_config_t,get_controlled_wire_config, &
 mode_projection_basis_t,build_mode_projection_basis,free_mode_projection_basis,compute_mode_rashba_hamiltonian
use sparse_matrices,only:csr_matrix,csr_to_dense_work,csr_free
use bdg_hamiltonian,only:build_bdg_hamiltonian_1d,build_bdg_hole_block
use,intrinsic::ieee_arithmetic,only:ieee_is_finite
use linalg,only:zheev
implicit none
private
public::build_full_wire_blocks
contains
subroutine build_full_wire_blocks(cfg,alpha,pitch,onsite,hopping,status,reference_cb)
type(simulation_config),intent(in)::cfg
real(dp),intent(in)::alpha,pitch
complex(dp),allocatable,intent(out)::onsite(:,:),hopping(:,:)
integer,intent(out)::status
! Optional metadata: retained CB eigenvalues at Gamma and ZERO reference field.
real(dp),allocatable,optional,intent(out)::reference_cb(:)
type(simulation_config)::cfg_run
type(simulation_setup)::setup
type(controlled_wire_config_t)::cw
type(mode_projection_basis_t)::canonical_basis
type(wavevector)::kv
type(csr_matrix)::csr
complex(dp),allocatable::h(:,:),vectors(:,:),phi(:,:),uq(:,:),hp(:,:),hm(:,:),work(:), &
 hr(:,:),rp(:,:),rm(:,:),hole(:,:),h0(:,:),half(:,:),c1(:,:),c2(:,:),candidate_a(:,:),candidate_t(:,:),bloch(:),expected(:)
real(dp),allocatable::values(:),rw(:),candidate_ref(:)
integer,allocatable::ret(:),excluded(:),swap(:)
integer::n,m,q,j,k,info,st
character(len=256)::message
complex(dp)::old_plus,old_minus
real(dp)::mu,delta,kz,err,ph0,ph1,theta,residual_error,column_error
status=1
if(trim(cfg%confinement)/='wire'.or..not.cfg%bdg%enabled)return
if(.not.ieee_is_finite(alpha).or.alpha<0._dp)return
if(.not.ieee_is_finite(pitch).or.pitch<=0._dp)return
if(.not.ieee_is_finite(cfg%bdg%kz).or.abs(cfg%bdg%kz)<=0._dp)return
cfg_run=cfg;cw=get_controlled_wire_config()
cfg_run%bdg%B_vec=0._dp
call simulation_setup_init(cfg_run,setup,skip_sc=.true.)
n=8*cfg%grid%npoints();m=cfg%bands%num_cb;q=n-m
if(m/=4.or.q<1)goto 900
allocate(h(n,n),values(n),work(2*n-1),rw(3*n-2),ret(m),excluded(q),swap(2*n))
kv%kx=0;kv%ky=0;kv%kz=0
call setup_build_H(setup,cfg_run,kv);call csr_to_dense_work(setup%HT_csr_ptr,h,n)
vectors=h
call zheev('V','U',n,vectors,n,values,work,size(work),rw,info)
if(info/=0)goto 900
k=0
do j=1,n
if(sum(abs(vectors(6*cfg%grid%npoints()+1:,j))**2)<cw%tolerance_purity)cycle
k=k+1;ret(k)=j
if(k==m)exit
enddo
if(k/=m)goto 900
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
call build_mode_projection_basis(cfg_run,cw,canonical_basis,st,message,publish_cache=.false.)
if(st/=0)then
print *,trim(message)
goto 900
endif
! Both frames have m orthonormal columns: zero Q overlap certifies equal retained spans.
if(maxval(abs(matmul(conjg(transpose(uq)),canonical_basis%phi)))>1e-10_dp) &
 goto 900
allocate(hr(m,m),hole(n,n))
call compute_mode_rashba_hamiltonian(canonical_basis,cw,kz,hr)
rp=matmul(canonical_basis%phi,matmul(hr,conjg(transpose(canonical_basis%phi))))
call compute_mode_rashba_hamiltonian(canonical_basis,cw,-kz,hr)
rm=matmul(canonical_basis%phi,matmul(hr,conjg(transpose(canonical_basis%phi))))

endif
deallocate(h,vectors,phi,uq)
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

if(alpha>0._dp)deallocate(rp,rm)
allocate(h0(2*n,2*n))
call build_at(0._dp,h0)
! Preserve each scalar expression while reusing the two sampled buffers.
do j=1,2*n
 do k=1,2*n
  old_plus=hp(k,j);old_minus=hm(k,j)
  hp(k,j)=(old_plus-old_minus)/(2._dp*kz)
  hm(k,j)=(old_plus+old_minus-2._dp*h0(k,j))/(2._dp*kz**2)
 enddo
enddo
call move_alloc(hp,c1);call move_alloc(hm,c2)
allocate(half(2*n,2*n))
call build_at(kz/2._dp,half)
if(alpha>0._dp)deallocate(hole)
allocate(bloch(2*n),expected(2*n))
err=0._dp
do j=1,2*n
 expected=h0(:,j)+c1(:,j)*kz/2._dp+c2(:,j)*(kz/2._dp)**2
 if(.not.all(ieee_is_finite(real(expected,dp))).or..not.all(ieee_is_finite(aimag(expected))))goto 900
 if(.not.all(ieee_is_finite(real(half(:,j),dp))).or..not.all(ieee_is_finite(aimag(half(:,j)))))goto 900
 column_error=maxval(abs(half(:,j)-expected))
 if(.not.ieee_is_finite(column_error))goto 900
 err=max(err,column_error)
enddo
if(err>1e-10_dp)goto 900
! Preview only: these full matrices are no longer needed after the fit check.
deallocate(half)
! Proposed longitudinal FD2: plane wave exp(+ikja), nodal Dirichlet at j=0,Nz+1.
! Transverse builder and its boundary closure remain unchanged.
swap(:n)=[(n+j,j=1,n)];swap(n+1:)=[(j,j=1,n)]
ph0=0._dp;ph1=0._dp;residual_error=0._dp
do j=1,2*n
 expected=lattice_a(h0(:,j),c2(:,j))+conjg(lattice_a(h0(swap,swap(j)),c2(swap,swap(j))))
 bloch=lattice_t(c1(:,j),c2(:,j))+conjg(lattice_t(c1(swap,swap(j)),c2(swap,swap(j))))
 if(.not.all(ieee_is_finite(real(expected,dp))).or..not.all(ieee_is_finite(aimag(expected))))goto 900
 if(.not.all(ieee_is_finite(real(bloch,dp))).or..not.all(ieee_is_finite(aimag(bloch))))goto 900
 ph0=max(ph0,maxval(abs(expected)));ph1=max(ph1,maxval(abs(bloch)))
 expected=lattice_a(h0(:,j),c2(:,j))-conjg(lattice_a(h0(j,:),c2(j,:)))
 if(.not.all(ieee_is_finite(real(expected,dp))).or..not.all(ieee_is_finite(aimag(expected))))goto 900
 residual_error=max(residual_error,maxval(abs(expected)))
enddo
if(.not.ieee_is_finite(ph0).or..not.ieee_is_finite(ph1).or..not.ieee_is_finite(residual_error))goto 900
if(max(ph0,ph1)>1e-10_dp)goto 900
if(residual_error>1e-10_dp)goto 900
theta=.37_dp
residual_error=0._dp
do j=1,2*n
 bloch=lattice_a(h0(:,j),c2(:,j))+lattice_t(c1(:,j),c2(:,j))*exp(cmplx(0._dp,theta,dp))+conjg(lattice_t(c1(j,:),c2(j,:)))*exp(cmplx(0._dp,-theta,dp))
 expected=h0(:,j)+c1(:,j)*sin(theta)/pitch+c2(:,j)*2._dp*(1._dp-cos(theta))/pitch**2
 if(.not.all(ieee_is_finite(real(bloch,dp))).or..not.all(ieee_is_finite(aimag(bloch))))goto 900
 if(.not.all(ieee_is_finite(real(expected,dp))).or..not.all(ieee_is_finite(aimag(expected))))goto 900
 err=maxval(abs(bloch-expected))
 if(.not.ieee_is_finite(err))goto 900
 residual_error=max(residual_error,err)
enddo
if(residual_error>1e-10_dp)goto 900
do j=1,2*n
 do k=1,2*n
  h0(k,j)=lattice_a(h0(k,j),c2(k,j))
  c1(k,j)=lattice_t(c1(k,j),c2(k,j))
 enddo
enddo
call move_alloc(h0,candidate_a);call move_alloc(c1,candidate_t)
deallocate(c2)
if(present(reference_cb))then
allocate(candidate_ref(m),stat=st)
if(st/=0)goto 900
candidate_ref=values(ret)
call move_alloc(candidate_ref,reference_cb)
endif
call move_alloc(candidate_a,onsite);call move_alloc(candidate_t,hopping)
status=0
900 continue
call free_mode_projection_basis(canonical_basis)
call simulation_setup_free(setup)
contains
pure elemental complex(dp) function lattice_a(zero,quadratic)
complex(dp),intent(in)::zero,quadratic
lattice_a=zero+2._dp*quadratic/pitch**2
end function
pure elemental complex(dp) function lattice_t(linear,quadratic)
complex(dp),intent(in)::linear,quadratic
lattice_t=-quadratic/pitch**2-cmplx(0._dp,1._dp,dp)*linear/(2._dp*pitch)
end function
subroutine build_at(kval,out)
real(dp),intent(in)::kval
complex(dp),intent(out)::out(:,:)
complex(dp),allocatable::rh(:,:),rr(:,:)
call build_bdg_hamiltonian_1d(csr,cfg_run,setup%profile_2d,setup%kpterms_2d,kval,mu,delta, &
 setup%wire_ws_ptr,B_vec=cfg%bdg%B_vec,g_factor=cfg%bdg%g_factor)
call csr_to_dense_work(csr,out,2*n);call csr_free(csr)
if(alpha>0._dp)then
allocate(rh(m,m));call compute_mode_rashba_hamiltonian(canonical_basis,cw,kval,rh)
rr=matmul(canonical_basis%phi,matmul(rh,conjg(transpose(canonical_basis%phi))))
out(:n,:n)=out(:n,:n)+rr
deallocate(rr)
call compute_mode_rashba_hamiltonian(canonical_basis,cw,-kval,rh)
rr=matmul(canonical_basis%phi,matmul(rh,conjg(transpose(canonical_basis%phi))))
call build_bdg_hole_block(rr,hole);out(n+1:,n+1:)=out(n+1:,n+1:)+hole
endif
end subroutine
end subroutine
end module
