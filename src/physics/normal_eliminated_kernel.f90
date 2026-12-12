module normal_eliminated_kernel
use definitions,only:dp
use linalg,only:zgetrf,zgetrs,zheev
use,intrinsic::ieee_arithmetic,only:ieee_is_finite
implicit none
private
public::eliminated_normal_kernel,solve_eliminated_normal_roots
integer,parameter,public::schur_invalid=1,schur_eigensolve=2,schur_pole=3,schur_kernel=4, &
 schur_branch=5,schur_unconverged=6
contains
subroutine eliminated_normal_kernel(energy,hpp,hqp,hqq,kernel,status)
! Exact algebraic Schur kernel Hpp+Hpq*(E-Hqq)^(-1)*Hqp, real E.
! Caller supplies one orthonormal partition and Hermitian full Hamiltonian.
! Poles/nonfinite results reject; successful LU is NOT a conditioning certificate.
real(dp),intent(in)::energy
complex(dp),intent(in)::hpp(:,:),hqp(:,:),hqq(:,:)
complex(dp),allocatable,intent(out)::kernel(:,:)
integer,intent(out)::status
complex(dp),allocatable::a(:,:),x(:,:)
integer,allocatable::piv(:)
integer::m,q,j
status=1;m=size(hpp,1);q=size(hqq,1)
if(m<1.or.size(hpp,2)/=m.or.size(hqq,2)/=q) return
if(any(shape(hqp)/=[q,m]))return
if(.not.ieee_is_finite(energy))return
if(.not.finite_matrix(hpp).or..not.finite_matrix(hqp).or..not.finite_matrix(hqq))return
kernel=hpp
if(q==0)then
status=0;return
endif
a=-hqq;x=hqp;allocate(piv(q))
do j=1,q
a(j,j)=a(j,j)+energy
enddo
if(.not.finite_matrix(a))return
call zgetrf(q,q,a,q,piv,status)
if(status/=0)return
call zgetrs('N',q,m,a,q,piv,x,q,status)
if(status/=0)return
kernel=hpp+matmul(conjg(transpose(hqp)),x)
if(.not.finite_matrix(kernel))status=1
end subroutine
logical function finite_matrix(a)
complex(dp),intent(in)::a(:,:)
finite_matrix=all(ieee_is_finite(real(a,dp))).and.all(ieee_is_finite(aimag(a)))
end function
subroutine solve_eliminated_normal_roots(hpp,hqp,hqq,roots,iterations,overlaps,gaps,status,max_iterations,states,dense_fallback_used,ritz_refinement_used)
! Experimental fixed-point solver for even-dimensional retained doublets.
! Energy rank + seed-pair overlap are checked at fixed k, not continuous-k tracking.
! No convergence guarantee; failed calls leave every output unallocated.
! Optional states try certified small-subspace Ritz refinement on Gram failure.
! If refinement rejects, a full dense eigensolve remains the fallback;
! this costs O((m+q)^3) time and O((m+q)^2) storage, without changing root energies.
complex(dp),intent(in)::hpp(:,:),hqp(:,:),hqq(:,:)
real(dp),allocatable,intent(out)::roots(:),overlaps(:),gaps(:)
integer,allocatable,intent(out)::iterations(:)
integer,intent(out)::status
integer,intent(in),optional::max_iterations
complex(dp),allocatable,intent(out),optional::states(:,:)
! Flags are true only on a successful call that used the respective numerical path.
logical,intent(out),optional::dense_fallback_used,ritz_refinement_used
logical::used_dense,used_ritz,refined
complex(dp),allocatable::seeds_vec(:,:),qvec(:,:),kernel(:,:),work(:),coupling(:,:),state_work(:,:),weights(:),gram(:,:)
real(dp),allocatable::seeds(:),qvalues(:),values(:),rw(:),answer(:),ov(:),gp(:)
integer,allocatable::counts(:)
real(dp)::energy,next,overlap,separation,state_energy,normalizer
complex(dp),allocatable::dense_states(:,:),dense_work(:)
real(dp),allocatable::dense_values(:),dense_rw(:)
integer,allocatable::selected(:)
logical,allocatable::available(:)
integer::m,q,j,it,info,limit,pair,iq,index
if(present(dense_fallback_used))dense_fallback_used=.false.
if(present(ritz_refinement_used))ritz_refinement_used=.false.
used_dense=.false.;used_ritz=.false.
status=schur_invalid;m=size(hpp,1);q=size(hqq,1);limit=50
if(present(max_iterations))limit=max_iterations
if(m<2.or.mod(m,2)/=0.or.limit<1)return
if(size(hpp,2)/=m.or.size(hqq,2)/=q.or.any(shape(hqp)/=[q,m]))return
if(.not.finite_matrix(hpp).or..not.finite_matrix(hqp).or..not.finite_matrix(hqq))return
if(maxval(abs(hpp-conjg(transpose(hpp))))>1e-10_dp)return
if(q>0)then
if(maxval(abs(hqq-conjg(transpose(hqq))))>1e-10_dp)return
endif
allocate(work(max(1,2*max(m,q)-1)),rw(max(1,3*max(m,q)-2)),seeds(m),qvalues(q),values(m))
seeds_vec=hpp;status=schur_eigensolve
call zheev('V','U',m,seeds_vec,m,seeds,work,size(work),rw,info)
if(info/=0)return
if(q>0)then
qvec=hqq
call zheev('V','U',q,qvec,q,qvalues,work,size(work),rw,info)
if(info/=0)return
coupling=matmul(conjg(transpose(qvec)),hqp)
endif
allocate(answer(m),counts(m),ov(m),gp(m))
do j=1,m
energy=seeds(j);pair=2*((j-1)/2)+1
 do it=1,limit
 separation=minval(abs(energy-qvalues));status=schur_pole
 if(separation<1e-8_dp)return
 ! Same exact Schur formula; reuse Q eigensystem for all iterations/roots.
 kernel=hpp
 do iq=1,q
 kernel=kernel+spread(conjg(coupling(iq,:)),2,m)*spread(coupling(iq,:),1,m)/(energy-qvalues(iq))
 enddo
 status=schur_kernel
 if(.not.finite_matrix(kernel))return
 if(maxval(abs(kernel-conjg(transpose(kernel))))>1e-10_dp)return
 status=schur_eigensolve
 call zheev('V','U',m,kernel,m,values,work,size(work),rw,info)
 if(info/=0)return
 overlap=sum(abs(matmul(conjg(transpose(seeds_vec(:,pair:pair+1))),kernel(:,j)))**2)
 status=schur_branch
 if(overlap<.9_dp)return
 next=values(j);separation=minval(abs(next-qvalues));status=schur_pole
 if(separation<1e-8_dp)return
 if(abs(next-energy)<1e-12_dp)exit
 energy=next
 enddo
 status=schur_unconverged
 if(it>limit)return
 answer(j)=next;counts(j)=it;ov(j)=overlap;gp(j)=separation
enddo
! Optional states use the same spectral Q cache; no new dense LU.
if(present(states))then
 allocate(state_work(m+q,m))
 do j=1,m
 pair=2*((j-1)/2)+1
 state_energy=answer(j)
 ! Common evaluation for a numerically degenerate pair fixes one eigengauge.
 ! Returned root energies are not averaged or modified.
 if(abs(answer(pair)-answer(pair+1))<=1e-12_dp) &
   state_energy=.5_dp*(answer(pair)+answer(pair+1))
 kernel=hpp
 do iq=1,q
 kernel=kernel+spread(conjg(coupling(iq,:)),2,m)*spread(coupling(iq,:),1,m)/(state_energy-qvalues(iq))
 enddo
 status=schur_kernel
 if(.not.finite_matrix(kernel))return
 call zheev('V','U',m,kernel,m,values,work,size(work),rw,info)
 if(info/=0)return
 state_work(1:m,j)=kernel(:,j)
 if(q>0)then
 weights=matmul(coupling,kernel(:,j))/(state_energy-qvalues)
 state_work(m+1:,j)=matmul(qvec,weights)
 endif
 if(.not.finite_matrix(state_work(:,j:j)))return
 normalizer=sqrt(sum(abs(state_work(:,j))**2))
 if(.not.ieee_is_finite(normalizer).or.normalizer<=0._dp)return
 state_work(:,j)=state_work(:,j)/normalizer
 enddo
 gram=matmul(conjg(transpose(state_work)),state_work)
 do j=1,m
gram(j,j)=gram(j,j)-1._dp
 enddo
 if(maxval(abs(gram))>1e-10_dp)then
 call certified_ritz(hpp,hqp,hqq,answer,state_work,refined)
 used_ritz=refined
 if(.not.refined)then
 used_dense=.true.
 ! Explicit dense fallback for ill-conditioned separate-kernel eigenvectors.
 ! Rejected Ritz candidates never alter the input states or physical partition.
 allocate(dense_states(m+q,m+q),dense_values(m+q),selected(m),available(m+q))
 allocate(dense_work(2*(m+q)-1),dense_rw(3*(m+q)-2))
 dense_states(1:m,1:m)=hpp
 dense_states(m+1:,1:m)=hqp
 dense_states(1:m,m+1:)=conjg(transpose(hqp))
 dense_states(m+1:,m+1:)=hqq
 call zheev('V','U',m+q,dense_states,m+q,dense_values,dense_work,size(dense_work),dense_rw,info)
 if(info/=0)return
 available=.true.
 do j=1,m
 index=minloc(abs(dense_values-answer(j)),dim=1,mask=available)
 if(abs(dense_values(index)-answer(j))>1e-10_dp)return
 selected(j)=index
 available(index)=.false.
 enddo
 state_work=dense_states(:,selected)
 gram=matmul(conjg(transpose(state_work)),state_work)
 do j=1,m
 gram(j,j)=gram(j,j)-1._dp
 enddo
 if(maxval(abs(gram))>1e-10_dp)return
 endif
 endif
endif
call move_alloc(answer,roots);call move_alloc(counts,iterations)
call move_alloc(ov,overlaps);call move_alloc(gp,gaps)
if(present(states))call move_alloc(state_work,states)
if(present(dense_fallback_used))dense_fallback_used=used_dense
if(present(ritz_refinement_used))ritz_refinement_used=used_ritz
status=0
end subroutine
subroutine certified_ritz(hpp,hqp,hqq,energies,vectors,accepted)
! Numerical state refinement only; roots and physical blocks remain unchanged.
! Commit only after distinct Ritz matching, full residual and Gram gates.
complex(dp),intent(in)::hpp(:,:),hqp(:,:),hqq(:,:)
real(dp),intent(in)::energies(:)
complex(dp),intent(inout)::vectors(:,:)
logical,intent(out)::accepted
complex(dp),allocatable::g(:,:),work(:),frame(:,:),action(:,:),small(:,:),candidate(:,:),r(:,:)
real(dp),allocatable::lambda(:),rw(:),evals(:)
integer,allocatable::chosen(:)
logical,allocatable::available(:)
integer::m,n,p,j,k,info
accepted=.false.;m=size(energies);n=size(vectors,1);p=size(hpp,1)
if(.not.finite_matrix(vectors))return
allocate(work(2*m-1),rw(3*m-2),lambda(m),evals(m),chosen(m),available(m))
g=matmul(conjg(transpose(vectors)),vectors)
call zheev('V','U',m,g,m,lambda,work,size(work),rw,info)
if(info/=0)return
if(.not.all(ieee_is_finite(lambda)).or.minval(lambda)<1e-12_dp)return
frame=matmul(vectors,g)
do j=1,m
frame(:,j)=frame(:,j)/sqrt(lambda(j))
enddo
allocate(action(n,m))
action(:p,:)=matmul(hpp,frame(:p,:))+matmul(conjg(transpose(hqp)),frame(p+1:,:))
action(p+1:,:)=matmul(hqp,frame(:p,:))+matmul(hqq,frame(p+1:,:))
small=matmul(conjg(transpose(frame)),action)
if(.not.finite_matrix(small))return
if(maxval(abs(small-conjg(transpose(small))))>1e-10_dp)return
call zheev('V','U',m,small,m,evals,work,size(work),rw,info)
if(info/=0.or..not.all(ieee_is_finite(evals)))return
available=.true.
do j=1,m
k=minloc(abs(evals-energies(j)),dim=1,mask=available)
if(k<1)return
if(abs(evals(k)-energies(j))>1e-10_dp)return
chosen(j)=k;available(k)=.false.
enddo
candidate=matmul(frame,small(:,chosen))
r=matmul(action,small(:,chosen))-candidate*spread(energies,1,n)
g=matmul(conjg(transpose(candidate)),candidate)
do j=1,m
g(j,j)=g(j,j)-1._dp
enddo
if(.not.finite_matrix(candidate).or..not.finite_matrix(r).or..not.finite_matrix(g))return
if(maxval(sqrt(sum(abs(r)**2,dim=1)))>1e-10_dp.or.maxval(abs(g))>1e-10_dp)return
vectors=candidate;accepted=.true.
end subroutine
end module
