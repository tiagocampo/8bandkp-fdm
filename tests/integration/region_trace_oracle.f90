program region_trace_oracle
use definitions,only:dp,pi_dp
use finite_chain_selected_green,only:selected_region_means
use linalg,only:zgetrf,zgetrs
implicit none
complex(dp)::a(2,2),t(2,2),lu(6,6),g(6,6),a65(65,65),t65(65,65)
integer,parameter::active(2)=[1,65]
real(dp),allocatable::means(:)
real(dp)::res,site(3),expected(3),collision_expected(40)
integer::j,k,st,piv(6),bounds(2,3),batch,collision_bounds(2,40)
a=0;a(1,1)=.2_dp;a(2,2)=-.3_dp
 a(1,2)=cmplx(.04_dp,.07_dp,dp);a(2,1)=conjg(a(1,2))
t=reshape([cmplx(.03_dp,.02_dp,dp),cmplx(.01_dp,-.04_dp,dp), &
 cmplx(-.02_dp,.01_dp,dp),cmplx(.05_dp,-.03_dp,dp)],[2,2])
lu=0;g=0
do k=0,2
lu(2*k+1:2*k+2,2*k+1:2*k+2)=-a
if(k<2)then
lu(2*k+1:2*k+2,2*k+3:2*k+4)=-t
lu(2*k+3:2*k+4,2*k+1:2*k+2)=-conjg(transpose(t))
endif
enddo
do j=1,6
lu(j,j)=lu(j,j)+cmplx(.13_dp,.02_dp,dp);g(j,j)=1
enddo
call zgetrf(6,6,lu,6,piv,st)
if(st/=0)error stop 'oracle factorization'
call zgetrs('N',6,6,lu,6,piv,g,6,st)
if(st/=0)error stop 'oracle solve'
do k=1,3
site(k)=-(aimag(g(2*k-1,2*k-1))+aimag(g(2*k,2*k)))/pi_dp
enddo
bounds=reshape([1,2,2,2,2,3],[2,3])
expected=[sum(site(1:2))/2,site(2),sum(site(2:3))/2]
call selected_region_means(a,t,3,bounds,.13_dp,.02_dp,[1,2],means,res,st)
if(st/=0)error stop 'nonzero-energy region rejected'
if(maxval(abs(means-expected))>1e-12_dp.or.res>1e-10_dp)error stop 'dense oracle mismatch'
do batch=1,2
  call selected_region_means(a,t,3,bounds,.13_dp,.02_dp,[1,2],means,res,st,max_batch=batch)
  if(st/=0.or..not.allocated(means))error stop 'batched regions rejected'
  if(maxval(abs(means-expected))>1e-12_dp.or.res>1e-10_dp)error stop 'batched dense oracle mismatch'
enddo
bounds=reshape([1,1,2,2,3,3],[2,3])
call selected_region_means(a,t,3,bounds,.13_dp,.02_dp,[1,2],means,res,st,max_batch=2)
if(st/=0.or..not.allocated(means))error stop 'disjoint regions rejected'
if(maxval(abs(means-site))>1e-12_dp)error stop 'disjoint dense oracle mismatch'
! Embed the same two-orbital chain across the first and last columns.
! Zero spectator coupling leaves the independent dense oracle unchanged.
a65=0;t65=0
a65(active,active)=a;t65(active,active)=t
call selected_region_means(a65,t65,3,bounds,.13_dp,.02_dp,active,means,res,st,max_batch=2)
if(st/=0.or..not.allocated(means))error stop 'last partial panel rejected'
if(maxval(abs(means-site))>1e-12_dp.or.res>1e-10_dp)error stop 'last partial panel dense oracle mismatch'
! Distinct sites 1 and 7 collide in a six-slot table; site 1 repeats.
bounds=reshape([1,1,7,7,1,1],[2,3])
call selected_region_means(a,t,7,bounds,.13_dp,.02_dp,[1,2],means,res,st)
if(st/=0.or..not.allocated(means))error stop 'collision reference rejected'
expected=means
call selected_region_means(a,t,7,bounds,.13_dp,.02_dp,[1,2],means,res,st,max_batch=1)
if(st/=0.or..not.allocated(means))error stop 'collision regions rejected'
if(maxval(abs(means-expected))>1e-12_dp)error stop 'collision mapping mismatch'
! Forty separated singleton contacts collide, crossing the probe limit.
do k=1,40
  collision_bounds(:,k)=1+80*(k-1)
enddo
call selected_region_means(a,t,3121,collision_bounds,.13_dp,.02_dp,[1,2],means,res,st)
if(st/=0.or..not.allocated(means))error stop 'collision fallback reference rejected'
collision_expected=means
call selected_region_means(a,t,3121,collision_bounds,.13_dp,.02_dp,[1,2],means,res,st,max_batch=39)
if(st/=0.or..not.allocated(means))error stop 'collision fallback regions rejected'
if(maxval(abs(means-collision_expected))>1e-12_dp)error stop 'collision fallback mapping mismatch'
bounds=reshape([1,1,2,2,3,3],[2,3])
call selected_region_means(a,t,3,bounds,.13_dp,.02_dp,[1,2],means,res,st,max_batch=0)
if(st==0.or.allocated(means))error stop 'invalid batch output'
bounds=reshape([1,2,2,2,2,3],[2,3])
bounds(1,1)=3
call selected_region_means(a,t,3,bounds,.13_dp,.02_dp,[1,2],means,res,st)
if(st==0.or.allocated(means))error stop 'invalid region output'
print *, 'PASS nonzero-energy all-row regional trace vs independent full-chain LU'
end program
