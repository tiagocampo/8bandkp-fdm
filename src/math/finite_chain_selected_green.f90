module finite_chain_selected_green
use definitions,only:dp,pi_dp
use linalg,only:zgetrf,zgetrs,zgetri,zgemm,zheev
use,intrinsic::ieee_arithmetic,only:ieee_is_finite
implicit none
private
public::left_finite_chain_selected_green,selected_cell_green,selected_contact_traces,selected_region_means
public::sample_chain_bloch_spectrum
contains
subroutine sample_chain_bloch_spectrum(a,t,theta,values,status)
! Eigenvalues of the periodic Bloch block using the finite-chain block convention.
complex(dp),intent(in)::a(:,:),t(:,:)
real(dp),intent(in)::theta(:)
real(dp),allocatable,intent(out)::values(:,:)
integer,intent(out)::status
complex(dp),allocatable::h(:,:),work(:)
real(dp),allocatable::candidate(:,:),eigenvalues(:),rwork(:)
complex(dp)::query(1),phase
integer::n,nt,k,st,lwork
status=1;n=size(a,1);nt=size(theta)
if(n<1.or.nt<1)return
if(size(a,2)/=n.or.size(t,1)/=n.or.size(t,2)/=n)return
if(n>huge(n)/3)return
if(.not.finite(a).or..not.finite(t))return
if(.not.all(ieee_is_finite(theta)))return
if(maxval(abs(a-conjg(transpose(a))))>1e-10_dp)return
allocate(candidate(n,nt),h(n,n),eigenvalues(n),rwork(max(1,3*n-2)),stat=st)
if(st/=0)return
do k=1,nt
phase=cmplx(cos(theta(k)),sin(theta(k)),dp)
h=a+t*phase+conjg(transpose(t))*conjg(phase)
if(.not.finite(h))return
call zheev('N','U',n,h,n,eigenvalues,query,-1,rwork,st)
if(st/=0.or..not.ieee_is_finite(real(query(1),dp)))return
if(real(query(1),dp)<1._dp.or.real(query(1),dp)>real(huge(lwork),dp))return
lwork=max(n,int(real(query(1),dp)))
allocate(work(lwork),stat=st)
if(st/=0)return
call zheev('N','U',n,h,n,eigenvalues,work,lwork,rwork,st)
deallocate(work)
if(st/=0.or..not.all(ieee_is_finite(eigenvalues)))return
candidate(:,k)=eigenvalues
enddo
call move_alloc(candidate,values);status=0
end subroutine

subroutine left_finite_chain_selected_green(a,t,sites,energy,eta,g,max_residual,status)
! Right-to-left Schur recursion for G_11 of zI-H with upper H block T.
! General complex matrices, unchanged physical blocks; approximate, not an interval certificate.
complex(dp),intent(in)::a(:,:),t(:,:)
integer,intent(in)::sites
real(dp),intent(in)::energy,eta
complex(dp),allocatable,intent(out)::g(:,:)
real(dp),intent(out)::max_residual
integer,intent(out)::status
complex(dp),allocatable::diag(:,:),lu(:,:),next(:,:),candidate(:,:),product(:,:)
integer,allocatable::piv(:)
integer::n,cell,j,st
complex(dp)::z
real(dp)::err,running_residual
status=1;max_residual=huge(1._dp);n=size(a,1)
if(n<1.or.sites<1)return
if(size(a,2)/=n.or.size(t,1)/=n.or.size(t,2)/=n)return
if(.not.finite(a).or..not.finite(t))return
if(.not.ieee_is_finite(energy).or..not.ieee_is_finite(eta).or.eta<=0)return
allocate(diag(n,n),lu(n,n),next(n,n),candidate(n,n),piv(n),stat=st)
if(st/=0)return
z=cmplx(energy,eta,dp);running_residual=0
! Only the previous right-tail inverse is retained, never a per-site array.
do cell=sites,1,-1
diag=-a
do j=1,n
diag(j,j)=diag(j,j)+z
enddo
if(cell<sites)diag=diag-matmul(t,matmul(next,conjg(transpose(t))))
if(.not.finite(diag))return
lu=diag;candidate=0
do j=1,n
candidate(j,j)=1
enddo
call zgetrf(n,n,lu,n,piv,st)
if(st/=0.or..not.finite(lu))return
call zgetrs('N',n,n,lu,n,piv,candidate,n,st)
if(st/=0.or..not.finite(candidate))return
product=matmul(diag,candidate)
do j=1,n
product(j,j)=product(j,j)-1
enddo
if(.not.finite(product))return
err=maxval(abs(product));running_residual=max(running_residual,err)
if(err>1e-10_dp)return
next=candidate
enddo
call move_alloc(candidate,g);max_residual=running_residual;status=0
end subroutine
subroutine selected_cell_green(a,t,sites,target,energy,eta,g,max_residual,status)
complex(dp),intent(in)::a(:,:),t(:,:)
integer,intent(in)::sites,target
real(dp),intent(in)::energy,eta
complex(dp),allocatable,intent(out)::g(:,:)
real(dp),intent(out)::max_residual
integer,intent(out)::status
complex(dp),allocatable::left(:,:),right(:,:),diag(:,:),lu(:,:),inverse(:,:),product(:,:)
integer,allocatable::piv(:)
integer::n,j,st
real(dp)::err,running_residual
status=1;max_residual=huge(1._dp);n=size(a,1)
if(n<1.or.sites<1.or.target<1.or.target>sites)return
if(size(a,2)/=n.or.size(t,1)/=n.or.size(t,2)/=n)return
if(.not.finite(a).or..not.finite(t))return
if(.not.ieee_is_finite(energy).or..not.ieee_is_finite(eta).or.eta<=0)return
running_residual=0
! Reverse hopping orientation to reuse the same tail recursion on the left.
if(target>1)then
call left_finite_chain_selected_green(a,conjg(transpose(t)),target-1,energy,eta,left,err,st)
if(st/=0)return
running_residual=max(running_residual,err)
endif
if(target<sites)then
call left_finite_chain_selected_green(a,t,sites-target,energy,eta,right,err,st)
if(st/=0)return
running_residual=max(running_residual,err)
endif
allocate(diag(n,n),lu(n,n),inverse(n,n),piv(n),stat=st)
if(st/=0)return
diag=-a
do j=1,n
diag(j,j)=diag(j,j)+cmplx(energy,eta,dp)
enddo
if(target>1)diag=diag-matmul(conjg(transpose(t)),matmul(left,t))
if(target<sites)diag=diag-matmul(t,matmul(right,conjg(transpose(t))))
if(.not.finite(diag))return
lu=diag;inverse=0
do j=1,n
inverse(j,j)=1
enddo
call zgetrf(n,n,lu,n,piv,st)
if(st/=0.or..not.finite(lu))return
call zgetrs('N',n,n,lu,n,piv,inverse,n,st)
if(st/=0.or..not.finite(inverse))return
product=matmul(diag,inverse)
do j=1,n
product(j,j)=product(j,j)-1
enddo
if(.not.finite(product))return
err=maxval(abs(product));running_residual=max(running_residual,err)
if(err>1e-10_dp)return
call move_alloc(inverse,g);max_residual=running_residual;status=0
end subroutine
subroutine selected_contact_traces(a,t,sites,targets,energy,eta,rows,traces,residual,status)
complex(dp),intent(in)::a(:,:),t(:,:)
integer,intent(in)::sites,targets(:),rows(:)
real(dp),intent(in)::energy,eta
real(dp),allocatable,intent(out)::traces(:)
real(dp),intent(out)::residual
integer,intent(out)::status
complex(dp),allocatable::effective(:,:),left(:,:,:),previous(:,:),work(:,:),right_rows(:,:)
real(dp),allocatable::candidate(:),unique_values(:)
integer,allocatable::unique_targets(:),target_map(:)
real(dp)::err,running_residual
integer,parameter::panel_width=64
integer::n,r,cell,k,j,st,nu,first,last,panel
status=1;residual=huge(1._dp);n=size(a,1);r=size(targets)
if(n<1.or.sites<1.or.r<1.or.size(rows)<1)return
if(size(a,2)/=n.or.size(t,1)/=n.or.size(t,2)/=n)return
if(any(targets<1).or.any(targets>sites).or.any(rows<1).or.any(rows>n))return
do j=2,size(rows)
if(any(rows(:j-1)==rows(j)))return
enddo
if(.not.finite(a).or..not.finite(t))return
if(.not.ieee_is_finite(energy).or..not.ieee_is_finite(eta).or.eta<=0)return
! Deduplicate targets before allocating the O(n^2) left-tail snapshots.
! The caller receives one result for every input in its original order.
allocate(unique_targets(r),target_map(r),stat=st)
if(st/=0)return
nu=0
do k=1,r
  j=1
  do while(j<=nu)
    if(unique_targets(j)==targets(k))exit
    j=j+1
  enddo
  if(j>nu)then
    nu=nu+1
    unique_targets(nu)=targets(k)
  endif
  target_map(k)=j
enddo
panel=min(n,panel_width)
allocate(left(n,n,nu),effective(n,n),previous(n,n),work(n,panel),right_rows(panel,n), &
         candidate(r),unique_values(nu),stat=st)
if(st/=0)return
first=minval(targets)
last=maxval(targets)
running_residual=0
! Left-tail self energies are saved only at requested cells, in caller order.
do cell=1,last
effective=0
if(cell>1)then
call form_self_energy(.true.)
endif
do k=1,nu
if(unique_targets(k)==cell)left(:,:,k)=effective
enddo
if(cell<last)then
call assemble_effective(0,.false.)
call invert_contact_block(effective,previous,work,err,st)
if(st/=0)return
running_residual=max(running_residual,err)
endif
enddo
! One right-tail pass completes every requested local trace.
do cell=sites,first,-1
effective=0
if(cell<sites)then
call form_self_energy(.false.)
endif
do k=1,nu
if(unique_targets(k)/=cell)cycle
! Both inverses need the right self-energy. Once read, this site's
! left snapshot can hold it until the local inverse has been evaluated.
call assemble_effective(k,cell>first)
call invert_contact_block(effective,previous,work,err,st)
if(st/=0)return
running_residual=max(running_residual,err);unique_values(k)=0
do j=1,size(rows)
unique_values(k)=unique_values(k)-aimag(previous(rows(j),rows(j)))/pi_dp
enddo
if(cell>first)effective(:,:)=left(:,:,k)
enddo
if(cell>first)then
call assemble_effective(0,.false.)
call invert_contact_block(effective,previous,work,err,st)
if(st/=0)return
running_residual=max(running_residual,err)
endif
enddo
candidate=unique_values(target_map)
if(.not.all(ieee_is_finite(candidate)))return
call move_alloc(candidate,traces);residual=running_residual;status=0
contains
subroutine form_self_energy(from_left)
logical,intent(in)::from_left
complex(dp),parameter::one=(1._dp,0._dp),zero=(0._dp,0._dp)
integer::start,stop,width
do start=1,n,panel
  stop=min(n,start+panel-1)
  width=stop-start+1
  if(from_left)then
    ! T^dagger (G_left T), restricted to the output panel.
    call zgemm('N','N',n,width,n,one,previous,n,t(:,start:stop),n,zero,work,n)
    call zgemm('C','N',n,width,n,one,t,n,work,n,zero,effective(:,start:stop),n)
  else
    ! T (G_right T^dagger). Pack rows for the transposed operand.
    right_rows(1:width,:)=t(start:stop,:)
    call zgemm('N','C',n,width,n,one,previous,n,right_rows,panel,zero,work,n)
    call zgemm('N','N',n,width,n,one,t,n,work,n,zero,effective(:,start:stop),n)
  endif
enddo
end subroutine form_self_energy
subroutine assemble_effective(left_index,save_right)
logical,intent(in)::save_right
integer,intent(in)::left_index
integer::row,column
complex(dp)::entry,z
z=cmplx(energy,eta,dp)
do column=1,n
  do row=1,n
    entry=-a(row,column)
    if(row==column)entry=entry+z
    if(left_index>0)entry=entry-left(row,column,left_index)
    if(save_right)left(row,column,left_index)=effective(row,column)
    effective(row,column)=entry-effective(row,column)
  enddo
enddo
end subroutine assemble_effective
end subroutine selected_contact_traces
subroutine selected_region_means(a,t,sites,bounds,energy,eta,rows,means,residual,status,max_batch)
! Explicit arithmetic interval means of the selected diagonal trace.
! Optional max_batch bounds saved target snapshots; smaller batches add passes.
complex(dp),intent(in)::a(:,:),t(:,:)
integer,intent(in)::sites,bounds(:,:),rows(:)
real(dp),intent(in)::energy,eta
real(dp),allocatable,intent(out)::means(:)
real(dp),intent(out)::residual
integer,intent(out)::status
integer,optional,intent(in)::max_batch
integer,allocatable::targets(:),unique_targets(:),target_map(:),buckets(:)
real(dp),allocatable::traces(:),candidate(:),unique_values(:)
real(dp)::local_residual,max_residual
integer::r,k,j,first,last,total,st,batch_end,batch_start,batch_limit,nu,slot,table_size,probes
status=1;residual=huge(1._dp);r=size(bounds,2)
if(size(bounds,1)/=2.or.r<1.or.sites<1)return
if(any(bounds<1).or.any(bounds>sites))return
if(any(bounds(1,:)>bounds(2,:)))return
! Bound the concatenation length before integer addition/allocation.
if(sites>huge(total)/r)return
total=sum(bounds(2,:)-bounds(1,:)+1)
batch_limit=total
if(present(max_batch))then
  if(max_batch<1)return
  batch_limit=min(max_batch,total)
endif
allocate(targets(total),candidate(r),stat=st)
if(st/=0)return
last=0
do k=1,r
first=last+1;last=last+bounds(2,k)-bounds(1,k)+1
targets(first:last)=[(j,j=bounds(1,k),bounds(2,k))]
enddo
if(batch_limit<total)then
  ! Deduplicate across regions before partitioning, then restore caller order.
  allocate(unique_targets(total),target_map(total),unique_values(total),stat=st)
  if(st/=0)return
  ! Keep first-occurrence order while avoiding a linear scan of prior targets.
  ! If a bounded table cannot be allocated, retain the original low-memory path.
  table_size=0
  if(total<=huge(total)/2)then
    allocate(buckets(2*total),stat=st)
    if(st==0)then
      table_size=size(buckets)
      buckets=0
    endif
  endif
  nu=0
  do k=1,total
    if(table_size>0)then
      slot=modulo(targets(k)-1,table_size)+1
      probes=0
      do
        j=buckets(slot)
        if(j==0)then
          j=nu+1
          buckets(slot)=j
          exit
        endif
        if(unique_targets(j)==targets(k))exit
        probes=probes+1
        if(probes>=32)then
          ! Bound hash overhead for adversarial collisions; retain prior order.
          table_size=0
          exit
        endif
        slot=modulo(slot,table_size)+1
      enddo
    endif
    if(table_size==0)then
      j=1
      do while(j<=nu)
        if(unique_targets(j)==targets(k))exit
        j=j+1
      enddo
    endif
    if(j>nu)then
      nu=nu+1;unique_targets(nu)=targets(k)
    endif
    target_map(k)=j
  enddo
  if(allocated(buckets))deallocate(buckets)
  max_residual=0._dp;batch_start=1
  do while(batch_start<=nu)
    batch_end=batch_start+min(batch_limit-1,nu-batch_start)
    call selected_contact_traces(a,t,sites,unique_targets(batch_start:batch_end),energy,eta,rows,traces,local_residual,st)
    if(st/=0)return
    if(any(traces<0).or..not.all(ieee_is_finite(traces)))return
    unique_values(batch_start:batch_end)=traces
    max_residual=max(max_residual,local_residual)
    if(batch_end==nu)exit
    batch_start=batch_end+1
  enddo
  deallocate(traces)
  allocate(traces(total),stat=st)
  if(st/=0)return
  traces=unique_values(target_map)
  local_residual=max_residual
else
  call selected_contact_traces(a,t,sites,targets,energy,eta,rows,traces,local_residual,st)
  if(st/=0)return
  if(any(traces<0).or..not.all(ieee_is_finite(traces)))return
endif
last=0
do k=1,r
first=last+1;last=last+bounds(2,k)-bounds(1,k)+1
candidate(k)=sum(traces(first:last)/real(last-first+1,dp))
enddo
if(.not.all(ieee_is_finite(candidate)))return
call move_alloc(candidate,means);residual=local_residual;status=0
end subroutine
subroutine invert_contact_block(d,g,product,residual,status)
complex(dp),contiguous,intent(in)::d(:,:)
complex(dp),contiguous,intent(out)::g(:,:),product(:,:)
real(dp),intent(out)::residual
integer,intent(out)::status
complex(dp),allocatable::work(:)
integer,allocatable::piv(:)
complex(dp)::query(1)
integer::n,j,st,lwork,start,stop,width,panel
status=1;residual=huge(1._dp);n=size(d,1)
if(.not.finite(d))return
g(:,:)=d
allocate(piv(n),stat=st)
if(st/=0)return
call zgetrf(n,n,g,n,piv,st)
if(st/=0.or..not.finite(g))return
call zgetri(n,g,n,piv,query,-1,st)
if(st/=0.or..not.ieee_is_finite(real(query(1),dp)))return
if(real(query(1),dp)>real(huge(lwork),dp).or.real(query(1),dp)<1._dp)return
lwork=max(n,int(real(query(1),dp)))
allocate(work(lwork),stat=st)
if(st/=0)return
call zgetri(n,g,n,piv,work,lwork,st)
if(st/=0.or..not.finite(g))return
panel=size(product,2)
residual=0._dp
do start=1,n,panel
  stop=min(n,start+panel-1)
  width=stop-start+1
  call zgemm('N','N',n,width,n,cmplx(1._dp,0._dp,dp),d,n,g(:,start:stop),n, &
             cmplx(0._dp,0._dp,dp),product,n)
  do j=1,width
    product(start+j-1,j)=product(start+j-1,j)-1
  enddo
  if(.not.finite(product(:,1:width)))return
  residual=max(residual,maxval(abs(product(:,1:width))))
enddo
if(residual>1e-10_dp)return
status=0
end subroutine
logical function finite(a)
complex(dp),intent(in)::a(:,:)
finite=all(ieee_is_finite(real(a,dp))).and.all(ieee_is_finite(aimag(a)))
end function
end module
