! Inject failure into the second batch, after the first has produced a trace.
module region_failure_state
  implicit none
  integer :: factor_calls=0,fail_at=3
end module
program region_batch_failure
  use definitions,only:dp
  use finite_chain_selected_green,only:selected_region_means,selected_contact_traces,selected_cell_green,left_finite_chain_selected_green
  use region_failure_state,only:factor_calls,fail_at
  implicit none
  complex(dp) :: a(1,1),t(1,1)
  complex(dp),allocatable :: green(:,:)
  real(dp),allocatable :: means(:)
  real(dp) :: residual
  integer :: st,bounds(2,3)
  a=cmplx(.2_dp,0._dp,dp);t=cmplx(0._dp,0._dp,dp)
  bounds=reshape([1,1,2,2,2,2],[2,3])
  call selected_region_means(a,t,2,bounds,.1_dp,.02_dp,[1],means,residual,st,max_batch=1)
  if(factor_calls/=3)error stop 'failure did not occur in the second batch'
  if(st==0.or.allocated(means))error stop 'partial means published'
  if(residual/=huge(1._dp))error stop 'partial residual published'
  factor_calls=0;fail_at=0
  call selected_region_means(a,t,2,bounds,.1_dp,.02_dp,[1],means,residual,st,max_batch=1)
  if(st/=0.or..not.allocated(means))error stop 'duplicate-target batches failed'
  if(factor_calls/=4)error stop 'overlapping regions recomputed a target'
  if(maxval(abs(means-means(1)))>1e-12_dp)error stop 'duplicate-target results differ'
  factor_calls=0;fail_at=2
  call selected_contact_traces(a,t,2,[1,2],.1_dp,.02_dp,[1],means,residual,st)
  if(st==0.or.allocated(means).or.residual/=huge(1._dp))error stop 'partial contact residual published'
  factor_calls=0;fail_at=2
  call left_finite_chain_selected_green(a,t,2,.1_dp,.02_dp,green,residual,st)
  if(st==0.or.allocated(green).or.residual/=huge(1._dp))error stop 'partial tail residual published'
  factor_calls=0;fail_at=2
  call selected_cell_green(a,t,2,1,.1_dp,.02_dp,green,residual,st)
  if(st==0.or.allocated(green).or.residual/=huge(1._dp))error stop 'partial cell residual published'
  print *, 'PASS second batch failure leaves output unpublished'
end program
subroutine zgetrf(m,n,a,lda,ipiv,info)
  use definitions,only:dp
  use region_failure_state,only:factor_calls,fail_at
  implicit none
  integer,intent(in)::m,n,lda
  complex(dp),intent(inout)::a(lda,*)
  integer,intent(out)::ipiv(*),info
  factor_calls=factor_calls+1
  if(m/=1.or.n/=1)error stop 'mock only supports 1x1'
  ipiv(1)=1;info=0
  if(factor_calls==fail_at)info=1
end subroutine
subroutine zgetri(n,a,lda,ipiv,work,lwork,info)
  use definitions,only:dp
  implicit none
  integer,intent(in)::n,lda,lwork,ipiv(*)
  complex(dp),intent(inout)::a(lda,*)
  complex(dp),intent(out)::work(*)
  integer,intent(out)::info
  if(n/=1)error stop 'mock only supports 1x1'
  info=0
  if(lwork==-1)then
    work(1)=cmplx(1._dp,0._dp,dp)
  else
    a(1,1)=1._dp/a(1,1)
  endif
end subroutine
