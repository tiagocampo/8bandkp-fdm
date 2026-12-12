module gap_ldos_callbacks
use definitions,only:dp
use outward_intervals,only:real_interval_t,interval_ok
use hermitian_gap_bounds,only:bloch_gap_cell_t
implicit none
private
public :: count_sample,count_cell,sample_count,cell_count
integer :: sample_count,cell_count
contains
subroutine count_sample(theta,point_gap,evaluation)
real(dp),intent(in)::theta
type(real_interval_t),intent(in)::point_gap
integer,intent(in)::evaluation
if(.not.interval_ok(point_gap).or.abs(theta)>4._dp.or.evaluation<1)error stop 'invalid sample callback'
sample_count=sample_count+1
end subroutine
subroutine count_cell(cell)
type(bloch_gap_cell_t),intent(in)::cell
if(.not.cell%valid)error stop 'invalid cell callback'
cell_count=cell_count+1
end subroutine
end module gap_ldos_callbacks

! Synthetic same-block integration; not a physical or Majorana certificate.
program full_wire_gap_ldos
use gap_ldos_callbacks,only:count_sample,count_cell,sample_count,cell_count
use definitions,only:dp,pi_dp
use outward_intervals,only:real_interval_t,interval_ok
use hermitian_gap_bounds,only:gap_success,gap_invalid,gap_unresolved,bloch_gap_cache_t,bloch_gap_cell_t
use full_wire_ldos_experimental,only:full_wire_blocks_gap_ldos
implicit none
complex(dp)::a(1,1),t(1,1),inverse(1,1)
real(dp),allocatable::rho(:,:)
real(dp)::res,expected
type(real_interval_t)::gap
type(bloch_gap_cache_t)::cache
type(bloch_gap_cache_t)::plan_cache
type(bloch_gap_cell_t)::last_cell
integer::st,gap_status,evals,bounds(2,3),new_evals,cell_hits,hits
a=cmplx(1._dp,0._dp,dp);t=0
bounds=reshape([1,1,2,2,1,2],[2,3])
call full_wire_blocks_gap_ldos(a,t,2,bounds,[0._dp],.1_dp,3,rho,res,gap,evals,gap_status,st)
if(st/=0.or.gap_status/=gap_success.or..not.allocated(rho))error stop 'gapped case failed'
expected=.1_dp/(pi_dp*1.01_dp)
if(any(abs(rho-expected)>1.e-12_dp))error stop 'same-block LDOS mismatch'
if(gap%lo<=0._dp.or.gap%lo>1._dp.or.gap%hi<1._dp)error stop 'gap mismatch'
call full_wire_blocks_gap_ldos(a,t,2,bounds,[0._dp],.1_dp,3,rho,res,gap,evals,gap_status,st, &
  cache=cache,max_new_evaluations=1,new_evaluations=new_evals)
if(st/=0.or.new_evals/=1)error stop 'cache setup failed'
call full_wire_blocks_gap_ldos(a,t,2,bounds,[0._dp],.1_dp,3,rho,res,gap,evals,gap_status,st, &
  cache=cache,max_new_evaluations=0,new_evaluations=new_evals)
if(st/=0.or.new_evals/=0.or..not.allocated(rho))error stop 'cached gap not reused'
a=2
call full_wire_blocks_gap_ldos(a,t,2,bounds,[0._dp],.1_dp,3,rho,res,gap,evals,gap_status,st, &
  cache=cache,max_new_evaluations=0,new_evaluations=new_evals)
if(st==0.or.allocated(rho).or.gap_status/=gap_unresolved.or.new_evals/=0)error stop 'wrong operator reused'
a=1
t=.1_dp
sample_count=0;cell_count=0
call full_wire_blocks_gap_ldos(a,t,2,bounds,[0._dp],.1_dp,3,rho,res,gap,evals,gap_status,st, &
  cache=plan_cache,max_new_evaluations=1,new_evaluations=new_evals,allowed_new_theta=0._dp)
if(st==0.or.allocated(rho).or.gap_status/=gap_invalid.or.new_evals/=0)error stop 'unplanned phase accepted'
call full_wire_blocks_gap_ldos(a,t,2,bounds,[0._dp],.1_dp,3,rho,res,gap,evals,gap_status,st, &
  cache=cache,max_new_evaluations=3,new_evaluations=new_evals,cache_hits=hits, &
  sample_progress=count_sample,cell_progress=count_cell,last_cell=last_cell)
if(st/=0.or.new_evals/=3)error stop 'coupled cache setup failed'
if(sample_count/=3.or.cell_count<1.or.hits/=0)error stop 'gap progress lost'
if(.not.last_cell%valid)error stop 'last cell lost'
if(gap%lo<=0._dp.or.gap%lo>.8_dp.or.gap%hi<.8_dp)error stop 'coupled gap mismatch'
call full_wire_blocks_gap_ldos(a,t,2,bounds,[0._dp],.1_dp,3,rho,res,gap,evals,gap_status,st, &
  cache=cache,max_new_evaluations=0,new_evaluations=new_evals)
if(st/=0.or.new_evals/=0.or..not.allocated(rho))error stop 'coupled cached gap not reused'
inverse=1
call full_wire_blocks_gap_ldos(a,t,2,bounds,[0._dp],.1_dp,3,rho,res,gap,evals,gap_status,st, &
  cache=cache,max_new_evaluations=0,new_evaluations=new_evals,inverse_candidate=inverse)
if(st/=0.or.new_evals/=0)error stop 'inverse-keyed cache setup failed'
call full_wire_blocks_gap_ldos(a,t,2,bounds,[0._dp],.1_dp,3,rho,res,gap,evals,gap_status,st, &
  cache=cache,max_new_evaluations=0,new_evaluations=new_evals,inverse_candidate=inverse,cell_cache_hits=cell_hits)
if(st/=0.or.cell_hits<1)error stop 'inverse-keyed cells not reused'
t=0
call full_wire_blocks_gap_ldos(a,t,2,bounds,[0._dp],.1_dp,2,rho,res,gap,evals,gap_status,st,last_cell=last_cell)
if(st==0.or.allocated(rho).or.gap_status/=gap_invalid.or.interval_ok(gap))error stop 'invalid budget published'
if(last_cell%valid)error stop 'stale last cell'
a=0
call full_wire_blocks_gap_ldos(a,t,2,bounds,[0._dp],.1_dp,3,rho,res,gap,evals,gap_status,st)
if(st==0.or.allocated(rho).or.gap_status/=gap_unresolved)error stop 'zero gap published'
if(interval_ok(gap))error stop 'zero-gap result published'
print *, 'PASS same-block numerical gap and LDOS; no physical certification'
end program
