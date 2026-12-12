! Caller-owned diagnostic state avoids an internal-procedure trampoline.
module full_wire_gap_cost_progress
use definitions,only:dp
use,intrinsic::iso_fortran_env,only:iostat_end,int64
use outward_intervals,only:real_interval_t,interval_ok
use hermitian_gap_bounds,only:enclose_bloch_point_gap,enclose_bloch_global_gap,bloch_gap_cache_t,bloch_gap_cell_t,gap_success,gap_unresolved,gap_invalid,gap_arithmetic,export_bloch_gap_cache,restore_bloch_gap_cache,export_bloch_gap_cells,restore_bloch_gap_cells_conditional
use full_wire_ldos_experimental,only:full_wire_blocks_gap_ldos
use,intrinsic::ieee_arithmetic,only:ieee_is_finite
use omp_lib,only:omp_get_wtime
implicit none
private
public::read_planned_global_phase,global_cell_reuse_request,load_supervised_global_cells,save_global_cell_snapshot,write_global_cell_snapshot,read_global_cell_snapshot,append_verified_global_point,global_anchor_reuse_request,load_supervised_global_anchor,read_global_anchor_snapshot,write_global_anchor_snapshot,build_global_relative_anchor,report_point_stage,point_cost_unit,point_cost_started,run_global_gap_stages,write_global_cache_snapshot,read_global_cache_snapshot,restore_verified_global_cache_snapshot,load_supervised_global_cache
public::run_authenticated_gap_replay,write_joint_record,read_supervised_global_samples,write_global_samples_snapshot
integer::point_cost_unit=0,global_sample_unit=0,global_last_sample=0
real(dp)::point_cost_started=0._dp,relative_cost_started=0._dp
contains
! Caller supplies an isolated, already-open staging unit and must publish it
! only after this routine and its enclosing supervised run both succeed.
subroutine write_joint_record(u,sites,bounds,energies,eta,means,gap,residual,combined_status,status)
integer,intent(in)::u,sites,bounds(2,3),combined_status
real(dp),intent(in)::energies(:),eta,residual
real(dp),allocatable,intent(in)::means(:,:)
type(real_interval_t),intent(in)::gap
integer,intent(out)::status
integer::ios,k
status=gap_invalid
if(combined_status/=0.or..not.allocated(means))return
if(sites<1.or.any(bounds<1).or.any(bounds>sites))return
if(any(bounds(1,:)>bounds(2,:)))return
if(.not.interval_ok(gap))return
if(gap%lo<=0._dp.or..not.ieee_is_finite(eta).or.eta<=0._dp)return
if(.not.ieee_is_finite(residual).or.residual<0._dp)return
if(size(energies)<1.or.any(.not.ieee_is_finite(energies)))return
if(any(shape(means)/=[3,size(energies)]))return
if(any(.not.ieee_is_finite(means)).or.any(means<0._dp))return
status=gap_arithmetic
write(u,'(A)',iostat=ios)'# scope: periodic FD2 gap and finite open-chain Nambu LDOS cell means; not a Majorana certificate'
if(ios/=0)return
write(u,'(A,I0)',iostat=ios)'# sites ',sites
if(ios/=0)return
do k=1,3
  write(u,'(A,3(1X,I0))',iostat=ios)'# region index first last',k,bounds(:,k)
  if(ios/=0)return
enddo
write(u,'(A,2(1X,ES24.16E3))',iostat=ios)'# gap_eV',gap%lo,gap%hi
if(ios/=0)return
write(u,'(A,2(1X,ES24.16E3))',iostat=ios)'# eta_eV inverse_residual',eta,residual
if(ios/=0)return
write(u,'(A)',iostat=ios)'# energy_eV region_1 region_2 region_3'
if(ios/=0)return
do k=1,size(energies)
  write(u,'(4(1X,ES24.16E3))',iostat=ios)energies(k),means(:,k)
  if(ios/=0)return
enddo
status=gap_success
end subroutine
! Append to the authenticated sample arrays while the caller retains the
! sole A/T allocation. A failed solve leaves the sample prefix intact.
subroutine append_verified_global_point(a,t,theta,solve_limit,angles,values,attempts,status)
complex(dp),intent(in)::a(:,:),t(:,:)
real(dp),intent(in)::theta
integer,intent(in)::solve_limit
real(dp),allocatable,intent(inout)::angles(:)
type(real_interval_t),allocatable,intent(inout)::values(:)
integer,intent(out)::attempts,status
real(dp),allocatable::extended_angles(:)
type(real_interval_t),allocatable::extended_values(:)
type(real_interval_t)::point
integer::n,st
attempts=0;status=gap_invalid
if(solve_limit/=0.and.solve_limit/=1)return
if(.not.ieee_is_finite(theta))return
if(theta< -4._dp.or.theta>4._dp)return
if(.not.allocated(angles).or..not.allocated(values))return
n=size(angles)
if(n/=size(values))return
if(any(angles==theta))then
 status=gap_success;return
endif
status=gap_unresolved
if(solve_limit==0.or.n>=100000)return
allocate(extended_angles(n+1),extended_values(n+1),stat=st)
if(st/=0)then
 status=gap_arithmetic;return
endif
extended_angles(1:n)=angles;extended_values(1:n)=values
attempts=1
call enclose_bloch_point_gap(a,t,theta,point,status)
if(status/=gap_success)return
extended_angles(n+1)=theta;extended_values(n+1)=point
call move_alloc(extended_angles,angles)
call move_alloc(extended_values,values)
end subroutine
! A separate, explicit physical solve budget: cache hits do not provide a basis.
subroutine build_global_relative_anchor(a,t,solve_limit,inverse,attempts,status)
complex(dp),intent(in)::a(:,:),t(:,:)
integer,intent(in)::solve_limit
complex(dp),allocatable,intent(out)::inverse(:,:)
integer,intent(out)::attempts,status
type(real_interval_t)::gap
attempts=0;status=gap_invalid
if(solve_limit/=0.and.solve_limit/=1)return
status=gap_unresolved
if(solve_limit==0)return
attempts=1
call enclose_bloch_point_gap(a,t,0._dp,gap,status,inverse_candidate=inverse)
if(status==gap_success.and..not.allocated(inverse))status=gap_unresolved
end subroutine
subroutine report_point_stage(stage)
integer,intent(in)::stage
write(point_cost_unit,*)'point_stage',stage,omp_get_wtime()-point_cost_started
flush(point_cost_unit)
end subroutine
subroutine report_global_sample(theta,point_gap,evaluation)
real(dp),intent(in)::theta
type(real_interval_t),intent(in)::point_gap
integer,intent(in)::evaluation
! Deterministic budget expansion replays the same prefix; persist new rows only.
if(evaluation<=global_last_sample)return
global_last_sample=evaluation
write(global_sample_unit,'(A,1X,I0,3(1X,ES24.16E3))')'sample',evaluation,theta,point_gap%lo,point_gap%hi
flush(global_sample_unit)
end subroutine
! Caller-owned IO only; stage1/2 brackets preparation,3/4 one full cell.
subroutine report_relative_stage(stage,left,right)
integer,intent(in)::stage
real(dp),intent(in)::left,right
write(global_sample_unit,'(A,1X,I0,3(1X,ES24.16E3))')'# relative_stage',stage,left,right, &
 omp_get_wtime()-relative_cost_started
flush(global_sample_unit)
end subroutine
! Persist every completed bound before another cell/point is attempted.
! These rows alone never certify a complete cover; supervisor authentication
! and exact operator binding are required before any later conditional reuse.
subroutine report_global_cell(cell)
type(bloch_gap_cell_t),intent(in)::cell
write(global_sample_unit,'(A,9(1X,ES24.16E3),1X,L1)')'# evaluated_cell', &
 cell%left,cell%right,cell%endpoint_lower,cell%linear_penalty,cell%trig_penalty, &
 cell%penalty,cell%lower,cell%p_norm,cell%q_norm,cell%trig_valid
flush(global_sample_unit)
end subroutine
subroutine report_replay_memory(u,stage)
integer,intent(in)::u
character(len=*),intent(in)::stage
integer::proc,ios
character(len=256)::line
write(u,'(A,1X,A)')'# replay memory',stage
open(newunit=proc,file='/proc/self/status',status='old',action='read',iostat=ios)
if(ios==0)then
 do
  read(proc,'(A)',iostat=ios)line
  if(ios/=0)exit
  if(index(line,'VmSize:')==1.or.index(line,'VmPeak:')==1.or.index(line,'VmRSS:')==1.or. &
     index(line,'Threads:')==1)write(u,'(A,1X,A)')'#',trim(line)
 enddo
 close(proc)
endif
flush(u)
end subroutine

subroutine run_authenticated_gap_replay(a,t,inverse,angles,values,cells,budget,u,gap,evaluations,status,total_new)
complex(dp),intent(in)::a(:,:),t(:,:),inverse(:,:)
real(dp),intent(in)::angles(:)
type(real_interval_t),intent(in)::values(:)
type(bloch_gap_cell_t),intent(in)::cells(:)
integer,intent(in)::budget,u
type(real_interval_t),intent(out)::gap
integer,intent(out)::evaluations,status,total_new
integer::points_hit,cells_hit
real(dp),allocatable::missing_phase
logical::missing_cell
global_sample_unit=u;global_last_sample=0;relative_cost_started=omp_get_wtime()
write(u,'(A,I0,A,I0)')'# replay input points=',size(angles),' cells=',size(cells)
write(u,'(A)')'# read-only replay; stage 9 unresolved cell, stages 10/11 closed by endpoint or neighborhood bounds'
call report_replay_memory(u,'before traversal')
call enclose_bloch_global_gap(a,t,budget,gap,evaluations,status, &
 report_global_sample,cache_hits=points_hit,max_new_evaluations=0,new_evaluations=total_new, &
 inverse_candidate=inverse,relative_progress=report_relative_stage,cell_progress=report_global_cell, &
 cell_cache_hits=cells_hit,replay_angles=angles,replay_bounds=values,replay_cells=cells, &
 missing_phase=missing_phase,missing_cell=missing_cell)
if(allocated(missing_phase))write(u,'(A,1X,ES24.16E3)')'# replay missing theta_rad',missing_phase
write(u,'(A,I0,A,I0,A,L1)')'# replay point hits=',points_hit,' cell hits=',cells_hit,' missing cell=',missing_cell
call report_replay_memory(u,'after traversal')
end subroutine
! Parse supervisor metadata; authentication is external, enforcement is native.
subroutine read_planned_global_phase(phase,status)
real(dp),allocatable,intent(out)::phase
integer,intent(out)::status
character(len=96)::token
real(dp)::value
integer::ios,n
status=gap_invalid
call get_environment_variable('FULL_WIRE_GAP_NEXT_THETA',token,length=n,status=ios)
if(ios==1)then
 status=gap_success;return
endif
if(ios/=0.or.n<1.or.n>len(token))return
if(verify(trim(token),'0123456789.eEdD+-')/=0)return
read(token,*,iostat=ios)value
if(ios/=0)return
if(.not.ieee_is_finite(value))return
if(abs(value)>4._dp)return
allocate(phase,stat=ios)
if(ios/=0)then
 status=gap_arithmetic;return
endif
phase=value;status=gap_success
end subroutine
subroutine run_global_gap_stages(a,t,gap_budget,global_wall_seconds,global_started,u, &
  global_gap,evaluations,st,total_new,cache,max_new_evaluations,inverse_candidate,allowed_new_theta, &
  joint_sites,joint_bounds,joint_energies,joint_eta,joint_means,joint_residual,joint_status)
complex(dp),intent(in)::a(:,:),t(:,:)
integer,intent(in)::gap_budget,u
real(dp),intent(in)::global_wall_seconds,global_started
type(real_interval_t),intent(out)::global_gap
integer,intent(out)::evaluations,st,total_new
type(bloch_gap_cache_t),optional,target,intent(inout)::cache
type(bloch_gap_cache_t),target::local_cache
type(bloch_gap_cache_t),pointer::global_cache
integer,optional,intent(in)::max_new_evaluations
complex(dp),optional,intent(in)::inverse_candidate(:,:)
real(dp),optional,intent(in)::allowed_new_theta
integer,optional,intent(in)::joint_sites,joint_bounds(:,:)
real(dp),optional,intent(in)::joint_energies(:),joint_eta
real(dp),allocatable,optional,intent(out)::joint_means(:,:)
real(dp),optional,intent(out)::joint_residual
integer,optional,intent(out)::joint_status
type(bloch_gap_cell_t)::cell
integer::stage_budget,hits,computed,new_limit,first_budget,stage_cell_hits,gap_st,combined_st
logical::joint
integer(int64)::total_cell_hits
global_gap=real_interval_t();evaluations=0;total_new=0;st=gap_invalid
if(present(joint_status))joint_status=1
if(present(joint_residual))joint_residual=huge(1._dp)
joint=present(joint_sites)
if(joint)then
 if(.not.present(joint_bounds).or..not.present(joint_energies).or..not.present(joint_eta).or. &
    .not.present(joint_means).or..not.present(joint_residual).or..not.present(joint_status))return
 if(any(shape(joint_bounds)/=[2,3]))return
else
 if(present(joint_bounds).or.present(joint_energies).or.present(joint_eta).or. &
    present(joint_means).or.present(joint_residual).or.present(joint_status))return
endif
if(gap_budget<3.or.gap_budget>100000)return
new_limit=gap_budget
if(present(max_new_evaluations))new_limit=max_new_evaluations
if(new_limit<0.or.new_limit>gap_budget)return
if(.not.ieee_is_finite(global_wall_seconds).or..not.ieee_is_finite(global_started))return
if(global_wall_seconds<=0._dp.or.global_wall_seconds>86400._dp)return
 global_cache=>local_cache
 if(present(cache))global_cache=>cache
 relative_cost_started=global_started
 global_sample_unit=u;global_last_sample=0;total_new=0;evaluations=0;st=gap_unresolved
 total_cell_hits=0_int64
 first_budget=3
 ! Relative products are constant: prepare once at the final logical budget.
 ! Point callbacks still flush partial progress; external hard timeout applies.
 if(present(inverse_candidate))first_budget=gap_budget
 do stage_budget=first_budget,gap_budget
  if(omp_get_wtime()-global_started>=global_wall_seconds)exit
  if(joint)then
   call full_wire_blocks_gap_ldos(a,t,joint_sites,joint_bounds,joint_energies,joint_eta,stage_budget, &
     joint_means,joint_residual,global_gap,evaluations,gap_st,combined_st,cache=global_cache, &
     max_new_evaluations=new_limit-total_new,new_evaluations=computed,last_cell=cell, &
     inverse_candidate=inverse_candidate,relative_progress=report_relative_stage, &
     sample_progress=report_global_sample,cell_progress=report_global_cell, &
     cell_cache_hits=stage_cell_hits,allowed_new_theta=allowed_new_theta,cache_hits=hits)
   joint_status=combined_st;st=gap_st
   write(u,'(A,I0,A,I0)')'# joint_gap_status=',gap_st,' combined_status=',combined_st
   if(gap_st==gap_success.and.combined_st/=0)st=gap_arithmetic
  else
   call enclose_bloch_global_gap(a,t,stage_budget,global_gap,evaluations,st, &
     report_global_sample,global_cache,hits,max_new_evaluations=new_limit-total_new,new_evaluations=computed,last_cell=cell,inverse_candidate=inverse_candidate,relative_progress=report_relative_stage,cell_progress=report_global_cell,cell_cache_hits=stage_cell_hits,allowed_new_theta=allowed_new_theta)
  endif
  total_cell_hits=total_cell_hits+int(stage_cell_hits,int64)
  total_new=total_new+computed
  if(total_new>new_limit)error stop 'global-gap new point attempt limit exceeded'
  write(u,'(A,5(1X,I0),1X,ES24.16E3)')'# stage',stage_budget,st,evaluations,hits,total_new, &
    omp_get_wtime()-global_started
  if(cell%valid)then
   write(u,'(A,9(1X,ES24.16E3),1X,L1)')'# cell',cell%left,cell%right,cell%endpoint_lower, &
     cell%linear_penalty,cell%trig_penalty,cell%penalty,cell%lower,cell%p_norm,cell%q_norm,cell%trig_valid
  endif
  flush(u)
  if(st/=gap_unresolved)exit
  if(evaluations>hits+computed)exit ! blocked cache miss: no later stage can advance this prefix
 enddo
 write(u,'(A,I0)')'# total_cell_cache_hits=',total_cell_hits
 flush(u)
end subroutine
! Native Gamma inverse CANDIDATE only, never a certified inverse or gap.
! Supervisor must bind producer/config/operator context and hash completed bytes.
subroutine write_global_anchor_snapshot(inverse,u,provenance,status)
complex(dp),intent(in)::inverse(:,:)
integer,intent(in)::u
character(len=*),intent(in)::provenance
integer,intent(out)::status
integer::n,ios
status=gap_invalid;n=size(inverse,1)
if(n<1.or.size(inverse,2)/=n.or.len(provenance)/=64)return
if(verify(provenance,'0123456789abcdefABCDEF')/=0)return
if(any(.not.ieee_is_finite(real(inverse,dp))).or.any(.not.ieee_is_finite(aimag(inverse))))return
status=gap_arithmetic
write(u,iostat=ios)'8BKP_GAP_ANCHOR_V1',provenance,n,0._dp
if(ios/=0)return
write(u,iostat=ios)inverse
if(ios/=0)return
write(u,iostat=ios)'END_ANCHOR_V1'
if(ios/=0)return
flush(u,iostat=ios)
if(ios/=0)return
status=gap_success
end subroutine
! Read ONLY a supervisor-authenticated private payload. Identity/shape checks
! do not authenticate R or certify an inverse; every use still needs I-RH.
! expected_n comes from the actual operator, whose cache/context is verified.
subroutine read_global_anchor_snapshot(u,provenance,expected_n,inverse,status)
integer,intent(in)::u,expected_n
character(len=*),intent(in)::provenance
complex(dp),allocatable,intent(out)::inverse(:,:)
integer,intent(out)::status
complex(dp),allocatable::candidate(:,:)
character(len=18)::magic
character(len=64)::identity
character(len=13)::trailer
character(len=1)::extra
real(dp)::theta
integer::n,ios
integer(int64)::bytes,count
status=gap_invalid
if(expected_n<1.or.len(provenance)/=64)return
if(verify(provenance,'0123456789abcdefABCDEF')/=0)return
read(u,iostat=ios)magic,identity,n,theta
if(ios/=0)return
if(magic/='8BKP_GAP_ANCHOR_V1'.or.identity/=provenance.or.n/=expected_n)return
if(.not.ieee_is_finite(theta))return
if(theta/=0._dp)return
count=int(n,int64)
if(count>(huge(bytes)-107_int64)/16_int64/count)return
inquire(unit=u,size=bytes,iostat=ios)
if(ios/=0)return
if(bytes/=107_int64+16_int64*count*count)return
allocate(candidate(n,n),stat=ios)
if(ios/=0)then
 status=gap_arithmetic;return
endif
read(u,iostat=ios)candidate,trailer
if(ios/=0)return
if(trailer/='END_ANCHOR_V1')return
read(u,iostat=ios)extra
if(ios/=iostat_end)return
if(any(.not.ieee_is_finite(real(candidate,dp))).or.any(.not.ieee_is_finite(aimag(candidate))))return
call move_alloc(candidate,inverse)
status=gap_success
end subroutine
! Native binary snapshot, not an authenticated file or an import API.
! The external supervisor must bind the caller-supplied manifest digest to the
! exact executable/config and hash this completed payload before future reuse.
! Native auxiliary payload only. The supervisor must authenticate producer,
! context, operator and certified records before reading a private staged file.
! Structural checks here do not certify arbitrary cell bounds.
! Save an auxiliary reuse payload, including unresolved completed cells.
! Any failed save remains diagnostic-only, even if a trailer was written.
! A trailer is never authentication: supervisor sealing requires save success
! plus independent producer/context and full payload verification.
subroutine save_global_cell_snapshot(cache,provenance,status)
type(bloch_gap_cache_t),intent(in)::cache
character(len=*),intent(in)::provenance
integer,intent(out)::status
integer::u,ios
status=gap_arithmetic
open(newunit=u,file='full_wire_global_gap_cells.bin',status='new', &
 access='stream',form='unformatted',action='write',iostat=ios)
if(ios/=0)return
call write_global_cell_snapshot(cache,u,provenance,status)
close(u,iostat=ios)
if(ios/=0)status=gap_arithmetic
end subroutine
subroutine write_global_cell_snapshot(cache,u,provenance,status)
type(bloch_gap_cache_t),intent(in)::cache
integer,intent(in)::u
character(len=*),intent(in)::provenance
integer,intent(out)::status
complex(dp),allocatable::a(:,:),t(:,:),inverse(:,:)
type(bloch_gap_cell_t),allocatable::cells(:)
character(len=16)::unit_access,unit_form
integer(int64)::unit_position
integer::ios,j,has_inverse
status=gap_invalid
inquire(unit=u,access=unit_access,form=unit_form,pos=unit_position,iostat=ios)
if(ios/=0)return
if(unit_access/='STREAM'.or.unit_form/='UNFORMATTED'.or.unit_position/=1_int64)return
if(storage_size(0)/=32.or.storage_size(0._dp)/=64)return
if(len(provenance)/=64)return
if(verify(provenance,'0123456789abcdefABCDEF')/=0)return
call export_bloch_gap_cells(cache,a,t,cells,inverse,status)
if(status/=gap_success)return
has_inverse=0
if(allocated(inverse))has_inverse=1
status=gap_arithmetic
write(u,iostat=ios)'8BKP_GAP_CELLS_V1',provenance,size(a,1),size(cells),has_inverse
if(ios/=0)return
write(u,iostat=ios)a,t
if(ios/=0)return
if(has_inverse==1)then
 write(u,iostat=ios)inverse
 if(ios/=0)return
endif
do j=1,size(cells)
 associate(c=>cells(j))
 write(u,iostat=ios)c%left,c%right,c%endpoint_lower,c%linear_penalty,c%trig_penalty, &
 c%penalty,c%lower,c%p_norm,c%q_norm,merge(1,0,c%trig_valid)
 end associate
 if(ios/=0)return
enddo
write(u,iostat=ios)'END_CELLS_V1'
if(ios/=0)return
flush(u,iostat=ios)
if(ios/=0)return
status=gap_success
end subroutine
! Install only after the complete authenticated payload passes consistency
! checks. On any error the previously loaded point/cell cache is untouched.
logical function matches_matrix_columns(u,matrix,column) result(matches)
integer,intent(in)::u
complex(dp),intent(in)::matrix(:,:)
complex(dp),intent(inout)::column(:)
integer::j,ios
matches=.false.
do j=1,size(matrix,2)
 read(u,iostat=ios)column
 if(ios/=0)return
 if(any(.not.ieee_is_finite(real(column,dp))).or.any(.not.ieee_is_finite(aimag(column))))return
 if(any(column/=matrix(:,j)))return
enddo
matches=.true.
end function

subroutine read_global_cell_snapshot(cache,u,provenance,a,t,max_cells,status,expected_inverse,require_inverse_key,replay_records)
type(bloch_gap_cache_t),optional,intent(inout)::cache
integer,intent(in)::u,max_cells
character(len=*),intent(in)::provenance
complex(dp),intent(in)::a(:,:),t(:,:)
integer,intent(out)::status
complex(dp),optional,intent(in)::expected_inverse(:,:)
logical,optional,intent(in)::require_inverse_key
type(bloch_gap_cell_t),optional,allocatable,intent(out)::replay_records(:)
complex(dp),allocatable::column(:),inverse(:,:)
type(bloch_gap_cell_t),allocatable::cells(:)
character(len=17)::magic
character(len=64)::identity
character(len=12)::trailer
character::extra
character(len=16)::unit_access,unit_form
integer(int64)::unit_position
integer::n,ncells,has_inverse,j,trig,ios
integer(int64)::bytes,count,base,width
real(dp)::fields(9)
status=gap_invalid
if(present(cache).eqv.present(replay_records))return
if(present(replay_records).and..not.present(expected_inverse))return
inquire(unit=u,access=unit_access,form=unit_form,pos=unit_position,iostat=ios)
if(ios/=0)return
if(unit_access/='STREAM'.or.unit_form/='UNFORMATTED'.or.unit_position/=1_int64)return
if(storage_size(0)/=32.or.storage_size(0._dp)/=64)return
if(len(provenance)/=64)return
if(verify(provenance,'0123456789abcdefABCDEF')/=0)return
if(max_cells<0.or.max_cells>100000)return
if(size(a,1)<1.or.size(a,2)/=size(a,1))return
if(any(shape(t)/=shape(a)))return
if(any(.not.ieee_is_finite(real(a,dp))).or.any(.not.ieee_is_finite(aimag(a))))return
if(any(.not.ieee_is_finite(real(t,dp))).or.any(.not.ieee_is_finite(aimag(t))))return
read(u,iostat=ios)magic,identity,n,ncells,has_inverse
if(ios/=0)return
if(magic/='8BKP_GAP_CELLS_V1'.or.identity/=provenance)return
if(n/=size(a,1).or.ncells<0.or.ncells>max_cells)return
if(has_inverse/=0.and.has_inverse/=1)return
! Supervised imports require the actual consumer key, including its absence.
! Legacy structural-only callers still rely on externally authenticated keys.
if(present(require_inverse_key))then
 if(require_inverse_key.and.((has_inverse==1).neqv.present(expected_inverse)))return
endif
if(present(expected_inverse))then
 if(has_inverse/=1)return
 if(any(shape(expected_inverse)/=shape(a)))return
 if(any(.not.ieee_is_finite(real(expected_inverse,dp))).or. &
    any(.not.ieee_is_finite(aimag(expected_inverse))))return
endif
base=105_int64+76_int64*ncells
width=32_int64+16_int64*has_inverse
count=int(n,int64)*int(n,int64)
if(count>(huge(count)-base)/width)return
inquire(unit=u,size=bytes,iostat=ios)
if(ios/=0)return
if(bytes/=base+width*count)return
allocate(column(n),cells(ncells),stat=ios)
if(ios/=0)then
 status=gap_arithmetic;return
endif
if(.not.matches_matrix_columns(u,a,column))return
if(.not.matches_matrix_columns(u,t,column))return
if(has_inverse==1)then
 if(present(expected_inverse))then
  if(.not.matches_matrix_columns(u,expected_inverse,column))return
 else
  allocate(inverse(n,n),stat=ios)
  if(ios/=0)then
   status=gap_arithmetic;return
  endif
  read(u,iostat=ios)inverse
  if(ios/=0)return
 endif
endif
do j=1,ncells
 associate(c=>cells(j))
 read(u,iostat=ios)c%left,c%right,c%endpoint_lower,c%linear_penalty,c%trig_penalty, &
 c%penalty,c%lower,c%p_norm,c%q_norm,trig
 if(ios/=0)return
 if(trig/=0.and.trig/=1)return
 fields=[c%left,c%right,c%endpoint_lower,c%linear_penalty,c%trig_penalty,c%penalty,c%lower,c%p_norm,c%q_norm]
 if(any(.not.ieee_is_finite(fields)))return
 if(c%left< -4._dp.or.c%right>4._dp.or.c%left>=c%right.or.any(fields(3:9)<0._dp))return
 c%valid=.true.;c%trig_valid=trig==1
 end associate
enddo
read(u,iostat=ios)trailer
if(ios/=0)return
if(trailer/='END_CELLS_V1')return
read(u,iostat=ios)extra
if(ios/=iostat_end)return
if(present(replay_records))then
 call move_alloc(cells,replay_records)
 status=gap_success
else if(present(expected_inverse))then
 call restore_bloch_gap_cells_conditional(cache,a,t,cells,status,expected_inverse)
else if(allocated(inverse))then
 call restore_bloch_gap_cells_conditional(cache,a,t,cells,status,inverse)
else
 call restore_bloch_gap_cells_conditional(cache,a,t,cells,status)
endif
end subroutine
subroutine write_global_cache_snapshot(cache,u,provenance,status)
type(bloch_gap_cache_t),intent(in)::cache
integer,intent(in)::u
character(len=*),intent(in)::provenance
integer,intent(out)::status
complex(dp),allocatable::a(:,:),t(:,:)
real(dp),allocatable::theta(:)
type(real_interval_t),allocatable::values(:)
call export_bloch_gap_cache(cache,a,t,theta,values,status)
if(status/=gap_success)return
call write_global_samples_snapshot(u,provenance,a,t,theta,values,status)
end subroutine

subroutine write_global_samples_snapshot(u,provenance,a,t,theta,values,status)
integer,intent(in)::u
character(len=*),intent(in)::provenance
complex(dp),intent(in)::a(:,:),t(:,:)
real(dp),intent(in)::theta(:)
type(real_interval_t),intent(in)::values(:)
integer,intent(out)::status
integer::ios
status=gap_invalid
if(len(provenance)/=64)return
if(verify(provenance,'0123456789abcdefABCDEF')/=0)return
if(size(theta)/=size(values))return
status=gap_arithmetic
write(u,iostat=ios)'8BKP_GAP_CACHE_V1',provenance,size(a,1),size(theta)
if(ios/=0)return
write(u,iostat=ios)a,t,theta,values%lo,values%hi
if(ios/=0)return
! This is the end of the payload, never a global-coverage success marker.
write(u,iostat=ios)'END_SNAPSHOT_V1'
if(ios/=0)return
flush(u,iostat=ios)
if(ios/=0)return
status=gap_success
end subroutine
! Parse an already externally authenticated native snapshot. Matching this
! caller identity is consistency checking, NOT authentication/certification.
! No cache installation occurs here; outputs remain unallocated on failure.
subroutine read_global_cache_snapshot(u,provenance,a,t,max_samples,theta,values,status)
integer,intent(in)::u,max_samples
character(len=*),intent(in)::provenance
complex(dp),intent(in)::a(:,:),t(:,:)
real(dp),allocatable,intent(out)::theta(:)
type(real_interval_t),allocatable,intent(out)::values(:)
integer,intent(out)::status
complex(dp),allocatable::column(:)
real(dp),allocatable::angles(:),lo(:),hi(:)
type(real_interval_t),allocatable::bounds(:)
character(len=len('8BKP_GAP_CACHE_V1'))::magic
character(len=64)::identity
character(len=len('END_SNAPSHOT_V1'))::trailer
character(len=1)::extra
integer::n,ns,j,ios
status=gap_invalid
if(len(provenance)/=64)return
if(verify(provenance,'0123456789abcdefABCDEF')/=0)return
if(max_samples<0.or.max_samples>100000)return
if(size(a,1)<1.or.size(a,2)/=size(a,1))return
if(any(shape(t)/=shape(a)))return
if(any(.not.ieee_is_finite(real(a,dp))).or.any(.not.ieee_is_finite(aimag(a))))return
if(any(.not.ieee_is_finite(real(t,dp))).or.any(.not.ieee_is_finite(aimag(t))))return
read(u,iostat=ios)magic,identity,n,ns
if(ios/=0)return
if(magic/='8BKP_GAP_CACHE_V1'.or.identity/=provenance)return
if(n/=size(a,1).or.ns<0.or.ns>max_samples)return
allocate(column(n),angles(ns),lo(ns),hi(ns),bounds(ns),stat=ios)
if(ios/=0)then
 status=gap_arithmetic;return
endif
if(.not.matches_matrix_columns(u,a,column))return
if(.not.matches_matrix_columns(u,t,column))return
read(u,iostat=ios)angles,lo,hi
if(ios/=0)return
read(u,iostat=ios)trailer
if(ios/=0)return
if(trailer/='END_SNAPSHOT_V1')return
read(u,iostat=ios)extra
if(ios/=iostat_end)return
if(any(.not.ieee_is_finite(angles)).or.any(abs(angles)>4._dp))return
if(any(.not.ieee_is_finite(lo)).or.any(.not.ieee_is_finite(hi)))return
if(any(lo<0._dp).or.any(lo>hi))return
do j=1,ns
 if(any(angles(1:j-1)==angles(j)))return
 bounds(j)=real_interval_t(lo(j),hi(j))
enddo
call move_alloc(angles,theta);call move_alloc(bounds,values)
status=gap_success
end subroutine
! Only call on the private staged payload AFTER independent manifest pins and
! producer provenance have been verified by the supervisor. No CLI activation.
subroutine restore_verified_global_cache_snapshot(cache,u,provenance,a,t,max_samples,status)
type(bloch_gap_cache_t),intent(inout)::cache
integer,intent(in)::u,max_samples
character(len=*),intent(in)::provenance
complex(dp),intent(in)::a(:,:),t(:,:)
integer,intent(out)::status
real(dp),allocatable::theta(:)
type(real_interval_t),allocatable::values(:)
call read_global_cache_snapshot(u,provenance,a,t,max_samples,theta,values,status)
if(status/=gap_success)return
call restore_bloch_gap_cache(cache,a,t,theta,values,status)
end subroutine
! Supervisor-only untrusted candidate handoff, never authentication by env.
subroutine global_anchor_reuse_request(requested,status)
logical,intent(out)::requested
integer,intent(out)::status
character(len=4096)::filename
character(len=64)::identity
integer::fs,ids,fl,idl
requested=.false.;status=gap_invalid
call get_environment_variable('FULL_WIRE_GAP_ANCHOR_RESUME',filename,length=fl,status=fs)
call get_environment_variable('FULL_WIRE_GAP_ANCHOR_RESUME_ID',identity,length=idl,status=ids)
if(fs==1.and.ids==1)then
 status=gap_success;return
endif
if(fs/=0.or.ids/=0)return
if(fl<1.or.fl>len(filename).or.idl/=64)return
if(verify(identity,'0123456789abcdefABCDEF')/=0)return
requested=.true.;status=gap_success
end subroutine
subroutine load_supervised_global_anchor(expected_n,inverse,status)
integer,intent(in)::expected_n
complex(dp),allocatable,intent(out)::inverse(:,:)
integer,intent(out)::status
character(len=4096)::filename
character(len=64)::identity
logical::requested
integer::u,ios
call global_anchor_reuse_request(requested,status)
if(status/=gap_success)return
status=gap_invalid
if(.not.requested)return
call get_environment_variable('FULL_WIRE_GAP_ANCHOR_RESUME',filename,status=ios)
if(ios/=0)return
call get_environment_variable('FULL_WIRE_GAP_ANCHOR_RESUME_ID',identity,status=ios)
if(ios/=0)return
open(newunit=u,file=trim(filename),status='old',access='stream',form='unformatted',action='read',iostat=ios)
if(ios/=0)return
call read_global_anchor_snapshot(u,identity,expected_n,inverse,status)
close(u)
end subroutine
! Supervisor-only handoff. These variables are NOT proof of provenance:
! only the Python verifier may supply them after independent pin verification.
subroutine load_supervised_global_cache(cache,a,t,max_samples,status)
type(bloch_gap_cache_t),intent(inout)::cache
complex(dp),intent(in)::a(:,:),t(:,:)
integer,intent(in)::max_samples
integer,intent(out)::status
real(dp),allocatable::theta(:)
type(real_interval_t),allocatable::values(:)
call read_supervised_global_samples(a,t,max_samples,theta,values,status)
if(status/=gap_success.or..not.allocated(theta))return
call restore_bloch_gap_cache(cache,a,t,theta,values,status)
end subroutine

subroutine read_supervised_global_samples(a,t,max_samples,theta,values,status)
complex(dp),intent(in)::a(:,:),t(:,:)
integer,intent(in)::max_samples
real(dp),allocatable,intent(out)::theta(:)
type(real_interval_t),allocatable,intent(out)::values(:)
integer,intent(out)::status
character(len=4096)::filename
character(len=64)::identity
integer::file_status,id_status,file_length,id_length,u,ios
status=gap_invalid
call get_environment_variable('FULL_WIRE_GAP_RESUME',filename,length=file_length,status=file_status)
call get_environment_variable('FULL_WIRE_GAP_RESUME_ID',identity,length=id_length,status=id_status)
if(file_status==1.and.id_status==1)then
 status=gap_success;return
endif
if(file_status/=0.or.id_status/=0)return
if(file_length<1.or.file_length>len(filename).or.id_length/=64)return
open(newunit=u,file=filename(1:file_length),status='old',access='stream',form='unformatted', &
 action='read',iostat=ios)
if(ios/=0)return
call read_global_cache_snapshot(u,identity,a,t,max_samples,theta,values,status)
close(u)
end subroutine
! Environment is a supervisor handoff, never authentication by itself.
subroutine global_cell_reuse_request(requested,status)
logical,intent(out)::requested
integer,intent(out)::status
character(len=4096)::filename
character(len=64)::identity
integer::fs,ids,fl,idl
requested=.false.;status=gap_invalid
call get_environment_variable('FULL_WIRE_GAP_CELLS',filename,length=fl,status=fs)
call get_environment_variable('FULL_WIRE_GAP_CELLS_ID',identity,length=idl,status=ids)
if(fs==1.and.ids==1)then
 status=gap_success;return
endif
if(fs/=0.or.ids/=0)return
if(fl<1.or.fl>len(filename).or.idl/=64)return
if(verify(identity,'0123456789abcdefABCDEF')/=0)return
requested=.true.;status=gap_success
end subroutine
! Only after independent Python pin verification/private staging and loading
! the current point operator and actual optional relative inverse candidate.
subroutine load_supervised_global_cells(cache,a,t,max_cells,status,inverse,replay_records)
type(bloch_gap_cache_t),optional,intent(inout)::cache
complex(dp),intent(in)::a(:,:),t(:,:)
integer,intent(in)::max_cells
integer,intent(out)::status
complex(dp),optional,intent(in)::inverse(:,:)
type(bloch_gap_cell_t),optional,allocatable,intent(out)::replay_records(:)
character(len=4096)::filename
character(len=64)::identity
logical::requested
integer::u,ios
call global_cell_reuse_request(requested,status)
if(status/=gap_success.or..not.requested)return
status=gap_invalid
call get_environment_variable('FULL_WIRE_GAP_CELLS',filename,status=ios)
if(ios/=0)return
call get_environment_variable('FULL_WIRE_GAP_CELLS_ID',identity,status=ios)
if(ios/=0)return
open(newunit=u,file=trim(filename),status='old',access='stream',form='unformatted',action='read',iostat=ios)
if(ios/=0)return
call read_global_cell_snapshot(cache,u,identity,a,t,max_cells,status, &
 expected_inverse=inverse,require_inverse_key=.true.,replay_records=replay_records)
close(u)
end subroutine
end module

! Periodic spectrum of exactly the approved finite-chain blocks; sampled only.
program full_wire_bloch_samples
use full_wire_gap_cost_progress,only:append_verified_global_point,report_point_stage,point_cost_unit,point_cost_started, &
  read_planned_global_phase,global_cell_reuse_request,load_supervised_global_cells,run_global_gap_stages,save_global_cell_snapshot,write_global_cache_snapshot,load_supervised_global_cache,build_global_relative_anchor,write_global_anchor_snapshot,global_anchor_reuse_request,load_supervised_global_anchor,write_joint_record, &
  read_supervised_global_samples,write_global_samples_snapshot,read_global_cache_snapshot, &
  run_authenticated_gap_replay,read_global_cell_snapshot
use definitions,only:dp,pi_dp,simulation_config,validate_semantic
use input_parser,only:read_config
use full_wire_blocks_experimental,only:build_full_wire_blocks
use finite_chain_selected_green,only:sample_chain_bloch_spectrum
use pfaffian,only:lattice_trim_log_candidate
use hermitian_gap_bounds,only:gap_arithmetic,enclose_bloch_global_gap,enclose_bloch_lipschitz_bound,enclose_bloch_point_gap,bloch_gap_cache_t,bloch_gap_cell_t,gap_success,gap_unresolved
use omp_lib,only:omp_get_wtime
use outward_intervals,only:real_interval_t
use,intrinsic::ieee_arithmetic,only:ieee_is_finite,ieee_next_after
implicit none
type(simulation_config)::cfg
complex(dp),allocatable::a(:,:),t(:,:),relative_inverse(:,:)
real(dp),allocatable::k(:),theta(:),values(:,:),reference_cb(:),joint_means(:,:)
real(dp)::pitch,alpha,gap,negative,positive,append_theta
type(real_interval_t)::global_gap
type(real_interval_t),allocatable::append_values(:)
real(dp),allocatable::append_angles(:)
type(bloch_gap_cache_t)::global_cache
type(bloch_gap_cell_t),allocatable::replay_cells(:)
real(dp),parameter::zero_guard=1e-10_dp
integer::anchor_attempts,joint_sites,joint_bounds(2,3),joint_status,joint_unit,joint_io
real(dp)::joint_energy(1),joint_eta,joint_residual
logical::relative_mode,anchor_reuse
integer::nk,j,st,u,candidate,signs(2),gap_budget,evaluations,total_new,new_limit,parse_status,snapshot_unit,snapshot_status,env_status,env_length
real(dp)::logs(2),gaps(2)
logical::trim_mode,reference_mode,global_gap_mode,cost_mode,append_mode,joint_mode,joint_exists
real(dp)::started,global_started,global_wall_seconds
character(len=96)::option
character(len=64)::provenance
real(dp),allocatable::planned_phase
logical::snapshot_enabled,cell_reuse,read_only_replay
if(command_argument_count()==1)then
 call token(1,option)
 if(trim(option)=='--test-joint-stages')then
  call test_joint_stages()
  call test_resumed_sample_append()
  call test_read_only_replay()
  stop
 endif
endif
if(command_argument_count()<3)error stop 'expected: pitch_A alpha_eVA k1_Ainv [k2_Ainv ...] or --global-gap=<integer_budget> [soft_wall_seconds]'
call real_arg(1,pitch);call real_arg(2,alpha)
snapshot_enabled=.false.
call token(3,option)
joint_mode=index(trim(option),'--joint-gap=')==1
if(joint_mode.and.command_argument_count()/=13)error stop 'joint mode requires 13 arguments'
trim_mode=command_argument_count()==3.and.trim(option)=='--trim-candidate'
reference_mode=command_argument_count()==3.and.trim(option)=='--normal-reference'
global_gap_mode=(command_argument_count()==3.or.command_argument_count()==4).and. &
  index(trim(option),'--global-gap=')==1
if(joint_mode)global_gap_mode=.true.
cost_mode=command_argument_count()==3.and.trim(option)=='--gap-cost'
append_mode=command_argument_count()==4.and.trim(option)=='--append-gap-point'
relative_mode=.false.;anchor_attempts=0
call get_environment_variable('FULL_WIRE_GAP_ANCHOR_SOLVES',option,length=env_length,status=env_status)
if(env_status/=1)then
 if(env_status/=0.or.env_length/=1.or.option(1:1)/='1')error stop 'anchor solve flag must be exactly 1'
 if(.not.global_gap_mode)error stop 'anchor solve requires global-gap mode'
 relative_mode=.true.
endif
call global_cell_reuse_request(cell_reuse,st)
if(st/=gap_success)error stop 'invalid supervised cell pair'
if(cell_reuse)then
 if(.not.global_gap_mode)error stop 'cell reuse requires global-gap mode'
 call get_environment_variable('FULL_WIRE_GAP_RESUME',length=env_length,status=env_status)
 if(env_status/=0.or.env_length<1)error stop 'cell reuse requires verified operator cache'
 call get_environment_variable('FULL_WIRE_GAP_RESUME_ID',length=env_length,status=env_status)
 if(env_status/=0.or.env_length/=64)error stop 'cell reuse requires cache identity'
endif
call global_anchor_reuse_request(anchor_reuse,st)
if(st/=gap_success)error stop 'invalid supervised anchor pair'
if(anchor_reuse)then
 if(.not.global_gap_mode.or.relative_mode)error stop 'anchor reuse requires global mode and excludes a fresh solve'
 relative_mode=.true.
 ! Existing cache reader binds exact current A/T before R may be used.
 call get_environment_variable('FULL_WIRE_GAP_RESUME',length=env_length,status=env_status)
 if(env_status/=0.or.env_length<1)error stop 'anchor reuse requires verified operator cache'
 call get_environment_variable('FULL_WIRE_GAP_RESUME_ID',length=env_length,status=env_status)
 if(env_status/=0.or.env_length/=64)error stop 'anchor reuse requires cache identity'
endif
call get_environment_variable('FULL_WIRE_GAP_READ_ONLY_REPLAY',option,length=env_length,status=env_status)
read_only_replay=env_status/=1
if(read_only_replay)then
 if(env_status/=0.or.env_length/=1.or.option(1:1)/='1')error stop 'invalid read-only replay flag'
 if(.not.global_gap_mode.or.joint_mode.or..not.anchor_reuse.or..not.cell_reuse) &
  error stop 'read-only replay requires global mode, reused anchor and reused cells'
endif
call read_planned_global_phase(planned_phase,st)
if(st/=gap_success)error stop 'invalid planned global phase'
if(allocated(planned_phase))then
 if(.not.global_gap_mode.or..not.anchor_reuse)error stop 'planned phase requires global mode and reused anchor'
endif
call token(3,option)
if(global_gap_mode)then
 if(joint_mode)then
  call global_gap_budget('--global-gap='//trim(option(13:)),gap_budget)
  call integer_arg(5,joint_sites)
  do j=1,3
   call integer_arg(4+2*j,joint_bounds(1,j))
   call integer_arg(5+2*j,joint_bounds(2,j))
  enddo
  if(joint_sites<1.or.any(joint_bounds<1).or.any(joint_bounds>joint_sites)) &
   error stop 'invalid joint regions'
  if(any(joint_bounds(1,:)>joint_bounds(2,:)))error stop 'invalid joint regions'
  call real_arg(12,joint_energy(1));call real_arg(13,joint_eta)
  if(joint_eta<=0._dp)error stop 'invalid joint eta'
 else
  call global_gap_budget(trim(option),gap_budget)
 endif
 new_limit=gap_budget
 call get_environment_variable('FULL_WIRE_GAP_MAX_NEW',option,length=env_length,status=env_status)
 if(env_status/=1)then
  if(env_status/=0.or.env_length<1.or.env_length>6)error stop 'invalid new solve limit'
  if(verify(trim(option),'0123456789')/=0)error stop 'invalid new solve limit'
  read(option,*,iostat=parse_status)new_limit
  if(parse_status/=0)error stop 'invalid new solve limit'
  if(new_limit<0.or.new_limit>gap_budget)error stop 'invalid new solve limit'
 endif
 if(read_only_replay.and.new_limit/=0)error stop 'read-only replay requires zero new phases'
 ! Reused R may accompany one explicitly budgeted point. A fresh R solve
 ! retains the zero-point budget; no unbounded relative continuation is enabled.
 if(relative_mode.and.new_limit/=0)then
  if(.not.anchor_reuse.or.new_limit/=1) &
   error stop 'relative point budget requires reused anchor and at most one new point'
  if(.not.allocated(planned_phase))error stop 'one-point relative mode requires planned phase'
 endif
 if(allocated(planned_phase).and.new_limit/=1)error stop 'planned phase requires one new point budget'
 call get_environment_variable('FULL_WIRE_GAP_PROVENANCE',provenance,length=env_length,status=env_status)
 if(env_status/=1)then
  if(env_status/=0.or.env_length/=64)error stop 'invalid snapshot provenance digest'
  if(verify(provenance,'0123456789abcdefABCDEF')/=0)error stop 'invalid snapshot provenance digest'
  snapshot_enabled=.true.
 endif
 if(relative_mode.and..not.snapshot_enabled.and..not.read_only_replay)error stop 'relative anchor requires snapshot provenance'
 if(joint_mode.and..not.snapshot_enabled)error stop 'joint mode requires provenance'
 if(read_only_replay.and.snapshot_enabled)error stop 'read-only replay cannot publish snapshots'
 if(joint_mode)then
  inquire(file='full_wire_joint_gap_ldos.dat',exist=joint_exists)
  if(joint_exists)error stop 'joint output already exists'
  inquire(file='full_wire_global_gap.dat',exist=joint_exists)
  if(joint_exists)error stop 'joint journal already exists'
 endif
 global_wall_seconds=30._dp
 if(command_argument_count()==4.or.joint_mode)call real_arg(4,global_wall_seconds)
 if(global_wall_seconds<=0._dp.or.global_wall_seconds>86400._dp) &
   error stop 'global-gap soft wall seconds must be positive and at most 86400' 
endif
if(append_mode)then
 call real_arg(4,append_theta)
 if(abs(append_theta)>4._dp)error stop 'append theta must lie within [-4,4]'
 call get_environment_variable('FULL_WIRE_GAP_MAX_NEW',option,length=env_length,status=env_status)
 if(env_status/=0.or.env_length/=1.or.trim(option)/='1')error stop 'append requires explicit new-point limit 1'
 call get_environment_variable('FULL_WIRE_GAP_RESUME',length=env_length,status=env_status)
 if(env_status/=0.or.env_length<1.or.env_length>4096)error stop 'append requires supervised cache path'
 call get_environment_variable('FULL_WIRE_GAP_RESUME_ID',provenance,length=env_length,status=env_status)
 if(env_status/=0.or.env_length/=64)error stop 'append requires supervised cache identity'
 if(verify(provenance,'0123456789abcdefABCDEF')/=0)error stop 'invalid append cache identity'
 call get_environment_variable('FULL_WIRE_GAP_PROVENANCE',provenance,length=env_length,status=env_status)
 if(env_status/=0.or.env_length/=64)error stop 'append requires output provenance'
 if(verify(provenance,'0123456789abcdefABCDEF')/=0)error stop 'invalid append output provenance'
endif
if(pitch<=0.or.alpha<0)error stop 'invalid Bloch geometry/operator'
nk=command_argument_count()-2
if(trim_mode.or.reference_mode.or.global_gap_mode.or.cost_mode.or.append_mode)nk=0
allocate(k(nk),theta(nk))
do j=1,nk
call real_arg(j+2,k(j));theta(j)=k(j)*pitch
enddo
if(any(.not.ieee_is_finite(theta)).or.any(abs(theta)>pi_dp))error stop 'k outside first longitudinal Brillouin zone'
global_started=omp_get_wtime()
call read_config(cfg);call validate_semantic(cfg,'topologicalAnalysis')
call build_full_wire_blocks(cfg,alpha,pitch,a,t,st,reference_cb)
if(st/=0)error stop 'finite-wire blocks failed'
if(append_mode)then
 call read_supervised_global_samples(a,t,100000,append_angles,append_values,st)
 if(st/=gap_success.or..not.allocated(append_angles))error stop 'verified append cache resume failed'
 ! Reserve exclusive outputs before the sole possible physical attempt.
 open(newunit=u,file='full_wire_gap_point.dat',status='new',iostat=st)
 if(st/=0)error stop 'append output already exists or unavailable'
 open(newunit=snapshot_unit,file='full_wire_global_gap_cache.bin',status='new', &
   access='stream',form='unformatted',action='write',iostat=snapshot_status)
 if(snapshot_status/=0)then
  close(u,status='delete');error stop 'append cache output already exists or unavailable'
 endif
 write(u,'(A)')'# isolated certified point append; no global gap or Majorana claim'
 write(u,'(A,1X,ES24.16E3)')'# theta_rad=',append_theta
 write(u,'(A)')'# new_point_limit=1 anchor_point_attempts=0; incomplete until final status'
 flush(u,iostat=parse_status)
 if(parse_status/=0)then
  close(snapshot_unit,status='delete');close(u,status='delete')
  error stop 'append header flush failed before point attempt'
 endif
 call append_verified_global_point(a,t,append_theta,1,append_angles,append_values,total_new,st)
 write(u,'(A,I0)')'# total_new_point_attempts=',total_new
 write(u,'(A,I0)')'# total_physical_point_attempts_including_anchor=',total_new
 write(u,'(A,I0)')'# point_status=',st
 flush(u)
 call write_global_samples_snapshot(snapshot_unit,provenance,a,t,append_angles,append_values,snapshot_status)
 close(snapshot_unit,iostat=parse_status)
 if(snapshot_status==gap_success.and.parse_status/=0)snapshot_status=gap_arithmetic
 write(u,'(A,I0)')'# cache_snapshot_status=',snapshot_status
 flush(u,iostat=parse_status)
 if(parse_status/=0)then
  close(u);error stop 'append result flush failed'
 endif
 close(u,iostat=parse_status)
 if(parse_status/=0)error stop 'append result close failed' 
 if(st/=gap_success.or.snapshot_status/=gap_success)error stop 'point append or persistence failed'
 stop
endif
if(cost_mode)then
 open(newunit=u,file='full_wire_gap_cost.dat',status='replace')
 write(u,'(A)')'# timing diagnostic only; no global-gap or Majorana certificate; incomplete unless both phase rows exist'
 write(u,*)pitch,alpha,size(a,1)
 write(u,*)cfg%bdg%mu,cfg%bdg%delta_0,cfg%bdg%B_vec,cfg%bdg%g_factor
 flush(u)
 started=omp_get_wtime()
 call enclose_bloch_lipschitz_bound(t,global_gap,st)
 write(u,*)'lipschitz',omp_get_wtime()-started,st,global_gap%lo,global_gap%hi
 flush(u)
 if(st/=gap_success)then
  close(u);error stop 'Lipschitz timing stage failed'
 endif
 started=omp_get_wtime()
 point_cost_unit=u;point_cost_started=started
 call enclose_bloch_point_gap(a,t,0._dp,global_gap,st,report_point_stage)
 write(u,*)'point_zero',omp_get_wtime()-started,st,global_gap%lo,global_gap%hi
 close(u)
 if(st/=gap_success)error stop 'point timing stage failed'
 stop
endif
if(reference_mode)then
 open(newunit=u,file='normal_wire_reference.dat',status='replace')
 write(u,'(A)')'# pitch_A alpha_eVA full_Nambu_dimension; unchanged experimental finite-wire blocks'
 write(u,*)pitch,alpha,size(a,1)
 write(u,'(A)')'# actual_mu_eV delta_eV actual_Bx_T actual_By_T actual_Bz_T g_factor'
 write(u,*)cfg%bdg%mu,cfg%bdg%delta_0,cfg%bdg%B_vec,cfg%bdg%g_factor
 write(u,'(A)')'# Gamma CB reference uses B=0; absolute energy_eV and actual_mu_minus_reference_eV'
 do j=1,size(reference_cb)
 write(u,*)reference_cb(j),cfg%bdg%mu-reference_cb(j)
 enddo
 write(u,'(A)')'# metadata only; no mu shift, field retuning, phase or Majorana acceptance applied'
 close(u)
 stop
endif
if(global_gap_mode)then
 ! Saved samples may exceed this run's logical visit budget; retain them all.
 ! The reader keeps its independent hard sample bound and exact A/T checks.
 if(read_only_replay)then
  call read_supervised_global_samples(a,t,100000,append_angles,append_values,st)
  if(st/=gap_success.or..not.allocated(append_angles))error stop 'verified replay samples failed'
 else
  call load_supervised_global_cache(global_cache,a,t,100000,st)
  if(st/=gap_success)error stop 'verified cache resume failed'
 endif
 if(joint_mode.or.read_only_replay)then
  open(newunit=u,file='full_wire_global_gap.dat',status='new',iostat=joint_io)
  if(joint_io/=0)error stop 'joint journal open failed'
 else
  open(newunit=u,file='full_wire_global_gap.dat',status='replace')
 endif
 write(u,'(A)')'# pitch_A alpha_eVA full_Nambu_dimension evaluation_budget; exact existing FD2 finite-wire blocks'
 write(u,*)pitch,alpha,size(a,1),gap_budget
 write(u,'(A)')'# mu_eV delta_eV Bx_T By_T Bz_T g_factor; conventional full-vector Zeeman'
 write(u,*)cfg%bdg%mu,cfg%bdg%delta_0,cfg%bdg%B_vec,cfg%bdg%g_factor
 write(u,'(A)')'# requested scope: full theta[-pi,pi] for this pitch_A; enclosure domain [-4,4] contains it; FD order 2'
 write(u,'(A)')'# INCOMPLETE until final status: sample rows alone do not certify a global gap'
 write(u,'(A)')'# sample evaluation theta_rad point_gap_lower_eV point_gap_upper_eV'
 flush(u)
 write(u,'(A,1X,ES24.16E3)')'# soft wall seconds (checked between stages, includes setup):',global_wall_seconds
 write(u,'(A)')'# hard timeout requires external runner; a point/stage cannot be interrupted here'
 write(u,'(A)')'# stage budget status visited cache_hits total_new_point_attempts elapsed_seconds'
 write(u,'(A)')'# cell left right endpoint_lower linear_penalty trig_penalty chosen_penalty lower Pnorm Qnorm trig_valid'
 flush(u)
 if(relative_mode.and..not.anchor_reuse)then
  if(omp_get_wtime()-global_started>=global_wall_seconds)error stop 'soft wall exhausted before anchor'
  write(u,'(A)')'# separate anchor solve limit=1 theta_rad=0; not included in point-attempt limit'
  write(u,'(A)')'# anchor_point_attempts_started=1'
  flush(u)
  call build_global_relative_anchor(a,t,1,relative_inverse,anchor_attempts,st)
  write(u,'(A,I0,A,I0)')'# anchor_point_attempts=',anchor_attempts,' status=',st
  flush(u)
  if(st/=gap_success)then
   write(u,'(A,I0)')'# total_physical_point_attempts_including_anchor=',anchor_attempts
   flush(u)
   close(u);error stop 'relative anchor candidate unavailable'
  endif
  open(newunit=snapshot_unit,file='full_wire_global_anchor.bin',status='new', &
    access='stream',form='unformatted',action='write',iostat=snapshot_status)
  if(snapshot_status==0)then
   call write_global_anchor_snapshot(relative_inverse,snapshot_unit,provenance,snapshot_status)
   close(snapshot_unit,iostat=parse_status)
   if(snapshot_status==0.and.parse_status/=0)snapshot_status=gap_arithmetic
  endif
  write(u,'(A,I0)')'# anchor_snapshot_status=',snapshot_status
  flush(u)
  if(snapshot_status/=gap_success)then
   write(u,'(A,I0)')'# total_physical_point_attempts_including_anchor=',anchor_attempts
   close(u);error stop 'anchor candidate persistence failed'
  endif
 else if(anchor_reuse)then
  call load_supervised_global_anchor(size(a,1),relative_inverse,st)
  write(u,'(A,I0)')'# anchor_reuse_status=',st
  write(u,'(A)')'# anchor_point_attempts=0 reused_candidate=T; residual verification remains mandatory'
  flush(u)
  if(st/=gap_success)then
   close(u);error stop 'supervised anchor reuse failed'
  endif
 endif
 if(read_only_replay)then
  call load_supervised_global_cells(a=a,t=t,max_cells=100000,status=st,inverse=relative_inverse,replay_records=replay_cells)
 else
  call load_supervised_global_cells(global_cache,a,t,100000,st,relative_inverse)
 endif
 if(cell_reuse)then
  write(u,'(A,I0)')'# cell_reuse_status=',st
  flush(u)
 endif
 if(st/=gap_success)then
  close(u);error stop 'supervised cell reuse failed'
 endif
 if(read_only_replay)then
  if(.not.allocated(replay_cells))error stop 'verified replay cells absent'
  if(omp_get_wtime()-global_started>=global_wall_seconds)error stop 'soft wall exhausted before read-only replay'
  call run_authenticated_gap_replay(a,t,relative_inverse,append_angles,append_values,replay_cells, &
   gap_budget,u,global_gap,evaluations,st,total_new)
 else if(joint_mode)then
  call run_global_gap_stages(a,t,gap_budget,global_wall_seconds,global_started,u, &
   global_gap,evaluations,st,total_new,global_cache,new_limit,relative_inverse,planned_phase, &
   joint_sites,joint_bounds,joint_energy,joint_eta,joint_means,joint_residual,joint_status)
  if(st==gap_success.and.joint_status==0)then
   open(newunit=joint_unit,file='full_wire_joint_gap_ldos.dat',status='new',action='write',iostat=joint_io)
   if(joint_io/=0)error stop 'joint output open failed'
   call write_joint_record(joint_unit,joint_sites,joint_bounds,joint_energy,joint_eta, &
     joint_means,global_gap,joint_residual,joint_status,joint_io)
   if(joint_io==0)write(joint_unit,'(A,A)',iostat=joint_io)'# claimed_context_sha256 ',provenance
   if(joint_io==0)write(joint_unit,'(A,2(1X,ES24.16E3))',iostat=joint_io) &
     '# pitch_A alpha_eVA',pitch,alpha
   if(joint_io==0)write(joint_unit,'(A,6(1X,ES24.16E3))',iostat=joint_io) &
     '# mu_eV delta_eV Bx_T By_T Bz_T g_factor',cfg%bdg%mu,cfg%bdg%delta_0,cfg%bdg%B_vec,cfg%bdg%g_factor
   if(joint_io/=0)then
    close(joint_unit,status='delete')
    error stop 'joint output write failed'
   endif
   close(joint_unit,iostat=joint_io)
   if(joint_io/=0)error stop 'joint output close failed'
  endif
 else
  call run_global_gap_stages(a,t,gap_budget,global_wall_seconds,global_started,u, &
   global_gap,evaluations,st,total_new,global_cache,new_limit,relative_inverse,planned_phase)
 endif
 write(u,'(A,I0)')'# total_physical_point_attempts_including_anchor=',total_new+anchor_attempts
 if(snapshot_enabled)then
  open(newunit=snapshot_unit,file='full_wire_global_gap_cache.bin',status='new', &
    access='stream',form='unformatted',action='write',iostat=snapshot_status)
  if(snapshot_status==0)then
   call write_global_cache_snapshot(global_cache,snapshot_unit,provenance,snapshot_status)
   close(snapshot_unit)
  endif
  write(u,'(A,I0)')'# cache_snapshot_status=',snapshot_status
  call save_global_cell_snapshot(global_cache,provenance,snapshot_status)
  write(u,'(A,I0)')'# cell_snapshot_status=',snapshot_status
 endif
 write(u,'(A,I0)')'# total_new_point_attempts=',total_new
 write(u,'(A,I0,A,I0)')'# status=',st,' evaluations=',evaluations
 if(st==gap_success)then
  write(u,'(A,2(1X,ES24.16E3))')'# certified finite-difference gap interval_eV:',global_gap%lo,global_gap%hi
  if(global_gap%lo>0.0_dp)then
   write(u,'(A)')'# positive global finite-difference gap established; enclosure covers the full requested theta[-pi,pi]'
  else
   write(u,'(A)')'# global finite-difference gap enclosed; lower bound is not positive'
  endif
 else if(st==gap_unresolved)then
  write(u,'(A)')'# unresolved: point budget, soft wall limit, or subdivision stall; no gap interval claim'
 else
  write(u,'(A)')'# enclosure failed; no gap interval claim'
 endif
 write(u,'(A)')'# scope: periodic FD2 model only; no continuum or Majorana claim'
 close(u)
 stop
endif
if(trim_mode)then
 call lattice_trim_log_candidate(a,t,candidate,signs,logs,gaps,st)
 if(st/=0)error stop 'logarithmic TRIM candidate unresolved'
 open(newunit=u,file='wire_trim_candidate.dat',status='replace')
 write(u,'(A)')'# pitch_A alpha_eVA full_Nambu_dimension TRIM_candidate; same finite-wire FD2 blocks'
 write(u,*)pitch,alpha,size(a,1),candidate
 write(u,'(A)')'# mu_eV delta_eV Bx_T By_T Bz_T g_factor; conventional full-vector Zeeman'
 write(u,*)cfg%bdg%mu,cfg%bdg%delta_0,cfg%bdg%B_vec,cfg%bdg%g_factor
 write(u,'(A)')'# theta Pfaffian_sign log_abs_Pfaffian_numeric_eV endpoint_gap_eV'
 do j=1,2
 write(u,*)real(j-1,dp)*pi_dp,signs(j),logs(j),gaps(j)
 enddo
 write(u,'(A)')'# checked TRIM candidate only; global gap/continuum/Majorana acceptance NOT established'
 close(u)
 stop
endif
call sample_chain_bloch_spectrum(a,t,theta,values,st)
if(st/=0)error stop 'sampled Bloch eigensolve failed'
if(any(minval(values,dim=1)>0).or.any(maxval(values,dim=1)<0))error stop 'missing Nambu energy branches'
open(newunit=u,file='periodic_wire_samples.dat',status='replace')
write(u,'(A)')'# pitch_A alpha_eVA full_Nambu_dimension sample_count; same FD2 onsite/hopping as finite wire'
write(u,*)pitch,alpha,size(values,1),nk
write(u,'(A)')'# mu_eV delta_eV Bx_T By_T Bz_T g_factor; conventional full-vector Zeeman'
write(u,*)cfg%bdg%mu,cfg%bdg%delta_0,cfg%bdg%B_vec,cfg%bdg%g_factor
write(u,'(A)')'# k_Ainv theta gap_to_zero_eV nearest_negative_eV nearest_positive_eV '// &
 'negative_count unresolved_count zero_guard_eV'
do j=1,nk
 gap=minval(abs(values(:,j)))
 negative=maxval(values(:,j),mask=values(:,j)<=0)
 positive=minval(values(:,j),mask=values(:,j)>=0)
 write(u,*)k(j),theta(j),gap,negative,positive, &
 count(values(:,j)<-zero_guard),count(abs(values(:,j))<=zero_guard),zero_guard
enddo
write(u,'(A)')'# all eigenvalues solved at each listed k; sampled gap is not global gap, topology or Majorana acceptance'
close(u)
contains
subroutine test_joint_stages()
complex(dp)::aa(1,1),tt(1,1),inverse(1,1)
real(dp),allocatable::rho(:,:)
real(dp)::res
type(real_interval_t)::g
integer::unit,stat,ng,attempts,combined,bounds(2,3)
integer::record_unit,write_status
character(len=512)::line
logical::saw_sample,saw_cell,saw_stage,saw_joint
aa=1;tt=.1_dp;bounds=reshape([1,1,2,2,1,2],[2,3])
open(newunit=unit,status='scratch',action='readwrite')
call run_global_gap_stages(aa,tt,3,1._dp,omp_get_wtime()-2._dp,unit,g,ng,stat,attempts, &
  joint_sites=2,joint_bounds=bounds,joint_energies=[0._dp],joint_eta=.1_dp, &
  joint_means=rho,joint_residual=res,joint_status=combined)
if(stat/=gap_unresolved.or.allocated(rho))error stop 'expired joint stage published'
call run_global_gap_stages(aa,tt,3,5._dp,omp_get_wtime(),unit,g,ng,stat,attempts, &
  joint_sites=2,joint_bounds=bounds,joint_energies=[0._dp],joint_eta=.1_dp, &
  joint_means=rho,joint_residual=res,joint_status=combined)
if(stat/=gap_success.or.combined/=0.or..not.allocated(rho))error stop 'joint stage failed'
if(g%lo<=0._dp)error stop 'joint gap not positive'
open(newunit=record_unit,status='scratch',action='readwrite')
call write_joint_record(record_unit,2,bounds,[0._dp],.1_dp,rho,g,res,combined,write_status)
if(write_status/=0)error stop 'joint record write failed'
rewind(record_unit);read(record_unit,'(A)',iostat=stat)line
if(stat/=0.or.index(line,'# scope:')/=1)error stop 'joint record absent'
close(record_unit)
rewind(unit);saw_sample=.false.;saw_cell=.false.;saw_stage=.false.;saw_joint=.false.
do
 read(unit,'(A)',iostat=stat)line
 if(stat/=0)exit
 if(index(line,'sample ')==1)saw_sample=.true.
 if(index(line,'# evaluated_cell')==1)saw_cell=.true.
 if(index(line,'# stage')==1)saw_stage=.true.
 if(index(line,'# joint_gap_status=0 combined_status=0')==1)saw_joint=.true.
enddo
if(.not.(saw_sample.and.saw_cell.and.saw_stage.and.saw_joint))error stop 'joint stage journal incomplete'
aa=0;tt=0
rewind(unit)
call run_global_gap_stages(aa,tt,3,5._dp,omp_get_wtime(),unit,g,ng,stat,attempts, &
  joint_sites=2,joint_bounds=bounds,joint_energies=[0._dp],joint_eta=.1_dp, &
  joint_means=rho,joint_residual=res,joint_status=combined)
if(stat/=gap_unresolved.or.allocated(rho))error stop 'zero gap published'
open(newunit=record_unit,status='scratch',action='readwrite')
call write_joint_record(record_unit,2,bounds,[0._dp],.1_dp,rho,g,res,combined,write_status)
if(write_status==0)error stop 'unresolved record accepted'
rewind(record_unit);read(record_unit,'(A)',iostat=stat)line
if(stat==0)error stop 'unresolved record written'
close(record_unit)
aa=1;tt=0
rewind(unit)
call run_global_gap_stages(aa,tt,3,5._dp,omp_get_wtime(),unit,g,ng,stat,attempts, &
  joint_sites=2,joint_bounds=bounds,joint_energies=[1._dp],joint_eta=ieee_next_after(0._dp,1._dp), &
  joint_means=rho,joint_residual=res,joint_status=combined)
if(stat/=gap_arithmetic.or.combined==0.or.allocated(rho))error stop 'failed LDOS published'
rewind(unit);saw_joint=.false.
do
 read(unit,'(A)',iostat=stat)line
 if(stat/=0)exit
 if(index(line,'# joint_gap_status=0 combined_status=1')==1)saw_joint=.true.
enddo
if(.not.saw_joint)error stop 'LDOS failure status not recorded'
aa=1;tt=.4_dp;inverse=1
rewind(unit)
call run_global_gap_stages(aa,tt,3,5._dp,omp_get_wtime(),unit,g,ng,stat,attempts, &
  inverse_candidate=inverse,joint_sites=2,joint_bounds=bounds,joint_energies=[0._dp],joint_eta=.1_dp, &
  joint_means=rho,joint_residual=res,joint_status=combined)
if(stat/=gap_success.and.allocated(rho))error stop 'relative incomplete result published'
rewind(unit);saw_joint=.false.
do
 read(unit,'(A)',iostat=stat)line
 if(stat/=0)exit
 if(index(line,'# relative_stage')==1)saw_joint=.true.
enddo
if(.not.saw_joint)error stop 'relative progress missing'
close(unit)
print *, 'PASS synthetic joint stages; not a Majorana certificate'
end subroutine
subroutine test_resumed_sample_append()
character(len=64),parameter::identity=repeat('a',64)
complex(dp)::aa(2,2),tt(2,2),wrong(2,2)
real(dp),allocatable::angles(:)
type(real_interval_t),allocatable::samples(:)
type(real_interval_t)::old(1)
integer::unit,status,attempts
aa=reshape([(2._dp,0._dp),(0._dp,0.125_dp),(0._dp,-0.125_dp),(3._dp,0._dp)],[2,2])
tt=reshape([(0.1_dp,0._dp),(0._dp,0.25_dp),(0.125_dp,0._dp),(0.2_dp,0._dp)],[2,2])
old=[real_interval_t(1._dp,3._dp)]
open(newunit=unit,status='scratch',access='stream',form='unformatted')
call write_global_samples_snapshot(unit,identity,aa,tt,[0._dp],old,status)
if(status/=gap_success)error stop 'synthetic snapshot write failed'
wrong=tt
wrong(2,2)=wrong(2,2)+(0._dp,0.125_dp)
rewind(unit)
call read_global_cache_snapshot(unit,identity,aa,wrong,2,angles,samples,status)
if(status==gap_success.or.allocated(angles).or.allocated(samples))error stop 'last T column mismatch accepted'
rewind(unit)
call read_global_cache_snapshot(unit,repeat('b',64),aa,tt,2,angles,samples,status)
if(status==gap_success.or.allocated(angles).or.allocated(samples))error stop 'wrong snapshot identity accepted'
rewind(unit)
call read_global_cache_snapshot(unit,identity,aa,tt,2,angles,samples,status)
close(unit)
if(status/=gap_success)error stop 'matching snapshot refused'
call append_verified_global_point(aa,tt,0._dp,1,angles,samples,attempts,status)
if(status/=gap_success.or.attempts/=0.or.size(angles)/=1)error stop 'cached point recomputed'
call append_verified_global_point(aa,tt,0.25_dp,1,angles,samples,attempts,status)
if(status/=gap_success.or.attempts/=1.or.size(angles)/=2)error stop 'new point append failed'
if(any(angles/=[0._dp,0.25_dp]).or.samples(1)%lo/=old(1)%lo.or.samples(1)%hi/=old(1)%hi) &
 error stop 'verified sample prefix changed'
end subroutine
subroutine test_read_only_replay()
character(len=64),parameter::identity=repeat('a',64)
complex(dp)::aa(1,1),tt(1,1),key(1,1)
type(real_interval_t)::bounds(3),g
type(bloch_gap_cell_t),allocatable::cells(:)
real(dp),allocatable::missing_phase
real(dp)::neighborhood_angles(11)
type(real_interval_t)::neighborhood_bounds(11)
integer::unit,status,visits,attempts,cell_hits,j
logical::missing_cell
aa=2._dp;tt=.5_dp;key=.5_dp
bounds=real_interval_t(1._dp,3._dp)
open(newunit=unit,status='scratch',access='stream',form='unformatted')
write(unit)'8BKP_GAP_CELLS_V1',identity,1,1,1,aa,tt,key
write(unit)0._dp,4._dp,1._dp,0._dp,0._dp,0._dp,1._dp,0._dp,0._dp,0
write(unit)'END_CELLS_V1'
rewind(unit)
call read_global_cell_snapshot(u=unit,provenance=identity,a=aa,t=tt,max_cells=1,status=status, &
 expected_inverse=key*2._dp,require_inverse_key=.true.,replay_records=cells)
if(status==gap_success.or.allocated(cells))error stop 'replay accepted a different inverse key'
rewind(unit)
call read_global_cell_snapshot(u=unit,provenance=identity,a=aa,t=tt,max_cells=1,status=status, &
 expected_inverse=key,require_inverse_key=.true.,replay_records=cells)
close(unit)
if(status/=gap_success.or..not.allocated(cells))error stop 'verified replay cells refused'
call enclose_bloch_global_gap(aa,tt,10,g,visits,status,max_new_evaluations=0,new_evaluations=attempts, &
 inverse_candidate=key,replay_angles=[-4._dp,0._dp,4._dp],replay_bounds=bounds,replay_cells=cells, &
 cell_cache_hits=cell_hits,missing_phase=missing_phase,missing_cell=missing_cell)
if(status/=gap_unresolved.or.attempts/=0.or.cell_hits/=1.or..not.missing_cell.or.allocated(missing_phase)) &
 error stop 'replay did not stop at first missing cell'
call enclose_bloch_global_gap(aa,tt,10,g,visits,status,max_new_evaluations=0,new_evaluations=attempts, &
 inverse_candidate=key,replay_angles=[-4._dp,0._dp],replay_bounds=bounds(:2),replay_cells=cells, &
 missing_phase=missing_phase,missing_cell=missing_cell)
if(status/=gap_unresolved.or.attempts/=0.or.missing_cell.or..not.allocated(missing_phase)) &
 error stop 'replay did not stop at first missing phase'
if(missing_phase/=4._dp)error stop 'wrong missing replay phase'
cells(1)%trig_valid=.true.
cells(1)%p_norm=.125_dp;cells(1)%q_norm=.125_dp
call enclose_bloch_global_gap(aa,tt,10,g,visits,status,max_new_evaluations=0,new_evaluations=attempts, &
 inverse_candidate=key,replay_angles=[-4._dp,0._dp,4._dp],replay_bounds=bounds,replay_cells=cells, &
 cell_cache_hits=cell_hits,missing_phase=missing_phase,missing_cell=missing_cell)
if(status/=gap_success.or.attempts/=0.or.cell_hits/=1.or.missing_cell.or.allocated(missing_phase)) &
 error stop 'authenticated trig replay did not close missing cell'
if(g%lo<=0._dp.or.g%lo>1._dp)error stop 'unexpected trig replay bound'
bounds=real_interval_t(0._dp,3._dp)
call enclose_bloch_global_gap(aa,tt,10,g,visits,status,max_new_evaluations=0,new_evaluations=attempts, &
 inverse_candidate=key,replay_angles=[-4._dp,0._dp,4._dp],replay_bounds=bounds,replay_cells=cells, &
 missing_phase=missing_phase,missing_cell=missing_cell)
if(status/=gap_unresolved.or.attempts/=0.or..not.missing_cell.or.allocated(missing_phase)) &
 error stop 'nonpositive trig replay result accepted'

neighborhood_angles=[-4._dp,0._dp,4._dp,(-4._dp+real(j,dp)*.4375_dp,j=1,7),-.4375_dp]
neighborhood_bounds=real_interval_t(.15_dp,3._dp)
neighborhood_bounds(:3)=real_interval_t(.01_dp,3._dp)
call enclose_bloch_global_gap(aa,tt,20,g,visits,status,max_new_evaluations=0,new_evaluations=attempts, &
 inverse_candidate=key,replay_angles=neighborhood_angles,replay_bounds=neighborhood_bounds,replay_cells=cells)
if(status/=gap_success.or.attempts/=0.or.g%lo<=0._dp)error stop 'neighborhood replay did not cover cell'
neighborhood_bounds(7:8)=real_interval_t(0._dp,3._dp)
call enclose_bloch_global_gap(aa,tt,20,g,visits,status,max_new_evaluations=0,new_evaluations=attempts, &
 inverse_candidate=key,replay_angles=neighborhood_angles,replay_bounds=neighborhood_bounds,replay_cells=cells, &
 missing_cell=missing_cell)
if(status/=gap_unresolved.or.attempts/=0.or..not.missing_cell)error stop 'neighborhood replay skipped a gap'
end subroutine
subroutine token(index,arg)
integer,intent(in)::index
character(len=*),intent(out)::arg
integer::s
call get_command_argument(index,arg,status=s)
if(s/=0.or.len_trim(arg)==0)error stop 'invalid point argument'
end subroutine
subroutine integer_arg(index,value)
integer,intent(in)::index
integer,intent(out)::value
character(len=96)::arg
integer::s
call token(index,arg)
if(verify(trim(arg),'0123456789+-')/=0)error stop 'invalid integer point token'
read(arg,*,iostat=s)value
if(s/=0)error stop 'invalid integer point value'
end subroutine
subroutine global_gap_budget(arg,value)
character(len=*),intent(in)::arg
integer,intent(out)::value
integer::s
character(len=96)::digits
digits=arg(len('--global-gap=')+1:)
if(len_trim(digits)==0)error stop 'global-gap budget must contain decimal digits'
if(verify(trim(digits),'0123456789')/=0)error stop 'global-gap budget must contain decimal digits only'
if(len_trim(digits)>6)error stop 'global-gap budget exceeds maximum 100000'
read(digits,*,iostat=s)value
if(s/=0)error stop 'invalid global-gap budget'
if(value<3.or.value>100000)error stop 'global-gap budget must be between 3 and 100000'
end subroutine
subroutine real_arg(index,value)
integer,intent(in)::index
real(dp),intent(out)::value
character(len=96)::arg
integer::s
call token(index,arg)
if(verify(trim(arg),'0123456789.eEdD+-')/=0)error stop 'invalid real point token'
read(arg,*,iostat=s)value
if(s/=0)error stop 'invalid real point value'
if(.not.ieee_is_finite(value))error stop 'nonfinite point value'
end subroutine
end program
