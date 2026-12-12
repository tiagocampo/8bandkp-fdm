module full_wire_ldos_experimental
use definitions,only:dp,pi_dp,simulation_config
use full_wire_blocks_experimental,only:build_full_wire_blocks
use finite_chain_selected_green,only:selected_cell_green,selected_contact_traces,selected_region_means
use hermitian_gap_bounds,only:enclose_bloch_global_gap,gap_success,gap_invalid,gap_unresolved, &
  bloch_gap_cache_t,bloch_gap_cell_t
use outward_intervals,only:real_interval_t
use,intrinsic::ieee_arithmetic,only:ieee_is_finite
implicit none
private
public::full_wire_electron_ldos,full_wire_electron_ldos_batch,full_wire_nambu_ldos_regions
public::full_wire_nambu_ldos_spectrum,full_wire_blocks_gap_ldos
contains
subroutine full_wire_electron_ldos(cfg,alpha,pitch,sites,target,energy,eta,ldos,inverse_residual,status)
! Explicit proposed FD2/OBC full-wire model, no activation/default or continuum certificate.
! Electron trace per one selected cell; no volume normalization or Majorana acceptance.
type(simulation_config),intent(in)::cfg
real(dp),intent(in)::alpha,pitch,energy,eta
integer,intent(in)::sites,target
real(dp),intent(out)::ldos,inverse_residual
integer,intent(out)::status
complex(dp),allocatable::a(:,:),t(:,:),g(:,:)
real(dp)::candidate,local_residual
integer::j,st,n
ldos=0;inverse_residual=huge(1._dp);status=1
if(sites<1.or.target<1.or.target>sites)return
if(.not.ieee_is_finite(energy).or..not.ieee_is_finite(eta).or.eta<=0)return
call build_full_wire_blocks(cfg,alpha,pitch,a,t,st)
if(st/=0)return
call selected_cell_green(a,t,sites,target,energy,eta,g,local_residual,st)
if(st/=0)return
n=size(g,1)
if(mod(n,16)/=0)return
candidate=0
do j=1,n/2
candidate=candidate-aimag(g(j,j))/pi_dp
enddo
if(.not.ieee_is_finite(candidate).or.candidate<0)return
ldos=candidate;inverse_residual=local_residual;status=0
end subroutine
subroutine full_wire_blocks_gap_ldos(a,t,sites,bounds,energies,eta,max_evaluations,means, &
    inverse_residual,gap,evaluations,gap_status,status,max_batch,cache,max_new_evaluations,new_evaluations, &
    inverse_candidate,cell_cache_hits,allowed_new_theta,cache_hits,sample_progress,cell_progress,relative_progress,last_cell)
! Same explicit operator for periodic FD2 gap and finite open-chain Nambu LDOS.
! A positive discrete gap is required; this is not a physical/Majorana certificate.
! The optional gap cache retains the underlying exact-operator binding and budget.
! Restricting a new phase does not authenticate any restored cache records.
complex(dp),intent(in)::a(:,:),t(:,:)
integer,intent(in)::sites,bounds(2,3),max_evaluations
real(dp),intent(in)::energies(:),eta
real(dp),allocatable,intent(out)::means(:,:)
real(dp),intent(out)::inverse_residual
type(real_interval_t),intent(out)::gap
integer,intent(out)::evaluations,gap_status,status
integer,optional,intent(in)::max_batch
type(bloch_gap_cache_t),optional,intent(inout)::cache
integer,optional,intent(in)::max_new_evaluations
integer,optional,intent(out)::new_evaluations
complex(dp),optional,intent(in)::inverse_candidate(:,:)
integer,optional,intent(out)::cell_cache_hits
real(dp),optional,intent(in)::allowed_new_theta
integer,optional,intent(out)::cache_hits
type(bloch_gap_cell_t),optional,intent(out)::last_cell
interface
  subroutine sample_progress(theta,point_gap,evaluation)
    import dp,real_interval_t
    real(dp),intent(in)::theta
    type(real_interval_t),intent(in)::point_gap
    integer,intent(in)::evaluation
  end subroutine
  subroutine cell_progress(cell)
    import bloch_gap_cell_t
    type(bloch_gap_cell_t),intent(in)::cell
  end subroutine
  subroutine relative_progress(stage,left,right)
    import dp
    integer,intent(in)::stage
    real(dp),intent(in)::left,right
  end subroutine
end interface
optional::sample_progress,cell_progress,relative_progress
type(real_interval_t)::local_gap
real(dp),allocatable::candidate(:,:),column(:)
real(dp)::local_residual,maximum_residual
integer::n,j,k,st
status=1;gap_status=gap_invalid;evaluations=0
if(present(new_evaluations))new_evaluations=0
if(present(cell_cache_hits))cell_cache_hits=0
if(present(cache_hits))cache_hits=0
if(present(last_cell))last_cell=bloch_gap_cell_t()
gap=real_interval_t();inverse_residual=huge(1._dp)
n=size(a,1)
if(n<1.or.size(a,2)/=n.or.size(t,1)/=n.or.size(t,2)/=n)return
if(sites<1.or.any(bounds<1).or.any(bounds>sites))return
if(any(bounds(1,:)>bounds(2,:)))return
if(size(energies)<1.or..not.all(ieee_is_finite(energies)))return
if(.not.ieee_is_finite(eta).or.eta<=0)return
if(present(max_batch))then
  if(max_batch<1)return
endif
call enclose_bloch_global_gap(a,t,max_evaluations,local_gap,evaluations,gap_status,cache=cache, &
  max_new_evaluations=max_new_evaluations,new_evaluations=new_evaluations, &
  inverse_candidate=inverse_candidate,cell_cache_hits=cell_cache_hits,allowed_new_theta=allowed_new_theta, &
  cache_hits=cache_hits,sample_progress=sample_progress,cell_progress=cell_progress, &
  relative_progress=relative_progress,last_cell=last_cell)
if(gap_status/=gap_success)return
if(local_gap%lo<=0._dp)then
  gap_status=gap_unresolved
  return
endif
allocate(candidate(3,size(energies)),stat=st)
if(st/=0)return
maximum_residual=0._dp
do k=1,size(energies)
  call selected_region_means(a,t,sites,bounds,energies(k),eta,[(j,j=1,n)],column,local_residual,st,max_batch)
  if(st/=0)return
  candidate(:,k)=column
  maximum_residual=max(maximum_residual,local_residual)
enddo
call move_alloc(candidate,means)
inverse_residual=maximum_residual;gap=local_gap;status=0
end subroutine
subroutine full_wire_electron_ldos_batch(cfg,alpha,pitch,sites,targets,energy,eta,ldos,inverse_residual,status)
! Same approved physical blocks, built once; shared numerical contact passes.
type(simulation_config),intent(in)::cfg
real(dp),intent(in)::alpha,pitch,energy,eta
integer,intent(in)::sites,targets(:)
real(dp),allocatable,intent(out)::ldos(:)
real(dp),intent(out)::inverse_residual
integer,intent(out)::status
complex(dp),allocatable::a(:,:),t(:,:)
real(dp),allocatable::candidate(:)
real(dp)::local_residual
integer::st,n,j
status=1;inverse_residual=huge(1._dp)
if(sites<1.or.size(targets)<1)return
if(any(targets<1).or.any(targets>sites))return
if(.not.ieee_is_finite(energy).or..not.ieee_is_finite(eta).or.eta<=0)return
call build_full_wire_blocks(cfg,alpha,pitch,a,t,st)
if(st/=0)return
n=size(a,1)
if(mod(n,16)/=0)return
call selected_contact_traces(a,t,sites,targets,energy,eta,[(j,j=1,n/2)],candidate,local_residual,st)
if(st/=0)return
if(any(candidate<0).or..not.all(ieee_is_finite(candidate)))return
call move_alloc(candidate,ldos);inverse_residual=local_residual;status=0
end subroutine
subroutine full_wire_nambu_ldos_regions(cfg,alpha,pitch,sites,bounds,energy,eta,means,inverse_residual,status,max_batch)
! Explicit inclusive cell intervals; arithmetic means of the FULL Nambu trace.
! Same approved blocks, no region defaults, density conversion or acceptance gate.
type(simulation_config),intent(in)::cfg
real(dp),intent(in)::alpha,pitch,energy,eta
integer,intent(in)::sites,bounds(2,3)
real(dp),allocatable,intent(out)::means(:)
real(dp),intent(out)::inverse_residual
integer,intent(out)::status
integer,optional,intent(in)::max_batch
real(dp),allocatable::spectrum(:,:)
call full_wire_nambu_ldos_spectrum(cfg,alpha,pitch,sites,bounds,[energy],eta,spectrum,inverse_residual,status,max_batch)
if(status/=0)return
means=spectrum(:,1)
end subroutine
subroutine full_wire_nambu_ldos_spectrum(cfg,alpha,pitch,sites,bounds,energies,eta,means,inverse_residual,status, &
    max_batch,onsite_out,hopping_out)
! One physical construction; every sampled energy must succeed before publication.
! Optional max_batch limits selected-contact snapshots at the cost of more passes.
! Optional block outputs must be requested together; they are the exact blocks used
! for this spectrum and are transferred only after every energy succeeds.
type(simulation_config),intent(in)::cfg
real(dp),intent(in)::alpha,pitch,energies(:),eta
integer,intent(in)::sites,bounds(2,3)
real(dp),allocatable,intent(out)::means(:,:)
real(dp),intent(out)::inverse_residual
integer,intent(out)::status
integer,optional,intent(in)::max_batch
complex(dp),allocatable,optional,intent(out)::onsite_out(:,:),hopping_out(:,:)
complex(dp),allocatable::a(:,:),t(:,:)
real(dp),allocatable::candidate(:,:),column(:)
real(dp)::local_residual,maximum_residual
integer::n,j,k,st
status=1;inverse_residual=huge(1._dp)
if(present(onsite_out).neqv.present(hopping_out))return
if(sites<1.or.any(bounds<1).or.any(bounds>sites))return
if(any(bounds(1,:)>bounds(2,:)))return
if(size(energies)<1.or..not.all(ieee_is_finite(energies)))return
if(.not.ieee_is_finite(eta).or.eta<=0)return
if(present(max_batch))then
  if(max_batch<1)return
endif
call build_full_wire_blocks(cfg,alpha,pitch,a,t,st)
if(st/=0)return
n=size(a,1)
if(mod(n,16)/=0)return
allocate(candidate(3,size(energies)),stat=st)
if(st/=0)return
maximum_residual=0
do k=1,size(energies)
call selected_region_means(a,t,sites,bounds,energies(k),eta,[(j,j=1,n)],column,local_residual,st,max_batch)
if(st/=0)return
candidate(:,k)=column;maximum_residual=max(maximum_residual,local_residual)
enddo
call move_alloc(candidate,means)
if(present(onsite_out))then
  call move_alloc(a,onsite_out)
  call move_alloc(t,hopping_out)
endif
inverse_residual=maximum_residual;status=0
end subroutine
end module
