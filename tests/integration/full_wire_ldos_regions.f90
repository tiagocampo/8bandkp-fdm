! Explicit full-Nambu region consumer; no default region policy or physical certificate.
program full_wire_ldos_regions
use definitions,only:dp,simulation_config,validate_semantic
use input_parser,only:read_config
use full_wire_ldos_experimental,only:full_wire_nambu_ldos_spectrum
use,intrinsic::ieee_arithmetic,only:ieee_is_finite
implicit none
type(simulation_config)::cfg
real(dp)::length,alpha,energy,eta,pitch,residual
real(dp),allocatable::rho(:,:),energies(:)
integer::sites,bounds(2,3),i,k,st,u,ne
if(command_argument_count()<11) &
 error stop 'expected: sites L alpha E eta left_first left_last center_first center_last right_first right_last'
call integer_arg(1,sites);call real_arg(2,length);call real_arg(3,alpha)
call real_arg(4,energy);call real_arg(5,eta)
ne=command_argument_count()-10
allocate(energies(ne));energies(1)=energy
do k=2,ne
call real_arg(10+k,energies(k))
enddo
do i=1,3
call integer_arg(4+2*i,bounds(1,i));call integer_arg(5+2*i,bounds(2,i))
enddo
if(sites<1.or.sites==huge(sites).or.length<=0.or.alpha<0.or.eta<=0)error stop 'invalid region parameters'
if(any(bounds<1).or.any(bounds>sites).or.any(bounds(1,:)>bounds(2,:)))error stop 'invalid region bounds'
pitch=length/(real(sites,dp)+1._dp)
if(.not.ieee_is_finite(pitch).or.pitch<=0)error stop 'invalid longitudinal pitch'
call read_config(cfg);call validate_semantic(cfg,'topologicalAnalysis')
call full_wire_nambu_ldos_spectrum(cfg,alpha,pitch,sites,bounds,energies,eta,rho,residual,st)
if(st/=0)error stop 'finite-wire LDOS point failed'
if(ne==1)then
open(newunit=u,file='regions.dat',status='replace')
write(u,'(A)')'# sites length_A pitch_A alpha_eVA energy_eV eta_eV; nodal Dirichlet FD2'
write(u,*)sites,length,pitch,alpha,energy,eta
write(u,'(A)')'# first_cell last_cell first_A last_A cell_count mean_full_Nambu_trace_per_eV'
do i=1,3
write(u,*)bounds(:,i),real(bounds(:,i),dp)*pitch,bounds(2,i)-bounds(1,i)+1,rho(i,1)
enddo
else
open(newunit=u,file='region_spectrum.dat',status='replace')
write(u,'(A)')'# sites length_A pitch_A alpha_eVA eta_eV energy_count; nodal Dirichlet FD2'
write(u,*)sites,length,pitch,alpha,eta,ne
write(u,'(A)')'# first_cell last_cell first_A last_A cell_count; caller region order'
do i=1,3
write(u,*)bounds(:,i),real(bounds(:,i),dp)*pitch,bounds(2,i)-bounds(1,i)+1
enddo
write(u,'(A)')'# energy_eV mean_left mean_center mean_right; full_Nambu_trace_per_eV in caller energy order'
do k=1,ne
write(u,*)energies(k),rho(:,k)
enddo
endif
write(u,'(A)')'# arithmetic means per cell; no length/volume division or Majorana acceptance'
write(u,'(A)')'# maximum_local_inverse_residual; no global/continuum/Majorana certificate'
write(u,*)residual
close(u)
contains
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
