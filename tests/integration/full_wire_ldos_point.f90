! Explicit point consumer for bounded fixed-length convergence jobs; no defaults or certificate.
program full_wire_ldos_point
use definitions,only:dp,simulation_config,validate_semantic
use input_parser,only:read_config
use full_wire_ldos_experimental,only:full_wire_electron_ldos_batch
use,intrinsic::ieee_arithmetic,only:ieee_is_finite
implicit none
type(simulation_config)::cfg
real(dp)::length,alpha,energy,eta,pitch,residual
real(dp),allocatable::rho(:)
integer::sites,targets(3),i,st,u
if(command_argument_count()/=8)error stop 'expected: sites length_A alpha_eVA energy_eV eta_eV contact1 contact2 contact3'
call integer_arg(1,sites);call real_arg(2,length);call real_arg(3,alpha)
call real_arg(4,energy);call real_arg(5,eta)
do i=1,3
call integer_arg(5+i,targets(i))
enddo
if(sites<1.or.sites==huge(sites).or.length<=0.or.alpha<0.or.eta<=0)error stop 'invalid point parameters'
if(any(targets<1).or.any(targets>sites))error stop 'invalid selected contacts'
pitch=length/(real(sites,dp)+1._dp)
if(.not.ieee_is_finite(pitch).or.pitch<=0)error stop 'invalid longitudinal pitch'
call read_config(cfg);call validate_semantic(cfg,'topologicalAnalysis')
call full_wire_electron_ldos_batch(cfg,alpha,pitch,sites,targets,energy,eta,rho,residual,st)
if(st/=0)error stop 'finite-wire LDOS point failed'
open(newunit=u,file='point.dat',status='replace')
write(u,'(A)')'# sites length_A pitch_A alpha_eVA energy_eV eta_eV; nodal Dirichlet FD2'
write(u,*)sites,length,pitch,alpha,energy,eta
write(u,'(A)')'# contact_cell electron_trace_per_eV'
do i=1,3
write(u,*)targets(i),rho(i)
enddo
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
