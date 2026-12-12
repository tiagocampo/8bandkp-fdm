program normal_dispersion_all_modes
use definitions,only:dp,simulation_config
use input_parser,only:read_config
use controlled_majorana_wire,only:controlled_wire_config_t,mode_projection_basis_t, &
get_controlled_wire_config,build_mode_projection_basis,verify_mode_dispersion_agreement
implicit none
type(simulation_config)::cfg
type(controlled_wire_config_t)::cw
type(mode_projection_basis_t)::basis
integer::st
character(512)::message
real(dp)::error
call read_config(cfg);cw=get_controlled_wire_config()
call build_mode_projection_basis(cfg,cw,basis,st,message)
if(st/=0)error stop trim(message)
if(size(basis%m0,1)<4)error stop 'requires second retained doublet'
! Deliberately damage only the upper retained doublet; lowest-only checker misses this.
basis%m0(3,3)=basis%m0(3,3)+1e-3_dp
basis%m0(4,4)=basis%m0(4,4)+1e-3_dp
call verify_mode_dispersion_agreement(cfg,cw,basis,error,max_kz=0._dp,nkz=1)
print *, 'upper_doublet_detected_error_eV=',error
! 1meV known perturbation, allowance 1e-10eV for dense-solver roundoff.
if(abs(error-1e-3_dp)>1e-10_dp)error stop 'missed error in upper retained doublet'
end program
