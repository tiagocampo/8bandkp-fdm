! Experimental direct normal-state consumer of the configured DENSE/FEAST backend.
! No full Schur complement; raw CB doublet strengths, not an occupied spectrum.
program normal_wire_solver_observables
use,intrinsic::ieee_arithmetic,only:ieee_is_finite
use definitions,only:dp,mu_B,simulation_config,wavevector
use input_parser,only:read_config
use simulation_setup_mod,only:simulation_setup,simulation_setup_init,setup_build_H, &
 setup_build_optical_velocity_matrices_at_k,simulation_setup_free
use eigensolver,only:eigensolver_result,eigensolver_result_free,select_certified_wire_eigenpairs,EIGEN_MODE_ENERGY
use controlled_majorana_wire,only:controlled_wire_config_t,get_controlled_wire_config
use velocity_observables,only:project_velocity_on_states
implicit none
type(simulation_config)::cfg
type(simulation_setup)::setup
type(eigensolver_result)::result
type(controlled_wire_config_t)::cw
type(wavevector)::kv
complex(dp),allocatable::states(:,:),projected(:,:),vectors(:,:)
real(dp),allocatable::values(:)
integer::ik,j,count,selected(4),axis,status,u,v,window_count
logical::ok
character(len=512)::diagnostic
character(len=32)::count_arg
real(dp)::purity,bx
if(command_argument_count()>2)error stop 'expected window count and optional diagnostic Bx_T'
bx=.005_dp
if(command_argument_count()==2)then
call get_command_argument(2,count_arg);read(count_arg,*,iostat=status)bx
if(status/=0)error stop 'invalid diagnostic Bx_T'
if(.not.ieee_is_finite(bx).or.bx==0._dp)error stop 'diagnostic Bx_T must be finite and nonzero'
endif
call read_config(cfg);cw=get_controlled_wire_config()
! Explicit diagnostic field; default matches the validated mesh sequence. No BdG activation.
cfg%bdg%B_vec=[bx,0._dp,0._dp]
call simulation_setup_init(cfg,setup)
! Exact ENERGY cardinality is caller evidence, not the requested CB+VB band count.
if(command_argument_count()>0)then
call get_command_argument(1,count_arg);read(count_arg,*,iostat=status)window_count
if(status/=0)error stop 'invalid expected window count'
if(setup%eigen_cfg%mode/=EIGEN_MODE_ENERGY.or.window_count<4.or.window_count>setup%Ntot) &
 error stop 'expected window count requires ENERGY and valid cardinality'
setup%eigen_cfg%nev=window_count
endif
open(newunit=u,file='effective_magnetic_parameters.dat',status='replace')
write(u,'(5(ES26.16E3,1X))')cfg%bdg%B_vec,cfg%bdg%g_factor,mu_B
close(u)
open(newunit=u,file='observables.dat',status='replace')
write(u,'(A)')'# k_Ainv split1_eV split2_eV raw_x_eV2A2 raw_y_eV2A2 raw_z_eV2A2'
open(newunit=v,file='energies.dat',status='replace')
kv%kx=0._dp;kv%ky=0._dp
do ik=-1,1,2
kv%kz=.015_dp*ik
call setup_build_H(setup,cfg,kv)
call setup%eigen_solver%solve_sparse(setup%HT_csr_ptr,setup%eigen_cfg,result)
if(.not.result%converged)then
print *, 'backend_info,m0,returned=',result%backend_info,result%m0_used,result%returned_count
print *, trim(result%diagnostic)
error stop 'normal backend did not converge'
endif
if(.not.allocated(result%eigenvalues).or..not.allocated(result%eigenvectors))error stop 'missing eigenpairs'
call select_certified_wire_eigenpairs(setup%HT_csr_ptr,result,result%returned_count, &
 setup%eigen_cfg%emin,setup%eigen_cfg%emax,values,vectors,ok,diagnostic)
if(.not.ok)then
print *,trim(diagnostic)
error stop 'normal eigenpairs failed certification'
endif
count=0
do j=1,size(values)
purity=sum(abs(vectors(6*cfg%grid%npoints()+1:,j))**2)
if(purity<cw%tolerance_purity)cycle
count=count+1;selected(count)=j
if(count==4)exit
enddo
if(count/=4)error stop 'configured window lacks four purity-qualified CB states'
states=vectors(:,selected)
write(v,'(5(ES26.16E3,1X))')kv%kz,values(selected)
write(u,'(3(ES26.16E3,1X))',advance='no')kv%kz, &
 values(selected(2))-values(selected(1)), &
 values(selected(4))-values(selected(3))
call setup_build_optical_velocity_matrices_at_k(setup,cfg,kv)
do axis=1,3
call project_velocity_on_states(setup%velocity(axis),states,projected,status)
if(status/=0)error stop 'normal observable projection'
write(u,'(ES26.16E3,1X)',advance='no')sum(abs(projected(1:2,3:4))**2)
enddo
write(u,*)
print *,trim(result%backend_name),' returned=',result%returned_count
call eigensolver_result_free(result)
enddo
close(u);close(v);call simulation_setup_free(setup)
end program
