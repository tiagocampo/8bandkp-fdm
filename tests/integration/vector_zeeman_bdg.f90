! Approved vector Zeeman assembly regression; arithmetic tolerances, not physical convergence.
! Synthetic fixtures certify operator/route contracts, not a calibrated observable.
program test
use bdg_hamiltonian, only: build_bdg_hamiltonian_1d
use definitions, only: dp,mu_B,simulation_config,wavevector

use hamiltonian_wire, only: wire_coo_cache,wire_workspace,ZB8bandGeneralized
use sparse_matrices, only: csr_matrix,csr_free,csr_build_from_coo
use gfactorFunctions, only: get_spin_operators_qw
implicit none
type(simulation_config)::cfg
type(wavevector)::k
type(csr_matrix)::cached,fresh,workspace
 type(wire_coo_cache)::cache
 type(wire_workspace)::ws
complex(dp),allocatable::spin(:,:,:)
complex(dp)::h(32,32),ref(32,32),hw(32,32),h0(32,32),expected(32,32)
real(dp)::profile(4,3),fields(3,5),v(3)
complex(dp)::baseline(64,64),full(64,64)
integer::i,j,t,mode
real(dp)::gopt
type(csr_matrix)::kp(16)
integer::rows(4)=[1,2,3,4]
complex(dp)::vals(4)
cfg%grid%nx=2;cfg%grid%ny=2;cfg%bdg%g_factor=2._dp
profile(:,1)=-.1_dp;profile(:,2)=.3_dp;profile(:,3)=1.5_dp
vals=.01_dp
do i=1,16
call csr_build_from_coo(kp(i),4,4,4,rows,rows,vals)
enddo
k%kx=0._dp;k%ky=0._dp;k%kz=0._dp
call get_spin_operators_qw(spin,4)
do mode=1,2
cfg%bdg%enabled=mode==1;cfg%bdg%B_vec=[0._dp,1._dp,2._dp]
call build_bdg_hamiltonian_1d(cached,cfg,profile,kp,.02_dp,0._dp,.001_dp,ws)
call unpack(cached,baseline)
fields(:,1)=cfg%bdg%B_vec;fields(:,2)=[0._dp,-2._dp,1._dp];fields(:,3)=0._dp
 do i=1,3
 gopt=-.5_dp
 v=fields(:,i)
 call build_bdg_hamiltonian_1d(fresh,cfg,profile,kp,.02_dp,0._dp,.001_dp,ws,B_vec=v,g_factor=gopt)
 call unpack(fresh,full)
 expected=-.5_dp*mu_B*((gopt*v(1)-2*cfg%bdg%B_vec(1))*spin(:,:,1)+ &
 (gopt*v(2)-2*cfg%bdg%B_vec(2))*spin(:,:,2)+(gopt*v(3)-2*cfg%bdg%B_vec(3))*spin(:,:,3))
 if(maxval(abs(full(1:32,1:32)-baseline(1:32,1:32)-expected))>1e-12_dp) &
 error stop 'BdG electron override mismatch'
 if(maxval(abs(full(33:64,33:64)-baseline(33:64,33:64)+conjg(expected)))>1e-12_dp) &
 error stop 'BdG canonical hole override mismatch'
 if(maxval(abs(full(1:32,33:64)-baseline(1:32,33:64)))>0._dp) &
 error stop 'pairing changed'
 enddo
enddo
print *, 'PASS BdG explicit negative g and enabled/disabled cfg override branches'
contains
subroutine unpack(c,h)
type(csr_matrix),intent(in)::c
complex(dp),intent(out)::h(64,64)
integer::row,t
h=0._dp
do row=1,64
do t=c%rowptr(row),c%rowptr(row+1)-1
h(row,c%colind(t))=c%values(t)
enddo
enddo
end subroutine
end program
