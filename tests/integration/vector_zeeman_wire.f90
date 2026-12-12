! Approved vector Zeeman assembly regression; arithmetic tolerances, not physical convergence.
! Synthetic fixtures certify operator/route contracts, not a calibrated observable.
program test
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
integer::i,j,t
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
fields(:,1)=0._dp;fields(:,2)=[1._dp,0._dp,0._dp]
fields(:,3)=[0._dp,1._dp,0._dp];fields(:,4)=[0._dp,0._dp,1._dp]
fields(:,5)=[1._dp,2._dp,-3._dp]
do i=1,5
 v=fields(:,i);cfg%bdg%B_vec=v
 call ZB8bandGeneralized(cached,.02_dp,profile,kp,cfg,coo_cache=cache)
 call ZB8bandGeneralized(workspace,.02_dp,profile,kp,cfg,ws=ws)
 call ZB8bandGeneralized(fresh,.02_dp,profile,kp,cfg)
 h=0._dp;ref=0._dp;hw=0._dp
 do j=1,32
 do t=cached%rowptr(j),cached%rowptr(j+1)-1
 h(j,cached%colind(t))=cached%values(t)
 enddo
 do t=fresh%rowptr(j),fresh%rowptr(j+1)-1
 ref(j,fresh%colind(t))=fresh%values(t)
 enddo
 do t=workspace%rowptr(j),workspace%rowptr(j+1)-1
 hw(j,workspace%colind(t))=workspace%values(t)
 enddo
 enddo
 if(i==1)h0=h
 expected=-mu_B*(v(1)*spin(:,:,1)+v(2)*spin(:,:,2)+v(3)*spin(:,:,3))
 if(maxval(abs(h-h0-expected))>1e-12_dp)error stop 'wire CSR signed insertion mismatch'
 if(maxval(abs(h-ref))>1e-14_dp)error stop 'wire standalone cache mismatch'
 if(maxval(abs(hw-ref))>1e-14_dp)error stop 'wire workspace cache mismatch'
 call csr_free(fresh)
enddo
print *, 'PASS actual wire CSR fresh/standalone/workspace zero-to-axes-to-mixed'
end program
