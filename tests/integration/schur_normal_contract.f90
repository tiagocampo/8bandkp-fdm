program schur_normal_contract
  use definitions,only:dp
  use linalg,only:zheev
  use normal_eliminated_kernel,only:solve_eliminated_normal_roots, &
    schur_pole,schur_unconverged,schur_invalid,eliminated_normal_kernel
  implicit none
  complex(dp)::hpp(2,2),hqp(1,2),hqq(1,1),full(3,3),work(12),d(2,2),expected(2,2),reference_full(3,3),hqq_pair(2,2),coupling_pair(2,2)
  complex(dp),allocatable::kernel(:,:),states(:,:),saved_states(:,:)
  real(dp)::truth(3),rw(9),saved(2),error
  real(dp),allocatable::roots(:),overlaps(:),gaps(:)
  integer,allocatable::iterations(:)
  logical::used_dense,used_ritz
  integer::status,j
  hpp=0._dp;hpp(2,2)=1._dp;hqq=4._dp
  hqp(1,:)=[cmplx(.2_dp,.1_dp,dp),cmplx(.3_dp,-.1_dp,dp)]
  ! Independent scalar-complement Schur formula at E=.5eV.
  call eliminated_normal_kernel(.5_dp,hpp,hqp,hqq,kernel,status)
  if(status/=0)error stop 'direct kernel solve'
  expected(1,1)=-.05_dp/3.5_dp;expected(2,2)=1._dp-.1_dp/3.5_dp
  expected(1,2)=-cmplx(.05_dp,-.05_dp,dp)/3.5_dp;expected(2,1)=conjg(expected(1,2))
  if(maxval(abs(kernel-expected))>1e-12_dp)error stop 'direct Schur formula'
  call eliminated_normal_kernel(4._dp,hpp,hqp,hqq,kernel,status)
  if(status==0)error stop 'direct kernel accepted pole'
  call eliminated_normal_kernel(.5_dp,hpp,hqp(:,1:1),hqq,kernel,status)
  if(status==0)error stop 'direct kernel accepted invalid dimensions'
  full=0._dp;full(1:2,1:2)=hpp;full(3:3,1:2)=hqp
  full(1:2,3:3)=conjg(transpose(hqp));full(3,3)=4._dp
  reference_full=full
  call zheev('N','U',3,full,3,truth,work,12,rw,status)
  if(status/=0)error stop 'full reference eigensolve'
  call solve_eliminated_normal_roots(hpp,hqp,hqq,roots,iterations,overlaps,gaps,status)
  if(status/=0)error stop 'root solve'
  ! Small dense roundoff allowance in eV; no physical acceptance criterion.
  error=maxval(abs(roots-truth(1:2)))
  if(error>1e-12_dp)error stop 'roots disagree with full reference'
  if(any(iterations<1).or.any(gaps<1e-8_dp).or.any(overlaps<.9_dp))error stop 'root diagnostics'
  saved=roots
  call solve_eliminated_normal_roots(hpp,hqp,hqq,roots,iterations,overlaps,gaps,status,states=states)
  if(status/=0)error stop 'state solve'
  if(any(shape(states)/=[3,2]))error stop 'state dimensions'
  do j=1,2
    if(sqrt(sum(abs(matmul(reference_full,states(:,j))-roots(j)*states(:,j))**2))>1e-12_dp) &
      error stop 'full-state residual'
  enddo
  expected=matmul(conjg(transpose(states)),states)
  do j=1,2
    expected(j,j)=expected(j,j)-1._dp
  enddo
  if(maxval(abs(expected))>1e-12_dp)error stop 'state Gram matrix'
  saved_states=states
  d=0._dp;d(1,1)=exp(cmplx(0._dp,.31_dp,dp));d(2,2)=exp(cmplx(0._dp,.73_dp,dp))
  call solve_eliminated_normal_roots(matmul(conjg(transpose(d)),matmul(hpp,d)), &
    matmul(hqp,d),hqq,roots,iterations,overlaps,gaps,status,states=states)
  if(status/=0)error stop 'rotated solve'
  if(maxval(abs(roots-saved))>1e-12_dp)error stop 'root phase covariance'
  states(1:2,:)=matmul(d,states(1:2,:))
  do j=1,2
    if(abs(abs(sum(conjg(saved_states(:,j))*states(:,j)))-1._dp)>1e-12_dp) &
      error stop 'full-state phase covariance'
  enddo
  call solve_eliminated_normal_roots(hpp,hqp,hqq,roots,iterations,overlaps,gaps,status,max_iterations=1,states=states)
  if(status/=schur_unconverged)error stop 'missing unconverged status'
  call require_no_outputs()
  hpp(1,1)=4._dp;hpp(2,2)=5._dp
  call solve_eliminated_normal_roots(hpp,hqp,hqq,roots,iterations,overlaps,gaps,status,states=states)
  if(status/=schur_pole)error stop 'missing pole status'
  call require_no_outputs()
  hpp(1,2)=cmplx(1._dp,1._dp,dp)
  call solve_eliminated_normal_roots(hpp,hqp,hqq,roots,iterations,overlaps,gaps,status,states=states)
  if(status/=schur_invalid)error stop 'non-Hermitian block accepted'
  call require_no_outputs()
  hpp=0._dp;hpp(2,2)=1._dp
  call solve_eliminated_normal_roots(hpp,reshape([complex(dp)::],[0,2]), &
    reshape([complex(dp)::],[0,0]),roots,iterations,overlaps,gaps,status,states=states)
  if(status/=0)error stop 'empty complement rejected'
  if(maxval(abs(roots-[0._dp,1._dp]))>1e-12_dp)error stop 'empty-complement roots'
  if(any(gaps/=huge(1._dp)))error stop 'empty-complement gap convention'
  if(any(shape(states)/=[2,2]))error stop 'empty-Q state dimensions'
  write(*,'(A,ES26.16E3)') 'empty_Q_gap_eV=',gaps(1)
  ! Exact coupled degenerate pair: common-energy state basis must be orthonormal.
  hpp=0._dp;hpp(1,1)=.3_dp;hpp(2,2)=.3_dp
  coupling_pair=0._dp;coupling_pair(1,1)=.2_dp;coupling_pair(2,2)=.2_dp
  hqq_pair=0._dp;hqq_pair(1,1)=4._dp;hqq_pair(2,2)=4._dp
  call solve_eliminated_normal_roots(hpp,coupling_pair,hqq_pair,roots,iterations,overlaps,gaps,status,states=states)
  if(status/=0)error stop 'degenerate state solve'
  if(maxval(abs(roots-(4.3_dp-sqrt(3.7_dp**2+4._dp*.2_dp**2))/2._dp))>1e-12_dp) &
    error stop 'degenerate root reference'
  expected=matmul(conjg(transpose(states)),states)
  do j=1,2
    expected(j,j)=expected(j,j)-1._dp
  enddo
  if(maxval(abs(expected))>1e-12_dp)error stop 'degenerate state Gram matrix' 
  write(*,'(A,ES26.16E3)') 'root_reference_error_eV=',error
  used_dense=.true.;used_ritz=.true.
  call solve_eliminated_normal_roots(hpp,coupling_pair,hqq_pair,roots,iterations,overlaps,gaps,status, &
    dense_fallback_used=used_dense,ritz_refinement_used=used_ritz)
  if(status/=0.or.used_dense.or.used_ritz)error stop 'root-only fallback report'
  used_dense=.true.;used_ritz=.true.
  call solve_eliminated_normal_roots(hpp,coupling_pair,hqq_pair,roots,iterations,overlaps,gaps,status, &
    max_iterations=0,states=states,dense_fallback_used=used_dense,ritz_refinement_used=used_ritz)
  if(status/=schur_invalid.or.used_dense.or.used_ritz)error stop 'failed fallback report'
  call require_no_outputs()
  print *, 'PASS experimental solver contract; no global or Majorana certificate'
contains
  subroutine require_no_outputs()
    if(allocated(roots).or.allocated(iterations).or.allocated(overlaps).or.allocated(gaps).or.allocated(states)) &
      error stop 'failed solver exposed partial outputs'
  end subroutine
end program
