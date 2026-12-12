program normal_projection_contract
  use definitions, only: dp
  use sparse_matrices, only: csr_matrix
  use projected_normal_derivative, only: project_normal_derivative, complete_complement_curvature
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  implicit none
  type(csr_matrix) :: a
  complex(dp) :: phi(2,2), rotation(2,2), coupling(1,2), bare(2,2), expected(2,2), original(2,2)
  complex(dp), allocatable :: p(:,:), rotated(:,:)
  real(dp) :: edges(2), excluded(1)
  character(32) :: mode
  call get_command_argument(1,mode)
  edges=[1._dp,2._dp];excluded=4._dp
  coupling(1,:)=[cmplx(1._dp,1._dp,dp),cmplx(2._dp,-1._dp,dp)]
  bare=0._dp;bare(1,1)=.1_dp;bare(2,2)=.2_dp
  bare(1,2)=cmplx(0._dp,.3_dp,dp);bare(2,1)=conjg(bare(1,2))
  select case(trim(mode))
  case('singular')
    excluded=edges(1)
  case('overflow')
    edges=1e308_dp;excluded=-1e308_dp
  case('reciprocal')
    edges=0._dp;excluded=1e-320_dp
  end select
  call complete_complement_curvature(edges,excluded,coupling,bare,p)
  if(len_trim(mode)>0.and.trim(mode)/='basis_nan'.and.trim(mode)/='values_nan'.and. &
     trim(mode)/='output_overflow') error stop 'expected curvature rejection missing'
  ! Closed-form symmetric-denominator sum; rounding allowance 1e-12 eV*A^2.
  expected(1,1)=.1_dp-2._dp/3._dp;expected(2,2)=.2_dp-5._dp/2._dp
  expected(1,2)=cmplx(-5._dp/12._dp,1.55_dp,dp);expected(2,1)=conjg(expected(1,2))
  if(maxval(abs(p-expected))>1e-12_dp) error stop 'curvature analytic reference'
  original=p
  rotation=0._dp;rotation(1,1)=exp(cmplx(0._dp,.31_dp,dp));rotation(2,2)=exp(cmplx(0._dp,.73_dp,dp))
  call complete_complement_curvature(edges,excluded,matmul(coupling,rotation), &
    matmul(conjg(transpose(rotation)),matmul(bare,rotation)),rotated)
  expected=matmul(conjg(transpose(rotation)),matmul(original,rotation))
  if(maxval(abs(rotated-expected))>1e-12_dp) error stop 'curvature covariance'
  call complete_complement_curvature([0._dp],[1e-14_dp], &
    reshape([cmplx(1e-7_dp,0._dp,dp)],[1,1]),reshape([cmplx(0._dp,0._dp,dp)],[1,1]),p)
  if(abs(p(1,1)+1._dp)>1e-12_dp) error stop 'small denominator discarded'
  ! Empty complement is meaningful when all states are retained.
  call complete_complement_curvature([0._dp],[real(dp)::], &
    reshape([complex(dp)::],[0,1]),reshape([cmplx(2._dp,0._dp,dp)],[1,1]),p)
  if(abs(p(1,1)-2._dp)>1e-12_dp) error stop 'empty complement'
  a%nrows=2;a%ncols=2;a%nnz=4
  allocate(a%values(4),a%colind(4),a%rowptr(3))
  a%rowptr=[1,3,5];a%colind=[1,2,1,2]
  a%values=[cmplx(2._dp,0._dp,dp),cmplx(0._dp,1._dp,dp), &
    cmplx(0._dp,-1._dp,dp),cmplx(3._dp,0._dp,dp)]
  expected(1,:) = a%values(1:2);expected(2,:)=a%values(3:4)
  phi=0._dp;phi(1,1)=1._dp;phi(2,2)=1._dp
  select case(trim(mode))
  case('basis_nan')
    phi(1,1)=cmplx(ieee_value(0._dp,ieee_quiet_nan),0._dp,dp)
  case('values_nan')
    a%values(1)=cmplx(ieee_value(0._dp,ieee_quiet_nan),0._dp,dp)
  case('output_overflow')
    phi(1,1)=1e308_dp
  end select
  call project_normal_derivative(phi,a,p)
  if(len_trim(mode)>0) error stop 'expected derivative rejection missing'
  if(maxval(abs(p-expected))>1e-12_dp) error stop 'derivative analytic reference'
  original=p
  call project_normal_derivative(matmul(phi,rotation),a,rotated)
  expected=matmul(conjg(transpose(rotation)),matmul(original,rotation))
  if(maxval(abs(rotated-expected))>1e-12_dp) error stop 'derivative covariance'
  print *, 'normal projection analytic and covariance checks PASS'
end program
