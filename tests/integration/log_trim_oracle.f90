program log_trim_oracle
  use definitions, only: dp
  use pfaffian, only: lattice_trim_candidate,lattice_trim_log_candidate
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  complex(dp) :: A(2,2),T(2,2)
  real(dp) :: old0,oldpi,logs(2),gaps(2),topological_logs(2),scaled_logs(2),scaled_gaps(2)
  integer :: old_candidate,candidate,signs(2),status

  A=cmplx(0._dp,0._dp,dp);T=A
  A(1,1)=0.2_dp;A(2,2)=-0.2_dp
  T(1,1)=cmplx(-1._dp,0.2_dp,dp);T(2,2)=-conjg(T(1,1))
  T(1,2)=cmplx(0.7_dp,0.2_dp,dp);T(2,1)=-conjg(T(1,2))
  call compare_with_legacy()
  if(candidate/=-1.or.any(signs==0).or.any(.not.ieee_is_finite(logs))) error stop 'topological case'
  topological_logs=logs

  A=cmplx(0._dp,0._dp,dp);T=A
  A(1,1)=3._dp;A(2,2)=-3._dp;T(1,1)=-1._dp;T(2,2)=1._dp
  call compare_with_legacy()
  if(candidate/=1) error stop 'trivial case'

  A(1,1)=A(1,1)+cmplx(0._dp,0.1_dp,dp)
  call lattice_trim_log_candidate(A,T,candidate,signs,logs,gaps,status)
  if(status==0.or.candidate/=0.or.any(signs/=0).or.any(logs/=huge(1._dp)).or.any(gaps/=huge(1._dp)) &
     ) error stop 'atomic invalid-PHS failure'

  A=cmplx(0._dp,0._dp,dp);T=A
  A(1,1)=2._dp;A(2,2)=-2._dp;T(1,1)=-1._dp;T(2,2)=1._dp
  call lattice_trim_log_candidate(A,T,candidate,signs,logs,gaps,status)
  if(status==0.or.candidate/=0.or.any(signs/=0)) error stop 'endpoint closure accepted'

  A=cmplx(0._dp,0._dp,dp);T=A
  A(1,1)=0.2_dp;A(2,2)=-0.2_dp
  T(1,1)=cmplx(-1._dp,0.2_dp,dp);T(2,2)=-conjg(T(1,1))
  T(1,2)=cmplx(0.7_dp,0.2_dp,dp);T(2,1)=-conjg(T(1,2))
  call lattice_trim_log_candidate(1.e100_dp*A,1.e100_dp*T,candidate,signs,scaled_logs,scaled_gaps,status)
  if(status/=0.or.candidate/=-1.or.any(.not.ieee_is_finite(scaled_logs)).or.any(scaled_gaps<=0._dp)) &
     error stop 'large-scale case'
  if(maxval(abs(scaled_logs-topological_logs-log(1.e100_dp)))>1.e-10_dp) error stop 'log scale'
contains
  subroutine compare_with_legacy()
    call lattice_trim_candidate(A,T,old_candidate,old0,oldpi,status)
    if(status/=0) error stop 'legacy rejected fixture'
    call lattice_trim_log_candidate(A,T,candidate,signs,logs,gaps,status)
    if(status/=0.or.candidate/=old_candidate.or.candidate/=signs(1)*signs(2)) error stop 'oracle mismatch'
    if(any(gaps<=0._dp)) error stop 'endpoint gap'
  end subroutine
end program log_trim_oracle
