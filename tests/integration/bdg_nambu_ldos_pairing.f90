! Paired two-level BdG resolvent: Nambu projections must retain Delta.
program bdg_nambu_ldos_pairing
  use definitions, only: dp, pi_dp
  use sparse_matrices, only: csr_matrix, csr_build_from_coo
  use spectral_bdg_wire, only: compute_bdg_ldos, compute_bdg_ldos_nambu
  implicit none
  type(csr_matrix) :: h
  complex(dp) :: vals(4), z, denom
  real(dp), allocatable :: total(:), electron(:), hole(:)
  real(dp) :: energy, eta, eps, delta, ref_e, ref_h
  integer :: i
  eps=.1_dp; delta=.2_dp; eta=.01_dp
  vals=[cmplx(eps,0._dp,dp),cmplx(delta,0._dp,dp), &
        cmplx(delta,0._dp,dp),cmplx(-eps,0._dp,dp)]
  call csr_build_from_coo(h,2,2,4,[1,1,2,2],[1,2,1,2],vals)
  do i=0,1
    energy=.13_dp*real(i,dp)
    z=cmplx(energy,eta,dp); denom=z*z-eps*eps-delta*delta
    ref_e=-aimag((z+eps)/denom)/pi_dp
    ref_h=-aimag((z-eps)/denom)/pi_dp
    call compute_bdg_ldos(h,energy,eta,total)
    call compute_bdg_ldos_nambu(h,energy,eta,electron,hole)
    if(abs(electron(1)-ref_e)>1e-10_dp) error stop 'paired electron LDOS mismatch'
    if(abs(hole(2)-ref_h)>1e-10_dp) error stop 'paired hole LDOS mismatch'
    if(electron(2)/=0._dp.or.hole(1)/=0._dp) error stop 'Nambu projection support mismatch'
    if(maxval(abs(electron+hole-total))>1e-10_dp) error stop 'Nambu LDOS sum mismatch'
    deallocate(total,electron,hole)
  end do
  print *, 'PASS paired analytic BdG resolvent and Nambu sum'
end program
