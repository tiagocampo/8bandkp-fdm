program test_qw_unsupported_direction
  use definitions, only: dp, paramStruct
  use confinement_init, only: confinementInitialization_raw
  implicit none
  real(dp) :: z(3), terms(3,3,10)
  real(dp), allocatable :: profile(:,:)
  type(paramStruct) :: params(1)
  character(len=255) :: material(1)
  z = [0.0_dp, 1.0_dp, 2.0_dp]
  terms = 0.0_dp
  material = 'GaAs'
  call confinementInitialization_raw(z, [1], [3], material, 1, params, 'x', profile, terms, 2)
  error stop 'unsupported direction unexpectedly returned'
end program
