program bdg_split_nonfinite
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  use definitions, only: dp
  use spectral_bdg_wire, only: split_bdg_ldos_nambu
  implicit none
  real(dp), allocatable :: electron(:), hole(:)
  real(dp) :: sample(2)
  sample = [ieee_value(0.0_dp, ieee_quiet_nan), 1.0_dp]
  call split_bdg_ldos_nambu(sample, electron, hole)
end program
