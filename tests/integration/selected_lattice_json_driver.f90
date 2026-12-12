program selected_lattice_json_driver
  use definitions, only: dp
  use outward_intervals, only: real_interval_t
  use controlled_majorana_wire, only: write_selected_field_lattice_json
  use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan
  implicit none
  type(real_interval_t) :: gap,p0,ppi,defect
  integer :: u,mode,gap_status
  real(dp) :: bx,pitch
  character(len=8) :: argument
  call get_command_argument(1,argument)
  read(argument,*)mode
  gap=real_interval_t(1.2345678901234567e-7_dp,2.3456789012345678e-5_dp)
  p0=real_interval_t(-2.0_dp,-1.0_dp)
  ppi=real_interval_t(1.0_dp,2.0_dp)
  defect=real_interval_t(0.0_dp,1.0e-20_dp)
  bx=.631_dp;pitch=200.0_dp;gap_status=0
  select case(mode)
  case(1)
    gap=real_interval_t();gap_status=3
  case(2)
    p0=real_interval_t(-1.0_dp,0.0_dp)
  case(3)
    defect=real_interval_t(0.0_dp,1.0_dp)
  case(4)
    bx=ieee_value(0.0_dp,ieee_quiet_nan)
  case(5)
    pitch=0.0_dp
  end select
  open(newunit=u,file='selected.json',status='replace',action='write')
  write(u,'(a)') '{'
  call write_selected_field_lattice_json(u,bx,pitch,-1,gap,259,0,gap_status,p0,ppi,defect,0)
  write(u,'(a)') '"sentinel": true}'
  close(u)
end program
