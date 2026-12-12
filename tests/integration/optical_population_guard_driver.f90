program optical_population_guard_driver
  use definitions, only: dp, optics_config
  use optical_spectra, only: optics_engine, optics_init, optics_set_gain_populations_from_sweep, optics_set_wire_gain_populations_from_sweep
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  implicit none
  type(optics_engine) :: engine
  type(optics_config) :: config
  real(dp) :: energies(4,3), weights(3)
  character(len=32) :: mode
  integer :: point
  logical :: wire

  call get_command_argument(1,mode)
  config%confinement='qw'
  config%gain_enabled=.true.
  config%gain_carrier_density=1.0e12_dp
  config%temperature=300.0_dp
  wire=index(trim(mode),'wire_')==1
  if (wire) then
    mode=mode(6:)
    config%confinement='wire'
    config%gain_line_density=1.0e4_dp
  end if
  weights=[0.0_dp,1.0e-4_dp,2.0e-4_dp]
  do point=1,3
    energies(1:2,point)=-0.7_dp-0.02_dp*real(point-1,dp)
    energies(3:4,point)=0.7_dp+0.1_dp*real(point-1,dp)
  end do
  select case(trim(mode))
  case('negative')
    weights(1)=-1.0e-4_dp
  case('nonfinite')
    energies(1,1)=ieee_value(0.0_dp,ieee_quiet_nan)
  case('shape','valid')
  case('capacity')
    config%gain_carrier_density=8.0e12_dp
    config%gain_line_density=8.0e4_dp
  case('temperature')
    config%temperature=0.0_dp
  case('geometry')
    config%confinement='wire'
    if (wire) config%confinement='qw'
  case('missing')
    config%gain_line_density=0.0_dp
  case('nan_density')
    config%gain_line_density=ieee_value(0.0_dp,ieee_quiet_nan)
  case default
    error stop 'unknown population guard mode'
  end select
  call optics_init(engine,config)
  if (wire) then
    if (mode=='shape') then
      call optics_set_wire_gain_populations_from_sweep(engine,energies(:,:2),weights,2,2)
    else
      call optics_set_wire_gain_populations_from_sweep(engine,energies,weights,2,2)
    end if
  else
    if (mode=='shape') then
      call optics_set_gain_populations_from_sweep(engine,energies(:,:2),weights,2,2)
    else
      call optics_set_gain_populations_from_sweep(engine,energies,weights,2,2)
    end if
  end if
  if (.not. engine%gain_fermi_computed) error stop 'population state not initialized'
  print '(a)', 'population accepted'
end program optical_population_guard_driver
