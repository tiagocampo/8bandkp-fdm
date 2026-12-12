program strain_q1_contract_driver
  use definitions, only: dp, spatial_grid, paramStruct
  use strain_types, only: strain_result
  use strain_q1_adapter, only: compute_strain_wire_q1
  implicit none
  type(spatial_grid) :: grid
  type(paramStruct) :: params(1)
  type(strain_result) :: strain
  character(len=32) :: mode, boundary
  logical :: periodic
  call get_command_argument(1,mode)
  grid%ndim=2; grid%nx=1; grid%ny=1
  grid%dx=2.0_dp; grid%dy=2.0_dp
  allocate(grid%x(1),grid%z(1),grid%coords(2,1),grid%material_id(1))
  grid%x=1.0_dp; grid%z=1.0_dp; grid%coords=1.0_dp; grid%material_id=1
  params(1)%a0=6.0_dp; params(1)%C11=10.0_dp
  params(1)%C12=3.0_dp; params(1)%C44=2.0_dp
  boundary='free'; periodic=.false.
  select case(trim(mode))
  case('valid')
  case('periodic')
    periodic=.true.
  case('cut')
    allocate(grid%cell_volume(1),grid%face_fraction_x(1,2),grid%face_fraction_y(1,2))
    grid%cell_volume=0.5_dp
    grid%face_fraction_x=1.0_dp; grid%face_fraction_y=1.0_dp
  case('implicit-boundary')
    boundary='automatic'
  case default
    error stop 'contract driver: unknown test mode'
  end select
  call compute_strain_wire_q1(grid,params,grid%material_id,5.94_dp,trim(boundary),strain,periodic_x=periodic)
end program strain_q1_contract_driver
