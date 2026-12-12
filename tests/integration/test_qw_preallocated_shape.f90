program test_qw_preallocated_shape
  use definitions, only: dp, simulation_config
  use parameters, only: paramDatabase
  use confinement_init, only: confinementInitialization
  implicit none
  type(simulation_config) :: cfg
  real(dp), allocatable :: profile(:,:), terms(:,:,:)
  character(len=8) :: axis
  cfg%confinement = 'qw'
  cfg%num_layers = 1
  cfg%FDorder = 2
  cfg%z = [0._dp, 1._dp, 2._dp, 3._dp, 4._dp]
  cfg%int_start_pos = [1]
  cfg%int_end_pos = [5]
  allocate(cfg%material_names(1), cfg%params(1))
  call get_command_argument(1, axis)
  select case (axis)
  case ('first')
    allocate(terms(3,5,10))
  case ('second')
    allocate(terms(5,3,10))
  case ('third')
    allocate(terms(5,5,9))
  case default
    error stop 'test requires a dimension'
  end select
  cfg%material_names(1) = 'GaAs'
  call paramDatabase(cfg%material_names, 1, cfg%params)
  terms = 0._dp
  call confinementInitialization(cfg, profile, terms)
end program test_qw_preallocated_shape
