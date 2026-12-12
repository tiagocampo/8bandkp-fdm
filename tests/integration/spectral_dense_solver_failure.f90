program spectral_dense_solver_failure
  use definitions, only: dp, simulation_config, init_grid_from_config
  use parameters, only: paramDatabase
  use green_functions, only: compute_spectral_function_bulk, compute_spectral_function_qw
  implicit none
  type(simulation_config) :: cfg
  real(dp), allocatable :: spectrum(:,:)
  real(dp) :: profile(5,3), kpterms(5,5,10)
  character(len=255) :: material(1)

  material = 'GaAs'
  allocate(cfg%params(1))
  call paramDatabase(material, 1, cfg%params)
  cfg%confinement = 'bulk'
  call compute_spectral_function_bulk(cfg, [0.0_dp], [0.0_dp], 0.1_dp, spectrum)
  if (size(spectrum) /= 0) error stop 'bulk dense failure returned a spectrum'

  cfg%confinement = 'qw'
  cfg%fd_step = 5
  cfg%FDorder = 2
  cfg%num_layers = 1
  cfg%totalSize = 50.0_dp
  cfg%delta = 10.0_dp
  cfg%dz = 10.0_dp
  cfg%bands%num_cb = 2
  cfg%bands%num_vb = 6
  cfg%evnum = 8
  call init_grid_from_config(cfg)
  profile = 0.0_dp
  profile(:,3) = 1.0_dp
  kpterms = 0.0_dp
  call compute_spectral_function_qw(cfg, profile, kpterms, [0.0_dp], [0.0_dp], 0.1_dp, spectrum)
  if (size(spectrum) /= 0) error stop 'QW dense failure returned a spectrum'
end program
