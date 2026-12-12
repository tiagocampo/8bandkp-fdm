program bdg_writer_paths
  use definitions, only: dp
  use outputFunctions, only: write_bdg_ldos, write_bdg_ldos_nambu, write_bdg_spectral, write_majorana_profile, &
    write_bdg_eigenvalues, write_bdg_lowest_state_profile
  implicit none
  character(len=16) :: mode
  call get_command_argument(1, mode)
  select case (trim(mode))
  case ('eigenvalues')
    call write_bdg_eigenvalues([0.0_dp], 'kz', 0.0_dp)
    stop
  case ('lowest')
    call write_bdg_lowest_state_profile([0.0_dp], [1.0_dp], 0.0_dp, 0.1_dp, 1.0_dp)
    stop
  case ('profile')
    call write_majorana_profile([0.0_dp], [1.0_dp], 'kz', 0.0_dp, 1.0_dp, 1)
    stop
  case ('ldos')
    call write_bdg_ldos([0.0_dp], [1.0_dp], 0.0_dp, 'missing/ldos.dat')
    stop
  case ('nambu')
    call write_bdg_ldos_nambu([1.0_dp], [0.0_dp], 0.0_dp, 'missing/nambu.dat')
    stop
  case ('spectral')
    call write_bdg_spectral([0.0_dp], [0.0_dp], reshape([1.0_dp],[1,1]), 'missing/spectral.dat')
    stop
  end select
  call write_bdg_ldos([0.0_dp], [1.0_dp], 0.0_dp)
  call write_bdg_ldos([0.0_dp], [2.0_dp], 0.1_dp, 'output/ldos_k2.dat')
  call write_bdg_ldos_nambu([1.0_dp,0.0_dp], [0.0_dp,2.0_dp], 0.0_dp)
  call write_bdg_ldos_nambu([3.0_dp,0.0_dp], [0.0_dp,4.0_dp], 0.1_dp, 'output/nambu_k2.dat')
  call write_bdg_spectral([0.0_dp], [0.0_dp], reshape([1.0_dp],[1,1]))
  call write_bdg_spectral([0.1_dp], [0.0_dp], reshape([2.0_dp],[1,1]), 'output/spectral_k2.dat')
end program
