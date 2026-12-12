program periodic_eigenstrain_driver

  use definitions, only: bir_pikus_blocks, dp, paramStruct, spatial_grid
  use geometry, only: grid_free, grid_init_rect
  use parameters, only: paramDatabase
  use strain_pde, only: compute_strain_wire
  use strain_solver, only: bir_pikus_blocks_free, compute_bir_pikus_blocks
  use strain_types, only: strain_result, strain_result_free

  implicit none

  real(dp), parameter :: period = 113.0_dp, layer_a = 90.0_dp, width = 100.0_dp
  real(dp), parameter :: gaas_a0 = 5.65325_dp, inas_a0 = 6.0583_dp
  type(spatial_grid) :: grid
  type(paramStruct) :: database(2), elastic_params(1), bp_params(2)
  type(strain_result) :: strain
  type(bir_pikus_blocks) :: bp
  character(len=255) :: materials(2), output_path, arg
  integer, allocatable :: elastic_ids(:,:), band_ids(:)
  real(dp), allocatable :: composition(:)
  integer :: nx, ny, ix, iy, ij, unit
  real(dp) :: dx, dy, x, y, alloy_a0, dbar, mean_c
  real(dp) :: c11, c12, c44, exx_el, eyy_el, sigma_xx, sigma_yy, sigma_xy

  call get_command_argument(1, output_path)
  call get_command_argument(2, arg)
  read(arg, *) nx
  call get_command_argument(3, arg)
  read(arg, *) ny
  if (len_trim(output_path) == 0 .or. nx < 3 .or. ny < 2) &
    error stop 'usage: periodic_eigenstrain_driver OUTPUT NX NY'

  materials = [character(len=255) :: 'GaAs', 'InAs']
  call paramDatabase(materials, 2, database)
  bp_params(2) = database(1)
  bp_params(1) = database(1)
  bp_params(1)%a0 = 0.8_dp * database(1)%a0 + 0.2_dp * database(2)%a0
  bp_params(1)%C11 = 0.8_dp * database(1)%C11 + 0.2_dp * database(2)%C11
  bp_params(1)%C12 = 0.8_dp * database(1)%C12 + 0.2_dp * database(2)%C12
  bp_params(1)%C44 = 0.8_dp * database(1)%C44 + 0.2_dp * database(2)%C44
  bp_params(1)%ac = 0.8_dp * database(1)%ac + 0.2_dp * database(2)%ac
  bp_params(1)%av = 0.8_dp * database(1)%av + 0.2_dp * database(2)%av
  bp_params(1)%b_dp = 0.8_dp * database(1)%b_dp + 0.2_dp * database(2)%b_dp
  bp_params(1)%d_dp = 0.8_dp * database(1)%d_dp + 0.2_dp * database(2)%d_dp

  c11 = (layer_a * database(1)%C11 + (period - layer_a) * bp_params(1)%C11) / period
  c12 = (layer_a * database(1)%C12 + (period - layer_a) * bp_params(1)%C12) / period
  c44 = (layer_a * database(1)%C44 + (period - layer_a) * bp_params(1)%C44) / period
  elastic_params(1) = database(1)
  elastic_params(1)%C11 = c11
  elastic_params(1)%C12 = c12
  elastic_params(1)%C44 = c44

  dx = period / real(nx, dp)
  dy = width / real(ny - 1, dp)
  allocate(elastic_ids(nx, ny), band_ids(nx * ny), composition(nx * ny))
  elastic_ids = 1
  call grid_init_rect(grid, nx, ny, dx, dy, elastic_ids)

  alloy_a0 = 0.8_dp * gaas_a0 + 0.2_dp * inas_a0
  dbar = (layer_a * gaas_a0 + (period - layer_a) * alloy_a0) / period
  do iy = 1, ny
    do ix = 1, nx
      ij = (iy - 1) * nx + ix
      x = -0.5_dp * period + real(ix - 1, dp) * dx
      if (abs(x) < 0.5_dp * (period - layer_a)) then
        composition(ij) = (alloy_a0 - dbar) / dbar
        band_ids(ij) = 1
      else
        composition(ij) = (gaas_a0 - dbar) / dbar
        band_ids(ij) = 2
      end if
    end do
  end do
  mean_c = sum(composition) / real(size(composition), dp)
  composition = composition - mean_c

  call compute_strain_wire(grid, elastic_params, grid%material_id, gaas_a0, &
    strain, eps_composition=composition, periodic_x=.true.)
  call compute_bir_pikus_blocks(strain, bp_params, band_ids, grid, bp)

  open(newunit=unit, file=trim(output_path), status='replace', action='write')
  write(unit, '(A)') '# x,y,material,composition,eps_xx,eps_yy,eps_zz,eps_xy,eps_xz,eps_yz,' // &
    'sigma_xx,sigma_yy,sigma_xy,delta_EHH,delta_ELH,delta_ESO,delta_Ec,R_re,R_im,QT2'
  do iy = 1, ny
    y = -0.5_dp * width + real(iy - 1, dp) * dy
    do ix = 1, nx
      ij = (iy - 1) * nx + ix
      x = -0.5_dp * period + real(ix - 1, dp) * dx
      exx_el = strain%eps_xx(ij) + composition(ij)
      eyy_el = strain%eps_yy(ij) + composition(ij)
      sigma_xx = c11 * exx_el + c12 * eyy_el
      sigma_yy = c12 * exx_el + c11 * eyy_el
      sigma_xy = 2.0_dp * c44 * strain%eps_xy(ij)
      write(unit, '(*(ES24.16,:,","))') x, y, real(band_ids(ij), dp), composition(ij), &
        strain%eps_xx(ij), strain%eps_yy(ij), strain%eps_zz(ij), strain%eps_xy(ij), &
        strain%eps_xz(ij), strain%eps_yz(ij), sigma_xx, sigma_yy, sigma_xy, &
        bp%delta_EHH(ij), bp%delta_ELH(ij), bp%delta_ESO(ij), bp%delta_Ec(ij), &
        real(bp%R_eps(ij), dp), aimag(bp%R_eps(ij)), bp%QT2_eps(ij)
    end do
  end do
  close(unit)

  call bir_pikus_blocks_free(bp)
  call strain_result_free(strain)
  call grid_free(grid)
  deallocate(elastic_ids, band_ids, composition)
end program periodic_eigenstrain_driver
