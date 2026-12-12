#!/usr/bin/env python3
"""Exercise the application's private certificate guard under GNU bounds checking."""
import subprocess
import sys
import tempfile
from pathlib import Path

compiler, source_dir, build_dir = sys.argv[1:]
source = (Path(source_dir) / 'src/apps/main_optics.f90').read_text()
start = source.index('  logical function is_canonical_certificate_config(cfg)')
end_marker = '  end function is_canonical_certificate_config'
end = source.index(end_marker, start) + len(end_marker)
guard = source[start:end]
driver = '''program guard_test
  use definitions, only: simulation_config, dp
  implicit none
  type(simulation_config) :: cfg
  cfg%confinement = 'qw'
  cfg%FDorder = 4
  cfg%fd_step = 201
  cfg%wave_vector%mode = 'kx'
  cfg%wave_vector%nsteps = 101
  cfg%wave_vector%max = 0.1_dp
  cfg%wave_vector%step = 0.01_dp
  cfg%bands%num_cb = 2
  cfg%bands%num_vb = 2
  if (is_canonical_certificate_config(cfg)) error stop 'unallocated materials accepted'
  allocate(cfg%material_names(2), cfg%z_min(2), cfg%z_max(2))
  cfg%material_names = ['Al30Ga70As', 'GaAs      ']
  cfg%z_min = [-200.0_dp, -50.0_dp]
  cfg%z_max = [200.0_dp, 50.0_dp]
  cfg%num_layers = 2
  if (is_canonical_certificate_config(cfg)) error stop 'unallocated z accepted'
  allocate(cfg%z(0))
  if (is_canonical_certificate_config(cfg)) error stop 'empty z accepted'
  deallocate(cfg%z)
  allocate(cfg%z(201))
  cfg%z = 0.0_dp
  cfg%z(1) = -200.0_dp
  cfg%z(201) = 200.0_dp
  cfg%grid%ndim = 1
  cfg%grid%ny = 201
  cfg%optics%enabled = .true.
  cfg%optics%num_energy_points = 300
  cfg%optics%E_min = 1.3_dp
  cfg%optics%gain_carrier_density = 0.0_dp
  cfg%solver%method = 'DENSE'
  if (.not. is_canonical_certificate_config(cfg)) error stop 'canonical config rejected'
  cfg%z(201) = 199.0_dp
  if (is_canonical_certificate_config(cfg)) error stop 'wrong z boundary accepted'
contains
''' + guard + '\nend program guard_test\n'
with tempfile.TemporaryDirectory(prefix='optical-guard-') as tmp:
    src = Path(tmp) / 'guard.f90'
    exe = Path(tmp) / 'guard'
    src.write_text(driver)
    subprocess.run([compiler, '-std=f2018', '-ffree-line-length-none', '-fcheck=all',
                    '-O0', '-I', str(Path(build_dir) / 'modules'), str(src),
                    '-o', str(exe)], check=True)
    subprocess.run([str(exe)], check=True)
