"""Exercise the real direct-wire guard with certified synthetic eigenpairs.

The guard and policy are extracted from the application sources.  Cleanup and
subsequent publication are test stubs, so this is not an end-to-end app run.
"""
from pathlib import Path
import subprocess
import sys
import tempfile

compiler, source_dir = sys.argv[1:]
root = Path(source_dir)
app = (root / 'src/apps/main_topology.f90').read_text()
app = app[app.index('  subroutine run_bdg_wire('):]
start = app.index('    if (.not. bdg_sample_spectrum_usable(')
end = app.index('    end if', start) + len('    end if')
guard = app[start:end]
obs = (root / 'src/physics/bdg_observables.f90').read_text()
start = obs.index('  pure logical function bdg_sample_spectrum_usable(')
marker = '  end function bdg_sample_spectrum_usable'
policy = obs[start:obs.index(marker, start) + len(marker)]
program = '''program direct_guard_test
  use iso_fortran_env, only: real64
  implicit none
  integer, parameter :: dp=real64
  type result_t
    logical :: converged
    integer :: nev_found,m0_used,backend_info
  end type
  type(result_t) :: eigen_res_local
  integer :: Ntot_local,H_bdg_csr,eigen_solver_local,wsetup,j,u
  real(dp) :: h(8,8), eigenvalues(4), vectors(8,4), residual
  character(len=16) :: mode
  h=0._dp;vectors=0._dp
  do j=1,8
    h(j,j)=real(j,dp)/10._dp
  enddo
  do j=1,4
    eigenvalues(j)=h(j,j);vectors(j,j)=1._dp
    residual=maxval(abs(matmul(h,vectors(:,j))-eigenvalues(j)*vectors(:,j)))
    if(residual>1e-14_dp.or.abs(sum(vectors(:,j)**2)-1._dp)>1e-14_dp) error stop 'invalid synthetic eigenpair'
  enddo
  Ntot_local=4;eigen_res_local%converged=.true.;eigen_res_local%nev_found=4
  eigen_res_local%m0_used=4;eigen_res_local%backend_info=0
  call get_command_argument(1,mode)
  if(trim(mode)=='unsaturated')eigen_res_local%m0_used=8
''' + guard + '''
  open(newunit=u,file='phase-map.dat',status='replace');write(u,'(A)')'published';close(u)
contains
''' + policy + '''
  subroutine bdg_wire_cleanup(hc,er,solver,ws)
    integer,intent(inout) :: hc,solver,ws
    type(result_t),intent(inout) :: er
    print *, 'cleanup reached'
  end subroutine
end program
'''
with tempfile.TemporaryDirectory(prefix='bdg-direct-guard-') as tmp:
    path = Path(tmp)
    src, exe = path / 'guard.f90', path / 'guard'
    src.write_text(program)
    subprocess.run([compiler, '-std=f2018', '-ffree-line-length-none', '-fcheck=all',
                    '-O0', str(src), '-o', str(exe)], check=True)
    marker = path / 'phase-map.dat'
    sentinel = b'prior map\n'
    marker.write_bytes(sentinel)
    saturated = subprocess.run([str(exe), 'saturated'], cwd=path, capture_output=True, text=True, timeout=10)
    if saturated.returncode == 0 or 'incomplete FEAST spectrum' not in saturated.stdout + saturated.stderr:
        raise AssertionError('saturated guard did not reject: ' + saturated.stdout + saturated.stderr)
    if 'cleanup reached' not in saturated.stdout or marker.read_bytes() != sentinel:
        raise AssertionError('cleanup missing or prior map replaced')
    accepted = subprocess.run([str(exe), 'unsaturated'], cwd=path, capture_output=True, text=True, timeout=10)
    if accepted.returncode != 0 or marker.read_text() != 'published\n':
        raise AssertionError('unsaturated control did not continue: ' + accepted.stdout + accepted.stderr)
print('PASS: saturated direct-wire guard rejects certified synthetic eigenpairs without publication')
