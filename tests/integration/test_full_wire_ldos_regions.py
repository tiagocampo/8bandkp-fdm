"""Explicit argument-driven auxiliary consumer; no Majorana acceptance claim."""
from pathlib import Path
import os
import shutil
import subprocess
import sys
import tempfile
import math

exe,config=(Path(x).resolve() for x in sys.argv[1:3])
args=['3','400','.2','0','.0001','1','2','2','2','2','3']
with tempfile.TemporaryDirectory() as directory:
    work=Path(directory)
    # Shared star runner has no argv support; this auxiliary requires explicit argv.
    for invalid in (args[:-1],args[:5]+['2','1']+args[7:],args[:4]+['0']+args[5:]):
        run=subprocess.run([str(exe),*invalid],cwd=work,capture_output=True,text=True,timeout=5)
        assert run.returncode != 0 and not (work/'regions.dat').exists()
    shutil.copy2(config,work/'input.toml')
    run=subprocess.run([str(exe),*args],cwd=work,capture_output=True,text=True,timeout=120,
        env=dict(os.environ,OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1'))
    if run.returncode:raise RuntimeError(run.stdout+run.stderr)
    lines=(work/'regions.dat').read_text().splitlines()
    data=[line.split() for line in lines if line.strip() and not line.startswith('#')]
    assert list(map(float,data[0])) == [3.,400.,100.,.2,0.,.0001]
    # Direct LU region means in eV⁻¹ (see HANDOFF.md for the full-Nambu reference).
    expected = [0.68518497911181364, 0.84359427470452386, 0.68518497911180809]
    assert len(data) == 5, f'expected metadata, three regions and residual, got {len(data)} rows'
    mismatches = []
    for row,bounds,value in zip(data[1:4],[(1,2),(2,2),(2,3)],expected):
        first,last,x0,x1,count,rho=map(float,row)
        assert (first,last)==bounds and (x0,x1)==tuple(x*100 for x in bounds)
        assert count == last-first+1, f'region {bounds}: unexpected cell count {count}'
        if not (math.isfinite(rho) and abs(rho-value) < 1e-10):
            mismatches.append(f'region {bounds}: rho={rho:.17g}, expected={value:.17g}, delta={rho-value:.6e}')
    if mismatches:
        raise AssertionError("LDOS mismatch at E=0 eV (absolute tolerance 1e-10):\n" + "\n".join(mismatches))
    assert math.isfinite(float(data[4][0])) and float(data[4][0])<1e-10
    assert 'mean_full_Nambu_trace_per_eV' in '\n'.join(lines)
    print('PASS explicit Nambu regions and metadata; no physical certificate')
