"""Explicit sampled energy grid, not a continuous-gap certificate."""
from pathlib import Path
import subprocess
import tempfile
import shutil
import sys
import os
import math
exe,config=(Path(x).resolve() for x in sys.argv[1:3])
args=['3','400','.2','.00005','.0001','1','2','2','2','2','3','0']
with tempfile.TemporaryDirectory() as directory:
    work=Path(directory)
    for bad in ('nan','0 trailing','1e9999'):
        run=subprocess.run([str(exe),*args[:-1],bad],cwd=work,capture_output=True,text=True,timeout=5)
        assert run.returncode and not (work/'region_spectrum.dat').exists()
    shutil.copy2(config,work/'input.toml')
    run=subprocess.run([str(exe),*args],cwd=work,capture_output=True,text=True,timeout=120,
        env=dict(os.environ,OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1'))
    if run.returncode:raise RuntimeError(run.stdout+run.stderr)
    lines=(work/'region_spectrum.dat').read_text().splitlines()
    data=[list(map(float,line.split())) for line in lines if line and not line.startswith('#')]
    assert data[0]==[3.,400.,100.,.2,.0001,2.]
    for row,bounds in zip(data[1:4],[(1,2),(2,2),(2,3)]):
        assert row==[*bounds,*(100*x for x in bounds),bounds[1]-bounds[0]+1]
    # Direct LU region means in eV⁻¹ (see HANDOFF.md for the full-Nambu reference).
    expected = [
        [.00005, 0.68524798917252583, 0.84367566301726815, 0.68524798917252039],
        [0., 0.68518500275683292, 0.84359430499551857, 0.68518500275681726],
    ]
    for actual,reference in zip(data[4:6],expected):
        assert len(actual)==4 and all(math.isfinite(x) and abs(x-y)<1e-10 for x,y in zip(actual,reference)), (
            f"LDOS grid mismatch (absolute tolerance 1e-10)\n"
            f"actual [E, left, center, right]: {data[4:6]}\n"
            f"expected: {expected}\nresidual: {data[6:7]}"
        )
    assert len(data)==7 and math.isfinite(data[6][0]) and data[6][0]<1e-10
    assert not (work/'regions.dat').exists()
    assert 'full_Nambu_trace_per_eV' in '\n'.join(lines)
    print('PASS explicit energy-grid output; no continuous-gap/Majorana certificate')
