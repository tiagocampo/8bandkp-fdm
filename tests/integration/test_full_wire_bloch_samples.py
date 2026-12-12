from pathlib import Path
import math
import os
import shutil
import subprocess
import sys
import tempfile
import tomllib
exe,config=(Path(x).resolve() for x in sys.argv[1:3])
with tempfile.TemporaryDirectory() as directory:
    work=Path(directory)
    for args in (['0','.2','0'],['100','.2','.1'],['100','nan','0']):
        run=subprocess.run([str(exe),*args],cwd=work,capture_output=True,text=True,timeout=5)
        assert run.returncode and not (work/'periodic_wire_samples.dat').exists()
    shutil.copy2(config,work/'input.toml')
    args=['100','.2','-.005','0','.005']
    run=subprocess.run([str(exe),*args],cwd=work,capture_output=True,text=True,timeout=120,
        env=dict(os.environ,OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1'))
    if run.returncode:raise RuntimeError(run.stdout+run.stderr)
    lines=(work/'periodic_wire_samples.dat').read_text().splitlines()
    rows=[list(map(float,line.split())) for line in lines if line and not line.startswith('#')]
    cfg=tomllib.loads(config.read_text())['bdg']
    assert rows[0][:2]==[100.,.2] and rows[0][2:]==[1936.,3.]
    assert rows[1]==[cfg['mu'],cfg['delta_0'],*cfg['B_vec'],cfg['g_factor']]
    assert len(rows)==5
    for row,k in zip(rows[2:],[-.005,0.,.005]):
        assert len(row)==8 and all(math.isfinite(x) for x in row) and row[:2]==[k,k*100]
        assert row[5:]==[rows[0][2]/2,0.,1e-10]
        assert row[3]<=0<=row[4] and row[2]>=0
        assert math.isclose(row[2],min(abs(row[3]),row[4]),rel_tol=1e-12)
    assert abs(rows[2][2]-rows[4][2])<1e-10
    print('PASS same-block sampled periodic gap/parameter metadata; no global/topology certificate')
    print('sampled gaps:',[row[2] for row in rows[2:]])
