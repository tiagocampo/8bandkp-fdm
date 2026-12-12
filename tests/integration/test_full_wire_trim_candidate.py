from pathlib import Path
import os
import shutil
import subprocess
import sys
import tempfile
import tomllib
import math
exe,config=(Path(x).resolve() for x in sys.argv[1:3])
with tempfile.TemporaryDirectory() as directory:
    work=Path(directory);shutil.copy2(config,work/'input.toml')
    run=subprocess.run([str(exe),'100','.2','--trim-candidate'],cwd=work,capture_output=True,text=True,
        timeout=120,env=dict(os.environ,OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1'))
    if run.returncode:raise RuntimeError(run.stdout+run.stderr)
    text=(work/'wire_trim_candidate.dat').read_text()
    rows=[list(map(float,x.split())) for x in text.splitlines() if x and not x.startswith('#')]
    assert len(rows)==4 and rows[0][:3]==[100.,.2,1936.]
    cfg=tomllib.loads(config.read_text())['bdg']
    assert rows[1]==[cfg['mu'],cfg['delta_0'],*cfg['B_vec'],cfg['g_factor']]
    assert all(math.isfinite(x) for row in rows for x in row)
    assert rows[0][3] in (-1,1) and rows[2][1] in (-1,1) and rows[3][1] in (-1,1)
    assert rows[0][3]==rows[2][1]*rows[3][1] and rows[2][3]>0 and rows[3][3]>0
    assert abs(rows[2][3]-.0005357961715650566)<1e-10
    assert rows[2][0]==0 and abs(rows[3][0]-math.pi)<1e-14
    assert 'NOT established' in text
    print(text)
