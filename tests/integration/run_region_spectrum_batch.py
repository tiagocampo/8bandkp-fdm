from pathlib import Path
import os
import sys
import tempfile
from star_helpers import run_executable_capture

exe, config = (Path(x).resolve() for x in sys.argv[1:3])
for key in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ[key] = '1'
with tempfile.TemporaryDirectory() as work:
    run, _ = run_executable_capture(str(exe), str(config), work, timeout=120)
    if run.returncode:
        raise RuntimeError(run.stdout + run.stderr)
    if 'PASS batched sampled spectrum' not in run.stdout:
        raise RuntimeError('missing batched spectrum success marker')
    print(run.stdout.splitlines()[-1])
