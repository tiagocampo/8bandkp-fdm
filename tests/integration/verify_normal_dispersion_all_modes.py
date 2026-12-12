"""Ensure the real full-band checker sees errors outside the lowest CB branch."""
from pathlib import Path
import os
import shutil
import subprocess
import sys
import tempfile

exe, config = [Path(x).resolve() for x in sys.argv[1:]]
with tempfile.TemporaryDirectory(prefix="all-modes-") as work:
    shutil.copyfile(config, Path(work) / "input.toml")
    env = dict(os.environ, OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    result = subprocess.run([str(exe)], cwd=work, env=env, capture_output=True, text=True, timeout=90)
    print(result.stdout)
    assert result.returncode == 0, result.stderr
