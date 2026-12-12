"""Library-only experimental full-model fixture; no physical adoption certificate."""
from pathlib import Path
import math
import os
import sys
import tempfile
from star_helpers import run_executable_capture

# Numerical API oracle only; does not certify a validation_universe physical cell.
exe, fixture = map(lambda x: Path(x).resolve(), sys.argv[1:3])
with tempfile.TemporaryDirectory(prefix="finite-api-") as directory:
    work = Path(directory)
    for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
        os.environ[name] = "1"
    run, _ = run_executable_capture(str(exe), str(fixture), str(work), timeout=180)
    if run.returncode:
        raise RuntimeError(run.stdout + run.stderr)
    ldos, residual = map(float, (work / "finite-api.dat").read_text().split())
    assert math.isfinite(ldos) and abs(ldos - .16655556902287141) < 1e-10
    assert math.isfinite(residual) and residual < 1e-10
    print(f"PASS electron trace={ldos:.16g}/eV, local inverse residual={residual:.3g}; no Majorana certificate")
