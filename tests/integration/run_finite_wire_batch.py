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
    center, right, residual = map(float, (work / "finite-batch.dat").read_text().split())
    # Independent full LU of the current, phase-corrected blocks; see
    # docs/recovery/forensics/2026-10-31-full-wire-current-oracle/.
    assert math.isfinite(center) and abs(center - .42179715249376393) < 1e-10
    assert math.isfinite(right) and abs(right - .26338785025692518) < 1e-10
    assert math.isfinite(residual) and residual < 1e-10
    print(f"PASS batched electron traces={center:.16g},{right:.16g}/eV; residual={residual:.3g}; no Majorana certificate")
