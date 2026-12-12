"""Actual full-wire BdG partition workflow; no controlled-model adoption or Majorana certificate."""
from pathlib import Path
import json
import os
import subprocess
import sys
import tempfile
import tomllib
import numpy as np

exe, fixture = (Path(x).resolve() for x in sys.argv[1:3])
app_mode = len(sys.argv) > 3 and sys.argv[3] == "--app"
arguments = ["--export-full-bdg-schur"] if app_mode else []
with tempfile.TemporaryDirectory(prefix="bdg-schur-") as directory:
    work = Path(directory)
    (work / "input.toml").write_bytes(fixture.read_bytes())
    def artifact(name):
        return work / "output" / ("full_bdg_schur_" + name) if app_mode else work / name
    if app_mode:
        for args, message in ((["--unknown-diagnostic"], "unknown argument"),
                              (["--export-full-bdg-schur", "--verify-selected-ldos"], "at most one"),
                              (["--verify-selected-ldos"], "requires controlled BdG wire")):
            rejected = subprocess.run([str(exe), *args], cwd=work, capture_output=True, text=True, timeout=10)
            if rejected.returncode == 0 or message not in rejected.stderr:
                raise ValueError("diagnostic CLI guard failed: " + str(args))
    run = subprocess.run([str(exe), *arguments], cwd=work, capture_output=True, text=True, timeout=180,
                         env=dict(os.environ, OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1"))
    if run.returncode:
        raise RuntimeError(run.stdout + run.stderr)
    config = tomllib.loads(fixture.read_text())["bdg"]
    parameters = np.loadtxt(artifact("parameters.dat"))
    expected = np.array([config["mu"], config["delta_0"], abs(config["kz"]), *config["B_vec"], config["g_factor"]])
    if parameters.shape != (7,) or not np.array_equal(parameters, expected):
        raise ValueError("exported parameters differ from explicit BdG input")
    scope = artifact("scope.txt").read_text()
    if not scope.startswith("COMPLETE EXPERIMENTAL") or "No controlled synthetic Rashba" not in scope or "No self-consistency" not in scope:
        raise ValueError("missing experimental scope")
    fields = artifact("phs-state-results.dat").read_text().split()
    errors = [float(x) for x in fields[:6]]
    if len(fields) != 10 or not all(np.isfinite(x) and x < 1e-10 for x in errors):
        raise ValueError("BdG state/covariance gates failed")
    if any(flag not in ("T", "F") for flag in fields[6:]):
        raise ValueError("invalid numerical path telemetry")
    if fields[6:8] != ["F", "F"]:
        raise ValueError("fixture unexpectedly required full dense fallback")
    states = []
    roots = []
    for name in ("positive", "negative"):
        path = artifact(name + "-states.bin")
        n, m = map(int, np.fromfile(path, dtype=np.int32, count=2))
        if n < 2 or n % 2 or m != 8 or path.stat().st_size != 8 + 8*m + 16*n*m:
            raise ValueError("invalid compact states payload")
        roots.append(np.fromfile(path, dtype=np.float64, count=m, offset=8))
        a = np.fromfile(path, dtype=np.complex128, offset=8 + 8*m).reshape((n, m), order="F")
        if not np.isfinite(a).all() or np.max(abs(a.conj().T @ a - np.eye(m))) > 1e-10:
            raise ValueError("invalid state Gram")
        states.append(a)
    if states[0].shape != states[1].shape or not all(np.isfinite(x).all() for x in roots):
        raise ValueError("incompatible signed-k outputs")
    print(json.dumps({"state_and_PH_errors": errors, "dense_fallback_used": fields[6:8], "ritz_refinement_used": fields[8:],
                      "state_shape": list(states[0].shape), "Majorana_certificate": False}))
