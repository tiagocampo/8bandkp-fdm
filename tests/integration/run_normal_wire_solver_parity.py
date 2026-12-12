"""Actual signed-k normal wire DENSE/FEAST energies and raw optical strengths."""
from pathlib import Path
import json
import hashlib
import tomllib
import math
import os
import re
import subprocess
import sys
import tempfile
import time

exe, fixture = [Path(x).resolve() for x in sys.argv[1:3]]
config = fixture.read_text()
expected_count = int(sys.argv[3]) if len(sys.argv) > 3 else 6
nx = tomllib.loads(config)["wire"]["nx"]
assert 4 <= expected_count <= 8*nx*tomllib.loads(config)["wire"]["ny"]
native_timeout = int(sys.argv[4]) if len(sys.argv) > 4 else (600 if nx > 23 else (300 if nx > 19 else 120))
if not 1 <= native_timeout <= 1800:
    raise ValueError("native timeout must be in [1,1800] seconds")
bx = float(sys.argv[5]) if len(sys.argv) > 5 else 0.005
if not math.isfinite(bx) or bx == 0:
    raise ValueError("diagnostic Bx_T must be finite and nonzero")
env = dict(os.environ, OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
reports = {}
with tempfile.TemporaryDirectory(prefix="wire-parity-") as folder:
    for backend in ("DENSE", "FEAST"):
        work = Path(folder) / backend
        work.mkdir()
        (work / "input.toml").write_text(config.replace('method = "FEAST"', f'method = "{backend}"'))
        started = time.monotonic()
        run = subprocess.run([str(exe), str(expected_count), str(bx)], cwd=work, env=env, capture_output=True, text=True, timeout=native_timeout)
        elapsed = time.monotonic() - started
        assert run.returncode == 0, (backend, run.stdout + run.stderr)
        actual = "dense LAPACK" if backend == "DENSE" else "FEAST"
        assert len(re.findall(re.escape(actual) + r"\s+returned=\s*6\b", run.stdout)) == 2, run.stdout
        def table(name, columns):
            rows = [[float(x) for x in line.split()] for line in (work / name).read_text().splitlines()
                    if line.strip() and not line.startswith("#")]
            assert len(rows) == 2 and all(len(row) == columns for row in rows)
            assert all(math.isfinite(v) for row in rows for v in row)
            assert [row[0] for row in rows] == [-0.015, 0.015]
            return rows
        magnetic = [float(x) for x in (work / "effective_magnetic_parameters.dat").read_text().split()]
        if len(magnetic) != 5 or not all(math.isfinite(x) for x in magnetic):
            raise ValueError("invalid effective magnetic parameters")
        if magnetic[:3] != [bx, 0.0, 0.0] or magnetic[3] != tomllib.loads(config)["bdg"]["g_factor"] or magnetic[4] <= 0:
            raise ValueError("effective magnetic parameters do not match diagnostic contract")
        reports[backend] = {"effective_magnetic_parameters": {"B_vec_T": magnetic[:3], "g_factor": magnetic[3], "mu_B_eV_per_T": magnetic[4]},"elapsed_s": elapsed, "energies": table("energies.dat", 5), "observables": table("observables.dat", 6)}
        # Finite-field splitting magnitude, not a signed g factor or B->0 derivative.
        scale = magnetic[4] * math.hypot(*magnetic[:3])
        reports[backend]["splitting_magnitudes_muB"] = [
            [row[0], row[1]/scale, row[2]/scale] for row in reports[backend]["observables"]]
    if reports["DENSE"]["effective_magnetic_parameters"] != reports["FEAST"]["effective_magnetic_parameters"]:
        raise ValueError("different effective magnetic parameters across backends")
    errors = {}
    for name, key, indices, tolerance in (
            ("energy_eV", "energies", range(1, 5), 1e-10),
            ("splitting_eV", "observables", (1, 2), 1e-10),
            ("raw_strength_eV2A2", "observables", (3, 4, 5), 1e-7)):
        error = max(abs(a[i]-b[i]) for a, b in zip(reports["DENSE"][key], reports["FEAST"][key]) for i in indices)
        assert error < tolerance, (name, error)
        errors[name] = error
    print(json.dumps({"max_errors": errors, "actual_backends": ["dense LAPACK", "FEAST"],
                      "configuration": tomllib.loads(config),
                      "executable_sha256": hashlib.sha256(exe.read_bytes()).hexdigest(),
                      "configuration_sha256": hashlib.sha256(fixture.read_bytes()).hexdigest(),
                      "magnetic_response_convention": "positive doublet splitting / (mu_B * |B|); finite field, not signed g",
                      "backend_reports": reports, "native_timeout_s": native_timeout, "window_count": expected_count, "continuum_or_Majorana_certificate": False}))
