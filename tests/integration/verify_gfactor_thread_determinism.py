#!/usr/bin/env python3
"""Check OpenMP-safe g-factor accumulation and thread determinism."""

# COVERAGE: observable=g*_cb geometry=QW material=GaAs/AlGaAs tier=verification

from __future__ import annotations

import math
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


def read_certificate(path: Path) -> dict[str, str]:
    values: dict[str, str] = {}
    for line in path.read_text().splitlines():
        if "=" in line:
            key, value = line.split("=", 1)
            values[key.strip()] = value.strip()
    return values


def run_case(executable: Path, config: Path, threads: int, root: Path) -> dict[str, str]:
    workdir = root / f"omp-{threads}"
    workdir.mkdir()
    shutil.copy2(config, workdir / "input.toml")
    (workdir / "output").mkdir()
    environment = dict(os.environ, OMP_NUM_THREADS=str(threads))
    completed = subprocess.run(
        [str(executable)], cwd=workdir, env=environment,
        capture_output=True, text=True, timeout=300,
    )
    if completed.returncode != 0:
        raise AssertionError(
            f"OMP={threads} failed:\n{completed.stdout[-2000:]}{completed.stderr[-2000:]}"
        )
    certificate = workdir / "output" / "gfactor_certificate.dat"
    if not certificate.is_file():
        raise AssertionError(f"OMP={threads} did not produce a certificate")
    return read_certificate(certificate)


def main() -> int:
    if len(sys.argv) != 3:
        print("usage: verify_gfactor_thread_determinism.py <gfactor-exe> <config>")
        return 2
    executable = Path(sys.argv[1]).resolve()
    config = Path(sys.argv[2]).resolve()
    root = Path(tempfile.mkdtemp(prefix="gfactor-omp-"))
    try:
        serial = run_case(executable, config, 1, root)
        parallel = run_case(executable, config, 4, root)
        if serial.get("status") != "certified" or parallel.get("status") != "certified":
            raise AssertionError("both thread counts must produce certified results")
        if int(parallel.get("parallel_threads", "0")) < 4:
            raise AssertionError("certificate did not record the requested OpenMP width")
        for axis in "xyz":
            a = float(serial[f"g_{axis}"])
            b = float(parallel[f"g_{axis}"])
            if not math.isfinite(a) or not math.isfinite(b):
                raise AssertionError(f"non-finite g_{axis}: {a}, {b}")
            if abs(a - b) > 1.0e-10:
                raise AssertionError(f"OMP changed g_{axis}: {a} vs {b}")
        print("PASS: g-factor accumulation is thread-deterministic and reports OpenMP width")
        return 0
    except (AssertionError, OSError, subprocess.TimeoutExpired, ValueError) as error:
        print(f"FAIL: {error}")
        return 1
    finally:
        shutil.rmtree(root, ignore_errors=True)


if __name__ == "__main__":
    raise SystemExit(main())
