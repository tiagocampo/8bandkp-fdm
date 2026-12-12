#!/usr/bin/env python3
"""Compare the complete-spectrum wire g-factor route under DENSE and FEAST.

The wire Lowdin response is only meaningful when the FEAST window returns the
complete 8*nx*ny spectrum.  This test uses the smallest non-trivial square
GaAs wire that still exercises the CSR wire Hamiltonian, the commutator
velocity adapters, the g3 propagation derivative, target selection, and the
full complement certificate.
"""

# COVERAGE: observable=g*_cb geometry=wire material=GaAs backend=FEAST-vs-DENSE
# COVERAGE: observable=g*_cb geometry=wire material=GaAs tier=verification

from __future__ import annotations

import math
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


NGRID = 5 * 5
N_TOTAL = 8 * NGRID
RELATIVE_TOLERANCE = 1.0e-6

WIRE_BODY = """\
confinement = "wire"
FDorder = 2
fd_step = 1
which_band = 0
band_idx = 1

[wave_vector]
mode = "k0"
max = 0.01
nsteps = 1

[bands]
num_cb = 4
num_vb = 8

[wire]
nx = 5
ny = 5
dx = 5.0
dy = 5.0

[wire.geometry]
shape = "rectangle"
width = 20.0
height = 20.0

[[region]]
material = "GaAs"
inner = 0.0
outer = 100.0
"""

WIRE_DENSE = WIRE_BODY + """\
[solver]
method = "DENSE"
mode = "FULL"
"""

WIRE_FEAST = WIRE_BODY + """\
[solver]
method = "FEAST"
mode = "ENERGY"
emin = 0.0
emax = 0.0
m0 = 200
"""


def parse_kv(path: Path) -> dict[str, str]:
    values: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if "=" in line:
            key, value = line.split("=", 1)
            values[key.strip()] = value.strip()
    return values


def run_case(executable: Path, config_text: str, label: str) -> tuple[int, str, dict[str, str]]:
    workdir = Path(tempfile.mkdtemp(prefix=f"wire-gfactor-{label}-"))
    try:
        (workdir / "input.toml").write_text(config_text, encoding="utf-8")
        (workdir / "output").mkdir()
        env = os.environ.copy()
        env["OMP_NUM_THREADS"] = "1"
        completed = subprocess.run(
            [str(executable)],
            cwd=workdir,
            env=env,
            capture_output=True,
            text=True,
            timeout=600,
        )
        certificate_path = workdir / "output" / "gfactor_certificate.dat"
        certificate = parse_kv(certificate_path) if certificate_path.is_file() else {}
        return completed.returncode, completed.stdout + completed.stderr, certificate
    finally:
        shutil.rmtree(workdir, ignore_errors=True)


def require(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def certify_metadata(certificate: dict[str, str], backend: str) -> tuple[float, float, float]:
    require(certificate.get("status") == "certified", f"{backend}: route is not certified")
    require(certificate.get("target_identity") == "CB-leading", f"{backend}: wrong target identity")
    require(certificate.get("band_idx") == "1", f"{backend}: wrong band ordinal")
    require(certificate.get("complete_complement") == "true", f"{backend}: incomplete complement")
    require(certificate.get("solver_complete") == "true", f"{backend}: solver returned incomplete spectrum")
    require(certificate.get("complement_count") == str(N_TOTAL - 2),
            f"{backend}: expected complement_count={N_TOTAL - 2}, "
            f"got {certificate.get('complement_count')}")
    require(len(certificate.get("target_state_indices", "").split()) == 2,
            f"{backend}: target pair metadata is incomplete")
    provenance = certificate.get("operator_provenance", "")
    for expected in ("adapter=commutator", "adapter=k-derivative-g3", "format=CSR"):
        require(expected in provenance, f"{backend}: missing {expected} in operator provenance")

    values = tuple(float(certificate[f"g_{axis}"]) for axis in "xyz")
    require(all(math.isfinite(value) for value in values), f"{backend}: non-finite g tensor {values}")
    require(abs(values[0] - values[1]) < 1.0e-8,
            f"{backend}: square wire broke gx=gy: {values[0]} vs {values[1]}")
    return values


def main() -> int:
    if len(sys.argv) != 2:
        print(f"Usage: {sys.argv[0]} <build_dir>")
        return 2
    executable = Path(sys.argv[1]).resolve() / "src" / "gfactorCalculation"
    require(executable.is_file(), f"missing executable: {executable}")

    dense_rc, dense_output, dense_cert = run_case(executable, WIRE_DENSE, "dense")
    feast_rc, feast_output, feast_cert = run_case(executable, WIRE_FEAST, "feast")
    require(dense_rc == 0, f"DENSE wire run failed:\n{dense_output}")
    require(feast_rc == 0, f"FEAST wire run failed:\n{feast_output}")
    dense = certify_metadata(dense_cert, "DENSE")
    feast = certify_metadata(feast_cert, "FEAST")

    for axis, dense_value, feast_value in zip("xyz", dense, feast):
        relative = abs(dense_value - feast_value) / max(abs(dense_value), 1.0e-12)
        require(relative < RELATIVE_TOLERANCE,
                f"g_{axis}: DENSE={dense_value} FEAST={feast_value} "
                f"relative difference={relative:.3e}")
        print(f"g_{axis}: DENSE={dense_value:.10e} FEAST={feast_value:.10e} "
              f"relative difference={relative:.3e}")

    print("PASS: wire g-factor complete-spectrum DENSE/FEAST parity")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (AssertionError, KeyError, ValueError, subprocess.TimeoutExpired) as error:
        print(f"FAIL: {error}")
        raise SystemExit(1)
