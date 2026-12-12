#!/usr/bin/env python3
"""Exercise explicit bulk DENSE selection modes and hard ENERGY failure.

# COVERAGE: observable=solver_provenance geometry=bulk material=GaAs ref=exact_global_index_contract

The successful cases prove that explicit FULL, INDEX, and ENERGY dispatches
all produce the complete eight-state bulk spectrum.  The narrow ENERGY case
must fail rather than pass a partial spectrum, and its diagnostic is part of
the executable contract.
"""

import os
import subprocess
import sys
import tempfile
from pathlib import Path


EXPECTED = [-0.341, -0.341, 0.0, 0.0, 0.0, 0.0, 1.519, 1.519]
TOL = 1.0e-8


def bulk_config(mode, emin=None, emax=None):
    solver = [
        "[solver]",
        'method = "DENSE"',
        f'mode = "{mode}"',
    ]
    if emin is not None:
        solver.extend([f"emin = {emin}", f"emax = {emax}"])
    return "\n".join([
        'confinement = "bulk"',
        "FDorder = 2",
        "fd_step = 101",
        "",
        "[wave_vector]",
        'mode = "k0"',
        "max = 0.0",
        "nsteps = 1",
        "",
        "[bands]",
        "num_cb = 2",
        "num_vb = 6",
        "",
        "[[material]]",
        'name = "GaAs"',
        "",
        *solver,
        "",
    ])


def parse_eigenvalues(path):
    rows = []
    for line in path.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        values = [float(value) for value in line.split()]
        if len(values) >= 2:
            rows.append(values[1:])
    return rows


def run_case(executable, config_text):
    with tempfile.TemporaryDirectory(prefix="bulk_solver_modes_") as work:
        work_path = Path(work)
        (work_path / "input.toml").write_text(config_text)
        result = subprocess.run(
            [executable],
            cwd=work,
            capture_output=True,
            text=True,
            timeout=60,
        )
        output = result.stdout + result.stderr
        eigenvalues = None
        eigenvalues_path = work_path / "output" / "eigenvalues.dat"
        if eigenvalues_path.is_file():
            eigenvalues = parse_eigenvalues(eigenvalues_path)
        return result.returncode, output, eigenvalues


def check_successful_mode(executable, mode):
    returncode, output, rows = run_case(executable, bulk_config(mode, -0.5, 2.0)
                                         if mode == "ENERGY"
                                         else bulk_config(mode))
    if returncode != 0:
        print(f"FAIL: explicit DENSE {mode} returned {returncode}\n{output}")
        return False
    if rows is None or len(rows) != 1 or len(rows[0]) != 8:
        print(f"FAIL: explicit DENSE {mode} did not emit exactly eight states")
        return False
    if any(abs(got - expected) > TOL for got, expected in zip(rows[0], EXPECTED)):
        print(f"FAIL: explicit DENSE {mode} emitted unexpected eigenvalues: {rows[0]}")
        return False
    print(f"PASS: explicit DENSE {mode} emitted exactly eight certified bulk states")
    return True


def check_narrow_energy_failure(executable):
    returncode, output, _ = run_case(executable, bulk_config("ENERGY", 0.1, 0.5))
    if returncode == 0:
        print("FAIL: narrow DENSE ENERGY window unexpectedly succeeded")
        return False
    required = [
        "geometry=bulk point=1",
        "backend=dense LAPACK",
        "mode=ENERGY",
        "requested global window=[1,8]",
        "requested energy window=[",
    ]
    missing = [field for field in required if field not in output]
    if missing:
        print(f"FAIL: narrow ENERGY diagnostic omitted {missing}\n{output}")
        return False
    print("PASS: narrow DENSE ENERGY window failed with complete diagnostic context")
    return True


def main():
    if len(sys.argv) != 2:
        print(f"Usage: {sys.argv[0]} <build_dir>")
        return 2
    executable = os.path.abspath(os.path.join(sys.argv[1], "src", "bandStructure"))
    if not os.path.isfile(executable):
        print(f"ERROR: executable not found: {executable}")
        return 2

    checks = [check_successful_mode(executable, mode) for mode in ("FULL", "INDEX", "ENERGY")]
    checks.append(check_narrow_energy_failure(executable))
    if all(checks):
        print("PASS: explicit bulk DENSE mode and narrow ENERGY coverage")
        return 0
    return 1


if __name__ == "__main__":
    sys.exit(main())
