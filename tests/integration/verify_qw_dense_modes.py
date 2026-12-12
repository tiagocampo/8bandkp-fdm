#!/usr/bin/env python3
"""Verify exact QW dense band-window selection for all three modes.

# COVERAGE: observable=solver_provenance geometry=QW material=GaAs/AlGaAs ref=exact_global_index_contract

Each run uses the same 3-point QW sweep and compares its output with the
explicit DENSE+INDEX reference.  FULL and ENERGY intentionally return more
than the requested gap window at the solver seam; the consumer must select
the global [il, iu] window rather than copy the first M states.
"""

import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np


QW_BODY = """\
confinement = "qw"
FDorder = 2
fd_step = 9

[wave_vector]
mode = "kx"
max = 0.04
nsteps = 3

[bands]
num_cb = 2
num_vb = 6

[[material]]
name = "Al30Ga70As"
z_min = -40
z_max = 40

[[material]]
name = "GaAs"
z_min = -15
z_max = 15

[solver]
method = "DENSE"
mode = "{mode}"
{energy_window}
"""


def parse_eigenvalues(path):
    rows = []
    for line in path.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        values = [float(value) for value in line.split()]
        rows.append(values[1:])
    return rows


def run_mode(executable, mode, energy_window):
    config = QW_BODY.format(mode=mode, energy_window=energy_window)
    with tempfile.TemporaryDirectory(prefix=f"qw_dense_{mode.lower()}_") as work:
        work_path = Path(work)
        (work_path / "input.toml").write_text(config)
        result = subprocess.run(
            [executable],
            cwd=work,
            capture_output=True,
            text=True,
            timeout=180,
        )
        output = result.stdout + result.stderr
        eigenvalues_path = work_path / "output" / "eigenvalues.dat"
        rows = parse_eigenvalues(eigenvalues_path) if eigenvalues_path.is_file() else None
        return result.returncode, output, rows


def main():
    if len(sys.argv) != 2:
        print(f"Usage: {sys.argv[0]} <build_dir>")
        return 2

    executable = os.path.abspath(os.path.join(sys.argv[1], "src", "bandStructure"))
    if not os.path.isfile(executable):
        print(f"ERROR: executable not found: {executable}")
        return 2

    results = {}
    for mode, energy_window in (
        ("INDEX", ""),
        ("FULL", ""),
        ("ENERGY", "emin = -100.0\nemax = 100.0"),
    ):
        returncode, output, rows = run_mode(executable, mode, energy_window)
        if returncode != 0:
            print(f"FAIL: DENSE {mode} QW sweep returned {returncode}\n{output}")
            return 1
        if rows is None or len(rows) != 3:
            print(f"FAIL: DENSE {mode} did not emit three QW k-points")
            return 1
        if any(len(row) != 8 for row in rows):
            print(f"FAIL: DENSE {mode} did not emit exactly eight states per point")
            return 1
        results[mode] = np.asarray(rows)
        print(f"PASS: DENSE {mode} emitted eight states at all three QW points")

    reference = results["INDEX"]
    for mode in ("FULL", "ENERGY"):
        error = float(np.max(np.abs(results[mode] - reference)))
        if error > 1.0e-8:
            print(
                f"FAIL: DENSE {mode} differs from the certified INDEX window "
                f"by {error:.3e} eV"
            )
            return 1
        print(f"PASS: DENSE {mode} matches the INDEX global window ({error:.3e} eV)")

    print("PASS: QW DENSE FULL/INDEX/ENERGY certify the same global band window")
    return 0


if __name__ == "__main__":
    sys.exit(main())
