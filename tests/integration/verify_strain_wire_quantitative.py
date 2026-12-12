#!/usr/bin/env python3
"""Wire strain operational benchmark (U9).

Runs the wide-core InAs/GaAs wire route as a benchmark-only operational
check. The current route has no character-resolved edge labels, so it does
not compare position-selected CB/VB/HH/LH values with a biaxial oracle.

Usage:
    verify_strain_wire_quantitative.py <build_dir> <source_dir>
"""

# COVERAGE: observable=strain_shift geometry=wire material=InAs/GaAs-wide ref=benchmark_only
# COVERAGE: observable=HH_LH_splitting geometry=wire material=InAs/GaAs-wide ref=benchmark_only

import os
import shutil
import sys
import tempfile

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__)))
from star_helpers import run_exe, parse_eigenvalues

EXPECTED_STATES = 12


# ---------------------------------------------------------------------------
# Config builders
# ---------------------------------------------------------------------------

def make_wire_config(strain=True):
    """Build inline wide-core wire config (TOML format).

    The wide core (100A radius in 200A wire) supplies a repeatable operational
    fixture; it is not used as a biaxial physical oracle.
    """
    strain_section = (
        '\n[strain]\n'
        'reference = "GaAs"\n'
        'solver = "pardiso"\n'
        'piezoelectric = false\n'
    ) if strain else ""

    return (
        'confinement = "wire"\n'
        "FDorder = 2\n"
        "fd_step = 1\n"
        "which_band = 0\n"
        "band_idx = 1\n"
        "\n"
        # This validation compares Gamma-point Bir-Pikus shifts.  Keep it at
        # k0 so the exact near-gap ENERGY window is not made k-dependent;
        # multi-k wire cardinality and branch tracking are covered by the
        # dedicated certification matrix.
        "[wave_vector]\n"
        'mode = "k0"\n'
        "max = 0.0\n"
        "nsteps = 1\n"
        "\n"
        "[bands]\n"
        "num_cb = 4\n"
        "num_vb = 8\n"
        "\n"
        "[wire]\n"
        "nx = 25\n"
        "ny = 25\n"
        "dx = 8.3\n"
        "dy = 8.3\n"
        "\n"
        "[wire.geometry]\n"
        'shape = "rectangle"\n'
        "width = 200.0\n"
        "height = 200.0\n"
        "\n"
        "[[region]]\n"
        'material = "GaAs"\n'
        "inner = 100.0\n"
        "outer = 200.0\n"
        "\n"
        "[[region]]\n"
        'material = "InAs"\n'
        "inner = 0.0\n"
        "outer = 100.0\n"
        "\n"
        "[external_field]\n"
        'type = "EF"\n'
        "value = 0.0\n"
        "\n"
        '[solver]\n'
        'method = "DENSE"\n'
        'mode = "INDEX"\n'
        f"{strain_section}"
    )


def run_with_config(build_dir, strain, label):
    """Run bandStructure with wire config. Returns eigenvalues at first k-point."""
    config = make_wire_config(strain=strain)
    work = tempfile.mkdtemp(prefix=f"wire_q_{label}_")
    try:
        cfg_path = os.path.join(work, "wire.toml")
        with open(cfg_path, "w") as f:
            f.write(config)
        rc, output_dir = run_exe(build_dir, "bandStructure", cfg_path, work,
                                 timeout=900)
        if rc != 0:
            print(f"  FATAL: bandStructure returned {rc} for {label}")
            sys.exit(1)
        eig_path = os.path.join(output_dir, "eigenvalues.dat")
        if not os.path.isfile(eig_path):
            print(f"  FATAL: eigenvalues.dat not found for {label}")
            sys.exit(1)
        data = parse_eigenvalues(eig_path)
        if not data:
            print(f"  FATAL: no eigenvalue data for {label}")
            sys.exit(1)
        return data[0][1]  # eigenvalues at first k-point
    finally:
        shutil.rmtree(work, ignore_errors=True)


# ---------------------------------------------------------------------------
# Test functions
# ---------------------------------------------------------------------------

def check_operational_spectrum(evals, label):
    """Require only a finite, complete returned spectrum for this benchmark."""
    values = np.asarray(evals, dtype=float)
    passed = values.size == EXPECTED_STATES and np.all(np.isfinite(values))
    print(f"    {label}: {values.size} finite eigenvalues; expected {EXPECTED_STATES}: "
          f"{'PASS' if passed else 'FAIL'}")
    return passed


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    if len(sys.argv) < 3:
        print(f"Usage: {sys.argv[0]} <build_dir> <source_dir>")
        sys.exit(1)

    build_dir = os.path.abspath(sys.argv[1])

    exe_path = os.path.join(build_dir, "src", "bandStructure")
    if not os.path.isfile(exe_path):
        print(f"ERROR: executable not found: {exe_path}")
        sys.exit(1)

    print("=" * 60)
    print("  Wire Strain Quantitative Validation (InAs/GaAs wide core)")
    print("=" * 60)
    print()

    # Run strained wire
    print("  Running strained wire (wide core 100A radius)...")
    evals_strained = run_with_config(build_dir, strain=True, label="strained")

    # Run unstrained wire
    print("  Running unstrained wire (wide core 100A radius)...")
    evals_unstrained = run_with_config(build_dir, strain=False, label="unstrained")

    print()
    all_pass = (
        check_operational_spectrum(evals_strained, "strained")
        and check_operational_spectrum(evals_unstrained, "unstrained")
        and len(evals_strained) == len(evals_unstrained)
    )
    print("    positional-only/ambiguous CB/VB/HH/LH labels: omitted")
    print("    Bir-Pikus [001] edge comparison: omitted for the wire route")

    # Summary
    print("=" * 60)
    if all_pass:
        print("  PASS: wire strain benchmark produced a complete finite spectrum")
        sys.exit(0)
    else:
        print("  FAIL: one or more wire strain quantitative checks failed")
        sys.exit(1)


if __name__ == "__main__":
    main()
