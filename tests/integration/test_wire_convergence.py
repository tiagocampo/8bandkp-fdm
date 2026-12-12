#!/usr/bin/env python3
"""Wire grid convergence tests (U6) for S7 (InAs wire).

Runs InAs wire at fixed geometry with varying grid resolution, extracting
subband energy. Grid convergence with Richardson extrapolation.

COVERAGE: observable=CB1_energy geometry=wire material=InAs tier=convergence

Usage:
    python3 test_wire_convergence.py <build_dir> <source_dir>
"""

import os
import sys
import tempfile
import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from star_helpers import run_exe, parse_eigenvalues
from convergence_helpers import (
    make_convergence_report, write_convergence_json,
)


# Exact near-gap target: eight valence states followed by two conduction
# states at k=0. One fixed energy window [emin, 1.50] cleanly isolates the
# fundamental conduction Kramers doublet across grid resolution while avoiding
# the near-degenerate higher-lying subband manifold near 2.33 eV.
NUM_VB = 8
NUM_CB = 2
EXPECTED_STATES = NUM_VB + NUM_CB
WIRE_ENERGY_WINDOWS = {
    (16, 16): (-0.92, 1.50),
    (21, 21): (-0.90, 1.50),
    (26, 26): (-0.89, 1.50),
    (31, 31): (-0.89, 1.50),
}

# FEAST keeps the 16x16--31x31 wire grids tractable.  Dense runs at these
# resolutions are too expensive; the dense adapter is covered by dedicated
# certification tests.


# ---------------------------------------------------------------------------
# Wire config template (fixed geometry, varying grid)
# ---------------------------------------------------------------------------

WIRE_TEMPLATE = (
    'confinement = "wire"\n'
    "FDorder = {fdorder}\n"
    "fd_step = 1\n"
    "\n"
    "[wave_vector]\n"
    'mode = "k0"\n'
    "max = 0\n"
    "nsteps = 1\n"
    "\n"
    "[bands]\n"
    "num_cb = 2\n"
    "num_vb = 8\n"
    "\n"
    "[[material]]\n"
    'name = "InAs"\n'
    "\n"
    "[wire]\n"
    "nx = {nx}\n"
    "ny = {ny}\n"
    "dx = {dx}\n"
    "dy = {dy}\n"
    "\n"
    "[wire.geometry]\n"
    'shape = "rectangle"\n'
    "width = 55.0\n"
    "height = 55.0\n"
    "\n"
    "[[region]]\n"
    'material = "InAs"\n'
    "inner = 0.0\n"
    "outer = 50.0\n"
    "\n"
    "[[region]]\n"
    'material = "GaAs"\n'
    "inner = 50.0\n"
    "outer = 100.0\n"
    "\n"
    "[solver]\n"
    'method = "FEAST"\n'
    'mode = "ENERGY"\n'
    "m0 = 64\n"
    "emin = {emin}\n"
    "emax = {emax}\n"
)

# Grid levels use a 55x55 Angstrom cell domain, not nanometres.
# Coordinate/extent validation below must pass before interpreting convergence.
GRID_LEVELS = [
    {'nx': 16, 'ny': 16},  # h = 55/16 = 3.4375 A
    {'nx': 21, 'ny': 21},  # h = 55/21 = 2.6190 A
    {'nx': 26, 'ny': 26},  # h = 55/26 = 2.1154 A
    {'nx': 31, 'ny': 31},  # h = 55/31 = 1.7742 A
]
EXPECTED_GRID_RESULTS = len(GRID_LEVELS)


def validate_cell_domain(output_dir, nx, ny):
    """Check the actual producer coordinates, not just the input geometry label."""
    profile = np.loadtxt(os.path.join(output_dir, 'potential_profile.dat'))
    assert profile.ndim == 2 and profile.shape[0] == nx*ny, 'incomplete wire coordinates'
    assert np.isfinite(profile[:, :2]).all(), 'nonfinite wire coordinates'
    for axis, count in enumerate((nx, ny)):
        coordinates = np.unique(profile[:, axis])
        expected = (np.arange(count)+0.5)*(55.0/count)
        assert coordinates.shape == expected.shape, 'wrong wire grid dimensions'
        assert np.allclose(coordinates, expected, rtol=0.0, atol=1e-12), 'wire cell domain changed under refinement'


def extract_wire_cb1(output_dir, numvb=NUM_VB):
    """Extract CB1 energy at k=0 from wire eigenvalues.dat."""
    eig_path = os.path.join(output_dir, "eigenvalues.dat")
    data = parse_eigenvalues(eig_path)
    if not data:
        raise ValueError(f"No certified wire eigenpairs found in {eig_path}")
    _, evals = data[0]
    if len(evals) != EXPECTED_STATES:
        raise AssertionError(
            f"Expected exactly {EXPECTED_STATES} certified wire eigenpairs, "
            f"got {len(evals)} from {eig_path}"
        )
    return evals[numvb]


def main():
    if len(sys.argv) < 3:
        print(f"Usage: {sys.argv[0]} <build_dir> <source_dir>")
        sys.exit(1)

    build_dir = sys.argv[1]
    source_dir = sys.argv[2]

    print("=" * 60)
    print("  WIRE GRID CONVERGENCE TESTS (U6)")
    print("  S7: InAs wire, fixed geometry, varying grid")
    print("=" * 60)

    all_reports = {}
    fdorder = 2
    all_passed = True

    # --- Subband energy ---
    print("\n  S7: Subband energy (bandStructure)")
    h_vals, cb1_vals = [], []
    for grid in GRID_LEVELS:
        nx, ny = grid['nx'], grid['ny']
        dx = 55.0 / nx
        dy = 55.0 / ny
        h = max(dx, dy)
        emin, emax = WIRE_ENERGY_WINDOWS[(nx, ny)]

        cfg_content = WIRE_TEMPLATE.format(
            nx=nx, ny=ny, dx=dx, dy=dy, fdorder=fdorder,
            emin=emin, emax=emax,
        )
        with tempfile.TemporaryDirectory() as work:
            cfg_path = os.path.join(work, "staged.toml")
            with open(cfg_path, 'w') as f:
                f.write(cfg_content)
            rc, output_dir = run_exe(build_dir, "bandStructure", cfg_path, work, timeout=600)
            if rc != 0:
                print(f"    {nx}x{ny}: FAILED (rc={rc})")
                continue
            validate_cell_domain(output_dir, nx, ny)
            cb1 = extract_wire_cb1(output_dir)
            h_vals.append(h)
            cb1_vals.append(cb1)
            print(f"    {nx}x{ny}: h={h:.4f} A, CB1={cb1:.8f} eV")

    if len(h_vals) >= 3:
        report = make_convergence_report(
            'S7_InAs_wire', 'CB1_energy',
            h_vals, cb1_vals, order=fdorder,
        )
        all_reports['CB1_energy'] = report
        report['geometry_domain_A'] = [55.0, 55.0]
        report['coordinate_model'] = 'cell-centered'
        report['sample_coordinates_verified'] = True
        report['convergence_scope'] = 'represented-model refinement; extrapolation is heuristic'
        print(f"    Richardson: {report['richardson_extrapolated']:.8f} eV")
        print(f"    GCI: {report['gci_percent']:.2f}%, max_rate: {report['max_observed_rate']:.3f}")
        if not report['passed']:
            all_passed = False
    if len(h_vals) != EXPECTED_GRID_RESULTS:
        print(
            f"    FAIL: only {len(h_vals)}/{EXPECTED_GRID_RESULTS} grid levels "
            f"produced exact {EXPECTED_STATES}-state output; energy convergence is incomplete"
        )
        all_passed = False

    # Write JSON
    results_dir = os.path.join(source_dir, "tests", "integration", "convergence_results")
    os.makedirs(results_dir, exist_ok=True)
    json_path = os.path.join(results_dir, "wire_convergence.json")
    write_convergence_json(all_reports, json_path)
    print(f"\n  JSON results written to {json_path}")

    # Summary
    print(f"\n  {'All tests passed' if all_passed else 'Some tests FAILED'}")
    sys.exit(0 if all_passed else 1)


if __name__ == "__main__":
    main()
