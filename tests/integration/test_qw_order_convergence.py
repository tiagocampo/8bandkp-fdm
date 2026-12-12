#!/usr/bin/env python3
"""QW FD order convergence tests (U5) for S4-S6.

Runs all declared QW systems at fixed grid spacing with FD orders {2,4,6,8,10}
and checks their finite CB1 energy spread. The QW coefficient-interpolation
parameter retains the same endpoint kinetic penalty in all modes, while the
derivative remains order 2. This is a fixed-grid spread check, not formal
high-order accuracy or continuum certification.

COVERAGE: observable=CB1_energy geometry=QW material=GaAs/AlGaAs tier=convergence_order

Usage:
    python3 test_qw_order_convergence.py <build_dir> <source_dir>
"""

import os
import math
import sys
import tempfile

sys.path.insert(0, os.path.dirname(__file__))
from star_helpers import run_exe, parse_eigenvalues
from convergence_helpers import (
    write_convergence_json,
)


# ---------------------------------------------------------------------------
# Config templates (parameterized by FDstep and FDorder)
# ---------------------------------------------------------------------------

S4_K0_TEMPLATE = (
    'confinement = "qw"\n'
    "FDorder = {fdorder}\n"
    "fd_step = {fdstep}\n"
    "\n"
    "[wave_vector]\n"
    'mode = "k0"\n'
    "max = 0\n"
    "nsteps = 1\n"
    "\n"
    "[bands]\n"
    "num_cb = 4\n"
    "num_vb = 8\n"
    "\n"
    "[[material]]\n"
    'name = "Al30Ga70As"\n'
    "z_min = -200\n"
    "z_max = 200\n"
    "\n"
    "[[material]]\n"
    'name = "GaAs"\n'
    "z_min = -50\n"
    "z_max = 50\n"
)

S5_K0_TEMPLATE = (
    'confinement = "qw"\n'
    "FDorder = {fdorder}\n"
    "fd_step = {fdstep}\n"
    "\n"
    "[wave_vector]\n"
    'mode = "k0"\n'
    "max = 0\n"
    "nsteps = 1\n"
    "\n"
    "[bands]\n"
    "num_cb = 4\n"
    "num_vb = 8\n"
    "\n"
    "[[material]]\n"
    'name = "AlSbW"\n'
    "z_min = -150\n"
    "z_max = 150\n"
    "\n"
    "[[material]]\n"
    'name = "InAsW"\n'
    "z_min = -15\n"
    "z_max = 0\n"
    "\n"
    "[[material]]\n"
    'name = "GaSbW"\n'
    "z_min = 0\n"
    "z_max = 10\n"
)

S6_K0_TEMPLATE = (
    'confinement = "qw"\n'
    "FDorder = {fdorder}\n"
    "fd_step = {fdstep}\n"
    "\n"
    "[wave_vector]\n"
    'mode = "k0"\n'
    "max = 0\n"
    "nsteps = 1\n"
    "\n"
    "[bands]\n"
    "num_cb = 4\n"
    "num_vb = 8\n"
    "\n"
    "[[material]]\n"
    'name = "GaAs"\n'
    "z_min = -200\n"
    "z_max = 200\n"
    "\n"
    "[[material]]\n"
    'name = "InAs"\n'
    "z_min = -50\n"
    "z_max = 50\n"
    "\n"
    "[strain]\n"
    "strain_substrate = 5.6533\n"
)


def extract_cb1_energy(output_dir, numvb=8):
    """Extract CB1 energy at k=0."""
    eig_path = os.path.join(output_dir, "eigenvalues.dat")
    data = parse_eigenvalues(eig_path)
    if not data:
        return None
    _, evals = data[0]
    if len(evals) <= numvb:
        return None
    return evals[numvb]


SYSTEMS = {
    'S4': {'name': 'GaAs/AlGaAs QW', 'template': S4_K0_TEMPLATE, 'fdstep': 401},
    'S5': {'name': 'InAsW/GaSbW QW', 'template': S5_K0_TEMPLATE, 'fdstep': 301},
    'S6': {'name': 'InAs/GaAs strained QW', 'template': S6_K0_TEMPLATE, 'fdstep': 401},
}

FD_ORDERS = [2, 4, 6, 8, 10]


def main():
    if len(sys.argv) < 3:
        print(f"Usage: {sys.argv[0]} <build_dir> <source_dir>")
        sys.exit(1)

    build_dir = sys.argv[1]
    source_dir = sys.argv[2]

    print("=" * 60)
    print("  QW FD ORDER CONVERGENCE TESTS (U5)")
    print("  S4-S6 at fixed grid, FD orders {2,4,6,8,10}")
    print("=" * 60)

    all_passed = True
    all_reports = {}

    for sys_key, sys_info in SYSTEMS.items():
        template = sys_info['template']
        fdstep = sys_info['fdstep']
        name = sys_info['name']

        print(f"\n  {sys_key}: {name} (FDstep={fdstep})")

        order_vals = []
        cb1_vals = []

        for order in FD_ORDERS:
            cfg_content = template.format(fdstep=fdstep, fdorder=order)
            with tempfile.TemporaryDirectory() as work:
                cfg_path = os.path.join(work, "staged.toml")
                with open(cfg_path, 'w') as f:
                    f.write(cfg_content)
                rc, output_dir = run_exe(build_dir, "bandStructure", cfg_path, work, timeout=300)
                if rc != 0:
                    print(f"    FDorder={order}: FAILED (rc={rc})")
                    continue
                cb1 = extract_cb1_energy(output_dir)
                if cb1 is not None and math.isfinite(cb1):
                    order_vals.append(order)
                    cb1_vals.append(cb1)
                    print(f"    FDorder={order}: CB1={cb1:.8f} eV")

        # Check spread is physically reasonable
        complete = order_vals == FD_ORDERS
        spread = max(cb1_vals) - min(cb1_vals) if cb1_vals else None
        spread_pass = complete and spread is not None and spread < 0.1  # 100 meV

        report = {
            'system': f'{sys_key}_{name}',
            'observable': 'CB1_energy',
            'scope': 'fixed_grid_order_spread',
            'continuum_certified': False,
            'common_boundary_certified': False,
            'formal_fd_order_certified': False,
            'kinetic_interior_derivative_order': 2,
            'endpoint_closures': {
                str(order): 'edge_penalty_half_coefficient_over_h_squared'
                for order in FD_ORDERS
            },
            'complete_order_sweep': complete,
            'expected_orders': FD_ORDERS,
            'fd_step': fdstep,
            'order_sweep': [
                {'fdorder': order_vals[i], 'CB1_eV': cb1_vals[i]}
                for i in range(len(order_vals))
            ],
            'spread_meV': spread * 1000 if spread is not None else None,
            'failures': ([] if complete else ['missing finite results for declared FD orders'])
                        + ([] if spread is None or spread < 0.1 else ['spread exceeds 100 meV']),
            'passed': spread_pass,
        }

        all_reports[sys_key] = report
        status = 'PASS' if spread_pass else 'FAIL'
        print(f"    {status}: orders={order_vals}, spread={report['spread_meV']} meV")

        if not spread_pass:
            all_passed = False

    # Write JSON
    results_dir = os.path.join(source_dir, "tests", "integration", "convergence_results")
    os.makedirs(results_dir, exist_ok=True)
    json_path = os.path.join(results_dir, "qw_order_convergence.json")
    write_convergence_json(all_reports, json_path)
    print(f"\n  JSON results written to {json_path}")

    print(f"\n  {'All tests passed' if all_passed else 'Some tests FAILED'}")
    sys.exit(0 if all_passed else 1)


if __name__ == "__main__":
    main()
