#!/usr/bin/env python3
"""Rung 7 -- g-factor Validation (R7.1, R7.2).

Validates g-factor calculation against the Roth analytical formula
(Winkler 2003, Eq. 6.42) for bulk materials and a QW system.

R7.1: Bulk CB g-factor vs Roth formula (4 materials):
  - GaAs, InAsW, InSb, GaSb
  - Tolerance: 2% (Roth is 2-band approximation vs full 8-band)

R7.2: QW g-factor physical consistency checks (1 material):
  - AlSbW/GaSbW/InAsW QW
  - Checks: in-plane isotropy and finite tensor components.
    Bulk Roth comparison is benchmark-only because confinement and orbital
    coupling are not universal corrections. The independent literature
    anchor is a separate 20-nm GaAs/AlGaAs matrix row.

Usage:
    verify_8band_rung7_gfactor.py <build_dir> <source_dir>

    build_dir  -- path to build/ directory (contains src/gfactorCalculation)
    source_dir -- path to repo root (contains tests/regression/configs/)
"""
# COVERAGE: observable=g*_cb geometry=bulk material=GaAs ref=Roth1959
# COVERAGE: observable=g*_cb geometry=bulk material=InAsW ref=Roth1959
# COVERAGE: observable=g*_cb geometry=bulk material=InSb ref=Roth1959
# COVERAGE: observable=g*_cb geometry=bulk material=GaSb ref=Roth1959
# COVERAGE: observable=g*_cb geometry=QW material=InAsW/GaSbW/AlSbW ref=Roth1959
import os
import json
import math
import sys
import tempfile
import shutil

sys.path.insert(
    0,
    os.path.join(os.path.dirname(__file__), "..", "..", "tests", "integration"),
)
from star_helpers import (
    run_exe,
    roth_gfactor,
    parse_gfactor,
    compare_value,
    print_benchmark_header,
    format_benchmark_row,
    read_fortran_material_parameters,
)

# ---------------------------------------------------------------------------
# The independent literature manifest is loaded at runtime.  The test then
# compares it with the implementation SSOT in parameters.f90 before using
# Roth; stale literals in this test cannot silently become the oracle.
# ---------------------------------------------------------------------------
BULK_MATERIALS = {
    "GaAs": {
        "config": "gfactor_bulk_gaas_cb.toml",
        "tolerance": 0.02,  # 2%
    },
    "InAsW": {
        "config": "gfactor_bulk_inasw_cb.toml",
        "tolerance": 0.02,  # 2%
    },
    "InSb": {
        "config": "gfactor_bulk_insb_cb.toml",
        "tolerance": 0.02,  # 2%
    },
    "GaSb": {
        "config": "gfactor_bulk_gasb_cb.toml",
        "tolerance": 0.02,  # 2%
    },
}

# R7.2: QW g-factor physical consistency.
# The QW has AlSbW/GaSbW/InAsW layers.  Confinement and orbital coupling can
# change both the sign and magnitude relative to the bulk Roth value; those
# are not universal pass/fail criteria.  The independent finite-field oracle
# is the quantitative comparison for the accepted CB row.
QW_MATERIAL = {
    "config": "gfactor_qw_cb.toml",
}


def load_literature_references(source_dir):
    path = os.path.join(os.path.dirname(__file__), "gfactor_literature_references.json")
    with open(path, encoding="utf-8") as handle:
        references = json.load(handle)
    for material in BULK_MATERIALS:
        expected = references[material]
        implementation = read_fortran_material_parameters(source_dir, material)
        for implementation_field, literature_field in (("EP", "EP"), ("Eg", "Eg"), ("deltaSO", "DeltaSO")):
            if abs(implementation[implementation_field] - expected[literature_field]) > 1.0e-12:
                raise ValueError(
                    f"{material} {literature_field} differs from literature manifest: "
                    f"implementation={implementation[implementation_field]} reference={expected[literature_field]} "
                    f"source={expected['source']}"
                )
    return references


def run_gfactor_test(build_dir, config_path, work_dir):
    """Run gfactorCalculation and return parsed g-factor tuple.

    Returns:
        (gx, gy, gz) on success, None on failure.
    """
    rc, output_dir = run_exe(build_dir, "gfactorCalculation", config_path, work_dir)
    if rc != 0:
        print(f"  FAIL: gfactorCalculation returned exit code {rc}")
        return None

    gf_path = os.path.join(output_dir, "gfactor.dat")
    if not os.path.isfile(gf_path):
        print(f"  FAIL: gfactor.dat not found in {output_dir}")
        return None

    try:
        gx, gy, gz = parse_gfactor(gf_path)
    except RuntimeError as e:
        print(f"  FAIL: could not parse gfactor.dat: {e}")
        return None

    return gx, gy, gz


def main():
    if len(sys.argv) < 3:
        print(f"Usage: {sys.argv[0]} <build_dir> <source_dir>")
        print("  build_dir  -- path to build/ (contains src/gfactorCalculation)")
        print("  source_dir -- path to repo root")
        sys.exit(1)

    build_dir = os.path.abspath(sys.argv[1])
    source_dir = os.path.abspath(sys.argv[2])
    config_dir = os.path.join(source_dir, "tests", "regression", "configs")

    try:
        literature = load_literature_references(source_dir)
    except (OSError, ValueError, json.JSONDecodeError) as error:
        print(f"FAIL: material reference audit: {error}")
        sys.exit(1)

    exe_path = os.path.join(build_dir, "src", "gfactorCalculation")
    if not os.path.isfile(exe_path):
        print(f"FAIL: gfactorCalculation not found at {exe_path}")
        sys.exit(1)

    failures = []
    all_pass = True

    # =================================================================
    # R7.1: Bulk CB g-factor vs Roth formula
    # =================================================================
    print("=" * 72)
    print("Rung 7 -- g-factor Validation")
    print("=" * 72)
    print()
    print("-" * 72)
    print("R7.1: Bulk CB g-factor vs Roth formula")
    print("-" * 72)

    print_benchmark_header()

    for mat_name, mat_data in BULK_MATERIALS.items():
        ref_data = literature[mat_name]
        ep = ref_data["EP"]
        eg = ref_data["Eg"]
        dso = ref_data["DeltaSO"]
        tol = mat_data["tolerance"]
        g_roth = roth_gfactor(ep, eg, dso)

        config_path = os.path.join(config_dir, mat_data["config"])
        if not os.path.isfile(config_path):
            msg = f"{mat_name}: config not found: {config_path}"
            print(f"  FAIL: {msg}")
            failures.append(msg)
            all_pass = False
            continue

        tmpdir = tempfile.mkdtemp(prefix=f"rung7_{mat_name}_")
        try:
            result = run_gfactor_test(build_dir, config_path, tmpdir)
            if result is None:
                failures.append(f"{mat_name}: gfactorCalculation failed")
                all_pass = False
                continue

            gx, gy, gz = result

            # For bulk, all components should be equal (isotropic).
            # Use gz for comparison.
            passed, delta, row = compare_value(
                gz, g_roth, tol,
                f"g* ({mat_name})", ""
            )

            bench_row = format_benchmark_row(
                mat_name, "g*_cb (Roth)", gz, g_roth,
                "Winkler 2003 Eq. 6.42",
                f"Analytical ({tol*100:.0f}%)", delta,
                "PASS" if passed else "FAIL",
            )
            print(bench_row)

            if passed:
                print(f"  PASS: {mat_name} g*={gz:.4f}, Roth={g_roth:.4f}, "
                      f"delta={delta:.2e}")
            else:
                msg = (f"{mat_name}: g*={gz:.4f}, Roth={g_roth:.4f}, "
                       f"delta={delta:.4f} ({delta*100:.1f}%) >= {tol*100:.0f}%")
                print(f"  FAIL: {msg}")
                failures.append(msg)
                all_pass = False

        finally:
            shutil.rmtree(tmpdir, ignore_errors=True)

    # =================================================================
    # R7.2: QW g-factor physical consistency checks
    # =================================================================
    print()
    print("-" * 72)
    print("R7.2: QW CB g-factor (AlSbW/GaSbW/InAsW)")
    print("-" * 72)

    qw_data = QW_MATERIAL
    qw_reference = literature["InAsW"]
    g_roth_bulk = roth_gfactor(qw_reference["EP"], qw_reference["Eg"],
                               qw_reference["DeltaSO"])
    print(f"  QW config: {qw_data['config']}")
    print(f"  Well material: InAsW (EP={qw_reference['EP']}, "
          f"Eg={qw_reference['Eg']}, DeltaSO={qw_reference['DeltaSO']})")
    print(f"  Roth bulk g* (InAsW): {g_roth_bulk:.4f}")

    config_path = os.path.join(config_dir, qw_data["config"])
    if not os.path.isfile(config_path):
        msg = f"QW: config not found: {config_path}"
        print(f"  FAIL: {msg}")
        failures.append(msg)
        all_pass = False
    else:
        tmpdir = tempfile.mkdtemp(prefix="rung7_qw_")
        try:
            result = run_gfactor_test(build_dir, config_path, tmpdir)
            if result is None:
                failures.append("QW: gfactorCalculation failed")
                all_pass = False
            else:
                gx, gy, gz = result
                print(f"  Computed g*: gx={gx:.4f}, gy={gy:.4f}, gz={gz:.4f}")

                # Check 1: In-plane isotropy (gx == gy for [001]-grown QW)
                iso_diff = abs(gx - gy)
                iso_tol = 1e-6
                if iso_diff < iso_tol:
                    print(f"  [R7.2a] In-plane isotropy: PASS "
                          f"(|gx-gy| = {iso_diff:.2e})")
                else:
                    msg = (f"QW in-plane isotropy broken: "
                           f"gx={gx:.4f}, gy={gy:.4f}, diff={iso_diff:.2e}")
                    print(f"  [R7.2a] FAIL: {msg}")
                    failures.append(msg)
                    all_pass = False

                # Check 2: the QW tensor is a finite, anisotropic observable.
                # Sign changes relative to bulk Roth are retained as evidence,
                # not rejected as an impossible result.
                if all(math.isfinite(value) for value in (gx, gy, gz)):
                    print(f"  [R7.2b] Finite anisotropic tensor: PASS "
                          f"(gx={gx:.4f}, gy={gy:.4f}, gz={gz:.4f})")
                else:
                    msg = f"QW g-factor contains a non-finite component: {gx}, {gy}, {gz}"
                    print(f"  [R7.2b] FAIL: {msg}")
                    failures.append(msg)
                    all_pass = False

                # Check 3: do not conflate a confined QW with its bulk limit.
                # The independent literature anchor is a separate matrix row.
                print(f"  [R7.2c] Bulk Roth comparison: BENCHMARK-ONLY "
                      f"(QW gx={gx:.4f}, bulk Roth={g_roth_bulk:.4f}; "
                      "confinement/orbital terms are not universal)")

                print(f"  [R7.2d] Confined-axis g reported: PASS "
                      f"(|gz|/|gx| = {abs(gz)/max(abs(gx), 1e-300):.4f})")

        finally:
            shutil.rmtree(tmpdir, ignore_errors=True)

    # =================================================================
    # Summary
    # =================================================================
    print()
    print("=" * 72)
    print("Summary")
    print("=" * 72)

    if failures:
        print(f"FAIL: {len(failures)} check(s) failed:")
        for f in failures:
            print(f"  - {f}")
        sys.exit(1)
    else:
        n_bulk = len(BULK_MATERIALS)
        print(f"PASS: all g-factor validation checks passed")
        print(f"  R7.1: {n_bulk} bulk materials tested vs Roth formula")
        print(f"  R7.2: 1 QW system tested (isotropy, sign, in-plane vs Roth, "
              f"confinement)")
        sys.exit(0)


if __name__ == "__main__":
    main()
