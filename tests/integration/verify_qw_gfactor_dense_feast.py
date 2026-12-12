#!/usr/bin/env python3
"""Verify QW g-factor: FEAST+ENERGY (full-spectrum window) vs DENSE+FULL.

This is the QW certification gate for issue #10 (ADR 0005).

The QW g-factor is computed via Lowdin (quasi-degenerate) partitioning,
which projects out the non-degenerate subspace and therefore needs the
COMPLETE spectrum (all 8N eigenstates). FEAST is a partial-spectrum
contour solver: if its energy window only covers a narrow band, the
Lowdin projection silently uses a truncated subspace and the g-factor
is wrong.

Before issue #08 this combination was rejected up front by a stopgap
guard in validate_semantic (defs.f90). With the dispersion-aware window
authority (issue #03) and ENERGY mode (the Gamma-point solver no longer
forced to a mode that truncates under FEAST), QW g-factor runs under
FEAST+ENERGY with the window authority's Gershgorin-envelope bound set
to cover the ENTIRE spectral range, so FEAST returns all 8N eigenvalues
and Lowdin sees the full spectrum.

This script runs the gfactorCalculation executable on the SAME QW
config twice - once method=DENSE, once method=FEAST - and asserts:

  1. The g-factor tensor (gx, gy, gz) matches within 1e-6 between the
     two backends. A truncated FEAST spectrum would move the Lowdin
     result, so this guards against silent truncation.
  2. BOTH backends return the FULL 8N spectrum. We count the
     eigenfunction files written to output/ (eigenfunctions_k_00001_ev_*.dat)
     and assert the count == 8 * fd_step under both backends. If FEAST
     truncated the spectrum it would write fewer files.

The config is a GaSbW/InAsW/AlSbW QW (the same Winkler-parameter system
used by the regression_gfactor_cb golden test) with a small grid
(fd_step = 21 -> N = 168) so the run is fast while still exercising a
non-trivial 8-band QW g-factor. The FEAST run uses the AUTO window
(emin = emax = 0) so the window authority's Gershgorin-envelope bound
is exercised end-to-end through the Gamma-point path.

Usage: verify_qw_gfactor_dense_feast.py <build_dir> <source_dir>

# COVERAGE: observable=g*_cb geometry=QW material=GaSbW/InAsW backend=FEAST-vs-DENSE
"""

# COVERAGE: observable=g*_cb geometry=QW material=GaSbW/InAsW/AlSbW tier=verification
# COVERAGE: observable=g*_vb geometry=QW material=GaSbW/InAsW/AlSbW tier=verification
# COVERAGE: observable=g*_cb geometry=QW material=GaAs/InAs strain=true tier=verification

import glob
import math
import os
import re
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.dirname(__file__))

from star_helpers import run_exe, parse_gfactor

TOL = 1.0e-6  # g-factor relative tolerance for FEAST-vs-DENSE agreement

FD_STEP = 21
N_TOTAL = 8 * FD_STEP  # full spectrum count the Gamma solver must return


# Shared QW config body (GaSbW/InAsW/AlSbW, Winkler parameters). The only
# field that varies between the two runs is [solver].method (+ mode/window).
# Both runs are at k=0 (mode = "k0", nsteps = 0), the Gamma-point g-factor.
QW_BODY = """\
confinement = "qw"
FDorder = 2
fd_step = {fd_step}
which_band = 0
band_idx = 1

[wave_vector]
mode = "k0"
max = 0.1
nsteps = 0

[bands]
num_cb = 8
num_vb = 24

[[material]]
name = "AlSbW"
z_min = -250
z_max = 250

[[material]]
name = "GaSbW"
z_min = -135
z_max = 135

[[material]]
name = "InAsW"
z_min = -35
z_max = 35
"""

# DENSE backend: FULL mode (LAPACK zheev returns all eigenvalues).
QW_DENSE = QW_BODY.format(fd_step=FD_STEP) + """\
[solver]
method = "DENSE"
mode = "FULL"
"""

# FEAST backend: ENERGY mode with AUTO window (emin = emax = 0). The
# Gamma-point solver routes this through apply_solver_window's single-H
# Gershgorin-envelope bound, which covers the entire spectrum so FEAST
# returns all 8N eigenvalues. m0 = N_total lets FEAST size its subspace
# to hold the full spectrum (the info=3 retry loop also grows M0 to N).
QW_FEAST = QW_BODY.format(fd_step=FD_STEP) + """\
[solver]
method = "FEAST"
mode = "ENERGY"
emin = 0.0
emax = 0.0
m0 = {m0}
""".format(m0=N_TOTAL)

QW_INCOMPLETE = QW_FEAST.replace(
    "emin = 0.0\nemax = 0.0", "emin = -0.1\nemax = 0.5")
QW_ORDINAL = QW_DENSE.replace("band_idx = 1", "band_idx = 2")
QW_VB = QW_DENSE.replace("which_band = 0", "which_band = 1")

# Small versions of the repository's InAs/GaAs strained-QW fixture.  The
# material stack and strain contract are unchanged; the smaller grid keeps
# this certification gate fast while the standard-star script retains the
# publication-resolution grid.
QW_STRAINED = """\
confinement = "qw"
FDorder = 2
fd_step = 21
which_band = 0
band_idx = 1

[wave_vector]
mode = "k0"
max = 0.1
nsteps = 0

[bands]
num_cb = 8
num_vb = 24

[[material]]
name = "GaAs"
z_min = -60
z_max = 60

[[material]]
name = "InAs"
z_min = -10
z_max = 10

[strain]
reference = "GaAs"
solver = "pardiso"
piezoelectric = false

[solver]
method = "DENSE"
mode = "FULL"
"""


def _run_gfactor(build_dir, work, config_text, label, timeout=300):
    """Write config, run gfactorCalculation, return (g, n_eig, certificate).

    g = (gx, gy, gz) parsed from output/gfactor.dat.
    n_eig = count of eigenfunctions_k_00001_ev_*.dat files (full spectrum).
    certificate = key/value metadata from the certified g-factor report.
    """
    run_dir = os.path.join(work, label)
    os.makedirs(run_dir, exist_ok=True)
    cfg_path = os.path.join(run_dir, "config.toml")
    with open(cfg_path, "w") as f:
        f.write(config_text)
    rc, outdir = run_exe(build_dir, "gfactorCalculation", cfg_path, run_dir,
                         timeout=timeout)
    if rc != 0:
        print(f"  FAIL: gfactorCalculation exited {rc} ({label})")
        return None
    gf_path = os.path.join(outdir, "gfactor.dat")
    if not os.path.isfile(gf_path):
        print(f"  FAIL: gfactor.dat not produced ({label})")
        return None
    g = parse_gfactor(gf_path)
    eig_files = glob.glob(os.path.join(
        outdir, "eigenfunctions_k_00001_ev_*.dat"))
    certificate_path = os.path.join(outdir, "gfactor_certificate.dat")
    if not os.path.isfile(certificate_path):
        print(f"  FAIL: certified g-factor report not produced ({label})")
        return None
    certificate = {}
    with open(certificate_path) as stream:
        for line in stream:
            if "=" in line:
                key, value = line.rstrip("\n").split("=", 1)
                certificate[key] = value
    return g, len(eig_files), certificate


def _compare_gfactors(g_dense, g_feast):
    """Compare (gx, gy, gz) between backends; return True if all match."""
    labels = ("gx", "gy", "gz")
    worst = 0.0
    for i, name in enumerate(labels):
        a, b = g_dense[i], g_feast[i]
        if not math.isfinite(a) or not math.isfinite(b):
            print(f"  FAIL: {name} is non-finite (DENSE={a}, FEAST={b})")
            return False
        # Relative tolerance with absolute floor for near-zero values.
        atol = 1.0e-12
        denom = max(abs(a), atol)
        err = abs(a - b) / denom
        if err > worst:
            worst = err
        if err > TOL:
            print(f"  FAIL: {name} DENSE={a:.10e} FEAST={b:.10e} "
                  f"rel_err={err:.2e} (tol {TOL:.0e})")
            return False
        print(f"  PASS: {name} DENSE={a:.10e} FEAST={b:.10e} "
              f"rel_err={err:.2e}")
    print(f"  g-factor worst relative diff across (gx,gy,gz): {worst:.2e}")
    return True


def _certificate_float(certificate, key):
    value = certificate.get(key)
    if value is None:
        raise ValueError(f"missing {key}")
    parsed = float(value.split()[0])
    if not math.isfinite(parsed):
        raise ValueError(f"{key} is non-finite")
    return parsed


def _certificate_indices(certificate):
    value = certificate.get("target_state_indices", "").split()
    if len(value) != 2:
        raise ValueError("target_state_indices must contain two entries")
    indices = tuple(int(item) for item in value)
    if indices[0] == indices[1] or min(indices) < 1:
        raise ValueError("target_state_indices are not a distinct positive pair")
    return indices


def _check_certificate(certificate, identity, ordinal, expected_states):
    """Check the common QW certificate contract for one successful run."""
    if certificate.get("status") != "certified":
        print("  FAIL: QW result is not certified")
        return False
    if certificate.get("target_identity") != identity:
        print(f"  FAIL: target identity is not {identity}")
        return False
    if certificate.get("band_idx") != str(ordinal):
        print(f"  FAIL: band_idx provenance is not {ordinal}")
        return False
    try:
        indices = _certificate_indices(certificate)
        if max(indices) > expected_states:
            raise ValueError("target_state_indices exceed spectrum size")
        for key in ("target_energy", "pair_spread", "cb_pair_weight", "vb_pair_weight",
                    "time_reversal_residual", "covariance_residual",
                    "g_x", "g_y", "g_z"):
            _certificate_float(certificate, key)
        complement_count = int(certificate["complement_count"])
        if complement_count != expected_states - 2:
            raise ValueError(f"complement_count={complement_count}, expected {expected_states - 2}")
        cb_weight = _certificate_float(certificate, "cb_pair_weight")
        vb_weight = _certificate_float(certificate, "vb_pair_weight")
        if not (0.0 <= cb_weight <= 1.0 and 0.0 <= vb_weight <= 1.0):
            raise ValueError("pair character weights are outside [0,1]")
        if identity == "CB-leading" and not cb_weight > vb_weight:
            raise ValueError("CB-leading target is not CB-dominant")
        if identity == "VB-leading" and not vb_weight > cb_weight:
            raise ValueError("VB-leading target is not VB-dominant")
        if _certificate_float(certificate, "time_reversal_residual") > 1.0e-8:
            raise ValueError("Kramers closure residual is too large")
        response_residuals = certificate.get("response_hermitian_residual", "").split()
        if len(response_residuals) != 3 or any(not math.isfinite(float(item)) for item in response_residuals):
            raise ValueError("response Hermiticity metadata is incomplete")
    except (KeyError, ValueError) as error:
        print(f"  FAIL: invalid target/pair metadata: {error}")
        return False
    if certificate.get("complete_complement") != "true":
        print("  FAIL: complement is not complete")
        return False
    if certificate.get("solver_complete") != "true":
        print("  FAIL: solver completeness is missing")
        return False
    if not certificate.get("completeness_certificate", "").startswith("full-spectrum"):
        print("  FAIL: full-spectrum certificate is missing")
        return False
    provenance = certificate.get("operator_provenance", "")
    provenance_segments = [segment.lower() for segment in re.split(r";\s*", provenance)]
    expected_axes = {
        "x": "x:conf=qw,adapter=k-derivative,units=eV Angstrom,format=CSR",
        "y": "y:conf=qw,adapter=k-derivative,units=eV Angstrom,format=CSR",
        "z": "z:conf=qw,adapter=k-derivative,units=eV Angstrom,format=CSR",
    }
    for axis, required in expected_axes.items():
        if not any(segment.startswith(required.lower()) for segment in provenance_segments):
            print(f"  FAIL: QW provenance lacks the expected {axis}-axis contract")
            return False
    return True


def _run_expected_rejection(build_dir, work, config_text, label):
    """Run a deliberately incomplete FEAST window and require hard failure."""
    run_dir = os.path.join(work, label)
    os.makedirs(run_dir, exist_ok=True)
    cfg_path = os.path.join(run_dir, "config.toml")
    with open(cfg_path, "w") as stream:
        stream.write(config_text)
    with open(os.path.join(run_dir, "input.toml"), "w") as stream:
        stream.write(config_text)
    outdir = os.path.join(run_dir, "output")
    os.makedirs(outdir, exist_ok=True)
    try:
        completed = subprocess.run(
            [os.path.join(os.path.abspath(build_dir), "src", "gfactorCalculation")],
            cwd=run_dir, capture_output=True, text=True, timeout=60)
    except subprocess.TimeoutExpired:
        print(f"  FAIL: incomplete-spectrum run timed out ({label})")
        return False
    rc = completed.returncode
    if rc == 0:
        print(f"  FAIL: incomplete spectrum unexpectedly succeeded ({label})")
        return False
    if os.path.isfile(os.path.join(outdir, "gfactor.dat")) or \
            os.path.isfile(os.path.join(outdir, "gfactor_certificate.dat")):
        print(f"  FAIL: incomplete spectrum produced an observable ({label})")
        return False
    diagnostic = completed.stdout + completed.stderr
    if not re.search(r"full global coverage|under-delivery|selection provenance|spectrum|incomplete",
                     diagnostic, re.IGNORECASE):
        print("  FAIL: rejection diagnostic does not identify incomplete spectrum")
        return False
    print("  PASS: incomplete FEAST window rejected before Lowdin evaluation")
    return True


def _load_fixture(source_dir, filename, reduced_fd_step=None):
    path = os.path.join(source_dir, "tests", "regression", "configs", filename)
    with open(path) as stream:
        config = stream.read()
    if reduced_fd_step is not None:
        config = re.sub(r"(?m)^fd_step\s*=\s*\d+\s*$",
                        f"fd_step = {reduced_fd_step}", config)
    return config


def verify_qw_gfactor_dense_vs_feast(build_dir, source_dir):
    print("\n" + "=" * 64)
    print("QW g-factor: FEAST+ENERGY (full-spectrum window) vs DENSE+FULL")
    print(f"  config: GaSbW/InAsW/AlSbW QW, fd_step={FD_STEP}, N={N_TOTAL}")
    print("=" * 64)

    with tempfile.TemporaryDirectory(prefix="qw_gf_ds_") as work:
        print("\n  [1/5] DENSE+FULL baseline run...")
        dense = _run_gfactor(build_dir, work, QW_DENSE, "dense")
        if dense is None:
            return False
        g_dense, n_dense, certificate_dense = dense
        print(f"        g = {g_dense}, eigenfunctions written = {n_dense}")

        print("\n  [2/5] FEAST+ENERGY (AUTO window) run...")
        feast = _run_gfactor(build_dir, work, QW_FEAST, "feast")
        if feast is None:
            return False
        g_feast, n_feast, certificate_feast = feast
        print(f"        g = {g_feast}, eigenfunctions written = {n_feast}")

        # Dense and FEAST must expose the same certified target/complement
        # and raw-operator provenance.
        for label, certificate in (("DENSE", certificate_dense),
                                   ("FEAST", certificate_feast)):
            if not _check_certificate(certificate, "CB-leading", 1, N_TOTAL):
                print(f"  FAIL: {label} QW target/operator metadata")
                return False
        print("  PASS: DENSE and FEAST expose certified QW target/operator metadata")

        # --- Full-spectrum assertion (8N) under BOTH backends ------------
        # The Lowdin projection needs the complete spectrum. If FEAST's
        # window did not cover the full spectral range it would return
        # fewer than 8N eigenvalues and write fewer eigenfunction files.
        print(f"\n  Full-spectrum count check (expected {N_TOTAL} = 8*fd_step):")
        ok = True
        if n_dense != N_TOTAL:
            print(f"  FAIL: DENSE wrote {n_dense} eigenfunctions, "
                  f"expected {N_TOTAL}")
            ok = False
        else:
            print(f"  PASS: DENSE wrote {n_dense} eigenfunctions "
                  f"(== 8*fd_step)")
        if n_feast != N_TOTAL:
            print(f"  FAIL: FEAST wrote {n_feast} eigenfunctions, "
                  f"expected {N_TOTAL} -- spectrum TRUNCATED")
            ok = False
        else:
            print(f"  PASS: FEAST wrote {n_feast} eigenfunctions "
                  f"(== 8*fd_step, full spectrum)")

        # --- g-factor agreement -----------------------------------------
        print(f"\n  g-factor agreement (tol {TOL:.0e} relative):")
        if not _compare_gfactors(g_dense, g_feast):
            ok = False

        # A symmetric [001] QW has conditional in-plane isotropy.  This is a
        # fixture property, not a universal confinement trend.
        in_plane_scale = max(abs(g_dense[0]), abs(g_dense[1]), 1.0e-12)
        if abs(g_dense[0] - g_dense[1]) / in_plane_scale > 1.0e-8:
            print("  FAIL: symmetric [001] QW is not in-plane isotropic")
            ok = False
        else:
            print("  PASS: symmetric [001] QW has conditional gx=gy isotropy")

    print("\n  [3/5] Non-default physical doublet ordinal...")
    with tempfile.TemporaryDirectory(prefix="qw_gf_ordinal_") as work:
        ordinal = _run_gfactor(build_dir, work, QW_ORDINAL, "ordinal")
        if ordinal is None:
            return False
        _, _, certificate = ordinal
        if not _check_certificate(certificate, "CB-leading", 2, N_TOTAL):
            return False
        default_indices = _certificate_indices(certificate_dense)
        ordinal_indices = _certificate_indices(certificate)
        default_energy = _certificate_float(certificate_dense, "target_energy")
        ordinal_energy = _certificate_float(certificate, "target_energy")
        if ordinal_indices == default_indices or ordinal_energy <= default_energy:
            print("  FAIL: band_idx=2 did not select the next physical CB-ranked doublet")
            return False
        print("  PASS: band_idx=2 selected a distinct higher-energy physical CB doublet")

    print("\n  [4/5] VB and strained-QW certification rows...")
    for label, config, identity in (("VB", QW_VB, "VB-leading"),
                                    ("strained CB", QW_STRAINED, "CB-leading")):
        with tempfile.TemporaryDirectory(prefix="qw_gf_row_") as work:
            row = _run_gfactor(build_dir, work, config, label.replace(" ", "_"))
            if row is None:
                return False
            g_row, _, certificate = row
            if not _check_certificate(certificate, identity, 1, N_TOTAL):
                return False
            print(f"  PASS: {label} certified all-axis result g={g_row}")

    print("\n  [5/6] Existing repository QW fixture smoke runs...")
    fixture_specs = (
        ("gfactor_qw_cb.toml", "CB-leading"),
        ("gfactor_qw_vb.toml", "VB-leading"),
        ("gfactor_qw_inas_gaas_strained.toml", "CB-leading"),
    )
    with tempfile.TemporaryDirectory(prefix="qw_gf_fixtures_") as work:
        def run_fixture(spec):
            filename, identity = spec
            config = _load_fixture(source_dir, filename)
            return filename, identity, _run_gfactor(build_dir, work, config, filename[:-5], timeout=360)

        fixture_rows = [run_fixture(spec) for spec in fixture_specs]
        for filename, identity, row in fixture_rows:
            if row is None:
                return False
            g_row, n_states, certificate = row
            fixture_config = _load_fixture(source_dir, filename)
            fd_match = re.search(r"^fd_step\s*=\s*(\d+)", fixture_config, re.MULTILINE)
            expected_states = 8 * int(fd_match.group(1))
            if n_states != expected_states:
                print(f"  FAIL: existing fixture wrote {n_states} states, expected {expected_states}")
                return False
            if not _check_certificate(certificate, identity, 1, expected_states):
                print(f"  FAIL: existing fixture did not certify ({filename})")
                return False
            print(f"  PASS: existing fixture certified ({filename}) g={g_row}")

    print("\n  [6/6] Incomplete-spectrum rejection...")
    with tempfile.TemporaryDirectory(prefix="qw_gf_reject_") as work:
        if not _run_expected_rejection(build_dir, work, QW_INCOMPLETE, "incomplete"):
            return False

    return ok


def main():
    if len(sys.argv) != 3:
        print(f"Usage: {sys.argv[0]} <build_dir> <source_dir>")
        sys.exit(2)
    build_dir = os.path.abspath(sys.argv[1])
    source_dir = os.path.abspath(sys.argv[2])

    exe = os.path.join(build_dir, "src", "gfactorCalculation")
    if not os.path.isfile(exe):
        print(f"ERROR: required executable not found: {exe}")
        sys.exit(1)

    if not verify_qw_gfactor_dense_vs_feast(build_dir, source_dir):
        print("\nFAIL: QW g-factor certification mismatch or incomplete spectrum "
              "(issue #10)")
        sys.exit(1)

    print("\nPASS: QW g-factor certification covers complete DENSE/FEAST, "
          "VB, strain, ordinal, isotropy, and rejection rows (issue #10)")
    sys.exit(0)


if __name__ == "__main__":
    main()
