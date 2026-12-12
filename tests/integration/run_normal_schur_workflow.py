"""Fixed-grid experimental normal wire workflow; no spectrum/Majorana certificate."""
from pathlib import Path
import json
import hashlib
import math
import os
import re
import tomllib
import shutil
import subprocess
import sys
import tempfile
import time

def spatial_summary(meshes):
    from convergence_helpers import extract_convergence_rates, richardson_extrapolate
    meshes = sorted(meshes, key=lambda row: row["spacing_A"], reverse=True)
    h = [row["spacing_A"] for row in meshes]
    assert len(meshes) >= 3 and all(abs(row["n"]*row["spacing_A"]-55) < 1e-12 for row in meshes)
    observables = []
    for name, table, column, keys in (
            ("splitting_magnitude", "magnetic_rows", 5, [(-0.015, 1), (0.015, 1)]),
            ("raw_transition_eV2_A2", "raw_transition_rows", 2,
             [(k, axis) for k in (-0.015, 0.015) for axis in (1, 2, 3)])):
        for key in keys:
            values = []
            for mesh in meshes:
                rows = mesh["report"][table]
                selected = [row[column] for row in rows
                            if (row[0], row[2] if table == "magnetic_rows" else row[1]) == key]
                assert len(selected) == 1
                values.append(selected[0])
            rates = extract_convergence_rates(h, values)
            rate = rates[0][1] if rates else None
            # Helper orders triples from finest to coarsest.
            extrapolated = richardson_extrapolate(h, values, order=rate) if rate else None
            observables.append({"observable": name, "k_Ainv": key[0], "pair_or_axis": key[1],
                                "values": values, "observed_order": rate,
                                "observed_order_by_triple": [r[1] for r in rates],
                                "estimated_limit": extrapolated,
                                "estimated_finest_relative_error":
                                abs(extrapolated-values[-1])/abs(extrapolated) if extrapolated else None})
    return {"boundary": "cell-face Dirichlet at 0 and 55 A; wire FD2 D2 boundary=-3/h^2",
            "momentum_closure": "skew-adjoint D1 with zero wall diagonal",
            "FD_order": 2, "spacings_A": h, "observables": observables,
            "spatial_convergence_certified": False,
            "limitation": "three-grid power-law estimate; asymptotic regime not independently verified; inspect orders across successive triples"}

if len(sys.argv) == 3 and sys.argv[1] == "spatial-report":
    saved = json.loads(Path(sys.argv[2]).read_text())
    print(json.dumps(spatial_summary(saved["meshes"]), allow_nan=False))
    sys.exit(0)

exe, config = [Path(arg).resolve() for arg in sys.argv[1:3]]
if len(sys.argv) > 3 and sys.argv[3] in ("spatial", "spatial-append"):
    # Rectangular wire grid is cell-centered: the physical domain is nx*dx by ny*dy.
    # Fix 55 Angstrom and FD2/Dirichlet; report mesh dependence without certification.
    original = config.read_text()
    parsed = tomllib.loads(original)
    assert parsed["FDorder"] == 2 and parsed["wire"]["geometry"]["shape"] == "rectangle"
    reports = []
    sizes = (9, 11, 13)
    provenance = {"config_sha256": hashlib.sha256(config.read_bytes()).hexdigest(),
                  "executable_sha256": hashlib.sha256(exe.read_bytes()).hexdigest()}
    if sys.argv[3] == "spatial-append":
        baseline = Path(sys.argv[4]).resolve()
        saved = json.loads(baseline.read_text())
        if "provenance" in saved:
            assert all(saved["provenance"][key] == value for key, value in provenance.items()), "different config or executable"
            if saved["provenance"].get("legacy_baseline_binary_unpinned"):
                provenance["legacy_baseline_binary_unpinned"] = True
        else:
            # Legacy data has a pinned TOML but no binary hash; disclose that limitation.
            pins = (baseline.parent / "pins.txt").read_text().splitlines()
            assert any(line.split(maxsplit=1) == [provenance["config_sha256"],
                       "tests/regression/configs/wire_inas_controlled_finite_feast.toml"] for line in pins)
            provenance["legacy_baseline_binary_unpinned"] = True
        reports = saved["meshes"]
        assert all(row["report"]["Bx_T"] == 0.005 for row in reports)
        sizes = (int(sys.argv[5]),)
        assert sizes[0] > max(row["n"] for row in reports)
    with tempfile.TemporaryDirectory(prefix="schur-spatial-") as staging:
        for n in sizes:
            spacing = 55.0 / n
            wire = f"[wire]\nnx = {n}\nny = {n}\ndx = {spacing:.17g}\ndy = {spacing:.17g}\n\n"
            text, count = re.subn(r"(?ms)^\[wire\]\s*\n.*?(?=^\[)", wire, original)
            assert count == 1
            path = Path(staging) / f"grid-{n}.toml"
            path.write_text(text)
            child = subprocess.run([sys.executable, __file__, str(exe), str(path), "0.005"],
                                   capture_output=True, text=True, timeout=660)
            assert child.returncode == 0, (n, child.stdout + child.stderr)
            reports.append({"n": n, "spacing_A": spacing, "report": json.loads(child.stdout)})
    print(json.dumps({"scope": "fixed55A cell-centered rectangular wire; Dirichlet FD2 mesh dependence",
                      "spatial_convergence_certified": False, "provenance": provenance, "summary": spatial_summary(reports), "meshes": reports}))
    sys.exit(0)
if len(sys.argv) > 3 and sys.argv[3] == "response":
    reports = {}
    for b in (0.01, -0.01, 0.005, -0.005):
        child = subprocess.run([sys.executable, __file__, str(exe), str(config), str(b)],
                               capture_output=True, text=True, timeout=150)
        assert child.returncode == 0, (b, child.stdout + child.stderr)
        reports[b] = json.loads(child.stdout)
    tr_error = 0.0
    step_changes = []
    for b in (0.01, 0.005):
        positive = reports[b]["magnetic_rows"]
        negative = {(-row[0], row[2]): row for row in reports[-b]["magnetic_rows"]}
        for row in positive:
            tr_error = max(tr_error, abs(row[4] - negative[row[0], row[2]][4]))
    assert tr_error < 1e-10, "splitting time-reversal disagreement"
    for b in (0.01, -0.01):
        smaller = {(row[0], row[2]): row for row in reports[b/2]["magnetic_rows"]}
        for row in reports[b]["magnetic_rows"]:
            if row[2] == 1:
                step_changes.append(abs(row[5]-smaller[row[0], 1][5])/abs(smaller[row[0], 1][5]))
    print(json.dumps({"scope": "finite-field splitting magnitude; no signed g or continuum certificate",
                      "max_TR_splitting_error_eV": tr_error,
                      "lowest_pair_max_relative_half_field_change": max(step_changes),
                      "field_reports": reports}))
    sys.exit(0)
field = sys.argv[3] if len(sys.argv) > 3 else "0"
with tempfile.TemporaryDirectory(prefix="normal-schur-") as work:
    folder = Path(work)
    shutil.copyfile(config, folder / "input.toml")
    env = dict(os.environ, OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    mesh = tomllib.loads(config.read_text())["wire"]
    native_timeout = 600 if mesh["nx"]*mesh["ny"] > 225 else 120
    started = time.monotonic()
    run = subprocess.run([str(exe), field], cwd=folder, env=env, capture_output=True, text=True, timeout=native_timeout)
    elapsed = time.monotonic() - started
    assert run.returncode == 0, run.stdout + run.stderr
    def table(name):
        rows = [[float(x) for x in line.split()] for line in (folder / name).read_text().splitlines()
                if line.strip() and not line.startswith("#")]
        assert all(math.isfinite(x) for row in rows for x in row), name
        return rows
    magnetic = table("magnetic.dat")
    assert len(magnetic) == 4 and all(len(row) == 6 for row in magnetic)
    assert {(row[0], row[2]) for row in magnetic} == {(k, pair) for k in (-0.015, 0.015) for pair in (1, 2)}
    assert all(row[1] == float(field) and row[3] >= 0 and row[4] >= 0
               and abs(row[3] - row[4]) < 1e-10 for row in magnetic)
    if float(field) != 0:
        # Only the lowest pair is a non-vacuity sentinel; higher pairs can have suppressed response.
        assert all(row[4] > 1e-8 for row in magnetic if row[2] == 1), ("field response must be nonzero", magnetic, run.stdout)
    roots = table("roots.dat")
    strengths = table("transitions.dat")
    assert len(roots) == 2 and all(len(row) == 5 and row[4] in (0, 1) for row in roots)
    assert {row[0] for row in roots} == {-0.015, 0.015}
    assert len(strengths) == 6 and all(len(row) == 5 for row in strengths)
    assert {(row[0], row[1]) for row in strengths} == {(k, axis) for k in (-0.015, 0.015) for axis in (1, 2, 3)}
    assert all(0 <= row[1] < 1e-10 and 0 <= row[2] < 1e-10 and 0 <= row[3] < 1e-10 for row in roots)
    # Numerical roundoff floor plus relative agreement; no physical acceptance claim.
    assert all(row[2] >= 0 and row[3] >= 0 and 0 <= row[4] <= 1e-12 + 1e-8 * abs(row[3]) for row in strengths)
    print(json.dumps({"scope": "fixed-grid normal roots/states/raw doublet strengths",
                     "Bx_T": float(field),
                     "native_elapsed_s": elapsed,
                     "dense_state_fallback_count": sum(int(row[4]) for row in roots),
                     "magnetic_rows": magnetic,
                     "raw_transition_rows": strengths,
                     "full_splittings_eV": [row[4] for row in magnetic],
                     "max_splitting_error_eV": max(abs(row[3]-row[4]) for row in magnetic),
                     "max_root_error_eV": max(row[1] for row in roots),
                     "max_state_residual_eV": max(row[3] for row in roots),
                     "max_strength_error_eV2_A2": max(row[4] for row in strengths),
                     "continuum_or_Majorana_certificate": False}))
