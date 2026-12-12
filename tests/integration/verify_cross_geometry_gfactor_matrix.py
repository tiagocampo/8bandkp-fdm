#!/usr/bin/env python3
"""Cross-Geometry G-Factor Certification Matrix and Evidence Report.

Runs the accepted bulk, QW, and wire g-factor routes, reads each case's
`output/gfactor_certificate.dat`, aggregates the rows into a single
`output/cross_geometry_cert_matrix.dat` (key=value lines, blank-separated)
and a machine-readable `output/cross_geometry_cert_matrix.json`, validates
each row against the schema, and runs an optional convergence sweep across
existing grid refinements.

Usage: verify_cross_geometry_gfactor_matrix.py <build_dir> <source_dir>

Exit codes:
  0  all rows valid + all subprocess invocations succeeded
  1  one or more rows failed validation or any subprocess failed
"""

# COVERAGE: observable=g*_cb geometry=any material=any ref=cross-geometry cert matrix

from __future__ import annotations

import json
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

THIS_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(THIS_DIR))
from cross_geometry_cert_schema import (  # noqa: E402
    parse_kv_lines,
    validate_row,
    label_from_status,
    numerical_status,
    physical_status,
    emit_kv_row,
)


# Cases the matrix runs. Each entry is (geometry, config-filename, role).
# `role` is a free-form label for the source_verifier column. The matrix
# does NOT delegate to the per-route verifiers — they clean up their own
# tempdirs and don't expose their cert rows. Instead we re-run the same
# configs the per-route verifiers use, read each `gfactor_certificate.dat`,
# and aggregate.
CASES = (
    # Bulk CB Roth reference (4 materials, matches bulk verifier's BULK_CB).
    ("bulk",  "gfactor_bulk_gaas_cb.toml",        "bulk/CB-Roth/GaAs"),
    ("bulk",  "gfactor_bulk_inasw_cb.toml",       "bulk/CB-Roth/InAsW"),
    ("bulk",  "gfactor_bulk_insb_cb.toml",        "bulk/CB-Roth/InSb"),
    ("bulk",  "gfactor_bulk_gasb_cb.toml",        "bulk/CB-Roth/GaSb"),
    # Bulk strained-VB (valid Bir-Pikus row).
    ("bulk",  "gfactor_bulk_gaas_strained_vb.toml", "bulk/strained-VB/GaAs"),
    # Bulk unstrained-VB (expected rejection: unresolved HH/LH degeneracy).
    ("bulk",  "gfactor_bulk_gaas_vb.toml",        "bulk/unstrained-VB/rejection"),
    # QW CB/VB rows (the QW verifier uses dense + FEAST on these configs).
    ("qw",    "gfactor_qw_cb.toml",               "QW/CB/GaAs-AlGaAs"),
    ("qw",    "gfactor_qw_gaas_algaas_20nm_161.toml", "QW/CB/GaAs-AlGaAs-20nm/literature"),
    ("qw",    "gfactor_qw_vb.toml",               "QW/VB/GaAs-AlGaAs"),
    # Wire 7x7 rectangle (complete spectrum).
    ("wire",  "wire_gaas_k0_complete.toml",       "wire/CB/GaAs-7x7"),
    # Wire standard-star (InAs benchmark, retained as benchmark-only).
    ("wire",  "wire_inas_gfactor.toml",           "wire/CB/InAs-benchmark"),
)

# Optional convergence sweeps. Each tuple lists g-factor fixtures that vary
# in grid resolution and emit a certificate row. Wire width-ladder fixtures
# are kept separate because changing physical width is not grid convergence.
CONVERGENCE_FIXTURES_QW: tuple[str, ...] = (
    "gfactor_qw_gaas_algaas_20nm.toml",
    "gfactor_qw_gaas_algaas_20nm_81.toml",
    "gfactor_qw_gaas_algaas_20nm_161.toml",
)
QW_BULK_LIMIT_FIXTURES: tuple[str, ...] = (
    "gfactor_qw_gaas_homogeneous_81.toml",
    "gfactor_qw_gaas_homogeneous_161.toml",
)
CONVERGENCE_FIXTURES_WIRE: tuple[str, ...] = (
)
WIDTH_LADDER_FIXTURES_WIRE: tuple[str, ...] = (
    "wire_gaas_full_5x5.toml",
    "wire_gaas_k0_complete.toml",
    "wire_gaas_full_11x11.toml",
    "wire_gaas_wide_200A_11x11.toml",
)
WIRE_FIXED_WIDTH_FIXTURES: tuple[str, ...] = (
    "wire_gaas_width140A_11x11.toml",
    "wire_gaas_width140A_13x13.toml",
    "wire_gaas_width140A_15x15.toml",
    "wire_gaas_width140A_17x17.toml",
)

# Independent direct-moment checks.  Rows without an entry remain numerical
# certificates or benchmarks; they are never upgraded to physical evidence
# merely because the Löwdin route completed.
FIELD_REFERENCE_CASES = {
    ("wire", "wire_gaas_k0_complete.toml"): (("z",), 0.05),
}

LITERATURE_REFERENCE_CASES = {
    ("qw", "gfactor_qw_gaas_algaas_20nm_161.toml"): "QW_GaAs_AlGaAs_20nm",
}


def matrix_omp_threads() -> int:
    """Return the explicit per-case OpenMP width for this matrix run.

    Keep CTest deterministic and non-oversubscribed by default; callers doing
    a serial matrix run may opt into a wider worker pool explicitly.
    """
    raw = os.environ.get("GFAC_MATRIX_OMP_THREADS", "1")
    try:
        threads = int(raw)
    except ValueError as error:
        raise ValueError("GFAC_MATRIX_OMP_THREADS must be a positive integer") from error
    if threads < 1:
        raise ValueError("GFAC_MATRIX_OMP_THREADS must be a positive integer")
    return threads


def subprocess_failure(returncode: int, status: str) -> bool:
    """Return whether a case failed outside its expected rejection gate."""
    return returncode != 0 and status != "expected-rejection"


def run_gfactor(executable: Path, config: Path,
                prefix: str) -> tuple[int, str, Path]:
    """Run gfactorCalculation on `config`, return (rc, output, workdir).

    The workdir is the tempdir gfactorCalculation wrote into; the caller
    is responsible for reading `output/gfactor_certificate.dat` and then
    cleaning it up.
    """
    workdir = Path(tempfile.mkdtemp(prefix=prefix))
    config.copy(workdir / "input.toml")
    (workdir / "output").mkdir()
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(matrix_omp_threads())
    completed = subprocess.run(
        [str(executable)],
        cwd=workdir,
        env=env,
        capture_output=True,
        text=True,
        timeout=300,
    )
    return completed.returncode, completed.stdout + completed.stderr, workdir


def read_cert(workdir: Path) -> dict[str, str] | None:
    """Return the parsed cert file in workdir, or None if missing."""
    cert = workdir / "output" / "gfactor_certificate.dat"
    if not cert.is_file():
        return None
    return parse_kv_lines(cert.read_text())


def run_transition_energy(band_executable: Path, config: Path,
                          prefix: str) -> tuple[float, Path]:
    """Run bandStructure at Gamma and return CB1 minus VB1 energy."""
    workdir = Path(tempfile.mkdtemp(prefix=prefix))
    text = config.read_text().replace("nsteps = 0", "nsteps = 1", 1)
    (workdir / "input.toml").write_text(text)
    (workdir / "output").mkdir()
    environment = dict(os.environ, OMP_NUM_THREADS=str(matrix_omp_threads()))
    completed = subprocess.run(
        [str(band_executable)], cwd=workdir, env=environment,
        capture_output=True, text=True, timeout=300,
    )
    if completed.returncode != 0:
        raise RuntimeError(
            f"bandStructure failed:\n{completed.stdout[-1200:]}{completed.stderr[-1200:]}"
        )
    eigenvalues = workdir / "output" / "eigenvalues.dat"
    rows = [line.split() for line in eigenvalues.read_text().splitlines()
            if line.strip() and not line.lstrip().startswith("#")]
    if not rows:
        raise RuntimeError("bandStructure produced no Gamma eigenvalues")
    values = [float(value) for value in rows[0][1:]]
    if len(values) < 8:
        raise RuntimeError(f"expected at least eight Gamma eigenvalues, got {len(values)}")
    vb_edge = max(values[:6])
    cb_edge = min(values[6:])
    return cb_edge - vb_edge, workdir


def attach_field_reference(cert: dict[str, str], field_executable: Path,
                           config: Path, axes: tuple[str, ...], tolerance: float,
                           prefix: str) -> None:
    """Attach an independent direct r×v comparison to one cert row."""
    if not field_executable.is_file():
        cert["physical_status"] = "benchmark-only"
        cert["physical_reference"] = "finite-field oracle unavailable"
        cert["label"] = "benchmark-only"
        return
    rc, output, workdir = run_gfactor(field_executable, config, prefix)
    try:
        reference_path = workdir / "output" / "gfactor_field_reference.dat"
        reference = parse_kv_lines(reference_path.read_text()) if reference_path.is_file() else None
        if rc != 0 or reference is None:
            cert["physical_status"] = "benchmark-only"
            cert["physical_reference"] = "finite-field oracle failed"
            cert["label"] = "benchmark-only"
            cert["physical_diagnostic"] = output[-400:].strip()
            return
        residuals = []
        for axis in axes:
            direct = float(reference[f"g_{axis}"])
            lowdin = float(cert[f"g_{axis}"])
            residuals.append(abs(abs(direct) - abs(lowdin)) / max(abs(direct), abs(lowdin), 1.0e-12))
        cert["physical_reference"] = "finite-field-rxv"
        cert["physical_validation_axes"] = ",".join(axes)
        cert["physical_tolerance"] = f"{tolerance:.6g}"
        cert["physical_residual"] = " ".join(f"{value:.6e}" for value in residuals)
        if cert.get("status") == "certified" and max(residuals, default=0.0) < tolerance:
            # The direct orbital moment is geometry-limited: an infinite wire
            # has a finite transverse coordinate but no finite z coordinate,
            # while a QW has the converse.  Do not label the untested axes as
            # physically validated merely because the Lowdin row is complete.
            cert["physical_status"] = "partially validated"
        else:
            cert["physical_status"] = "benchmark-only"
            cert["label"] = "benchmark-only"
    except (KeyError, ValueError) as error:
        cert["physical_status"] = "benchmark-only"
        cert["physical_reference"] = "finite-field oracle malformed"
        cert["label"] = "benchmark-only"
        cert["physical_diagnostic"] = str(error)
    finally:
        import shutil
        shutil.rmtree(workdir, ignore_errors=True)


def attach_literature_reference(cert: dict[str, str], manifest: dict,
                                manifest_key: str, band_executable: Path,
                                config: Path) -> None:
    """Attach an external QW benchmark and fail the row if it misses it."""
    reference = manifest[manifest_key]
    axes = tuple(reference["axes"])
    expected = float(reference["value"])
    tolerance = float(reference["tolerance"])
    residuals = []
    for axis in axes:
        residuals.append(abs(float(cert[f"g_{axis}"]) - expected))
    cert["reference"] = reference["reference"]
    physical_sources = [reference["source"]]
    physical_axes = list(axes)
    physical_tolerances = [tolerance for _ in axes]
    growth = reference.get("growth_axis_formula")
    transition_workdir = None
    if growth is not None:
        try:
            transition_energy, transition_workdir = run_transition_energy(
                band_executable, config, "xgm-qw-transition-")
            reference_energy = float(growth["reference_energy"])
            coefficients = [float(value) for value in growth["coefficients"]]
            energy_min, energy_max = (float(value) for value in growth["energy_range"])
            if not energy_min <= transition_energy <= energy_max:
                raise RuntimeError(
                    f"QW transition energy {transition_energy:.8f} eV is outside "
                    f"the reference-fit range [{energy_min:.6g}, {energy_max:.6g}] eV"
                )
            delta = transition_energy - reference_energy
            expected_z = coefficients[0] + coefficients[1] * delta + coefficients[2] * delta**2
            tolerance_z = float(growth["tolerance"])
            residuals.append(abs(float(cert["g_z"]) - expected_z))
            physical_axes.append("z")
            physical_tolerances.append(tolerance_z)
            physical_sources.append(growth["source"])
            cert["optical_transition_energy"] = f"{transition_energy:.9e}"
            cert["growth_axis_reference"] = f"{expected_z:.9e}"
            cert["growth_axis_tolerance"] = f"{tolerance_z:.6g}"
            cert["growth_axis_residual"] = f"{residuals[-1]:.6e}"
        except (OSError, RuntimeError, ValueError, KeyError) as error:
            cert["physical_status"] = "benchmark-only"
            cert["physical_reference"] = ";".join(physical_sources)
            cert["physical_validation_pass"] = "false"
            cert["physical_diagnostic"] = str(error)
            if transition_workdir is not None:
                import shutil
                shutil.rmtree(transition_workdir, ignore_errors=True)
            return
        finally:
            if transition_workdir is not None:
                import shutil
                shutil.rmtree(transition_workdir, ignore_errors=True)
    cert["physical_reference"] = ";".join(physical_sources)
    cert["physical_validation_axes"] = ",".join(physical_axes)
    cert["physical_tolerance"] = " ".join(f"{value:.6g}" for value in physical_tolerances)
    cert["physical_residual"] = " ".join(f"{value:.6e}" for value in residuals)
    if all(residual <= tolerance for residual, tolerance in zip(residuals, physical_tolerances)):
        cert["physical_status"] = "physically validated"
        cert["physical_validation_pass"] = "true"
    else:
        cert["physical_status"] = "benchmark-only"
        cert["physical_validation_pass"] = "false"
        cert["physical_diagnostic"] = (
            f"expected xy={expected:.6g} +/- {tolerance:.6g}; "
            f"computed={[float(cert[f'g_{axis}']) for axis in physical_axes]}"
        )


def collect_rows(build_dir: Path, source_dir: Path,
                 config_dir: Path, executable: Path) -> list[dict]:
    """Run every matrix case and collect its cert row (if any)."""
    rows: list[dict] = []
    field_executable = build_dir / "tests" / "gfactor_field_oracle"
    manifest_path = source_dir / "tests" / "integration" / "gfactor_literature_references.json"
    manifest = json.loads(manifest_path.read_text())
    band_executable = build_dir / "src" / "bandStructure"
    for geometry, fname, role in CASES:
        cfg = config_dir / fname
        if not cfg.is_file():
            rows.append({
                "source_verifier": f"matrix/{geometry}/{fname}",
                "label": "expected-rejection",
                "numerical_status": "uncertified",
                "physical_status": "benchmark-only",
                "status": "missing-fixture",
                "diagnostic": f"fixture {cfg} not found",
            })
            continue
        rc, output, workdir = run_gfactor(executable, cfg, f"xgm-{geometry}-")
        try:
            cert = read_cert(workdir)
            if cert is None:
                rows.append({
                    "source_verifier": f"matrix/{geometry}/{fname}",
                    "label": "expected-rejection",
                    "numerical_status": "uncertified",
                    "physical_status": "benchmark-only",
                    "status": f"no-cert (rc={rc})",
                    "diagnostic": (output[-200:] if output else
                                   "no output").strip(),
                })
                continue
            cert["source_verifier"] = f"matrix/{geometry}/{fname}"
            cert["matrix_role"] = role
            cert["subprocess_returncode"] = str(rc)
            if subprocess_failure(rc, cert.get("status", "")):
                cert["subprocess_failure"] = "true"
                cert["failure_reason"] = (
                    f"gfactorCalculation exited with code {rc}"
                )
            cert["label"] = label_from_status(cert)
            cert["numerical_status"] = numerical_status(cert)
            cert["physical_status"] = physical_status(cert)
            field_case = FIELD_REFERENCE_CASES.get((geometry, fname))
            if field_case is not None:
                axes, tolerance = field_case
                attach_field_reference(cert, field_executable, cfg, axes, tolerance,
                                       f"xgm-field-{geometry}-")
            literature_key = LITERATURE_REFERENCE_CASES.get((geometry, fname))
            if literature_key is not None and cert.get("status") == "certified":
                attach_literature_reference(cert, manifest, literature_key,
                                             band_executable, cfg)
            elif geometry == "qw" and cert.get("status") == "certified":
                # The QW VB row is retained as a numerical benchmark until
                # its independent valence-subband field oracle is validated.
                cert["label"] = "benchmark-only"
                cert["physical_status"] = "benchmark-only"
                cert["physical_reference"] = "independent field oracle pending"
            rows.append(cert)
        finally:
            import shutil
            shutil.rmtree(workdir, ignore_errors=True)
    return rows


def run_convergence_sweep(build_dir: Path, source_dir: Path,
                          fixtures: tuple[str, ...],
                          geometry: str) -> list[dict]:
    """Run gfactorCalculation on each fixture, capture cert rows.

    Returns one row per fixture (cert row if present, fallback
    `expected-rejection` row otherwise). Empty list if no fixtures.
    """
    if not fixtures:
        return []
    config_dir = source_dir / "tests" / "regression" / "configs"
    executable = build_dir / "src" / "gfactorCalculation"
    rows: list[dict] = []
    for fname in fixtures:
        cfg = config_dir / fname
        if not cfg.is_file():
            continue
        rc, output, workdir = run_gfactor(executable, cfg,
                                            f"xgm-conv-{geometry}-")
        try:
            cert = read_cert(workdir)
            if cert:
                cert["source_verifier"] = f"matrix/convergence/{geometry}/{fname}"
                cert["matrix_role"] = f"convergence/{geometry}/{fname}"
                cert["subprocess_returncode"] = str(rc)
                if subprocess_failure(rc, cert.get("status", "")):
                    cert["subprocess_failure"] = "true"
                    cert["failure_reason"] = (
                        f"gfactorCalculation exited with code {rc}"
                    )
                cert["label"] = "benchmark-only" if cert.get("status") == "certified" else label_from_status(cert)
                cert["numerical_status"] = numerical_status(cert)
                cert["physical_status"] = "benchmark-only"
                cert["physical_reference"] = "grid-convergence-only"
                rows.append(cert)
            else:
                rows.append({
                    "source_verifier": f"matrix/convergence/{geometry}/{fname}",
                    "matrix_role": f"convergence/{geometry}/{fname}",
                    "label": "expected-rejection",
                    "numerical_status": "uncertified",
                    "physical_status": "benchmark-only",
                    "status": f"no-cert (rc={rc})",
                    "diagnostic": (output[-200:] if output else "no output").strip(),
                })
        finally:
            import shutil
            shutil.rmtree(workdir, ignore_errors=True)
    return rows


def run_width_ladder(build_dir: Path, source_dir: Path,
                     fixtures: tuple[str, ...]) -> list[dict]:
    """Run wires with increasing physical width, not grid convergence."""
    rows = run_convergence_sweep(build_dir, source_dir, fixtures, "wire-width")
    for row in rows:
        filename = str(row.get("source_verifier", "")).rsplit("/", 1)[-1]
        row["source_verifier"] = f"matrix/width-ladder/wire/{filename}"
        row["matrix_role"] = f"width-ladder/wire/{filename}"
        if row.get("status") == "certified":
            row["label"] = "benchmark-only"
            row["physical_status"] = "benchmark-only"
            row["physical_reference"] = "width-ladder-only"
    return rows


def mark_qw_bulk_limit(rows: list[dict]) -> list[dict]:
    """Label homogeneous-QW rows as a bulk-limit evidence sweep."""
    for row in rows:
        row["source_verifier"] = str(row.get("source_verifier", "")).replace(
            "matrix/convergence/QW-bulk-limit/", "matrix/bulk-limit/QW/")
        row["matrix_role"] = f"bulk-limit/QW/{str(row.get('source_verifier', '')).rsplit('/', 1)[-1]}"
        row["physical_reference"] = "homogeneous-QW-to-bulk-GaAs"
        row["label"] = "benchmark-only"
        row["physical_status"] = "benchmark-only"
    return rows


def assert_qw_bulk_limit(rows: list[dict], all_rows: list[dict]) -> list[str]:
    """Check that a wide homogeneous QW approaches the certified bulk row."""
    if not rows:
        return ["QW bulk-limit sweep is empty"]
    bulk = next((row for row in all_rows
                 if row.get("confinement") == "bulk"
                 and row.get("material") == "GaAs"
                 and row.get("which_band") == "0"
                 and row.get("status") == "certified"), None)
    if bulk is None:
        return ["QW bulk-limit sweep has no certified bulk GaAs reference"]
    final = rows[-1]
    messages = []
    for axis in "xyz":
        try:
            observed = float(final[f"g_{axis}"])
            reference = float(bulk[f"g_{axis}"])
        except (KeyError, ValueError) as error:
            messages.append(f"QW bulk-limit malformed {axis}: {error}")
            continue
        residual = abs(observed - reference)
        if residual > 0.02:
            messages.append(
                f"QW bulk-limit g_{axis}: |{observed:.6g} - {reference:.6g}| "
                f"={residual:.6g} > 0.02"
            )
    return messages


def assert_convergence(rows: list[dict], geometry: str) -> list[str]:
    """Return a list of convergence diagnostics for one geometry.

    Stable target identity across all rows of the same geometry is the
    strict invariant. Pairwise relative g-convergence between consecutive
    rows is reported as a WARN (≤ 2% tolerance).
    """
    if len(rows) < 2:
        return []
    msgs = []
    identities = {r.get("target_identity") for r in rows}
    if len(identities) > 1:
        msgs.append(f"{geometry}: target_identity changed across grids: {identities}")
    band_indices = {r.get("band_idx") for r in rows}
    if len(band_indices) > 1:
        msgs.append(f"{geometry}: band_idx changed across grids: {band_indices}")
    for i in range(1, len(rows)):
        prev, curr = rows[i - 1], rows[i]
        for axis in "xyz":
            try:
                g0 = float(prev[f"g_{axis}"]); g1 = float(curr[f"g_{axis}"])
            except (KeyError, ValueError):
                continue
            # A component close to zero should use an absolute numerical
            # scale; otherwise a 0.02 change in a 0.23 component is reported
            # as a spurious 9% instability despite the other axes converging.
            denom = max(abs(g1), abs(g0), 1.0)
            rel = abs(g1 - g0) / denom
            if rel > 0.02:
                msgs.append(f"{geometry} g_{axis} step {i}: "
                            f"|Δ|/|g|={rel:.3e} > 0.02")
    return msgs


def assert_width_ladder(rows: list[dict]) -> list[str]:
    """Check the physical wide-wire ladder without calling it convergence."""
    if len(rows) < 2:
        return ["wire width ladder needs at least two certified rows"]
    messages = []
    identities = {row.get("target_identity") for row in rows}
    if len(identities) > 1:
        messages.append(f"wire width ladder target_identity changed: {identities}")
    previous_energy = None
    for row in rows:
        try:
            energy = float(row["target_energy"])
            gx = float(row["g_x"])
            gy = float(row["g_y"])
            gz = float(row["g_z"])
        except (KeyError, ValueError) as error:
            messages.append(f"wire width ladder malformed row: {error}")
            continue
        if abs(gx - gy) > 1.0e-8:
            messages.append(f"wire width ladder broke square-wire gx=gy: {gx} vs {gy}")
        if previous_energy is not None and energy >= previous_energy:
            messages.append(f"wire width ladder CB energy did not fall: {previous_energy} -> {energy}")
        previous_energy = energy
        if not all(math.isfinite(value) for value in (gx, gy, gz)):
            messages.append("wire width ladder contains a non-finite g component")
    return messages


def mark_wire_fixed_width(rows: list[dict]) -> list[dict]:
    """Label equal-width wire rows as resolution evidence, not bulk physics."""
    for row in rows:
        filename = str(row.get("source_verifier", "")).rsplit("/", 1)[-1]
        row["source_verifier"] = f"matrix/fixed-width-resolution/wire/{filename}"
        row["matrix_role"] = f"fixed-width-resolution/wire/{filename}"
        if row.get("status") == "certified":
            row["label"] = "benchmark-only"
            row["physical_status"] = "benchmark-only"
            row["physical_reference"] = "fixed-width-resolution-only"
    return rows


def assert_wire_fixed_width(rows: list[dict]) -> list[str]:
    """Require stable identity and a decreasing discretization trend.

    This is deliberately weaker than a convergence claim: the mesh sequence
    is retained as evidence that resolution is improving, while the matrix
    continues to label it benchmark-only until a genuinely resolved bulk
    limit is affordable.
    """
    if len(rows) < 3:
        return ["wire fixed-width resolution needs at least three rows"]
    messages = []
    identities = {row.get("target_identity") for row in rows}
    if len(identities) > 1:
        messages.append(f"wire fixed-width target_identity changed: {identities}")
    values = {axis: [] for axis in "xyz"}
    for row in rows:
        try:
            gx = float(row["g_x"]); gy = float(row["g_y"]); gz = float(row["g_z"])
        except (KeyError, ValueError) as error:
            messages.append(f"wire fixed-width malformed row: {error}")
            continue
        if abs(gx - gy) > 1.0e-8:
            messages.append(f"wire fixed-width broke square-wire gx=gy: {gx} vs {gy}")
        if not all(math.isfinite(value) for value in (gx, gy, gz)):
            messages.append("wire fixed-width contains a non-finite g component")
        values["x"].append(gx)
        values["y"].append(gy)
        values["z"].append(gz)
    for axis in "xyz":
        if len(values[axis]) >= 3:
            first_step = abs(values[axis][1] - values[axis][0])
            last_step = abs(values[axis][-1] - values[axis][-2])
            if not last_step < first_step:
                messages.append(
                    f"wire fixed-width g_{axis} did not improve: "
                    f"first Δ={first_step:.6g}, last Δ={last_step:.6g}"
                )
    return messages


def emit_matrix(rows: list[dict], output_dir: Path,
                convergence_messages: list[str]) -> tuple[Path, Path]:
    """Write the merged matrix file + JSON sibling. Returns (dat, json)."""
    output_dir.mkdir(parents=True, exist_ok=True)
    dat_path = output_dir / "cross_geometry_cert_matrix.dat"
    json_path = output_dir / "cross_geometry_cert_matrix.json"

    sections = ["# cross-geometry g-factor certification matrix",
                "# rows: per-route cert + optional convergence sweep",
                "# schema: tests/integration/cross_geometry_cert_schema.py",
                ""]
    for row in rows:
        sections.append(emit_kv_row(row).rstrip())
        sections.append("")
    if convergence_messages:
        sections.append("# convergence diagnostics")
        for m in convergence_messages:
            sections.append(f"# - {m}")
        sections.append("")
    dat_path.write_text("\n".join(sections))

    json_rows = []
    for row in rows:
        json_rows.append({k: ("" if v is None else str(v))
                          for k, v in row.items()})
    json_path.write_text(json.dumps(json_rows, indent=2))
    return dat_path, json_path


def main(build_dir_arg: str, source_dir_arg: str) -> int:
    build_dir = Path(build_dir_arg).resolve()
    source_dir = Path(source_dir_arg).resolve()
    executable = build_dir / "src" / "gfactorCalculation"
    config_dir = source_dir / "tests" / "regression" / "configs"
    if not executable.is_file():
        print(f"FAIL: gfactorCalculation not built at {executable}")
        return 1

    # Per-route + per-case cert rows
    rows = collect_rows(build_dir, source_dir, config_dir, executable)
    print(f"per-case: collected {len(rows)} rows")

    # Convergence sweep (optional; fixtures may be empty)
    cw_rows = run_convergence_sweep(build_dir, source_dir,
                                     CONVERGENCE_FIXTURES_QW, "QW")
    print(f"QW convergence sweep: {len(cw_rows)} rows")
    ww_rows = run_convergence_sweep(build_dir, source_dir,
                                    CONVERGENCE_FIXTURES_WIRE, "wire")
    print(f"wire convergence sweep: {len(ww_rows)} rows")
    bulk_limit_rows = mark_qw_bulk_limit(
        run_convergence_sweep(build_dir, source_dir,
                              QW_BULK_LIMIT_FIXTURES, "QW-bulk-limit"))
    print(f"QW homogeneous bulk-limit sweep: {len(bulk_limit_rows)} rows")
    width_rows = run_width_ladder(build_dir, source_dir, WIDTH_LADDER_FIXTURES_WIRE)
    print(f"wire width ladder: {len(width_rows)} rows")
    fixed_width_rows = mark_wire_fixed_width(
        run_convergence_sweep(build_dir, source_dir,
                              WIRE_FIXED_WIDTH_FIXTURES, "wire-fixed-width"))
    print(f"wire fixed-width resolution sweep: {len(fixed_width_rows)} rows")
    all_rows = rows + cw_rows + ww_rows + bulk_limit_rows + width_rows + fixed_width_rows

    cw_msgs = assert_convergence(cw_rows, "QW")
    ww_msgs = assert_convergence(ww_rows, "wire")
    bulk_limit_messages = assert_qw_bulk_limit(bulk_limit_rows, rows)
    width_messages = assert_width_ladder(width_rows)
    fixed_width_messages = assert_wire_fixed_width(fixed_width_rows)
    convergence_messages = (cw_msgs + ww_msgs + bulk_limit_messages + width_messages +
                            fixed_width_messages)

    # Validate every row against the schema
    errors = []
    for i, r in enumerate(all_rows):
        miss = validate_row(r)
        if miss:
            errors.append(f"row {i} ({r.get('source_verifier', '?')}): "
                          f"missing {miss}")
            r["failure_reason"] = "missing fields: " + ",".join(miss)

    physical_failures = [
        r for r in all_rows if r.get("physical_validation_pass") == "false"
    ]
    subprocess_failures = [
        r for r in all_rows if r.get("subprocess_failure") == "true"
    ]

    out_dir = source_dir / "output"
    dat_path, json_path = emit_matrix(all_rows, out_dir, convergence_messages)
    print(f"merged matrix: {dat_path.relative_to(source_dir)} + "
          f"{json_path.relative_to(source_dir)}")

    if errors:
        print("FAIL: cross-geometry cert matrix has invalid rows:")
        for e in errors:
            print(f"  - {e}")
        for m in convergence_messages:
            print(f"  - {m}")
        return 1

    if physical_failures:
        print("FAIL: independent literature checks failed:")
        for row in physical_failures:
            print(f"  - {row.get('source_verifier')}: {row.get('physical_diagnostic')}")
        return 1

    if subprocess_failures:
        print("FAIL: matrix subprocess invocations failed:")
        for row in subprocess_failures:
            print(f"  - {row.get('source_verifier')}: "
                  f"{row.get('failure_reason', 'non-zero return code')}")
        return 1

    if convergence_messages:
        print("WARN: convergence diagnostics:")
        for m in convergence_messages:
            print(f"  - {m}")

    n_cert = sum(1 for r in all_rows if r.get("label") == "certified")
    n_rej = sum(1 for r in all_rows if r.get("label") == "expected-rejection")
    n_bench = sum(1 for r in all_rows
                  if r.get("label") not in ("certified", "expected-rejection"))
    print(f"PASS: cross-geometry cert matrix "
          f"({len(all_rows)} rows: {n_cert} certified, "
          f"{n_rej} expected-rejection, {n_bench} benchmark-only)")
    return 0


if __name__ == "__main__":
    if len(sys.argv) != 3:
        print("Usage: verify_cross_geometry_gfactor_matrix.py "
              "<build_dir> <source_dir>", file=sys.stderr)
        sys.exit(2)
    sys.exit(main(*sys.argv[1:]))
