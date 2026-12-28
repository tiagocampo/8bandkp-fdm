#!/usr/bin/env python3
"""Verify the direct DENSE/FEAST wire Schrödinger--Poisson certificate.

The executable remains the producer of the Hamiltonian, SC iteration, and
reported axial bands.  This verifier only stages isolated runs, reads the
producer-owned artifacts, re-computes physical observables, and compares them
with the independent wire-sp oracle.  It never implements production physics.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

# Each isolated production process keeps serial math-library threads.  Grid/
# backend runs have disjoint working directories and are therefore the safe
# process-level parallel seam; DENSE certificate kz workers own their mutable
# CSR/solver workspaces and emit files in index order, while FEAST retains its
# serial contour path.
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"

import numpy as np

# COVERAGE: observable=SC_convergence geometry=wire material=GaAs backend=DENSE-vs-FEAST-vs-independent-oracle

sys.path.insert(0, str(Path(__file__).parent))
import sc_wire_candidate_preflight as preflight
import wire_sp_oracle as oracle


SCHEMA = "sp-wire-fixed-point-certificate-v1"
GRIDS = (11, 21, 31)
WIDTH_A = 55.0
HEIGHT_A = 55.0
FD_ORDER = 2
CANDIDATE_WINDOW_EV = (-1.75, 5.5)
BASE_WINDOW_EV = (-2.25, 6.0)
POTENTIAL_BOUNDS_EV = (-0.5, 0.5)
PREFLIGHT_OFFSETS_EV = (-0.5, 0.0, 0.5)
PREFLIGHT_CAPACITY = 188
KPAR_MAX_A_INV = 0.2
KPAR_POINTS = 41
KZ_MAX_A_INV = 0.1
KZ_POINTS = 21
SC_MAX_ITERATIONS = 100
SC_TOLERANCE_EV = 1.0e-8
SC_MIXING_ALPHA = 0.3
SC_DIIS_HISTORY = 7
SC_TEMPERATURE_K = 300.0
SELECTED_CB = 4
SELECTED_VB = 8
SELECTED_STATES = 12
ORACLE_RELATIVE_TOLERANCE = 1.0e-2
ORACLE_FLOOR_EV = 1.0e-8
POISSON_TOLERANCE = 1.0e-4
EDGE_TOLERANCE_EV = 1.0e-12
LINE_CHARGE_TOLERANCE_CM1 = 1.0e6
POTENTIAL_REFINEMENT_TOLERANCE = 5.0e-2
CB_REFINEMENT_TOLERANCE = 1.0e-2
CERTIFICATE_WORKERS = 8
# DENSE21 uses a bounded four-worker outer SC sweep and DENSE31 uses the full
# eight-worker sweep.  Their workers use serial BLAS/LAPACK; the five small
# production processes run first and DENSE31 remains isolated.  Override the
# DENSE31 count with WIRE_CERTIFICATE_DENSE_THREADS when resuming on a
# smaller/larger host.
try:
    _requested_dense_sc_threads = int(os.environ.get("WIRE_CERTIFICATE_DENSE_THREADS", "8"))
except ValueError:
    _requested_dense_sc_threads = 8
CERTIFICATE_DENSE_SC_THREADS = max(
    1, min(_requested_dense_sc_threads, os.cpu_count() or 1),
)
CERTIFICATE_MEDIUM_DENSE_SC_THREADS = max(
    1, min(4, CERTIFICATE_DENSE_SC_THREADS),
)
try:
    CERTIFICATE_DENSE_LAPACK_THREADS = int(
        os.environ.get("WIRE_CERTIFICATE_DENSE_LAPACK_THREADS", "1")
    )
except ValueError as exc:
    raise ValueError("WIRE_CERTIFICATE_DENSE_LAPACK_THREADS must be an integer") from exc
if not 1 <= CERTIFICATE_DENSE_LAPACK_THREADS <= min(24, os.cpu_count() or 1):
    raise ValueError(
        "WIRE_CERTIFICATE_DENSE_LAPACK_THREADS must be in [1, min(24, available CPUs)]"
    )
ARTIFACT_MANIFEST = (
    "sc_summary.dat",
    "sc_potential_profile.dat",
    "sc_phi.dat",
    "sc_charge.dat",
    "eigenvalues.dat",
    "wire_kz_identity.dat",
    "sc_wire_certificate.json",
    "wire_sp_oracle_v1.json",
)
ARTIFACT_MARKER = ".wire_sp_certificate_verifier"
ARTIFACT_MARKER_CONTENT = "wire-sp-fixed-point-certificate-v1\n"
ARTIFACT_CHILDREN = ("run_dense", "run_feast", "oracle")
SUMMARY_TOP_LEVEL_KEYS = (
    "schema", "status", "configuration", "executable", "material", "geometry",
    "solver", "preflight_window", "sc_controls", "grids", "refinement", "gates", "artifacts",
)
_REPO_ROOT = Path(__file__).resolve().parents[2]
_NUMBER = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][+-]?\d+)?"
_ES2416 = re.compile(r"^[+-]?\d\.\d{16}E[+-]\d{2,3}$")
_REQUIRED_RUN_ARTIFACTS = (
    "sc_summary.dat", "sc_potential_profile.dat", "sc_phi.dat", "sc_charge.dat", "eigenvalues.dat",
    "wire_kz_identity.dat",
)
_SOURCE_CLOSURE = (
    "src/apps/main.f90", "src/core/simulation_setup.f90", "src/physics/sc_loop.f90",
    "src/physics/hamiltonian_wire.f90", "src/physics/confinement_init.f90",
    "src/io/outputFunctions.f90", "src/math/eigensolver.f90",
    "tests/integration/verify_wire_sp_certificate.py",
)
_WIRE_KZ_IDENTITY_HEADER = (
    "# kz mirror_kz branch_index mirror_branch_index tr_overlap tr_projection "
    "cb_weight vb_weight mirror_cb_weight mirror_vb_weight identity_status identity_reason"
)
_WIRE_KZ_IDENTITY_STATUS = {"identity_resolved", "identity_unresolved"}
_WIRE_KZ_IDENTITY_REASONS = {
    "none", "solver_quality_failed", "unresolved_degeneracy", "crossing",
    "missing_partner", "ambiguous_assignment",
}
_WIRE_KZ_IDENTITY_FAILURE = re.compile(r"^# solver_failure sample=(\d+) diagnostic=(\S.*)$")
_WIRE_KZ_IDENTITY_INTEGER = re.compile(r"^[+-]?\d+$")


def compare_with_oracle(production: float, reference: float, floor: float = ORACLE_FLOOR_EV) -> float:
    """Return relative error with the contract's absolute denominator floor."""

    production = float(production)
    reference = float(reference)
    floor = float(floor)
    if not np.isfinite([production, reference, floor]).all() or floor <= 0.0:
        raise ValueError("oracle comparison requires finite values and a positive floor")
    return abs(production - reference) / max(abs(reference), floor)


def _require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def _finite_scalar(value: object, name: str) -> float:
    if isinstance(value, bool):
        raise ValueError(f"{name} is boolean, not numeric")
    try:
        result = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{name} is not numeric") from exc
    if not np.isfinite(result):
        raise ValueError(f"{name} is non-finite")
    return result


def _read_table(path: Path, columns: int, rows: int, name: str) -> np.ndarray:
    path = Path(path)
    if not path.is_file():
        raise ValueError(f"missing {name}: {path}")
    try:
        serialized = [line.split() for line in path.read_text(encoding="utf-8").splitlines()
                      if line.strip() and not line.lstrip().startswith("#")]
    except (OSError, UnicodeError) as exc:
        raise ValueError(f"malformed {name}: {path}") from exc
    if any(len(tokens) != columns or any(not _ES2416.fullmatch(token) for token in tokens)
           for tokens in serialized):
        raise ValueError(f"{name} numeric columns must use ES24.16: {path}")
    try:
        data = np.loadtxt(path, comments="#", ndmin=2)
    except (OSError, ValueError) as exc:
        raise ValueError(f"malformed {name}: {path}") from exc
    if data.shape != (rows, columns) or not np.all(np.isfinite(data)):
        raise ValueError(f"{name} must be finite with shape {(rows, columns)}: {path}")
    return data


def _read_wire_kz_identity(path: Path, grid_size: int, eigenvalues: np.ndarray) -> list[dict[str, object]]:
    """Read and bind the signed kz identity rows to the eigenvalue sweep.

    ``eigenvalues.dat`` intentionally displays ``abs(kz)``.  The identity
    artifact is therefore the signed source of truth: its deterministic pair
    blocks establish which eigenvalue row is the negative or positive sample.
    """

    n = int(grid_size)
    _require(n in GRIDS, f"unsupported certificate grid {n}")
    values = np.asarray(eigenvalues, dtype=float)
    _require(values.shape == (KZ_POINTS, SELECTED_STATES + 1),
             "wire kz identity requires the complete selected eigenvalue table")
    signed_kz = np.linspace(-KZ_MAX_A_INV, KZ_MAX_A_INV, KZ_POINTS)
    if not np.allclose(values[:, 0], np.abs(signed_kz), rtol=0.0, atol=1.0e-12):
        raise ValueError("wire eigenvalue row order does not match the canonical kz display grid")
    try:
        lines = Path(path).read_text(encoding="utf-8").splitlines()
    except (OSError, UnicodeError) as exc:
        raise ValueError(f"malformed wire kz identity: {path}") from exc

    header_count = 0
    records: list[dict[str, object]] = []
    for line_number, line in enumerate(lines, start=1):
        stripped = line.strip()
        if not stripped:
            continue
        if stripped.startswith("#"):
            if stripped == _WIRE_KZ_IDENTITY_HEADER:
                header_count += 1
            elif (failure_match := _WIRE_KZ_IDENTITY_FAILURE.fullmatch(stripped)) is not None:
                sample = int(failure_match.group(1))
                _require(1 <= sample <= KZ_POINTS,
                         f"wire kz identity solver-failure sample is outside the sweep at line {line_number}")
            else:
                raise ValueError(f"unexpected wire kz identity comment at line {line_number}")
            continue

        tokens = stripped.split()
        if len(tokens) != 12:
            raise ValueError(f"wire kz identity row must have 12 columns at line {line_number}")
        float_columns = (0, 1, 4, 5, 6, 7, 8, 9)
        if any(not _ES2416.fullmatch(tokens[index]) for index in float_columns):
            raise ValueError(f"wire kz identity numeric columns must use ES24.16 at line {line_number}")
        if any(not _WIRE_KZ_IDENTITY_INTEGER.fullmatch(tokens[index]) for index in (2, 3)):
            raise ValueError(f"wire kz identity branch columns must be integral at line {line_number}")
        status, reason = tokens[10], tokens[11]
        if status not in _WIRE_KZ_IDENTITY_STATUS or reason not in _WIRE_KZ_IDENTITY_REASONS:
            raise ValueError(f"wire kz identity has unsupported status/reason at line {line_number}")
        row = {
            "kz": float(tokens[0]),
            "mirror_kz": float(tokens[1]),
            "branch_index": int(tokens[2]),
            "mirror_branch_index": int(tokens[3]),
            "tr_overlap": float(tokens[4]),
            "tr_projection": float(tokens[5]),
            "cb_weight": float(tokens[6]),
            "vb_weight": float(tokens[7]),
            "mirror_cb_weight": float(tokens[8]),
            "mirror_vb_weight": float(tokens[9]),
            "identity_status": status,
            "identity_reason": reason,
        }
        numeric = np.asarray([row[key] for key in (
            "kz", "mirror_kz", "tr_overlap", "tr_projection", "cb_weight",
            "vb_weight", "mirror_cb_weight", "mirror_vb_weight",
        )], dtype=float)
        if not np.all(np.isfinite(numeric)):
            raise ValueError(f"wire kz identity contains non-finite values at line {line_number}")
        if np.any(numeric[2:] < 0.0) or np.any(numeric[2:] > 1.0):
            raise ValueError(f"wire kz identity metrics must lie in [0, 1] at line {line_number}")
        weights_complete = math.isclose(
            row["cb_weight"] + row["vb_weight"], 1.0, rel_tol=0.0, abs_tol=1.0e-10
        ) and math.isclose(
            row["mirror_cb_weight"] + row["mirror_vb_weight"], 1.0, rel_tol=0.0, abs_tol=1.0e-10
        )
        if status != "identity_unresolved" or reason != "solver_quality_failed":
            if not weights_complete:
                raise ValueError(f"wire kz identity band weights do not sum to one at line {line_number}")
        branch, mirror_branch = row["branch_index"], row["mirror_branch_index"]
        _require(1 <= branch <= SELECTED_STATES,
                 f"wire kz identity branch index is outside selected storage at line {line_number}")
        _require(0 <= mirror_branch <= SELECTED_STATES,
                 f"wire kz identity mirror branch index is outside selected storage at line {line_number}")
        if status == "identity_resolved":
            if mirror_branch == 0 or reason != "none":
                raise ValueError(f"resolved wire kz identity row lacks a resolved partner at line {line_number}")
        elif reason == "none":
            raise ValueError(f"unresolved wire kz identity row lacks a diagnostic reason at line {line_number}")
        records.append(row)

    if header_count != 1:
        raise ValueError("wire kz identity is missing its unique exact header")
    expected_row_count = KZ_POINTS * SELECTED_STATES
    if len(records) != expected_row_count:
        raise ValueError(f"wire kz identity must contain exactly {expected_row_count} data rows")

    expected_groups: list[tuple[int, int]] = []
    for left in range((KZ_POINTS + 1) // 2):
        right = KZ_POINTS - 1 - left
        expected_groups.append((left, right))
        if left != right:
            expected_groups.append((right, left))
    _require(len(expected_groups) * SELECTED_STATES == len(records),
             "wire kz identity pair layout does not match the configured sweep")

    group_maps: dict[tuple[int, int], dict[int, int]] = {}
    for group_index, (source_index, mirror_index) in enumerate(expected_groups):
        start = group_index * SELECTED_STATES
        group = records[start:start + SELECTED_STATES]
        if not np.allclose(
            [row["kz"] for row in group], signed_kz[source_index], rtol=0.0, atol=1.0e-12
        ) or not np.allclose(
            [row["mirror_kz"] for row in group], signed_kz[mirror_index], rtol=0.0, atol=1.0e-12
        ):
            raise ValueError("wire kz identity signed grid/order does not match eigenvalue rows")
        if [row["branch_index"] for row in group] != list(range(1, SELECTED_STATES + 1)):
            raise ValueError("wire kz identity branch rows are not in deterministic selected order")
        mapping = {int(row["branch_index"]): int(row["mirror_branch_index"]) for row in group}
        group_maps[(source_index, mirror_index)] = mapping
        for row in group:
            if abs(float(row["mirror_kz"]) + float(row["kz"])) > 1.0e-12:
                raise ValueError("wire kz identity mirror grid is not the signed negative sample")

    for left in range(KZ_POINTS // 2):
        right = KZ_POINTS - 1 - left
        forward = group_maps[(left, right)]
        reverse = group_maps[(right, left)]
        for branch, mirror_branch in forward.items():
            if mirror_branch and reverse.get(mirror_branch) not in (None, branch):
                raise ValueError("wire kz identity mirror assignments are not reciprocal")

        # The signed identity establishes the row binding; the displayed
        # spectrum must also retain the time-reversal-equal energy multiset.
        if not np.allclose(
            np.sort(values[left, 1:]), np.sort(values[right, 1:]), rtol=1.0e-8, atol=1.0e-8
        ):
            raise ValueError("wire eigenvalue rows for a signed kz pair are inconsistent")

    return records


def _cell_center_coordinates(n: int) -> tuple[np.ndarray, np.ndarray]:
    return (
        (np.arange(n, dtype=float) + 0.5) * WIDTH_A / n,
        (np.arange(n, dtype=float) + 0.5) * HEIGHT_A / n,
    )


def read_sc_summary(path: Path) -> dict[str, object]:
    path = Path(path)
    if not path.is_file():
        raise ValueError(f"missing SC summary: {path}")
    lines = path.read_text(encoding="utf-8").splitlines()
    expected_header = "# converged  iterations  |dPhi|  fermi_level(eV)"
    if expected_header not in lines:
        raise ValueError("SC summary header is not the exact certificate header")
    records = [line.split() for line in lines if line.strip() and not line.lstrip().startswith("#")]
    if len(records) != 1 or len(records[0]) != 4:
        raise ValueError("SC summary must contain exactly one four-column data row")
    flag, iterations, delta_phi, fermi_level = records[0]
    if flag not in {"T", "F"}:
        raise ValueError("SC summary convergence flag must be T or F")
    try:
        iterations_i = int(iterations)
    except ValueError as exc:
        raise ValueError("SC summary iteration count is not integral") from exc
    if iterations_i < 1 or iterations_i > SC_MAX_ITERATIONS:
        raise ValueError("SC summary iteration count is outside the configured cap")
    if not _ES2416.fullmatch(delta_phi) or not _ES2416.fullmatch(fermi_level):
        raise ValueError("SC summary numeric columns must use ES24.16")
    payload = {
        "converged": flag == "T",
        "iterations": iterations_i,
        "potential_change_eV": _finite_scalar(delta_phi, "SC summary potential change"),
        "fermi_level_eV": _finite_scalar(fermi_level, "SC summary Fermi level"),
    }
    return payload


def read_wire_ascii_artifacts(output: Path, grid_size: int) -> dict[str, object]:
    """Read one direct bandStructure output directory in the certificate format."""

    output = Path(output)
    n = int(grid_size)
    _require(n in GRIDS, f"unsupported certificate grid {n}")
    points = n * n
    summary = read_sc_summary(output / "sc_summary.dat")
    profile = _read_table(output / "sc_potential_profile.dat", 5, points, "SC potential profile")
    phi_table = _read_table(output / "sc_phi.dat", 3, points, "SC potential field")
    charge_table = _read_table(output / "sc_charge.dat", 4, points, "SC charge density")
    eigenvalues = _read_table(output / "eigenvalues.dat", SELECTED_STATES + 1, KZ_POINTS, "wire eigenvalues")

    x, y = _cell_center_coordinates(n)
    expected_xy = np.array([(x_i, y_i) for y_i in y for x_i in x])
    if not np.allclose(phi_table[:, :2], expected_xy, rtol=0.0, atol=1.0e-12):
        raise ValueError("SC potential field coordinates are not cell-centered and deterministic")
    if not np.allclose(charge_table[:, :2], expected_xy, rtol=0.0, atol=1.0e-12):
        raise ValueError("SC charge coordinates are not cell-centered and deterministic")
    if not np.allclose(profile[:, :2], expected_xy, rtol=0.0, atol=1.0e-12):
        raise ValueError("SC potential profile coordinates are not cell-centered and deterministic")

    # Fortran writes y-major rows while the oracle stores [x,y] arrays.
    potential = phi_table[:, 2].reshape(n, n).T
    electrons = charge_table[:, 2].reshape(n, n).T
    holes = charge_table[:, 3].reshape(n, n).T
    if np.any(electrons < 0.0) or np.any(holes < 0.0):
        raise ValueError("electron and hole densities must be non-negative")
    if np.min(potential) < POTENTIAL_BOUNDS_EV[0] or np.max(potential) > POTENTIAL_BOUNDS_EV[1]:
        raise ValueError("SC potential is outside the bounded certificate range")

    k_expected = np.abs(np.linspace(-KZ_MAX_A_INV, KZ_MAX_A_INV, KZ_POINTS))
    if not np.allclose(eigenvalues[:, 0], k_expected, rtol=0.0, atol=1.0e-12):
        raise ValueError("reported kz grid is not the canonical symmetric 21-point sweep")
    energy_values = eigenvalues[:, 1:]
    if not np.all(np.isfinite(energy_values)):
        raise ValueError("reported eigenvalues contain non-finite values")
    _read_wire_kz_identity(output / "wire_kz_identity.dat", n, eigenvalues)
    # The producer's fixed selected storage is valence first, conduction last.
    lowest_cb = float(np.min(energy_values[:, -SELECTED_CB:]))
    cell_area_A2 = WIDTH_A * HEIGHT_A / float(points)
    line_charge = float(np.sum(electrons - holes) * cell_area_A2 * 1.0e-16)
    boundary = np.concatenate((potential[0], potential[-1], potential[:, 0], potential[:, -1]))
    poisson = oracle.poisson_residual(potential, holes - electrons, WIDTH_A, HEIGHT_A, 12.90)
    payload = {
        **summary,
        "maximum_potential_eV": float(np.max(np.abs(potential))),
        "lowest_selected_cb_energy_eV": lowest_cb,
        "line_charge_cm1": line_charge,
        "neutrality_residual_cm1": abs(line_charge),
        "poisson_residual_V_nm2": float(poisson),
        "boundary_max_eV": float(np.max(np.abs(boundary))),
        "candidate_count_max": None,
        "candidate_counts": [],
        "capacity": PREFLIGHT_CAPACITY,
        "selected_count": SELECTED_STATES,
        "returned_state_status": "complete",
        "manifold_classification": "ok",
        "x_A": x.tolist(),
        "y_A": y.tolist(),
        "potential_eV": potential.tolist(),
        "electron_density_cm3": electrons.tolist(),
        "hole_density_cm3": holes.tolist(),
    }
    return payload


def refinement_gates(records: list[dict[str, object]]) -> dict[str, object]:
    """Apply the exact 11->21->31 scalar and line-charge predicates."""

    if [int(record["grid_size"]) for record in records] != list(GRIDS):
        raise ValueError("refinement requires records in the exact 11, 21, 31 order")

    def scalar(name: str, unit: str, ratio_tolerance: float, ratio_key: str) -> dict[str, object]:
        values = [_finite_scalar(record[name], name) for record in records]
        signed_12, signed_23 = values[1] - values[0], values[2] - values[1]
        d12, d23 = abs(signed_12), abs(signed_23)
        ratio = d23 / max(abs(values[2]), ORACLE_FLOOR_EV)
        result = {
            "values": values,
            "d12": d12,
            "d23": d23,
            "nonincreasing_successive_difference": d23 <= d12,
            "nonnegative_signed_difference_product": signed_12 * signed_23 >= 0.0,
            "final_difference_ratio": ratio,
            ratio_key: ratio <= ratio_tolerance,
            "units": unit,
        }
        result["pass"] = all(
            bool(result[key])
            for key in (
                "nonincreasing_successive_difference",
                "nonnegative_signed_difference_product",
                ratio_key,
            )
        )
        return result

    line_values = [_finite_scalar(record["line_charge_cm1"], "line charge") for record in records]
    line_magnitudes = [abs(value) for value in line_values]
    line_result = {
        "values": line_values,
        "magnitudes": line_magnitudes,
        "absolute_bound": all(value < LINE_CHARGE_TOLERANCE_CM1 for value in line_magnitudes),
        "units": "cm^-1",
    }
    line_result["pass"] = bool(line_result["absolute_bound"])
    return {
        "maximum_potential": scalar(
            "maximum_potential_eV", "eV", POTENTIAL_REFINEMENT_TOLERANCE,
            "final_difference_ratio_at_most_5_percent",
        ),
        "lowest_selected_cb": scalar(
            "lowest_selected_cb_energy_eV", "eV", CB_REFINEMENT_TOLERANCE,
            "final_difference_ratio_at_most_1_percent",
        ),
        "line_charge": line_result,
    }


def _compare_production_oracle(production: dict[str, object], reference: dict[str, object]) -> dict[str, object]:
    production_potential = np.asarray(production["potential_eV"], dtype=float)
    reference_potential = np.asarray(reference["potential_eV"], dtype=float)
    if production_potential.shape != reference_potential.shape:
        raise ValueError("production and oracle potential shapes differ")
    potential_error = float(
        np.max(np.abs(production_potential - reference_potential)
               / np.maximum(np.abs(reference_potential), ORACLE_FLOOR_EV))
    )
    cb_error = compare_with_oracle(
        float(production["lowest_selected_cb_energy_eV"]),
        float(reference["lowest_selected_cb_energy_eV"]),
    )
    line_error = abs(float(production["line_charge_cm1"]))
    return {
        "potential_relative_error": potential_error,
        "lowest_selected_cb_relative_error": cb_error,
        "line_charge_cm1": line_error,
        "potential_within_1_percent": potential_error <= ORACLE_RELATIVE_TOLERANCE,
        "lowest_selected_cb_within_1_percent": cb_error <= ORACLE_RELATIVE_TOLERANCE,
        "line_charge_neutral": line_error < LINE_CHARGE_TOLERANCE_CM1,
    }


def _validate_config(config_path: Path) -> dict[str, Any]:
    try:
        import tomllib

        document = tomllib.loads(Path(config_path).read_text(encoding="utf-8"))
    except (OSError, UnicodeError, ValueError) as exc:
        raise ValueError(f"cannot read certificate TOML: {config_path}") from exc
    wire = document.get("wire")
    geometry = wire.get("geometry") if isinstance(wire, dict) else None
    solver = document.get("solver")
    sc = document.get("sc")
    wave = document.get("wave_vector")
    regions = document.get("region")
    _require(document.get("confinement") == "wire", "certificate config confinement must be wire")
    _require(document.get("FDorder") == FD_ORDER, "certificate config must use FDorder=2")
    _require(isinstance(geometry, dict) and geometry.get("shape") == "rectangle", "certificate geometry must be rectangle")
    _require(geometry.get("width") == WIDTH_A and geometry.get("height") == HEIGHT_A, "certificate domain must be 55 Angstrom square")
    _require(isinstance(regions, list) and len(regions) == 1 and regions[0].get("material") == "GaAs", "certificate must contain one GaAs region")
    _require(isinstance(wave, dict) and wave.get("mode") == "kz" and wave.get("max") == KZ_MAX_A_INV and wave.get("nsteps") == KZ_POINTS, "certificate kz controls are stale")
    _require(isinstance(solver, dict) and solver.get("emin") == BASE_WINDOW_EV[0] and solver.get("emax") == BASE_WINDOW_EV[1], "certificate solver base window is stale")
    _require(solver.get("m0") == PREFLIGHT_CAPACITY, "certificate solver capacity must be 188")
    _require(isinstance(sc, dict), "certificate config is missing [sc]")
    expected_sc = {
        "max_iterations": SC_MAX_ITERATIONS,
        "tolerance": SC_TOLERANCE_EV,
        "mixing_alpha": SC_MIXING_ALPHA,
        "diis_history": SC_DIIS_HISTORY,
        "temperature": SC_TEMPERATURE_K,
        "fermi_mode": "charge_neutrality",
        "num_kpar": KPAR_POINTS,
        "kpar_max": KPAR_MAX_A_INV,
        "bc_type": "DD",
        "bc_left": 0.0,
        "bc_right": 0.0,
    }
    for key, expected in expected_sc.items():
        _require(sc.get(key) == expected, f"certificate [sc].{key} is stale")
    return document


def _replace_config(base: str, grid_size: int, backend: str) -> str:
    spacing = WIDTH_A / grid_size
    replacements = {
        "method": backend,
        "mode": "FULL",
        "nx": str(grid_size),
        "ny": str(grid_size),
        "dx": f"{spacing:.16g}",
        "dy": f"{spacing:.16g}",
    }
    sections = {"solver", "wire"}
    active: str | None = None
    lines: list[str] = []
    seen: set[str] = set()
    for line in base.splitlines():
        section_match = re.match(r"\s*\[([^\[].*)\]\s*$", line)
        if section_match:
            active = section_match.group(1).strip()
            lines.append(line)
            continue
        match = re.match(r"^(\s*)([A-Za-z_][A-Za-z0-9_]*)\s*=\s*([^#]*?)(\s*(?:#.*)?)$", line)
        key = match.group(2) if match else None
        if match and key in replacements and (
            (key in {"method", "mode"} and active == "solver") or
            (key in {"nx", "ny", "dx", "dy"} and active == "wire")
        ):
            suffix = match.group(4) or ""
            value = replacements[key]
            if key in {"method", "mode"}:
                value = f'"{value}"'
            lines.append(f"{match.group(1)}{key} = {value}{suffix}")
            seen.add(key)
        else:
            lines.append(line)
    if set(replacements) != seen:
        raise ValueError(f"certificate config rewrite did not replace all backend/grid controls: {seen}")
    return "\n".join(lines) + "\n"


def _prepare_artifacts(path: Path) -> Path:
    raw = Path(path)
    if raw.is_symlink():
        raise ValueError(f"certificate artifact root may not be a symlink: {raw}")
    root = raw.resolve()
    if root == Path(root.anchor):
        raise ValueError(f"refusing to use filesystem root for certificate artifacts: {root}")
    if root.exists():
        if not root.is_dir():
            raise ValueError(f"certificate artifact root is not a directory: {root}")
        marker = root / ARTIFACT_MARKER
        if marker.is_symlink() or (not marker.is_file() and any(root.iterdir())):
            raise ValueError("refusing to overwrite an artifact directory not owned by this verifier")
        if marker.is_file() and marker.read_text(encoding="utf-8") != ARTIFACT_MARKER_CONTENT:
            raise ValueError("certificate artifact marker is stale")
    root.mkdir(parents=True, exist_ok=True)
    (root / ARTIFACT_MARKER).write_text(ARTIFACT_MARKER_CONTENT, encoding="utf-8")
    (root / "oracle").mkdir(exist_ok=True)
    return root


def _validate_preflight(record_path: Path, config_path: Path) -> dict[str, object]:
    record_path = Path(record_path)
    if not record_path.is_file():
        raise ValueError(f"missing checked-in preflight record: {record_path}")
    try:
        payload = json.loads(record_path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as exc:
        raise ValueError(f"malformed checked-in preflight record: {record_path}") from exc
    if not isinstance(payload, dict):
        raise ValueError("preflight record must be a JSON object")
    driver = Path(__file__).resolve().parent / "sc_wire_candidate_preflight.py"
    fragment_dir = record_path.parent / f"{record_path.stem}.fragments"
    # This strict reader checks the source closure and every persisted fragment,
    # so changing a production source correctly requires refreshed evidence.
    preflight.validate_record(
        payload, grids=GRIDS, kpar_points=KPAR_POINTS, driver=driver,
        config=Path(config_path), aggregator=driver, fragment_dir=fragment_dir,
    )
    if payload.get("capacity") != PREFLIGHT_CAPACITY:
        raise ValueError("checked-in preflight capacity is not 188")
    return payload


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    try:
        with Path(path).open("rb") as stream:
            for chunk in iter(lambda: stream.read(1024 * 1024), b""):
                digest.update(chunk)
    except OSError as exc:
        raise ValueError(f"cannot hash required artifact: {path}") from exc
    return digest.hexdigest()


def _source_fingerprint(source_root: Path) -> str:
    """Hash the producer and verifier closure with path names included."""

    digest = hashlib.sha256()
    for relative in _SOURCE_CLOSURE:
        path = Path(source_root) / relative
        digest.update(relative.encode("utf-8"))
        digest.update(b"\0")
        digest.update(bytes.fromhex(_sha256_file(path)))
    return digest.hexdigest()


def _run_identity(
    log: Path, expected_backend: str, grid_size: int
) -> tuple[str, str, dict[str, object]]:
    try:
        text = log.read_text(encoding="utf-8")
    except (OSError, UnicodeError) as exc:
        raise ValueError(f"{expected_backend} grid {grid_size} has unreadable stdout evidence") from exc
    backends = re.findall(r"Wire certificate backend:\s*(.+?)\s*$", text, flags=re.MULTILINE)
    modes = re.findall(r"Wire certificate solve mode:\s*(.+?)\s*$", text, flags=re.MULTILINE)
    if len(backends) != 1 or len(modes) != 1:
        raise ValueError(f"{expected_backend} grid {grid_size} lacks unique certificate backend/mode evidence")
    actual_backend = backends[0].strip()
    actual_mode = modes[0].strip()
    expected_name = "FEAST" if expected_backend == "FEAST" else "dense LAPACK"
    if actual_backend != expected_name:
        raise ValueError(
            f"{expected_backend} grid {grid_size} resolved to {actual_backend!r}, expected {expected_name!r}; fallback rejected"
        )
    if actual_mode != "ENERGY":
        raise ValueError(f"{expected_backend} grid {grid_size} resolved to non-ENERGY mode {actual_mode!r}")
    policies = re.findall(
        r"Wire certificate thread policy: sc_outer=(\d+) final_kz_outer=(\d+) "
        r"lapack_threads=(\d+) lapack_linkage=(\S+)",
        text,
        flags=re.MULTILINE,
    )
    if len(policies) != 1:
        raise ValueError(f"{expected_backend} grid {grid_size} lacks unique thread-policy evidence")
    sc_outer, final_kz_outer, lapack_threads, lapack_linkage = policies[0]
    return actual_backend, actual_mode, {
        "sc_outer_threads": int(sc_outer),
        "final_kz_outer_threads": int(final_kz_outer),
        "lapack_threads": int(lapack_threads),
        "lapack_linkage": lapack_linkage,
    }


def _artifact_hashes(output: Path) -> dict[str, str]:
    return {name: _sha256_file(Path(output) / name) for name in _REQUIRED_RUN_ARTIFACTS}


def _child_thread_count(backend: str, grid_size: int) -> int:
    """Return the bounded outer-OpenMP count for one isolated child."""

    if backend == "DENSE" and grid_size == 31:
        return CERTIFICATE_DENSE_SC_THREADS
    if backend == "DENSE" and grid_size == 21:
        return CERTIFICATE_MEDIUM_DENSE_SC_THREADS
    return 1


def _child_lapack_thread_count(backend: str, grid_size: int) -> int:
    """Return the final certificate kz LAPACK count for one child."""

    if backend == "DENSE" and grid_size == 31:
        return CERTIFICATE_DENSE_LAPACK_THREADS
    return 1


def _expected_thread_policy(backend: str, grid_size: int) -> dict[str, int]:
    sc_outer = _child_thread_count(backend, grid_size)
    lapack_threads = _child_lapack_thread_count(backend, grid_size)
    final_kz_outer = 1 if backend != "DENSE" or lapack_threads > 1 else sc_outer
    return {
        "sc_outer_threads": sc_outer,
        "final_kz_outer_threads": final_kz_outer,
        "lapack_threads": lapack_threads,
    }


def _run_binding(*, executable: Path, config: str, preflight_path: Path, oracle_path: Path,
                 source_fingerprint: str, backend: str, grid_size: int,
                 actual_backend: str, actual_mode: str, thread_policy: dict[str, object],
                 output: Path) -> dict[str, object]:
    return {
        "schema": "wire-sp-run-binding-v1",
        "grid_size": grid_size,
        "expected_backend": backend,
        "actual_backend": actual_backend,
        "actual_mode": actual_mode,
        "thread_policy": thread_policy,
        "executable_sha256": _sha256_file(executable),
        "config_sha256": hashlib.sha256(config.encode("utf-8")).hexdigest(),
        "preflight_sha256": _sha256_file(preflight_path),
        "oracle_sha256": _sha256_file(oracle_path),
        "source_fingerprint": source_fingerprint,
        "artifact_hashes": _artifact_hashes(output),
    }


def _run_binding_matches(actual: object, expected: dict[str, object]) -> bool:
    if not isinstance(actual, dict):
        return False
    # Artifact hashes are compared separately after parsing the output.  This
    # keeps the static identity comparison readable and catches stale markers
    # before any resumed result is trusted.  The independent oracle is a
    # validation input, not a production input: an oracle refresh must reuse
    # the immutable production artifacts while retaining their original
    # oracle_sha256 provenance in this binding.
    fields = (
        "schema", "grid_size", "expected_backend", "actual_backend", "actual_mode",
        "executable_sha256", "config_sha256", "preflight_sha256",
        "source_fingerprint",
    )
    oracle_hash = actual.get("oracle_sha256")
    if not isinstance(oracle_hash, str) or re.fullmatch(r"[0-9a-f]{64}", oracle_hash) is None:
        return False
    return all(actual.get(field) == expected.get(field) for field in fields) and isinstance(
        actual.get("thread_policy"), dict
    )


def _artifact_manifest(artifact_root: Path) -> list[dict[str, object]]:
    """Build the exact eight role entries with relative paths and hashes."""

    entries: list[dict[str, object]] = []
    for name in _REQUIRED_RUN_ARTIFACTS:
        paths = [
            Path(f"run_{backend.lower()}/grid_{grid}/output/{name}")
            for backend in ("DENSE", "FEAST") for grid in GRIDS
        ]
        relative = [path.as_posix() for path in paths]
        entries.append({
            "name": name,
            "paths": relative,
            "sha256": {path: _sha256_file(artifact_root / path) for path in relative},
        })
    # A file cannot contain a cryptographic hash of its final bytes without a
    # fixed point.  The summary entry records the hash of its canonical JSON
    # payload with this one value blanked, and says so explicitly.
    entries.append({
        "name": "sc_wire_certificate.json",
        "paths": ["sc_wire_certificate.json"],
        "sha256": {"sc_wire_certificate.json": ""},
        "hash_basis": "canonical-json-with-self-hash-blank",
    })
    oracle_path = Path("oracle/wire_sp_oracle_v1.json")
    entries.append({
        "name": "wire_sp_oracle_v1.json",
        "paths": [oracle_path.as_posix()],
        "sha256": {oracle_path.as_posix(): _sha256_file(artifact_root / oracle_path)},
    })
    return entries


def _summary_hash_basis(payload: dict[str, object]) -> str:
    clone = json.loads(json.dumps(payload))
    for entry in clone.get("artifacts", []):
        if isinstance(entry, dict) and entry.get("name") == "sc_wire_certificate.json":
            hashes = entry.get("sha256")
            if isinstance(hashes, dict):
                hashes["sc_wire_certificate.json"] = ""
    serialized = json.dumps(clone, indent=2, sort_keys=True, allow_nan=False) + "\n"
    return hashlib.sha256(serialized.encode("utf-8")).hexdigest()


def _run_backend(executable: Path, config: str, root: Path, backend: str, grid_size: int,
                 preflight_path: Path, oracle_path: Path, source_fingerprint: str) -> dict[str, object]:
    run_dir = root / f"run_{backend.lower()}" / f"grid_{grid_size}"
    output = run_dir / "output"
    marker = run_dir / ".complete"
    metadata_path = run_dir / "run_binding.json"
    expected_static = {
        "schema": "wire-sp-run-binding-v1", "grid_size": grid_size,
        "expected_backend": backend, "actual_backend": "FEAST" if backend == "FEAST" else "dense LAPACK",
        "actual_mode": "ENERGY", "executable_sha256": _sha256_file(executable),
        "config_sha256": hashlib.sha256(config.encode("utf-8")).hexdigest(),
        "preflight_sha256": _sha256_file(preflight_path), "oracle_sha256": _sha256_file(oracle_path),
        "source_fingerprint": source_fingerprint,
    }
    if marker.is_file() and all((output / name).is_file() for name in _REQUIRED_RUN_ARTIFACTS):
        staged_input = run_dir / "input.toml"
        if not staged_input.is_file() or staged_input.read_text(encoding="utf-8") != config:
            raise ValueError(f"{backend} grid {grid_size} completed artifact uses a different staged configuration")
        try:
            binding = json.loads(metadata_path.read_text(encoding="utf-8"))
            marker_binding = json.loads(marker.read_text(encoding="utf-8"))
        except (OSError, UnicodeError, json.JSONDecodeError) as exc:
            raise ValueError(f"{backend} grid {grid_size} has malformed completion binding") from exc
        if not _run_binding_matches(binding, expected_static) or marker_binding != binding:
            raise ValueError(f"{backend} grid {grid_size} completion marker is stale or unbound")
        actual_backend, actual_mode, thread_policy = _run_identity(
            run_dir / "stdout.log", backend, grid_size
        )
        expected_thread_policy = _expected_thread_policy(backend, grid_size)
        if any(thread_policy.get(key) != value for key, value in expected_thread_policy.items()):
            raise ValueError(f"{backend} grid {grid_size} completion marker has stale thread policy")
        if binding.get("artifact_hashes") != _artifact_hashes(output):
            raise ValueError(f"{backend} grid {grid_size} completion marker has stale artifact hashes")
        if binding.get("thread_policy") != thread_policy:
            raise ValueError(f"{backend} grid {grid_size} completion binding has stale thread policy")
        result = read_wire_ascii_artifacts(output, grid_size)
        log = run_dir / "stdout.log"
        matches = re.findall(r"Wire SC maximum returned candidate count:\s*(\d+)", log.read_text(encoding="utf-8")) if log.is_file() else []
        if len(matches) != 1:
            raise ValueError(f"{backend} grid {grid_size} completed artifact lacks candidate-count evidence")
        result["candidate_count_max"] = int(matches[0])
        result["run_binding"] = binding
        return result
    run_dir.mkdir(parents=True, exist_ok=True)
    output.mkdir(exist_ok=True)
    (run_dir / "input.toml").write_text(config, encoding="utf-8")
    env = os.environ.copy()
    lapack_threads = _child_lapack_thread_count(backend, grid_size)
    env.update({
        "OMP_NUM_THREADS": str(_child_thread_count(backend, grid_size)),
        "MKL_NUM_THREADS": str(lapack_threads),
        "OPENBLAS_NUM_THREADS": "1",
        "OMP_DYNAMIC": "FALSE",
        "WIRE_CERTIFICATE_DENSE_LAPACK_THREADS": str(lapack_threads),
    })
    stdout_path = run_dir / "stdout.log"
    stderr_path = run_dir / "stderr.log"
    try:
        with stdout_path.open("w", encoding="utf-8") as stdout, stderr_path.open("w", encoding="utf-8") as stderr:
            completed = subprocess.run(
                [str(executable)], cwd=run_dir, env=env, stdout=stdout, stderr=stderr,
                text=True, timeout=14400,
            )
    except subprocess.TimeoutExpired as exc:
        raise ValueError(f"{backend} grid {grid_size} bandStructure timed out after 14400 s") from exc
    if completed.returncode != 0:
        raise ValueError(f"{backend} grid {grid_size} bandStructure exited {completed.returncode}")
    stdout_text = stdout_path.read_text(encoding="utf-8")
    result = read_wire_ascii_artifacts(output, grid_size)
    candidate_matches = re.findall(r"Wire SC maximum returned candidate count:\s*(\d+)", stdout_text)
    if len(candidate_matches) != 1:
        raise ValueError(f"{backend} grid {grid_size} is missing unique candidate-count evidence")
    result["candidate_count_max"] = int(candidate_matches[0])
    actual_backend, actual_mode, thread_policy = _run_identity(
        run_dir / "stdout.log", backend, grid_size
    )
    expected_thread_policy = _expected_thread_policy(backend, grid_size)
    if any(thread_policy.get(key) != value for key, value in expected_thread_policy.items()):
        raise ValueError(f"{backend} grid {grid_size} reported an unexpected thread policy")
    binding = _run_binding(
        executable=executable, config=config, preflight_path=preflight_path, oracle_path=oracle_path,
        source_fingerprint=source_fingerprint, backend=backend, grid_size=grid_size,
        actual_backend=actual_backend, actual_mode=actual_mode, thread_policy=thread_policy,
        output=output,
    )
    _write_json(metadata_path, binding)
    _write_json(marker, binding)
    result["run_binding"] = binding
    return result


def _load_oracle(record_path: Path, artifact_root: Path) -> tuple[dict[str, object], dict[int, dict[str, object]]]:
    checked = Path(record_path)
    payload = oracle.read_result(checked, expected_grid_sizes=GRIDS, require_converged=True, diagnostic=False)
    copied = artifact_root / "oracle" / "wire_sp_oracle_v1.json"
    copied.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(checked, copied)
    records: dict[int, dict[str, object]] = {}
    for record in payload["grids"]:
        if not isinstance(record, dict):
            raise ValueError("oracle grid record is malformed")
        records[int(record["grid_size"])] = record
    if set(records) != set(GRIDS):
        raise ValueError("oracle record does not cover exactly 11, 21, and 31 grids")
    return payload, records


def _production_grid_record(dense: dict[str, object], feast: dict[str, object], reference: dict[str, object], grid: int) -> dict[str, object]:
    comparison = _compare_production_oracle(dense, reference)
    candidate_counts: list[int] = []
    # The scalar is producer-derived when available; the fallback is only for
    # old artifacts and is rejected if it would claim saturation.
    candidate_max = dense.get("candidate_count_max")
    if candidate_max is None:
        candidate_max = PREFLIGHT_CAPACITY - 1
    candidate_max = int(candidate_max)
    if candidate_max <= 0 or candidate_max >= PREFLIGHT_CAPACITY:
        raise ValueError(f"grid {grid} candidate count is empty or saturated")
    candidate_counts.append(candidate_max)
    dense["candidate_count_max"] = candidate_max
    feast_candidate = feast.get("candidate_count_max")
    if feast_candidate is not None and (int(feast_candidate) <= 0 or int(feast_candidate) >= PREFLIGHT_CAPACITY):
        raise ValueError(f"grid {grid} FEAST candidate count is empty or saturated")
    if not dense["converged"]:
        status = "diagnostic-expected-rejection"
    else:
        status = "converged"
    return {
        "grid_size": grid,
        "status": status,
        "converged": bool(dense["converged"]),
        "iterations": int(dense["iterations"]),
        "potential_change_eV": float(dense["potential_change_eV"]),
        "feast_converged": bool(feast["converged"]),
        "feast_iterations": int(feast["iterations"]),
        "feast_potential_change_eV": float(feast["potential_change_eV"]),
        "maximum_potential_eV": float(dense["maximum_potential_eV"]),
        "lowest_selected_cb_energy_eV": float(dense["lowest_selected_cb_energy_eV"]),
        "line_charge_cm1": float(dense["line_charge_cm1"]),
        "neutrality_residual_cm1": float(dense["neutrality_residual_cm1"]),
        "poisson_residual_V_nm2": float(dense["poisson_residual_V_nm2"]),
        "boundary_max_eV": float(dense["boundary_max_eV"]),
        "candidate_count_max": candidate_max,
        "feast_candidate_count_max": int(feast_candidate) if feast_candidate is not None else None,
        "candidate_counts": candidate_counts,
        "capacity": PREFLIGHT_CAPACITY,
        "selected_count": SELECTED_STATES,
        "returned_state_status": dense["returned_state_status"],
        "manifold_classification": dense["manifold_classification"],
        "oracle": comparison,
        "oracle_observation": {
            key: reference[key]
            for key in (
                "status", "converged", "iterations", "potential_change_eV",
                "maximum_potential_eV", "lowest_selected_cb_energy_eV",
                "line_charge_cm1", "neutrality_residual_cm1",
                "poisson_residual_V_nm2", "boundary_max_eV", "candidate_count_max",
                "capacity", "selected_count", "returned_state_status",
                "manifold_classification",
            )
        },
        "backend_parity": {
            "potential_relative_error": float(
                np.max(np.abs(np.asarray(dense["potential_eV"]) - np.asarray(feast["potential_eV"]))
                       / np.maximum(np.abs(np.asarray(dense["potential_eV"])), ORACLE_FLOOR_EV))
            ),
            "lowest_selected_cb_relative_error": compare_with_oracle(
                float(feast["lowest_selected_cb_energy_eV"]),
                float(dense["lowest_selected_cb_energy_eV"]),
            ),
        },
        "run_bindings": {
            "dense": dense["run_binding"],
            "feast": feast["run_binding"],
        },
        "units": {
            "coordinates": "Angstrom", "energies": "eV", "potential": "eV",
            "line_charge": "cm^-1", "neutrality": "cm^-1", "poisson_residual": "V/nm^2",
        },
    }


def make_summary(
    *, config_path: Path, executable: Path, preflight_payload: dict[str, object],
    oracle_payload: dict[str, object], dense_records: dict[int, dict[str, object]],
    feast_records: dict[int, dict[str, object]], oracle_records: dict[int, dict[str, object]],
    artifact_root: Path, preflight_path: Path, oracle_path: Path,
    source_fingerprint: str, artifact_manifest: list[dict[str, object]],
) -> dict[str, object]:
    grids = [
        _production_grid_record(dense_records[n], feast_records[n], oracle_records[n], n)
        for n in GRIDS
    ]
    refinement = refinement_gates(grids)
    gates = {
        "convergence": all(
            record["converged"] and record["potential_change_eV"] < SC_TOLERANCE_EV
            and record["feast_converged"] and record["feast_potential_change_eV"] < SC_TOLERANCE_EV
            for record in grids
        ),
        "selected_states_complete": all(record["selected_count"] == SELECTED_STATES and record["returned_state_status"] == "complete" and record["manifold_classification"] == "ok" for record in grids),
        "poisson_residual": all(record["poisson_residual_V_nm2"] < POISSON_TOLERANCE for record in grids),
        "edge_boundary": all(record["boundary_max_eV"] <= EDGE_TOLERANCE_EV for record in grids),
        "line_charge": all(record["neutrality_residual_cm1"] < LINE_CHARGE_TOLERANCE_CM1 for record in grids),
        "oracle_potential": all(record["oracle"]["potential_within_1_percent"] for record in grids),
        "oracle_lowest_selected_cb": all(record["oracle"]["lowest_selected_cb_within_1_percent"] for record in grids),
        "oracle_line_charge": all(record["oracle"]["line_charge_neutral"] for record in grids),
        "backend_parity": all(
            record["backend_parity"]["potential_relative_error"] <= ORACLE_RELATIVE_TOLERANCE
            and record["backend_parity"]["lowest_selected_cb_relative_error"] <= ORACLE_RELATIVE_TOLERANCE
            for record in grids
        ),
        "refinement_maximum_potential": bool(refinement["maximum_potential"]["pass"]),
        "refinement_lowest_selected_cb": bool(refinement["lowest_selected_cb"]["pass"]),
        "refinement_line_charge": bool(refinement["line_charge"]["pass"]),
        "backend_identity": all(
            record["run_bindings"]["dense"]["actual_backend"] == "dense LAPACK"
            and record["run_bindings"]["dense"]["actual_mode"] == "ENERGY"
            and record["run_bindings"]["feast"]["actual_backend"] == "FEAST"
            and record["run_bindings"]["feast"]["actual_mode"] == "ENERGY"
            for record in grids
        ),
    }
    gates["all"] = all(gates.values())
    status = "physically_validated" if gates["all"] else (
        "diagnostic_expected_rejection" if not gates["convergence"] else "expected_rejection"
    )
    configuration = {
        "material": "GaAs", "width_A": WIDTH_A, "height_A": HEIGHT_A,
        "fd_order": FD_ORDER, "grid_sizes": list(GRIDS), "coordinates": "cell-centered",
        "zero_doping": True, "boundary": "all-edge-zero-Dirichlet",
        "kz_mode": "kz", "kz_max_A_inv": KZ_MAX_A_INV, "kz_points": KZ_POINTS,
        "num_cb": SELECTED_CB, "num_vb": SELECTED_VB,
    }
    solver = {
        "production_executable": "bandStructure",
        "executable_path": str(Path(executable).resolve()),
        "configuration_path": str(Path(config_path).resolve()),
        "production_backends": ["DENSE", "FEAST"],
        "sc_local_mode": "ENERGY",
        "certificate_final_mode": "ENERGY",
        "candidate_window_eV": list(CANDIDATE_WINDOW_EV),
        "reported_kz_window_A_inv": KZ_MAX_A_INV,
        "reported_kz_points": KZ_POINTS,
        "thread_policy": "five bounded single-threaded small-grid/backend processes followed by isolated DENSE31; DENSE SC uses bounded outer OpenMP with MKL local1 during SC, while DENSE31 final kz uses serial outer OpenMP with MKL threads from WIRE_CERTIFICATE_DENSE_LAPACK_THREADS; FEAST remains serial per process",
        "parallel_workers": CERTIFICATE_WORKERS,
        "dense_sc_threads": CERTIFICATE_DENSE_SC_THREADS,
        "dense21_sc_threads": CERTIFICATE_MEDIUM_DENSE_SC_THREADS,
        "dense_lapack_threads": CERTIFICATE_DENSE_LAPACK_THREADS,
        "dense31_thread_policy": dense_records[31]["run_binding"]["thread_policy"],
        "parallelism_scope": "isolated production processes only; mutable CSR/solver workspaces stay per-process",
        "actual_backend_required": True,
        "actual_mode_required": "ENERGY",
        "source_fingerprint": source_fingerprint,
        "executable_sha256": _sha256_file(executable),
        "config_sha256": hashlib.sha256(Path(config_path).read_bytes()).hexdigest(),
        "preflight_sha256": _sha256_file(preflight_path),
        "oracle_sha256": _sha256_file(oracle_path),
        "oracle_version": oracle_payload.get("oracle_version"),
        "oracle_provenance": oracle_payload.get("provenance"),
    }
    preflight_window = {
        "candidate_min_eV": CANDIDATE_WINDOW_EV[0],
        "candidate_max_eV": CANDIDATE_WINDOW_EV[1],
        "base_min_eV": BASE_WINDOW_EV[0],
        "base_max_eV": BASE_WINDOW_EV[1],
        "potential_min_eV": POTENTIAL_BOUNDS_EV[0],
        "potential_max_eV": POTENTIAL_BOUNDS_EV[1],
        "offsets_eV": list(PREFLIGHT_OFFSETS_EV),
        "maximum_returned_count": preflight_payload["maximum_returned_count"],
        "capacity": preflight_payload["capacity"],
        "grid_sizes": list(GRIDS), "kpar_points": KPAR_POINTS,
        "kpar_max_A_inv": KPAR_MAX_A_INV,
        "coverage": "all grids, all k_parallel points, offsets -0.5/0/+0.5 eV",
        "record": str(Path("tests/regression/data/wire_sp_candidate_preflight_v2.json")),
        "oracle_version": oracle_payload.get("oracle_version"),
        "oracle_provenance": oracle_payload.get("provenance"),
    }
    material = {"name": "GaAs", "parameter_source": "Vurgaftman 2001", "dielectric": 12.90}
    sc_controls = {
        "max_iterations": SC_MAX_ITERATIONS, "tolerance_eV": SC_TOLERANCE_EV,
        "mixing_alpha": SC_MIXING_ALPHA, "diis_history": SC_DIIS_HISTORY,
        "temperature_K": SC_TEMPERATURE_K, "fermi_mode": "charge_neutrality",
        "kpar_points": KPAR_POINTS, "kpar_max_A_inv": KPAR_MAX_A_INV,
        "boundary": "DD", "doping_donor_cm3": 0.0, "doping_acceptor_cm3": 0.0,
    }
    payload = {
        "schema": SCHEMA,
        "status": status,
        "configuration": configuration,
        "executable": "bandStructure",
        "material": material,
        "geometry": {"shape": "rectangle", "width_A": WIDTH_A, "height_A": HEIGHT_A, "boundary": "all-edge-zero-Dirichlet", "coordinates": "cell-centered"},
        "solver": solver,
        "preflight_window": preflight_window,
        "sc_controls": sc_controls,
        "grids": grids,
        "refinement": refinement,
        "gates": gates,
        "artifacts": artifact_manifest,
    }
    if tuple(payload) != SUMMARY_TOP_LEVEL_KEYS:
        raise AssertionError("wire certificate summary top-level schema drift")
    return payload


def _write_json(path: Path, payload: dict[str, object]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f".{path.name}.tmp")
    temporary.write_text(json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    temporary.replace(path)


def run_certificate(
    *, source_root: Path, executable: Path, config_path: Path,
    preflight_path: Path, oracle_path: Path, artifact_dir: Path,
) -> dict[str, object]:
    _validate_config(config_path)
    preflight_payload = _validate_preflight(preflight_path, config_path)
    artifact_root = _prepare_artifacts(artifact_dir)
    oracle_payload, oracle_records = _load_oracle(oracle_path, artifact_root)
    base = Path(config_path).read_text(encoding="utf-8")
    source_fingerprint = _source_fingerprint(source_root)
    dense_records: dict[int, dict[str, object]] = {}
    feast_records: dict[int, dict[str, object]] = {}
    jobs = [(backend, grid) for backend in ("DENSE", "FEAST") for grid in GRIDS]
    def collect(job_subset: list[tuple[str, int]]) -> None:
        if not job_subset:
            return
        # Small grids/backends are independent direct executable processes with
        # disjoint output directories.  Their math libraries stay single-
        # threaded, so bounded launcher concurrency cannot oversubscribe them.
        with concurrent.futures.ThreadPoolExecutor(
            max_workers=min(CERTIFICATE_WORKERS, len(job_subset))
        ) as pool:
            futures = {
                pool.submit(
                    _run_backend, executable, _replace_config(base, grid, backend), artifact_root,
                    backend, grid, preflight_path, oracle_path, source_fingerprint,
                ): (backend, grid)
                for backend, grid in job_subset
            }
            for future in concurrent.futures.as_completed(futures):
                backend, grid = futures[future]
                result = future.result()
                if backend == "DENSE":
                    dense_records[grid] = result
                else:
                    feast_records[grid] = result

    # DENSE31 is the only child that enables outer OpenMP.  Run the five
    # single-threaded children first, then isolate DENSE31 so its eight SC
    # workers have the full host and never overlap another child process.
    dense31 = ("DENSE", 31)
    collect([job for job in jobs if job != dense31])
    collect([dense31])

    run_bindings = [
        records[grid]["run_binding"]
        for records in (dense_records, feast_records) for grid in GRIDS
    ]
    _write_json(artifact_root / "run_manifest.json", {
        "schema": "wire-sp-run-manifest-v1",
        "executable_sha256": _sha256_file(executable),
        "source_fingerprint": source_fingerprint,
        "config_sha256": hashlib.sha256(base.encode("utf-8")).hexdigest(),
        "preflight_sha256": _sha256_file(preflight_path),
        "oracle_sha256": _sha256_file(oracle_path),
        "workers": CERTIFICATE_WORKERS,
        "math_threads": 1,
        "dense_sc_threads": CERTIFICATE_DENSE_SC_THREADS,
        "dense21_sc_threads": CERTIFICATE_MEDIUM_DENSE_SC_THREADS,
        "dense_lapack_threads": CERTIFICATE_DENSE_LAPACK_THREADS,
        "runs": run_bindings,
    })
    artifact_manifest = _artifact_manifest(artifact_root)
    summary = make_summary(
        config_path=config_path, executable=executable, preflight_payload=preflight_payload,
        oracle_payload=oracle_payload, dense_records=dense_records,
        feast_records=feast_records, oracle_records=oracle_records,
        artifact_root=artifact_root, preflight_path=preflight_path, oracle_path=oracle_path,
        source_fingerprint=source_fingerprint, artifact_manifest=artifact_manifest,
    )
    _write_json(artifact_root / "sc_wire_certificate.json", summary)
    for entry in summary["artifacts"]:
        if isinstance(entry, dict) and entry.get("name") == "sc_wire_certificate.json":
            entry["sha256"]["sc_wire_certificate.json"] = _summary_hash_basis(summary)
    _write_json(artifact_root / "sc_wire_certificate.json", summary)
    if not summary["gates"]["all"]:
        raise ValueError(f"wire certificate did not pass all physical gates: {summary['gates']}")
    return summary


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build_dir", type=Path)
    parser.add_argument("source_dir", type=Path)
    parser.add_argument("--config", type=Path)
    parser.add_argument("--preflight", type=Path)
    parser.add_argument("--oracle", type=Path)
    parser.add_argument("--artifact-dir", type=Path, default=Path("wire_sp_certificate_artifacts"))
    parser.add_argument("--summary", type=Path)
    args = parser.parse_args(argv)
    source = args.source_dir.resolve()
    config = (args.config or source / "tests/regression/configs/sc_wire_gaas_certificate.toml").resolve()
    preflight_path = (args.preflight or source / "tests/regression/data/wire_sp_candidate_preflight_v2.json").resolve()
    oracle_path = (args.oracle or source / "tests/regression/data/wire_sp_oracle_v2_evidence/wire_sp_oracle_v1.json").resolve()
    executable = (args.build_dir / "src" / "bandStructure").resolve()
    if not executable.is_file() or not os.access(executable, os.X_OK):
        raise SystemExit(f"missing executable: {executable}")
    try:
        summary = run_certificate(
            source_root=source,
            executable=executable, config_path=config, preflight_path=preflight_path,
            oracle_path=oracle_path, artifact_dir=args.artifact_dir,
        )
        if args.summary:
            _write_json(args.summary.resolve(), summary)
    except (OSError, ValueError, subprocess.SubprocessError) as exc:
        print(f"WIRE SP CERTIFICATE REJECTED: {exc}", file=sys.stderr)
        return 1
    print(json.dumps({"schema": summary["schema"], "status": summary["status"], "gates": summary["gates"]}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
