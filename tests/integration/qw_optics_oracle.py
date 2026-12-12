#!/usr/bin/env python3
"""Independent dense NumPy oracle for the canonical finite-kx QW optics case.

The implementation deliberately owns its material constants, finite-difference
operators, 8-band block assembly, diagonalization, and matrix elements.  It
does not import or execute any production module or executable.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path
from typing import Mapping

# Each independent k-point worker owns one BLAS call at a time.  Keep the
# numerical kernels single-threaded so QW_OPTICS_ORACLE_JOBS is the only
# parallelism knob rather than multiplying nested BLAS teams.
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np

try:
    from scipy.linalg import eigh as _dense_eigh
except ImportError:  # NumPy remains a complete fallback for minimal installs.
    _dense_eigh = None


ORACLE_VERSION = "qw-optics-oracle-v1"
TABLE_HEADER = (
    "# columns: kx(Angstrom^-1) vb_ordinal(1-based) cb_ordinal(1-based) "
    "DeltaE(eV) f_TE(dimensionless) f_TM(dimensionless)"
)
FD_ORDER = 4
Z_GRID = np.linspace(-200.0, 200.0, 201)
INTERFACES = (-50.0, 50.0)
KX_GRID = np.linspace(0.0, 0.1, 101)
KX_QUADRATURE_GRID = np.linspace(0.0, 0.1, 51)
MAX_ORACLE_JOBS = 4
Z_BASIS = np.tile(Z_GRID, 8)
POSITION_DIFFERENCE = Z_BASIS[:, None] - Z_BASIS[None, :]
CONST = 3.8099820104685644  # production k.p energy conversion, eV Angstrom^2
HBAR = 6.582119514e-16  # eV s
M0 = 0.5109989461e6 / (2.99792458e18**2)  # eV s^2 / Angstrom^2
HBAR2_OVER_2M0 = HBAR**2 / (2.0 * M0)
DEGENERACY_TOLERANCE = 1.0e-10


# Vurgaftman 2001 values used by the production parameter database.  The
# derived P and A values are formed below exactly as in that database.
PARAMETERS: dict[str, dict[str, float]] = {
    "Al30Ga70As": {
        "meff": 0.093,
        "EP": 26.32,
        "Eg": 1.977,
        "deltaSO": 0.353,
        "gamma1": 6.107,
        "gamma2": 1.773,
        "gamma3": 2.543,
        "EV": -0.959,
        "EC": 1.018,
    },
    "GaAs": {
        "meff": 0.067,
        "EP": 28.8,
        "Eg": 1.519,
        "deltaSO": 0.341,
        "gamma1": 6.98,
        "gamma2": 2.06,
        "gamma3": 2.93,
        "EV": -0.8,
        "EC": 0.719,
    },
}

_SQRT2 = np.sqrt(2.0)
_SQRT3 = np.sqrt(3.0)
_RQS2 = 1.0 / _SQRT2
_RQS3 = 1.0 / _SQRT3
_I = 1j


def _canonical_json(value: object) -> bytes:
    return json.dumps(value, sort_keys=True, separators=(",", ":")).encode()


def _sha256(value: object) -> str:
    return "sha256:" + hashlib.sha256(_canonical_json(value)).hexdigest()


def _material_values() -> dict[str, dict[str, float]]:
    values = {}
    for name, raw in PARAMETERS.items():
        values[name] = {
            **raw,
            "P": float(np.sqrt(raw["EP"] * CONST)),
            "A": 1.0 / raw["meff"],
        }
    return values


MATERIAL_VALUES = _material_values()


def _validate_kx_grid(kx_grid: np.ndarray) -> np.ndarray:
    points = np.array(kx_grid, dtype=float, copy=True)
    if points.ndim != 1 or points.size == 0 or not np.all(np.isfinite(points)):
        raise ValueError("kx grid must be a non-empty finite one-dimensional array")
    return points


def _configuration(kx_grid: np.ndarray = KX_GRID) -> dict[str, object]:
    points = _validate_kx_grid(kx_grid)
    return {
        "materials": [
            {"name": "Al30Ga70As", "z_min_A": -200.0, "z_max_A": 200.0},
            {"name": "GaAs", "z_min_A": -50.0, "z_max_A": 50.0},
        ],
        "fd_order": FD_ORDER,
        "z_min_A": -200.0,
        "z_max_A": 200.0,
        "z_points": 201,
        "interfaces_A": list(INTERFACES),
        "kx_min_A_inv": float(points.min()),
        "kx_max_A_inv": float(points.max()),
        "kx_points": int(points.size),
        "kx_values_A_inv": points.tolist(),
        "quadrature_control_points": int(KX_QUADRATURE_GRID.size),
        "quadrature_control_values_A_inv": KX_QUADRATURE_GRID.tolist(),
        "wavefunction_boundaries": "zero",
        "strain": False,
        "magnetic_field": [0.0, 0.0, 0.0],
        "self_consistent": False,
    }


def _provenance(kx_grid: np.ndarray = KX_GRID) -> dict[str, object]:
    points = _validate_kx_grid(kx_grid)
    return {
        "oracle_version": ORACLE_VERSION,
        "parameter_source_hash": _sha256(
            {"source": "Vurgaftman 2001", "materials": MATERIAL_VALUES}
        ),
        "configuration_hash": _sha256(_configuration(points)),
        "grid": {
            "axis": "z",
            "units": "Angstrom",
            "points": 201,
            "z_min": -200.0,
            "z_max": 200.0,
            "spacing": 2.0,
            "fd_order": 4,
            "kx_points": int(points.size),
            "kx_min": float(points.min()),
            "kx_max": float(points.max()),
            "kx_values": points.tolist(),
            "kx_units": "Angstrom^-1",
            "quadrature_control_points": int(KX_QUADRATURE_GRID.size),
            "quadrature_control_values": KX_QUADRATURE_GRID.tolist(),
        },
        "boundaries": {"left": "zero_wavefunction", "right": "zero_wavefunction"},
        "formulas": {
            "M_x": "<c|dH/dkx|v>, analytic k derivative at current kx",
            "M_y": "<c|dH/dky|v>, analytic k derivative at current kx, ky=0",
            "M_z": "<c|-i*(z_i-z_j)*H_ij|v>, discrete position commutator",
            "f_TE": "(abs(M_x)^2 + abs(M_y)^2)/(hbar2O2m0*DeltaE)",
            "f_TM": "abs(M_z)^2/(hbar2O2m0*DeltaE)",
            "DeltaE": "E_conduction - E_valence > 0",
            "I_TE": "ordinary-dkx Simpson quadrature of sum f_TE(kx)",
            "hbar2O2m0_units": "eV Angstrom^2",
        },
    }


def _diag(values: np.ndarray) -> np.ndarray:
    return np.diag(np.asarray(values))


def _half_point_interpolation(values: np.ndarray) -> np.ndarray:
    result = np.empty(values.size - 1, dtype=float)
    result[0] = 0.5 * (values[0] + values[1])
    result[-1] = 0.5 * (values[-2] + values[-1])
    result[1:-1] = (
        -values[:-3] + 9.0 * values[1:-2] + 9.0 * values[2:-1] - values[3:]
    ) / 16.0
    return result


def _staggered_second_derivative(coefficient: np.ndarray, dz: float) -> np.ndarray:
    # FDorder=4 in the production path uses the order-2 staggered derivative
    # pair, while interpolation of the coefficient is fourth order.
    n = coefficient.size
    inner = np.zeros((n - 1, n), dtype=float)
    rows = np.arange(n - 1)
    inner[rows, rows] = -1.0 / dz
    inner[rows, rows + 1] = 1.0 / dz
    half = _half_point_interpolation(coefficient)
    return inner.T @ (half[:, None] * inner)


def _first_derivative(coefficient: np.ndarray, dz: float) -> np.ndarray:
    n = coefficient.size
    forward = np.zeros((n, n), dtype=float)
    rows = np.arange(n - 1)
    forward[rows, rows] = 1.0
    forward[rows, rows + 1] = 1.0
    forward[-1, -1] = 1.0
    backward = forward.T
    offup = forward @ coefficient
    offdown = backward @ coefficient
    result = np.zeros((n, n), dtype=float)
    for i in range(1, n - 1):
        result[i + 1, i] = offup[i]
        result[i - 1, i] = -offdown[i]
    result[1, 0] = offup[0]
    result[-2, -1] = -offdown[-1]
    return result / (4.0 * dz)


def _profile_and_terms() -> tuple[np.ndarray, dict[str, np.ndarray]]:
    barrier = MATERIAL_VALUES["Al30Ga70As"]
    well = MATERIAL_VALUES["GaAs"]
    in_well = (Z_GRID >= INTERFACES[0]) & (Z_GRID <= INTERFACES[1])
    values = {
        key: np.where(in_well, well[key], barrier[key]).astype(float)
        for key in ("EV", "EC", "deltaSO", "gamma1", "gamma2", "gamma3", "P", "A")
    }
    profile = np.column_stack(
        (values["EV"], values["EV"] - values["deltaSO"], values["EC"])
    )
    dz = float(Z_GRID[1] - Z_GRID[0])
    terms = {
        "gamma1": _diag(values["gamma1"] * CONST),
        "gamma2": _diag(values["gamma2"] * CONST),
        "gamma3": _diag(values["gamma3"] * CONST),
        "P": _diag(values["P"]),
        "A0": _diag(values["A"] * CONST),
        "Az": _staggered_second_derivative(values["A"] * CONST, dz),
        "Qz": _staggered_second_derivative(
            (values["gamma1"] - 2.0 * values["gamma2"]) * CONST, dz
        ),
        "Tz": _staggered_second_derivative(
            (values["gamma1"] + 2.0 * values["gamma2"]) * CONST, dz
        ),
        "Pz": _first_derivative(values["P"], dz),
        "Sz": _first_derivative(values["gamma3"] * CONST, dz),
    }
    return profile, terms


def _blocks(kx: float, terms: Mapping[str, np.ndarray], ky: float = 0.0) -> dict[str, np.ndarray]:
    kx2 = kx * kx
    ky2 = ky * ky
    k2 = kx2 + ky2
    q = -((terms["gamma1"] + terms["gamma2"]) * k2 + terms["Qz"])
    t = -((terms["gamma1"] - terms["gamma2"]) * k2 + terms["Tz"])
    s = 2.0 * _SQRT3 * (kx - 1j * ky) * terms["Sz"]
    sc = 2.0 * _SQRT3 * (kx + 1j * ky) * terms["Sz"].T
    # gamma3 supplies the imaginary cross term in R/RC.
    gamma2 = np.diag(terms["gamma2"])
    gamma3 = np.diag(terms["gamma3"])
    r = _diag(-_SQRT3 * (gamma2 * (kx2 - ky2) - 2j * gamma3 * kx * ky))
    rc = _diag(-_SQRT3 * (gamma2 * (kx2 - ky2) + 2j * gamma3 * kx * ky))
    pp = terms["P"] * (kx + 1j * ky) * _RQS2
    pm = terms["P"] * (kx - 1j * ky) * _RQS2
    pz = -_I * terms["Pz"]
    a = terms["Az"] + k2 * terms["A0"]
    return {
        "Q": q.astype(complex),
        "T": t.astype(complex),
        "S": s.astype(complex),
        "SC": sc.astype(complex),
        "R": r.astype(complex),
        "RC": rc.astype(complex),
        "PP": pp.astype(complex),
        "PM": pm.astype(complex),
        "PZ": pz.astype(complex),
        "A": a.astype(complex),
    }


def _assemble(blocks: Mapping[str, np.ndarray], profile: np.ndarray) -> np.ndarray:
    n = profile.shape[0]
    size = 8 * n
    h = np.zeros((size, size), dtype=complex)
    q, t = blocks["Q"], blocks["T"]
    diff = q - t
    half = 0.5 * (q + t)
    entries: tuple[tuple[int, int, str, complex], ...] = (
        (0, 0, "Q", 1), (0, 1, "SC", 1), (0, 2, "RC", 1),
        (0, 4, "SC", -_I * _RQS2), (0, 5, "RC", _I * _SQRT2),
        (0, 6, "PP", _I),
        (1, 0, "S", 1), (1, 1, "T", 1), (1, 3, "RC", 1),
        (1, 4, "DIFF", _I * _RQS2),
        (1, 5, "SC", -_I * _SQRT3 * _RQS2),
        (1, 6, "PZ", _SQRT2 * _RQS3), (1, 7, "PP", -_RQS3),
        (2, 0, "R", 1), (2, 2, "T", 1), (2, 3, "SC", -1),
        (2, 4, "S", _I * _SQRT3 * _RQS2),
        (2, 5, "DIFF", _I * _RQS2), (2, 6, "PM", _I * _RQS3),
        (2, 7, "PZ", _I * _SQRT2 * _RQS3),
        (3, 1, "R", 1), (3, 2, "S", -1), (3, 3, "Q", 1),
        (3, 4, "R", _I * _SQRT2), (3, 5, "S", _I * _RQS2),
        (3, 7, "PM", -1),
        (4, 0, "S", _I * _RQS2), (4, 1, "DIFF", -_I * _RQS2),
        (4, 2, "SC", -_I * _SQRT3 * _RQS2), (4, 3, "RC", -_I * _SQRT2),
        (4, 4, "HALF", 1), (4, 6, "PZ", _I * _RQS3),
        (4, 7, "PP", _I * _SQRT2 * _RQS3),
        (5, 0, "R", -_I * _SQRT2), (5, 1, "S", _I * _SQRT3 * _RQS2),
        (5, 2, "DIFF", -_I * _RQS2), (5, 3, "SC", -_I * _RQS2),
        (5, 5, "HALF", 1), (5, 6, "PM", _SQRT2 * _RQS3),
        (5, 7, "PZ", -_RQS3),
        (6, 0, "PM", -_I), (6, 1, "PZ", _SQRT2 * _RQS3),
        (6, 2, "PP", -_I * _RQS3), (6, 4, "PZ", -_I * _RQS3),
        (6, 5, "PP", _SQRT2 * _RQS3), (6, 6, "A", 1),
        (7, 1, "PM", -_RQS3), (7, 2, "PZ", -_I * _SQRT2 * _RQS3),
        (7, 3, "PP", -1), (7, 4, "PM", -_I * _SQRT2 * _RQS3),
        (7, 5, "PZ", -_RQS3), (7, 7, "A", 1),
    )
    sources = {**blocks, "DIFF": diff, "HALF": half}
    for row, col, source, factor in entries:
        rs = slice(row * n, (row + 1) * n)
        cs = slice(col * n, (col + 1) * n)
        h[rs, cs] += factor * sources[source]
    for band in range(8):
        sl = slice(band * n, (band + 1) * n)
        h[sl, sl] += np.diag(profile[:, 0 if band < 4 else 1 if band < 6 else 2])
    return h


def _derivative_blocks(kx: float, terms: Mapping[str, np.ndarray]) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray]]:
    n = terms["A0"].shape[0]
    gamma1 = np.diag(terms["gamma1"])
    gamma2 = np.diag(terms["gamma2"])
    gamma3 = np.diag(terms["gamma3"])
    p = np.diag(terms["P"])
    a = np.diag(terms["A0"])
    dx: dict[str, np.ndarray] = {
        "Q": _diag(-2.0 * kx * (gamma1 + gamma2)),
        "T": _diag(-2.0 * kx * (gamma1 - gamma2)),
        "S": 2.0 * _SQRT3 * terms["Sz"],
        "SC": 2.0 * _SQRT3 * terms["Sz"].T,
        "R": _diag(-2.0 * _SQRT3 * gamma2 * kx),
        "RC": _diag(-2.0 * _SQRT3 * gamma2 * kx),
        "PP": _diag(p * _RQS2),
        "PM": _diag(p * _RQS2),
        "PZ": np.zeros((n, n), complex),
        "A": _diag(2.0 * kx * a),
    }
    dy: dict[str, np.ndarray] = {
        "Q": np.zeros((n, n), complex),
        "T": np.zeros((n, n), complex),
        "S": -2.0j * _SQRT3 * terms["Sz"],
        "SC": 2.0j * _SQRT3 * terms["Sz"].T,
        "R": _diag(2.0j * _SQRT3 * gamma3 * kx),
        "RC": _diag(-2.0j * _SQRT3 * gamma3 * kx),
        "PP": _diag(1j * p * _RQS2),
        "PM": _diag(-1j * p * _RQS2),
        "PZ": np.zeros((n, n), complex),
        "A": np.zeros((n, n), complex),
    }
    return dx, dy


def _assemble_derivative(blocks: Mapping[str, np.ndarray], profile_shape: int) -> np.ndarray:
    profile = np.zeros((profile_shape, 3), dtype=float)
    return _assemble(blocks, profile)


def _canonicalize_eigenvectors(energies: np.ndarray, vectors: np.ndarray) -> np.ndarray:
    """Make selected vectors deterministic within numerically degenerate groups."""
    canonical = np.array(vectors, dtype=complex, copy=True)
    tie_breaker = np.arange(canonical.shape[0], dtype=float)
    start = 0
    while start < energies.size:
        stop = start + 1
        while stop < energies.size and abs(energies[stop] - energies[start]) <= DEGENERACY_TOLERANCE:
            stop += 1
        subspace = canonical[:, start:stop]
        if stop - start > 1:
            projected = subspace.conj().T @ (tie_breaker[:, None] * subspace)
            _, rotation = np.linalg.eigh((projected + projected.conj().T) / 2.0)
            subspace = subspace @ rotation
        for column in range(subspace.shape[1]):
            pivot = int(np.argmax(np.abs(subspace[:, column])))
            pivot_value = subspace[pivot, column]
            if abs(pivot_value) == 0.0:
                raise ValueError("selected eigenvector has no canonical phase pivot")
            subspace[:, column] *= np.conj(pivot_value) / abs(pivot_value)
        canonical[:, start:stop] = subspace
        start = stop
    return canonical


def _selected_eigenpairs(hamiltonian: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return the two highest VB and two lowest CB pairs in canonical order."""
    n = hamiltonian.shape[0] // 8
    first = 6 * n - 2
    last = 6 * n + 1
    if _dense_eigh is None:
        all_energies, all_vectors = np.linalg.eigh(hamiltonian)
        energies = all_energies[first : last + 1]
        vectors = all_vectors[:, first : last + 1]
    else:
        energies, vectors = _dense_eigh(
            hamiltonian, subset_by_index=(first, last), check_finite=True
        )
    return energies, _canonicalize_eigenvectors(energies, vectors)


def _evaluate_point(kx: float, profile: np.ndarray, terms: Mapping[str, np.ndarray]) -> tuple[list[list[float]], float]:
    """Evaluate one kx point; all inputs are read-only shared worker state."""

    blocks = _blocks(float(kx), terms)
    hamiltonian = _assemble(blocks, profile)
    if not np.allclose(hamiltonian, hamiltonian.conj().T, rtol=0.0, atol=2.0e-12):
        raise ValueError("independent Hamiltonian is not Hermitian")
    energies, vectors = _selected_eigenpairs(hamiltonian)
    vb_indices = np.arange(0, 2)
    cb_indices = np.arange(2, 4)
    dx_blocks, dy_blocks = _derivative_blocks(float(kx), terms)
    n = Z_GRID.size
    mx = _assemble_derivative(dx_blocks, n)
    my = _assemble_derivative(dy_blocks, n)
    mz = -1j * POSITION_DIFFERENCE * hamiltonian
    k_rows: list[list[float]] = []
    for vb_ordinal, vb_index in enumerate(vb_indices, start=1):
        for cb_ordinal, cb_index in enumerate(cb_indices, start=1):
            delta_e = float(energies[cb_index] - energies[vb_index])
            if not np.isfinite(delta_e) or delta_e <= 0.0:
                raise ValueError(f"non-positive transition energy at kx={kx}")
            valence = vectors[:, vb_index]
            conduction = vectors[:, cb_index]
            mx2 = abs(np.vdot(conduction, mx @ valence)) ** 2
            my2 = abs(np.vdot(conduction, my @ valence)) ** 2
            mz2 = abs(np.vdot(conduction, mz @ valence)) ** 2
            f_te = float((mx2 + my2) / (HBAR2_OVER_2M0 * delta_e))
            f_tm = float(mz2 / (HBAR2_OVER_2M0 * delta_e))
            row = [float(kx), float(vb_ordinal), float(cb_ordinal), delta_e, f_te, f_tm]
            if not np.all(np.isfinite(row)):
                raise ValueError(f"non-finite transition row at kx={kx}")
            k_rows.append(row)
    return k_rows, sum(row[4] for row in k_rows)


@dataclass(frozen=True)
class OracleResult:
    transitions: np.ndarray
    provenance: dict[str, object]
    quadrature: dict[str, float]


def _simpson_weights(points: np.ndarray) -> np.ndarray:
    if points.size < 3 or points.size % 2 == 0:
        raise ValueError("Simpson control grid must have an odd number of points")
    h = points[1] - points[0]
    if not np.allclose(np.diff(points), h, rtol=0.0, atol=1.0e-14):
        raise ValueError("Simpson control grid must be equally spaced")
    weights = np.ones(points.size)
    weights[1:-1:2] = 4.0
    weights[2:-1:2] = 2.0
    return weights * h / 3.0


def run_oracle(kx_grid: np.ndarray | None = None, jobs: int | None = None) -> OracleResult:
    points = KX_GRID.copy() if kx_grid is None else _validate_kx_grid(kx_grid)
    profile, terms = _profile_and_terms()
    if jobs is None:
        jobs = int(os.environ.get("QW_OPTICS_ORACLE_JOBS", "1"))
    if jobs < 1:
        raise ValueError("oracle jobs must be positive")
    jobs = min(jobs, points.size, MAX_ORACLE_JOBS)
    if jobs == 1:
        point_results = [_evaluate_point(float(kx), profile, terms) for kx in points]
    else:
        # executor.map preserves input order, so output rows remain exactly
        # grouped by the canonical kx grid regardless of worker completion.
        with ThreadPoolExecutor(max_workers=jobs) as executor:
            point_results = list(executor.map(
                lambda kx: _evaluate_point(float(kx), profile, terms), points
            ))
    rows = [row for point_rows, _ in point_results for row in point_rows]
    te_values = [te for _, te in point_results]
    transitions = np.asarray(rows, dtype=float)
    quadrature: dict[str, float] = {}
    if points.size == KX_GRID.size and np.allclose(points, KX_GRID, rtol=0.0, atol=1.0e-14):
        control_indices = np.searchsorted(points, KX_QUADRATURE_GRID)
        if np.any(control_indices >= points.size) or not np.allclose(
            points[control_indices], KX_QUADRATURE_GRID, rtol=0.0, atol=1.0e-14
        ):
            raise ValueError("quadrature control grid is not represented in the canonical kx grid")
        control_te = np.asarray(te_values)[control_indices]
        full_te = np.asarray(te_values)
        quadrature = {
            "I_TE_101": float(np.dot(_simpson_weights(points), full_te)),
            "I_TE_51": float(np.dot(_simpson_weights(points[control_indices]), control_te)),
        }
    return OracleResult(transitions, _provenance(points), quadrature)


def write_result(result: OracleResult, output_dir: Path) -> dict[str, Path]:
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    table_path = output_dir / "optical_oracle_transition_sweep.dat"
    provenance_path = output_dir / "optical_oracle_v1.json"
    np.savetxt(
        table_path,
        result.transitions,
        fmt=("%.17e", "%d", "%d", "%.17e", "%.17e", "%.17e"),
        header=TABLE_HEADER[2:],
        comments="# ",
    )
    provenance_path.write_text(json.dumps(result.provenance, indent=2, sort_keys=True) + "\n")
    return {"transition_table": table_path, "provenance": provenance_path}


def read_transition_table(
    path: Path,
    expected_kx_points: int | None = None,
    expected_kx_grid: np.ndarray | None = None,
) -> np.ndarray:
    path = Path(path)
    if not path.is_file():
        raise ValueError(f"missing transition table: {path}")
    try:
        header_lines = path.read_text(encoding="utf-8").splitlines()
    except (OSError, UnicodeError) as exc:
        raise ValueError(f"malformed transition table: {exc}") from exc
    if TABLE_HEADER not in header_lines:
        raise ValueError("transition table is missing the exact columns/units header")
    try:
        data = np.loadtxt(path, comments="#", ndmin=2)
    except (OSError, ValueError) as exc:
        raise ValueError(f"malformed transition table: {exc}") from exc
    if data.shape[1] != 6:
        raise ValueError("transition table must have exactly six columns")
    if expected_kx_grid is None:
        count = KX_GRID.size if expected_kx_points is None else int(expected_kx_points)
        if count <= 0:
            raise ValueError("expected kx point count must be positive")
        expected_kx = np.linspace(0.0, 0.1, count)
    else:
        expected_kx = _validate_kx_grid(expected_kx_grid)
        if expected_kx_points is not None and int(expected_kx_points) != expected_kx.size:
            raise ValueError("expected kx point count does not match expected kx grid")
    if data.shape[0] != expected_kx.size * 4:
        raise ValueError("transition table must contain exactly four rows per kx")
    if not np.all(np.isfinite(data)):
        raise ValueError("transition table contains non-finite values")
    if not np.all(data[:, 3] > 0.0):
        raise ValueError("transition table contains non-positive DeltaE")
    if not np.all(data[:, 4:] >= 0.0):
        raise ValueError("transition table contains negative oscillator strength")
    for index, kx in enumerate(expected_kx):
        block = data[4 * index : 4 * index + 4]
        if not np.isclose(block[0, 0], kx, rtol=0.0, atol=1.0e-12):
            raise ValueError("transition table kx grid is not canonical")
        if not np.allclose(block[:, 0], kx, rtol=0.0, atol=1.0e-12):
            raise ValueError("transition table rows are not grouped by kx")
        if not np.array_equal(block[:, 1:3].astype(int), np.array([[1, 1], [1, 2], [2, 1], [2, 2]])):
            raise ValueError("transition table state ordinals are not deterministic")
        if not np.allclose(block[:, 1:3], block[:, 1:3].astype(int), rtol=0.0, atol=0.0):
            raise ValueError("transition table state ordinals are not integral")
    return data


def read_provenance(
    path: Path, expected_kx_grid: np.ndarray | None = None
) -> dict[str, object]:
    path = Path(path)
    if not path.is_file():
        raise ValueError(f"missing provenance: {path}")
    try:
        payload = json.loads(path.read_text())
    except (OSError, json.JSONDecodeError) as exc:
        raise ValueError(f"malformed provenance: {exc}") from exc
    if not isinstance(payload, dict):
        raise ValueError("provenance must be a JSON object")
    expected_provenance = _provenance(KX_GRID if expected_kx_grid is None else expected_kx_grid)
    expected = set(expected_provenance)
    if set(payload) != expected:
        raise ValueError("provenance keys do not match the exact oracle contract")
    if payload["oracle_version"] != ORACLE_VERSION:
        raise ValueError("provenance oracle version mismatch")
    if payload["configuration_hash"] != expected_provenance["configuration_hash"]:
        raise ValueError("provenance configuration hash mismatch")
    if payload["parameter_source_hash"] != expected_provenance["parameter_source_hash"]:
        raise ValueError("provenance parameter-source hash mismatch")
    if payload["boundaries"] != expected_provenance["boundaries"]:
        raise ValueError("provenance boundary mismatch")
    if payload["grid"] != expected_provenance["grid"]:
        raise ValueError("provenance grid mismatch")
    if payload["formulas"] != expected_provenance["formulas"]:
        raise ValueError("provenance formula record mismatch")
    return payload


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=Path("output"))
    parser.add_argument("--jobs", type=int, default=None,
                        help="independent kx workers (default: QW_OPTICS_ORACLE_JOBS or 1)")
    args = parser.parse_args()
    result = run_oracle(jobs=args.jobs)
    paths = write_result(result, args.output_dir)
    read_transition_table(paths["transition_table"])
    read_provenance(paths["provenance"])
    print(f"wrote {paths['transition_table']} ({result.transitions.shape[0]} rows)")
    print(f"wrote {paths['provenance']}")
    if result.quadrature:
        print(json.dumps(result.quadrature, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
