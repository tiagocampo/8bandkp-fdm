#!/usr/bin/env python3
"""Independent bounded GaAs wire SP oracle with dense preflight and sparse runtime."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from contextlib import contextmanager, nullcontext
from functools import lru_cache
import hashlib
import importlib
import json
import multiprocessing
import os
import resource
import sys
import tempfile
import time
import zipfile
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable, Iterable, Mapping

import numpy as np


SCHEMA = "sp-wire-fixed-point-certificate-v1"
PREFLIGHT_SCHEMA = "sp-wire-preflight-v2"
ORACLE_VERSION = "wire-sp-oracle-v2"
EIGENPAIR_TOLERANCE = 1.0e-8
SPARSE_ENDPOINT_DELTA_EV = 1.0e-10
PREFLIGHT_BACKEND_ID = "scipy.linalg.eigh/evr"
RUNTIME_BACKEND_ID = "scipy.sparse.linalg.eigsh/shift-invert"
DIIS_ALGORITHM_ID = "constrained-nullspace-svd-v2"
DIIS_SVD_RCOND = 1.0e-12
DIIS_COEFFICIENT_NORM_LIMIT = 2.0
PREFLIGHT_PROGRESS_SCHEMA = "wire-sp-preflight-progress-v2"
PREFLIGHT_FRAGMENT_SCHEMA = "wire-sp-preflight-fragment-v2"
RUNTIME_PROGRESS_SCHEMA = "wire-sp-runtime-progress-v3"
RUNTIME_FRAGMENT_SCHEMA = "wire-sp-runtime-fragment-v3"
RITZ_ORDER_POLICY_ID = "pre-repair-stable-pair-sort-v1/order-insensitive-subspace"
RUNTIME_MAX_WORKERS = 16
# Conservative per-worker peak observed by the canonical 31² sparse run.
RUNTIME_OBSERVED_PEAK_RSS_BYTES = 2_179_500_000
RUNTIME_MEMORY_RESERVE_BYTES = 12 * 1024**3
RUNTIME_MEMORY_SAFETY_FACTOR = 1.30
RUNTIME_EXECUTION_HISTORY_LIMIT = 64
CANDIDATE_WINDOW_EV = (-1.75, 5.5)
PREFLIGHT_BASE_WINDOW_EV = (-2.25, 6.0)
KPAR_MAX_A_INV = 0.2
DEFAULT_PREFLIGHT_RECORD = (
    Path(__file__).resolve().parents[1] / "regression/data/wire_sp_preflight_v2.json"
)
FD_ORDER = 2
CONST_EVA2 = 3.8099820104685644
E_CHARGE_C = 1.602176634e-19
EPS0_C_V_NM = 8.8541878128e-21
PI = float(np.pi)
KB_EV_K = 8.617333262e-5
MATERIAL = {
    "name": "GaAs",
    "source": "Vurgaftman 2001",
    "meff": 0.067,
    "EP": 28.8,
    "Eg": 1.519,
    "deltaSO": 0.341,
    "gamma1": 6.98,
    "gamma2": 2.06,
    "gamma3": 2.93,
    "EV": -0.8,
    "EC": 0.719,
    "eps_r": 12.90,
}


def _canonical_json(value: object) -> bytes:
    return json.dumps(value, sort_keys=True, separators=(",", ":")).encode()


def _sha256(value: object) -> str:
    return "sha256:" + hashlib.sha256(_canonical_json(value)).hexdigest()


def _file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return "sha256:" + digest.hexdigest()


def _write_runtime_fragment(
    path: Path, metadata: Mapping[str, object], arrays: Mapping[str, np.ndarray],
) -> str:
    """Atomically publish one resumable runtime k-point fragment."""
    destination = Path(path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    encoded_metadata = json.dumps(dict(metadata), sort_keys=True, separators=(",", ":"))
    temporary_path: str | None = None
    try:
        with tempfile.NamedTemporaryFile(
            dir=destination.parent, prefix=f".{destination.name}.", suffix=".tmp", delete=False
        ) as stream:
            temporary_path = stream.name
            np.savez(
                stream,
                metadata=np.asarray(encoded_metadata),
                **{key: np.asarray(value) for key, value in arrays.items()},
            )
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(temporary_path, destination)
        temporary_path = None
        try:
            directory_fd = os.open(destination.parent, os.O_DIRECTORY)
        except OSError:
            directory_fd = None
        if directory_fd is not None:
            try:
                os.fsync(directory_fd)
            finally:
                os.close(directory_fd)
    finally:
        if temporary_path is not None:
            try:
                os.unlink(temporary_path)
            except FileNotFoundError:
                pass
    return _file_sha256(destination)


def _read_runtime_fragment(
    path: Path, *, expected_digest: str,
) -> tuple[dict[str, object], dict[str, np.ndarray]]:
    """Read one fragment only when its atomic-publish digest is still valid."""
    fragment = Path(path)
    try:
        actual_digest = _file_sha256(fragment)
    except OSError as exc:
        raise ValueError(f"runtime fragment is missing: {fragment}") from exc
    if actual_digest != expected_digest:
        raise ValueError(f"runtime fragment digest mismatch: {fragment}")
    try:
        with np.load(fragment, allow_pickle=False) as archive:
            raw_metadata = np.asarray(archive["metadata"])
            metadata = json.loads(str(raw_metadata.item()))
            arrays = {
                key: np.asarray(archive[key]).copy()
                for key in archive.files if key != "metadata"
            }
    except (OSError, KeyError, TypeError, ValueError, json.JSONDecodeError, zipfile.BadZipFile) as exc:
        raise ValueError(f"runtime fragment is malformed: {fragment}") from exc
    if not isinstance(metadata, dict):
        raise ValueError(f"runtime fragment metadata is malformed: {fragment}")
    return metadata, arrays


def _write_json_atomic(path: Path, payload: Mapping[str, object]) -> None:
    """Atomically publish small runtime progress metadata."""
    destination = Path(path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary_path: str | None = None
    try:
        with tempfile.NamedTemporaryFile(
            dir=destination.parent, prefix=f".{destination.name}.", suffix=".tmp", mode="w",
            encoding="utf-8", delete=False,
        ) as stream:
            temporary_path = stream.name
            json.dump(dict(payload), stream, sort_keys=True, separators=(",", ":"), allow_nan=False)
            stream.write("\n")
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(temporary_path, destination)
        temporary_path = None
    finally:
        if temporary_path is not None:
            try:
                os.unlink(temporary_path)
            except FileNotFoundError:
                pass


def _runtime_fragment_arrays(candidates: list[Candidate]) -> dict[str, np.ndarray]:
    return {
        "energies": np.asarray([candidate.energy for candidate in candidates], dtype=float),
        "cb_weights": np.asarray([candidate.cb_weight for candidate in candidates], dtype=float),
        "vb_weights": np.asarray([candidate.vb_weight for candidate in candidates], dtype=float),
        "ordinals": np.asarray([candidate.ordinal for candidate in candidates], dtype=int),
        "manifolds": np.asarray([candidate.manifold for candidate in candidates], dtype="U2"),
        "vectors": np.column_stack([candidate.vector for candidate in candidates]),
    }


def _candidates_from_runtime_fragment(
    metadata: Mapping[str, object], arrays: Mapping[str, np.ndarray],
    *, expected_metadata: Mapping[str, object], config: WireSPConfig,
) -> tuple[list[Candidate], list[Candidate]]:
    if dict(metadata) != dict(expected_metadata):
        raise ValueError("runtime fragment metadata is stale or mismatched")
    required = {"energies", "cb_weights", "vb_weights", "ordinals", "manifolds", "vectors"}
    if set(arrays) != required:
        raise ValueError("runtime fragment arrays are incomplete")
    energies = np.asarray(arrays["energies"], dtype=float)
    cb_weights = np.asarray(arrays["cb_weights"], dtype=float)
    vb_weights = np.asarray(arrays["vb_weights"], dtype=float)
    ordinals = np.asarray(arrays["ordinals"], dtype=int)
    manifolds = np.asarray(arrays["manifolds"])
    vectors = np.asarray(arrays["vectors"], dtype=complex)
    candidates = classify_candidates(energies, vectors)
    if cb_weights.shape != energies.shape or vb_weights.shape != energies.shape or \
            ordinals.shape != energies.shape or manifolds.shape != energies.shape or \
            not np.allclose(cb_weights, [candidate.cb_weight for candidate in candidates], rtol=0.0, atol=0.0) or \
            not np.allclose(vb_weights, [candidate.vb_weight for candidate in candidates], rtol=0.0, atol=0.0) or \
            not np.array_equal(ordinals, [candidate.ordinal for candidate in candidates]) or \
            not np.array_equal(manifolds.astype(str), [candidate.manifold for candidate in candidates]):
        raise ValueError("runtime fragment candidate metadata is inconsistent")
    return candidates, select_states(candidates, config.num_cb, config.num_vb)


def _runtime_progress_path(checkpoint_dir: Path, grid_size: int) -> Path:
    return Path(checkpoint_dir) / f"grid_{grid_size}.progress.json"


def _preflight_progress_path(checkpoint_dir: Path, grid_size: int) -> Path:
    return Path(checkpoint_dir) / f"preflight_grid_{grid_size}.progress.json"


@contextmanager
def _runtime_checkpoint_lock(checkpoint_dir: Path | None) -> Iterable[None]:
    """Serialize top-level writers sharing a resumable checkpoint directory."""
    if checkpoint_dir is None:
        yield
        return
    try:
        import fcntl
    except (ImportError, ModuleNotFoundError):
        fcntl = None
    lock_path = Path(checkpoint_dir) / ".wire-sp-oracle.lock"
    Path(checkpoint_dir).mkdir(parents=True, exist_ok=True)
    with lock_path.open("a+", encoding="utf-8") as stream:
        if fcntl is not None:
            try:
                fcntl.flock(stream.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
            except OSError as exc:
                raise ValueError(f"wire runtime checkpoint is already active: {lock_path}") from exc
        try:
            yield
        finally:
            if fcntl is not None:
                fcntl.flock(stream.fileno(), fcntl.LOCK_UN)


def _runtime_fragment_path(
    checkpoint_dir: Path, grid_size: int, iteration: int, k_index: int,
) -> Path:
    return Path(checkpoint_dir) / f"grid_{grid_size}_iteration_{iteration:03d}_k_{k_index + 1:03d}.npz"


def _preflight_fragment_path(checkpoint_dir: Path, grid_size: int, k_index: int) -> Path:
    return Path(checkpoint_dir) / f"preflight_grid_{grid_size}_k_{k_index + 1:03d}.npz"


def _runtime_progress_payload(
    config: WireSPConfig, grid_size: int, iteration: int, potential: np.ndarray,
    history: list[np.ndarray], residuals: list[np.ndarray], completed_k: Mapping[int, str],
    *, runtime_backend: str, stage: str = "iteration", stage_status: str = "idle",
    k_index: int | None = None, fixed_point_iteration: int | None = None,
    converged: bool | None = None, potential_change_eV: float | None = None,
    mixer_history: Iterable[Mapping[str, object]] = (),
    runtime_execution: Mapping[str, object] | None = None,
) -> dict[str, object]:
    solver_identity = RUNTIME_BACKEND_ID if runtime_backend == "sparse" else "numpy.linalg.eigh"
    payload: dict[str, object] = {
        "schema": RUNTIME_PROGRESS_SCHEMA,
        "configuration_hash": _sha256(config.as_dict()),
        "grid_size": int(grid_size),
        "runtime_backend": runtime_backend,
        "solver_identity": solver_identity,
        "backend_identity": _runtime_backend_identity(config, runtime_backend),
        "diis_algorithm": DIIS_ALGORITHM_ID,
        "iteration": int(iteration),
        "stage": stage,
        "stage_status": stage_status,
        "k_index": None if k_index is None else int(k_index),
        "potential_hash": _sha256(np.asarray(potential, dtype=float).tolist()),
        "potential_eV": np.asarray(potential, dtype=float).tolist(),
        "history": [np.asarray(value, dtype=float).tolist() for value in history],
        "residuals": [np.asarray(value, dtype=float).tolist() for value in residuals],
        "mixer_history": [dict(record) for record in mixer_history],
        "runtime_execution": _runtime_execution_payload(runtime_execution),
        "completed_k": [
            {"k_index": int(index), "sha256": digest}
            for index, digest in sorted(completed_k.items())
        ],
    }
    if fixed_point_iteration is not None:
        payload["fixed_point_iteration"] = int(fixed_point_iteration)
    if converged is not None:
        payload["converged"] = bool(converged)
    if potential_change_eV is not None:
        payload["potential_change_eV"] = float(potential_change_eV)
    return payload


def _runtime_execution_summary(
    execution: Mapping[str, object], *, fallback_iteration: int | None = None,
) -> dict[str, object] | None:
    """Extract one flat, JSON-safe execution summary from a runtime snapshot."""
    if not isinstance(execution, Mapping):
        return None
    summary: dict[str, object] = {}
    iteration = execution.get("iteration", fallback_iteration)
    if isinstance(iteration, int) and not isinstance(iteration, bool):
        summary["iteration"] = int(iteration)
    for key in (
        "stage", "workers", "blas_threads", "mode", "remaining_kpoints", "available_cpu",
        "mem_available_bytes", "memory_reserve_bytes", "memory_safety_factor",
        "measured_peak_rss_bytes", "iteration_wall_time_s",
    ):
        value = execution.get(key)
        if isinstance(value, (str, int, float)) and not isinstance(value, bool):
            summary[key] = value
    observations = execution.get("worker_observations", ())
    if isinstance(observations, list):
        valid_observations = [
            item for item in observations
            if isinstance(item, Mapping)
            and isinstance(item.get("k_index"), int)
            and isinstance(item.get("wall_time_s"), (int, float))
            and isinstance(item.get("peak_rss_bytes"), (int, float))
        ]
        summary["observed_kpoints"] = len(valid_observations)
        if valid_observations:
            summary["observed_peak_rss_bytes"] = max(
                int(item["peak_rss_bytes"]) for item in valid_observations
            )
    return summary or None


def _compact_runtime_execution_history(raw_history: object) -> list[dict[str, object]]:
    """Flatten legacy recursive history and retain only bounded summaries."""
    if not isinstance(raw_history, list):
        raise ValueError("runtime execution history is malformed")
    compact: list[dict[str, object]] = []
    for index, value in enumerate(raw_history, 1):
        summary = _runtime_execution_summary(value, fallback_iteration=index)
        if summary is not None:
            compact.append(summary)
    return compact[-RUNTIME_EXECUTION_HISTORY_LIMIT:]


def _runtime_execution_payload(runtime_execution: Mapping[str, object] | None) -> dict[str, object]:
    """Publish policy plus current observations without recursive history copies."""
    if runtime_execution is None:
        return {}
    if not isinstance(runtime_execution, Mapping):
        raise ValueError("runtime execution policy is malformed")
    payload: dict[str, object] = {}
    for key in (
        "iteration", "stage", "workers", "blas_threads", "mode", "remaining_kpoints",
        "available_cpu", "mem_available_bytes", "memory_reserve_bytes",
        "memory_safety_factor", "measured_peak_rss_bytes", "iteration_wall_time_s",
        "observed_kpoints", "observed_peak_rss_bytes",
    ):
        if key in runtime_execution:
            payload[key] = runtime_execution[key]
    observations = runtime_execution.get("worker_observations")
    if isinstance(observations, list):
        payload["worker_observations"] = [
            dict(item) for item in observations if isinstance(item, Mapping)
        ]
    if "iterations" in runtime_execution:
        payload["iterations"] = _compact_runtime_execution_history(
            runtime_execution["iterations"]
        )
    return payload


def _validate_measured_peak_rss(measured_peak_rss_bytes: object) -> int:
    if isinstance(measured_peak_rss_bytes, bool) or not isinstance(measured_peak_rss_bytes, int) or \
            measured_peak_rss_bytes <= 0:
        raise ValueError("wire runtime measured RSS is malformed")
    if measured_peak_rss_bytes < RUNTIME_OBSERVED_PEAK_RSS_BYTES:
        raise ValueError("wire runtime measured RSS is below the historical peak")
    return measured_peak_rss_bytes


@dataclass(frozen=True)
class WireSPConfig:
    width_A: float = 55.0
    height_A: float = 55.0
    grid_sizes: tuple[int, ...] = (11, 21, 31)
    fd_order: int = FD_ORDER
    candidate_window_eV: tuple[float, float] = CANDIDATE_WINDOW_EV
    potential_bounds_eV: tuple[float, float] = (-0.5, 0.5)
    preflight_offsets_eV: tuple[float, ...] = (-0.5, 0.0, 0.5)
    kpar_points: int = 41
    # None represents an absent bound and uses the certificate default.  An
    # explicitly supplied value is still validated rather than silently
    # clipped to the bounded certificate sweep.
    kpar_max_A_inv: float | None = None
    max_iterations: int = 100
    tolerance_eV: float = 1.0e-8
    mixing_alpha: float = 0.3
    diis_history: int = 7
    temperature_K: float = 300.0
    fermi_mode: str = "charge_neutrality"
    num_cb: int = 4
    num_vb: int = 8
    dielectric: float = MATERIAL["eps_r"]

    def __post_init__(self) -> None:
        try:
            grid_sizes = tuple(self.grid_sizes)
        except TypeError as exc:
            raise ValueError("wire grids must be an iterable of integers") from exc
        if any(isinstance(n, (bool, np.bool_)) or not isinstance(n, (int, np.integer)) for n in grid_sizes):
            raise ValueError("wire grid sizes must be integers")
        object.__setattr__(self, "grid_sizes", tuple(int(n) for n in grid_sizes))
        for name in ("fd_order", "kpar_points", "max_iterations", "diis_history", "num_cb", "num_vb"):
            value = getattr(self, name)
            if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)):
                raise ValueError(f"wire {name} must be an integer")
        if self.kpar_max_A_inv is None:
            object.__setattr__(self, "kpar_max_A_inv", KPAR_MAX_A_INV)
        for name in ("width_A", "height_A", "kpar_max_A_inv", "tolerance_eV", "mixing_alpha", "temperature_K", "dielectric"):
            value = getattr(self, name)
            if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, float, np.number)) or not np.isfinite(value):
                raise ValueError(f"wire {name} must be finite")
        if self.width_A != 55.0 or self.height_A != 55.0:
            raise ValueError("wire rectangle must be exactly 55 Angstrom by 55 Angstrom")
        if self.fd_order != 2:
            raise ValueError("wire oracle requires FDorder 2")
        if self.candidate_window_eV != CANDIDATE_WINDOW_EV:
            raise ValueError("wire candidate window must be [-1.75, 5.5] eV")
        if self.potential_bounds_eV != (-0.5, 0.5):
            raise ValueError("wire potential bounds must be [-0.5, 0.5] eV")
        if self.preflight_offsets_eV != (-0.5, 0.0, 0.5):
            raise ValueError("wire preflight offsets must be -0.5, 0, and +0.5 eV")
        if self.fermi_mode != "charge_neutrality":
            raise ValueError("wire oracle requires charge-neutrality occupation")
        if self.kpar_max_A_inv <= 0.0 or self.kpar_max_A_inv > KPAR_MAX_A_INV:
            raise ValueError("wire k_parallel maximum must be in (0, 0.2] A^-1")
        if self.kpar_points < 3 or self.kpar_points % 2 == 0:
            raise ValueError("k_parallel quadrature requires an odd number of points >= 3")
        if not self.grid_sizes or any(n < 3 or n % 2 == 0 for n in self.grid_sizes):
            raise ValueError("wire grids must be non-empty odd sizes >= 3")
        if self.max_iterations < 1 or self.diis_history < 1:
            raise ValueError("iteration and DIIS history controls must be positive")
        if not 0.0 < self.mixing_alpha <= 1.0 or self.tolerance_eV <= 0.0:
            raise ValueError("mixing alpha and tolerance must be positive")
        if self.dielectric <= 0.0:
            raise ValueError("wire dielectric must be positive")
        if self.temperature_K <= 0.0 or self.num_cb != 4 or self.num_vb != 8:
            raise ValueError("wire selection and temperature controls are fixed")

    @property
    def schema(self) -> str:
        return SCHEMA

    @property
    def kpar_values(self) -> np.ndarray:
        return np.linspace(0.0, self.kpar_max_A_inv, self.kpar_points)

    @property
    def kpar_weights(self) -> np.ndarray:
        return simpson_grid(self.kpar_points, self.kpar_max_A_inv)[1]

    def as_dict(self) -> dict[str, object]:
        return {
            "width_A": self.width_A,
            "height_A": self.height_A,
            "grid_sizes": list(self.grid_sizes),
            "fd_order": self.fd_order,
            "candidate_window_eV": list(self.candidate_window_eV),
            "potential_bounds_eV": list(self.potential_bounds_eV),
            "preflight_offsets_eV": list(self.preflight_offsets_eV),
            "kpar_points": self.kpar_points,
            "kpar_max_A_inv": self.kpar_max_A_inv,
            "max_iterations": self.max_iterations,
            "tolerance_eV": self.tolerance_eV,
            "mixing_alpha": self.mixing_alpha,
            "diis_history": self.diis_history,
            "temperature_K": self.temperature_K,
            "fermi_mode": self.fermi_mode,
            "num_cb": self.num_cb,
            "num_vb": self.num_vb,
            "dielectric": self.dielectric,
        }


def estimate_dense_execution(config: WireSPConfig) -> dict[str, int]:
    """Estimate canonical interval-solve work without allocating arrays.

    Only the preflight uses dense LAPACK.  Canonical fixed-point iterations use
    the independent sparse shift-invert runtime, but the total solve bound is
    retained here because it is the explicit opt-in guard's audit summary.
    """
    maximum_grid = max(config.grid_sizes)
    dimension = 8 * maximum_grid * maximum_grid
    preflight_dense_solves = len(config.grid_sizes) * config.kpar_points
    runtime_sparse_solves = len(config.grid_sizes) * (config.max_iterations + 1) * config.kpar_points
    return {
        "max_dense_dimension": dimension,
        "max_dense_matrix_bytes": 16 * dimension * dimension,
        "preflight_dense_solves": preflight_dense_solves,
        "runtime_sparse_solves": runtime_sparse_solves,
        "eigensolve_count_upper_bound": preflight_dense_solves + runtime_sparse_solves,
    }


def cell_center_coordinates(n: int, width_A: float, height_A: float) -> tuple[np.ndarray, np.ndarray]:
    if n < 3 or n % 2 == 0 or width_A <= 0.0 or height_A <= 0.0:
        raise ValueError("cell-centered wire grid must be odd and at least 3 points")
    dx, dy = width_A / n, height_A / n
    x = -width_A / 2.0 + (np.arange(n, dtype=float) + 0.5) * dx
    y = -height_A / 2.0 + (np.arange(n, dtype=float) + 0.5) * dy
    return x, y


def dirichlet_second_derivative(n: int, spacing_A: float) -> np.ndarray:
    if n < 3 or spacing_A <= 0.0:
        raise ValueError("second-derivative grid is invalid")
    result = np.zeros((n, n), dtype=float)
    diagonal = -2.0 / spacing_A**2
    np.fill_diagonal(result, diagonal)
    result[0, 0] = result[-1, -1] = -3.0 / spacing_A**2
    indices = np.arange(n - 1)
    result[indices, indices + 1] = 1.0 / spacing_A**2
    result[indices + 1, indices] = 1.0 / spacing_A**2
    return result


def dirichlet_first_derivative(n: int, spacing_A: float) -> np.ndarray:
    if n < 3 or spacing_A <= 0.0:
        raise ValueError("first-derivative grid is invalid")
    result = np.zeros((n, n), dtype=float)
    indices = np.arange(1, n - 1)
    result[indices, indices - 1] = -0.5 / spacing_A
    result[indices, indices + 1] = 0.5 / spacing_A
    result[0, 0], result[0, 1] = 0.5 / spacing_A, 0.5 / spacing_A
    result[-1, -2], result[-1, -1] = -0.5 / spacing_A, -0.5 / spacing_A
    return result


def simpson_grid(points: int, maximum: float) -> tuple[np.ndarray, np.ndarray]:
    if points < 3 or points % 2 == 0 or maximum <= 0.0:
        raise ValueError("Simpson grid requires an odd number of points >= 3")
    values = np.linspace(0.0, maximum, points)
    weights = np.ones(points, dtype=float)
    weights[1:-1:2] = 4.0
    weights[2:-1:2] = 2.0
    return values, weights * (maximum / (points - 1)) / 3.0


def fermi_dirac(energy_eV: np.ndarray | float, mu_eV: float, temperature_K: float) -> np.ndarray:
    if temperature_K <= 0.0:
        raise ValueError("temperature must be positive")
    x = (np.asarray(energy_eV, dtype=float) - mu_eV) / (KB_EV_K * temperature_K)
    return np.where(x > 40.0, np.exp(-x), 1.0 / (1.0 + np.exp(np.clip(x, -700.0, 40.0))))


@lru_cache(maxsize=8)
def _wire_spatial_operators(
    grid_size: int, width_A: float, height_A: float,
) -> tuple[np.ndarray, ...]:
    """Build the read-only FD operators shared by every k_parallel solve."""
    n = int(grid_size)
    dx, dy = float(width_A) / n, float(height_A) / n
    identity_1d_x, identity_1d_y = np.eye(n), np.eye(n)
    d2x = dirichlet_second_derivative(n, dx)
    d2y = dirichlet_second_derivative(n, dy)
    d1x = dirichlet_first_derivative(n, dx)
    d1y = dirichlet_first_derivative(n, dy)
    operators = (
        np.kron(d2x, identity_1d_y),
        np.kron(identity_1d_x, d2y),
        np.kron(d1x, identity_1d_y),
        np.kron(identity_1d_x, d1y),
    )
    lap_x, lap_y, grad_x, grad_y = operators
    cached = operators + (grad_y @ grad_x, np.eye(n * n, dtype=complex))
    for operator in cached:
        operator.setflags(write=False)
    return cached


def wire_kp_terms(
    grid_size: int, kpar_A_inv: float, config: WireSPConfig | None = None
) -> dict[str, np.ndarray]:
    """Return the standard Q/T/S/R/Kane spatial blocks for a wire point."""

    config = WireSPConfig() if config is None else config
    n = int(grid_size)
    if n < 3 or n % 2 == 0:
        raise ValueError("wire grid must be odd and at least 3 points")
    lap_x, lap_y, grad_x, grad_y, cross, identity = _wire_spatial_operators(
        n, config.width_A, config.height_A
    )
    laplacian = lap_x + lap_y
    g1 = MATERIAL["gamma1"] * CONST_EVA2
    g2 = MATERIAL["gamma2"] * CONST_EVA2
    g3 = MATERIAL["gamma3"] * CONST_EVA2
    kz2 = float(kpar_A_inv) ** 2
    kp7 = -((g1 - 2.0 * g2) * laplacian)
    kp8 = -((g1 + 2.0 * g2) * laplacian)
    q = -(0.25 * kp7 + 0.75 * kp8 + (g1 - 2.0 * g2) * kz2 * identity)
    t = -(0.75 * kp7 + 0.25 * kp8 + (g1 + 2.0 * g2) * kz2 * identity)
    s = 2.0 * np.sqrt(3.0) * kpar_A_inv * g3 * (grad_x - 1j * grad_y)
    r = -np.sqrt(3.0) * (
        (-g2 * lap_x + g2 * lap_y) + 2j * g3 * cross + g2 * kz2 * identity
    )
    p = float(np.sqrt(MATERIAL["EP"] * CONST_EVA2))
    pp = p * (-1j * grad_x + grad_y) / np.sqrt(2.0)
    a = (CONST_EVA2 / MATERIAL["meff"]) * (-laplacian + kz2 * identity)
    return {
        "Q": q.astype(complex),
        "T": t.astype(complex),
        "S": s.astype(complex),
        "SC": s.conj().T,
        "R": r.astype(complex),
        "RC": r.conj().T,
        "PP": pp.astype(complex),
        "PM": pp.conj().T,
        "PZ": (p * kpar_A_inv * identity).astype(complex),
        "A": a.astype(complex),
    }


def _wire_block_entries() -> tuple[tuple[int, int, str, complex], ...]:
    return (
        (0, 0, "Q", 1), (0, 1, "SC", 1), (0, 2, "RC", 1),
        (0, 4, "SC", -1j / np.sqrt(2.0)), (0, 5, "RC", 1j * np.sqrt(2.0)),
        (0, 6, "PP", 1j),
        (1, 0, "S", 1), (1, 1, "T", 1), (1, 3, "RC", 1),
        (1, 4, "DIFF", 1j / np.sqrt(2.0)),
        (1, 5, "SC", -1j * np.sqrt(3.0 / 2.0)),
        (1, 6, "PZ", np.sqrt(2.0 / 3.0)), (1, 7, "PP", -1.0 / np.sqrt(3.0)),
        (2, 0, "R", 1), (2, 2, "T", 1), (2, 3, "SC", -1),
        (2, 4, "S", 1j * np.sqrt(3.0 / 2.0)),
        (2, 5, "DIFF", 1j / np.sqrt(2.0)),
        (2, 6, "PM", 1j / np.sqrt(3.0)), (2, 7, "PZ", 1j * np.sqrt(2.0 / 3.0)),
        (3, 1, "R", 1), (3, 2, "S", -1), (3, 3, "Q", 1),
        (3, 4, "R", 1j * np.sqrt(2.0)), (3, 5, "S", 1j / np.sqrt(2.0)),
        (3, 7, "PM", -1),
        (4, 0, "S", 1j / np.sqrt(2.0)), (4, 1, "DIFF", -1j / np.sqrt(2.0)),
        (4, 2, "SC", -1j * np.sqrt(3.0 / 2.0)), (4, 3, "RC", -1j * np.sqrt(2.0)),
        (4, 4, "HALF", 1), (4, 6, "PZ", 1j / np.sqrt(3.0)),
        (4, 7, "PP", 1j * np.sqrt(2.0 / 3.0)),
        (5, 0, "R", -1j * np.sqrt(2.0)), (5, 1, "S", 1j * np.sqrt(3.0 / 2.0)),
        (5, 2, "DIFF", -1j / np.sqrt(2.0)), (5, 3, "SC", -1j / np.sqrt(2.0)),
        (5, 5, "HALF", 1), (5, 6, "PM", np.sqrt(2.0 / 3.0)),
        (5, 7, "PZ", -1.0 / np.sqrt(3.0)),
        (6, 0, "PM", -1j), (6, 1, "PZ", np.sqrt(2.0 / 3.0)),
        (6, 2, "PP", -1j / np.sqrt(3.0)), (6, 4, "PZ", -1j / np.sqrt(3.0)),
        (6, 5, "PP", np.sqrt(2.0 / 3.0)), (6, 6, "A", 1),
        (7, 1, "PM", -1.0 / np.sqrt(3.0)), (7, 2, "PZ", -1j * np.sqrt(2.0 / 3.0)),
        (7, 3, "PP", -1), (7, 4, "PM", -1j * np.sqrt(2.0 / 3.0)),
        (7, 5, "PZ", -1.0 / np.sqrt(3.0)), (7, 7, "A", 1),
    )


def assemble_hamiltonian(
    grid_size: int, kpar_A_inv: float, potential_eV: np.ndarray | None = None,
    config: WireSPConfig | None = None,
) -> np.ndarray:
    """Assemble an independent dense 8-band envelope Hamiltonian."""

    config = WireSPConfig() if config is None else config
    n = int(grid_size)
    if n not in config.grid_sizes and n < 3:
        raise ValueError("grid size is not supported")
    ngrid = n * n
    if potential_eV is None:
        potential = np.zeros((n, n), dtype=float)
    else:
        potential = np.asarray(potential_eV, dtype=float)
        if potential.shape != (n, n) or not np.all(np.isfinite(potential)):
            raise ValueError("wire potential shape or finiteness is invalid")
    identity = np.eye(ngrid, dtype=complex)
    terms = wire_kp_terms(n, kpar_A_inv, config)
    h = np.zeros((8 * ngrid, 8 * ngrid), dtype=complex)
    diff, half = terms["Q"] - terms["T"], 0.5 * (terms["Q"] + terms["T"])
    entries = _wire_block_entries()
    sources = {**terms, "DIFF": diff, "HALF": half}
    for row, col, source, factor in entries:
        rs = slice(row * ngrid, (row + 1) * ngrid)
        cs = slice(col * ngrid, (col + 1) * ngrid)
        h[rs, cs] += factor * sources[source]
    profile = (MATERIAL["EV"], MATERIAL["EV"] - MATERIAL["deltaSO"], MATERIAL["EC"])
    for band in range(8):
        sl = slice(band * ngrid, (band + 1) * ngrid)
        base = profile[0 if band < 4 else 1 if band < 6 else 2]
        h[sl, sl] += np.diag((base - potential.reshape(-1)).astype(complex))
    if not np.allclose(h, h.conj().T, rtol=0.0, atol=2.0e-11):
        raise ValueError("independent wire Hamiltonian is not Hermitian")
    return h


def _load_scipy_sparse() -> Any:
    try:
        return importlib.import_module("scipy.sparse")
    except (ImportError, ModuleNotFoundError) as exc:
        raise RuntimeError(
            "SciPy sparse is required for canonical wire runtime evidence; "
            "there is no dense runtime fallback"
        ) from exc


def _load_scipy_sparse_linalg() -> Any:
    try:
        return importlib.import_module("scipy.sparse.linalg")
    except (ImportError, ModuleNotFoundError) as exc:
        raise RuntimeError(
            "SciPy sparse.linalg is required for canonical wire runtime evidence; "
            "there is no dense runtime fallback"
        ) from exc


@lru_cache(maxsize=8)
def _sparse_wire_spatial_operators(
    grid_size: int, width_A: float, height_A: float,
) -> tuple[Any, ...]:
    sparse = _load_scipy_sparse()
    n = int(grid_size)
    dx, dy = float(width_A) / n, float(height_A) / n
    identity = sparse.eye(n, format="csr", dtype=complex)
    d2x = sparse.csr_matrix(dirichlet_second_derivative(n, dx))
    d2y = sparse.csr_matrix(dirichlet_second_derivative(n, dy))
    d1x = sparse.csr_matrix(dirichlet_first_derivative(n, dx))
    d1y = sparse.csr_matrix(dirichlet_first_derivative(n, dy))
    operators = (
        sparse.kron(d2x, identity, format="csr"),
        sparse.kron(identity, d2y, format="csr"),
        sparse.kron(d1x, identity, format="csr"),
        sparse.kron(identity, d1y, format="csr"),
    )
    lap_x, lap_y, grad_x, grad_y = operators
    return operators + (grad_y @ grad_x, sparse.eye(n * n, format="csr", dtype=complex))


def _sparse_wire_kp_terms(
    grid_size: int, kpar_A_inv: float, config: WireSPConfig,
) -> dict[str, Any]:
    sparse = _load_scipy_sparse()
    n = int(grid_size)
    lap_x, lap_y, grad_x, grad_y, cross, identity = _sparse_wire_spatial_operators(
        n, config.width_A, config.height_A
    )
    laplacian = lap_x + lap_y
    g1 = MATERIAL["gamma1"] * CONST_EVA2
    g2 = MATERIAL["gamma2"] * CONST_EVA2
    g3 = MATERIAL["gamma3"] * CONST_EVA2
    kz2 = float(kpar_A_inv) ** 2
    kp7 = -((g1 - 2.0 * g2) * laplacian)
    kp8 = -((g1 + 2.0 * g2) * laplacian)
    q = -(0.25 * kp7 + 0.75 * kp8 + (g1 - 2.0 * g2) * kz2 * identity)
    t = -(0.75 * kp7 + 0.25 * kp8 + (g1 + 2.0 * g2) * kz2 * identity)
    s = 2.0 * np.sqrt(3.0) * kpar_A_inv * g3 * (grad_x - 1j * grad_y)
    r = -np.sqrt(3.0) * (
        (-g2 * lap_x + g2 * lap_y) + 2j * g3 * cross + g2 * kz2 * identity
    )
    p = float(np.sqrt(MATERIAL["EP"] * CONST_EVA2))
    pp = p * (-1j * grad_x + grad_y) / np.sqrt(2.0)
    a = (CONST_EVA2 / MATERIAL["meff"]) * (-laplacian + kz2 * identity)
    return {
        "Q": q.astype(complex), "T": t.astype(complex), "S": s.astype(complex),
        "SC": s.conj().T, "R": r.astype(complex), "RC": r.conj().T,
        "PP": pp.astype(complex), "PM": pp.conj().T,
        "PZ": (p * kpar_A_inv * identity).astype(complex), "A": a.astype(complex),
    }


def _assemble_sparse_hamiltonian(
    grid_size: int, kpar_A_inv: float, potential_eV: np.ndarray | None = None,
    config: WireSPConfig | None = None,
) -> Any:
    """Build the independent wire Hamiltonian as strict sorted complex CSR."""
    sparse = _load_scipy_sparse()
    config = WireSPConfig() if config is None else config
    n = int(grid_size)
    if n < 3 or n % 2 == 0:
        raise ValueError("wire sparse grid is invalid")
    potential = np.zeros((n, n), dtype=float) if potential_eV is None else np.asarray(potential_eV, dtype=float)
    if potential.shape != (n, n) or not np.all(np.isfinite(potential)):
        raise ValueError("wire sparse potential shape or finiteness is invalid")
    terms = _sparse_wire_kp_terms(n, kpar_A_inv, config)
    sources = {**terms, "DIFF": terms["Q"] - terms["T"], "HALF": 0.5 * (terms["Q"] + terms["T"])}
    blocks: list[list[Any | None]] = [[None for _ in range(8)] for _ in range(8)]
    for row, col, source, factor in _wire_block_entries():
        value = factor * sources[source]
        blocks[row][col] = value if blocks[row][col] is None else blocks[row][col] + value
    profile = (MATERIAL["EV"], MATERIAL["EV"] - MATERIAL["deltaSO"], MATERIAL["EC"])
    potential_flat = potential.reshape(-1)
    for band in range(8):
        base = profile[0 if band < 4 else 1 if band < 6 else 2]
        diagonal = sparse.diags(base - potential_flat, format="csr", dtype=complex)
        blocks[band][band] = diagonal if blocks[band][band] is None else blocks[band][band] + diagonal
    matrix = sparse.bmat(blocks, format="csr", dtype=complex)
    matrix.sum_duplicates()
    matrix.eliminate_zeros()
    matrix.sort_indices()
    if matrix.shape != (8 * n * n, 8 * n * n) or not matrix.has_sorted_indices:
        raise ValueError("wire sparse Hamiltonian shape or CSR ordering is invalid")
    if not np.all(np.isfinite(matrix.data)) or np.any(matrix.data == 0.0):
        raise ValueError("wire sparse Hamiltonian has non-finite or explicit-zero entries")
    hermitian_error = matrix - matrix.getH()
    if hermitian_error.nnz and float(np.max(np.abs(hermitian_error.data))) > 2.0e-11:
        raise ValueError("wire sparse Hamiltonian is not Hermitian")
    return matrix


def resolve_eigensolver(requested: str, *, diagnostic: bool) -> str:
    if requested not in ("auto", "numpy", "scipy"):
        raise ValueError("eigensolver must be auto, numpy, or scipy")
    if requested == "auto":
        return "numpy" if diagnostic else "scipy"
    if requested == "scipy" and diagnostic:
        raise ValueError(
            "diagnostic wire runs require eigensolver=numpy; "
            "use --diagnostic --eigensolver numpy"
        )
    if requested == "numpy" and not diagnostic:
        raise ValueError("canonical wire evidence requires eigensolver=scipy")
    return requested


def _load_scipy_linalg() -> Any:
    try:
        return importlib.import_module("scipy.linalg")
    except (ImportError, ModuleNotFoundError) as exc:
        raise RuntimeError(
            "SciPy is required for canonical wire evidence; "
            "use --diagnostic --eigensolver numpy for bounded diagnostics"
        ) from exc


def _scipy_version() -> str:
    """Return the version of the lazily loaded SciPy package."""
    _load_scipy_linalg()
    scipy_module = sys.modules.get("scipy")
    version = getattr(scipy_module, "__version__", None)
    if not isinstance(version, str) or not version:
        try:
            scipy_module = importlib.import_module("scipy")
        except (ImportError, ModuleNotFoundError) as exc:
            raise RuntimeError(
                "SciPy is required for canonical wire evidence; "
                "use --diagnostic --eigensolver numpy for bounded diagnostics"
            ) from exc
        version = getattr(scipy_module, "__version__", None)
    if not isinstance(version, str) or not version:
        raise RuntimeError("SciPy version is unavailable for canonical wire evidence")
    return version


def _preflight_backend_identity(config: WireSPConfig, backend: str) -> dict[str, object]:
    """Describe every dependency and reuse rule that makes preflight bytes valid."""
    if backend not in ("numpy", "scipy"):
        raise ValueError(f"unknown wire preflight backend: {backend}")
    scipy = backend == "scipy"
    return {
        "backend": backend,
        "preflight_backend": PREFLIGHT_BACKEND_ID if scipy else "numpy.linalg.eigh",
        "scipy_version": _scipy_version() if scipy else None,
        "lapack_driver": "evr" if scipy else "numpy.linalg.eigh",
        "lapack_method": (
            "scipy.linalg.eigh(subset_by_value, driver=evr, check_finite=False)"
            if scipy else "numpy.linalg.eigh(full-spectrum)"
        ),
        "interval_selection": (
            "scipy evr subset_by_value with nextafter bounds and exact inclusive filter"
            if scipy else "numpy full eigh with exact inclusive filter"
        ),
        "preflight_reuse": {
            "rule": "H(V)=H(0)-V*I; E(V)=E(0)-V",
            "base_window_eV": list(PREFLIGHT_BASE_WINDOW_EV),
            "offsets_eV": [float(value) for value in config.preflight_offsets_eV],
            "scope": "one zero-potential solve per grid and k_parallel; no cross-kpar or nonuniform reuse",
        },
    }


def _runtime_backend_identity(config: WireSPConfig, runtime_backend: str) -> dict[str, object]:
    """Bind resumable runtime progress to solver, dependency, and preflight policy."""
    if runtime_backend not in ("dense", "sparse"):
        raise ValueError(f"unknown wire runtime backend: {runtime_backend}")
    canonical_backend = "scipy" if runtime_backend == "sparse" else "numpy"
    preflight = _preflight_backend_identity(config, canonical_backend)
    return {
        **preflight,
        "runtime_backend": runtime_backend,
        "runtime_solver": RUNTIME_BACKEND_ID if runtime_backend == "sparse" else "numpy.linalg.eigh",
        "runtime_lapack_driver": "ARPACK" if runtime_backend == "sparse" else "numpy.linalg.eigh",
        "runtime_method": (
            "scipy.sparse.linalg.eigsh(k, sigma, which=LM, mode=normal, tol=1e-11)"
            if runtime_backend == "sparse" else "numpy.linalg.eigh(full-spectrum)"
        ),
    }


def _eigh_backend(
    matrix: np.ndarray, window: tuple[float, float], backend: str,
) -> tuple[np.ndarray, np.ndarray]:
    if backend == "numpy":
        return np.linalg.eigh(matrix)
    if backend != "scipy":
        raise ValueError(f"unknown wire eigensolver backend: {backend}")
    scipy_linalg = _load_scipy_linalg()
    lower, upper = window
    return scipy_linalg.eigh(
        matrix,
        subset_by_value=(np.nextafter(lower, -np.inf), np.nextafter(upper, np.inf)),
        driver="evr",
        check_finite=False,
    )


def dense_eigensolve(
    hamiltonian: np.ndarray, window: tuple[float, float], *, backend: str,
) -> tuple[np.ndarray, np.ndarray]:
    matrix = np.asarray(hamiltonian, dtype=complex)
    if matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1] or not np.all(np.isfinite(matrix)):
        raise ValueError("dense wire Hamiltonian must be finite and square")
    try:
        if len(window) != 2:
            raise ValueError
        lower, upper = float(window[0]), float(window[1])
    except (TypeError, IndexError, ValueError, OverflowError) as exc:
        raise ValueError("wire eigensolver window is invalid") from exc
    if not np.isfinite(lower) or not np.isfinite(upper) or lower > upper:
        raise ValueError("wire eigensolver window is invalid")
    values, vectors = _eigh_backend(matrix, (lower, upper), backend)
    try:
        raw_values = np.asarray(values, dtype=complex)
    except (TypeError, ValueError) as exc:
        raise ValueError("wire eigensolver returned malformed eigenvalues") from exc
    if np.any(np.imag(raw_values) != 0.0):
        raise ValueError("wire eigensolver returned eigenvalues with nonzero imaginary component")
    values, vectors = np.asarray(raw_values.real, dtype=float), np.asarray(vectors, dtype=complex)
    if values.ndim != 1 or vectors.ndim != 2 or vectors.shape != (matrix.shape[0], values.size):
        raise ValueError("wire eigensolver returned shape mismatch")
    if not np.all(np.isfinite(values)) or not np.all(np.isfinite(vectors)):
        raise ValueError("wire eigensolver returned non-finite values")
    if np.any(values[1:] < values[:-1]):
        raise ValueError("wire eigensolver returned non-ascending values")
    mask = (values >= lower) & (values <= upper)
    values, vectors = values[mask], vectors[:, mask]
    if values.size and (np.any(values < lower) or np.any(values > upper)):
        raise ValueError("wire eigensolver returned a value outside the inclusive window")
    if values.size:
        matrix_scale = float(np.max(np.abs(matrix))) if matrix.size else 0.0
        value_scale = float(np.max(np.abs(values))) if values.size else 0.0
        scale = max(1.0, matrix_scale, value_scale)
        if not np.isfinite(scale):
            raise ValueError("wire eigensolver residual scale is non-finite")
        with np.errstate(over="ignore", invalid="ignore"):
            residual = (matrix / scale) @ vectors - vectors * (values / scale)[None, :]
        if not np.all(np.isfinite(residual)):
            raise ValueError("wire eigensolver eigenpair residual is non-finite")
        if float(np.max(np.abs(residual))) > EIGENPAIR_TOLERANCE:
            raise ValueError("wire eigensolver eigenpair residual exceeds 1e-8")
        with np.errstate(over="ignore", invalid="ignore"):
            orthogonality = vectors.conj().T @ vectors - np.eye(values.size, dtype=complex)
        if not np.all(np.isfinite(orthogonality)):
            raise ValueError("wire eigensolver orthogonality residual is non-finite")
        if float(np.max(np.abs(orthogonality))) > EIGENPAIR_TOLERANCE:
            raise ValueError("wire eigensolver orthogonality residual exceeds 1e-8")
    return values, vectors


def _normalize_raw_ritz_pairs(
    values: object, vectors: object, *, dimension: int, k: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Validate finite raw Ritz pairs and stably order them before subspace repair."""
    try:
        raw = np.asarray(values)
        if np.iscomplexobj(raw) and np.any(np.imag(raw) != 0.0):
            raise ValueError("wire eigensolver returned eigenvalues with nonzero imaginary component")
        ordered = np.asarray(raw, dtype=float)
    except (TypeError, ValueError) as exc:
        raise ValueError("wire eigensolver returned malformed eigenvalues") from exc
    if ordered.shape != (k,):
        raise ValueError("sparse eigsh did not return all k Ritz values")
    if not np.all(np.isfinite(ordered)):
        raise ValueError("wire eigensolver returned non-finite values")
    try:
        raw_vectors = np.asarray(vectors, dtype=complex)
    except (TypeError, ValueError) as exc:
        raise ValueError("wire eigensolver returned malformed eigenvectors") from exc
    if raw_vectors.shape != (dimension, k):
        raise ValueError("sparse eigsh did not return all k Ritz vectors")
    if not np.all(np.isfinite(raw_vectors)):
        raise ValueError("wire eigensolver returned non-finite eigenvectors")
    order = np.argsort(ordered, kind="stable")
    return ordered[order], raw_vectors[:, order]


def _validate_ascending_values(values: object) -> np.ndarray:
    """Validate the normalized/repaired Ritz output ordering."""
    try:
        ordered = np.asarray(values, dtype=float)
    except (TypeError, ValueError) as exc:
        raise ValueError("wire eigensolver returned malformed eigenvalues") from exc
    if ordered.ndim != 1 or not np.all(np.isfinite(ordered)):
        raise ValueError("wire eigensolver returned non-finite values")
    if np.any(ordered[1:] < ordered[:-1]):
        raise ValueError("wire eigensolver returned non-ascending values after repair")
    return ordered


def _sparse_eigensolve(
    matrix: Any, window: tuple[float, float], *, k: int, context: str,
) -> tuple[np.ndarray, np.ndarray]:
    """Solve one complete interval with sparse shift-invert ARPACK."""
    try:
        dimension = int(matrix.shape[0])
        if matrix.ndim != 2 or matrix.shape[1] != dimension or matrix.format != "csr":
            raise ValueError("CSR matrix shape/format is invalid")
        lower, upper = float(window[0]), float(window[1])
        if not np.isfinite(lower) or not np.isfinite(upper) or lower > upper:
            raise ValueError("sparse eigensolver window is invalid")
        if isinstance(k, bool) or not isinstance(k, (int, np.integer)) or not 1 <= int(k) < dimension - 1:
            raise ValueError(f"sparse eigensolver k={k} is invalid for dimension={dimension}")
    except (AttributeError, IndexError, TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f"{context}, k={k}, radius=unknown, margin=unknown: {exc}") from exc
    matrix_data = np.asarray(matrix.data, dtype=complex)
    if not np.all(np.isfinite(matrix_data)) or np.any(matrix_data == 0.0):
        raise ValueError(f"{context}, k={k}, radius=unknown, margin=unknown: sparse matrix data is invalid")
    midpoint = 0.5 * (lower + upper)
    sigma = float(np.nextafter(midpoint, upper))
    radius = 0.5 * (upper - lower)
    margin = SPARSE_ENDPOINT_DELTA_EV
    try:
        sparse_linalg = _load_scipy_sparse_linalg()
        # maxiter bounds ARPACK work; there is no safe in-process wall-clock
        # cancellation for eigsh, so the stage checkpoint is the fail-closed
        # watchdog signal rather than risking a live BLAS/ARPACK teardown.
        values, vectors = sparse_linalg.eigsh(
            matrix, k=int(k), sigma=sigma, which="LM", return_eigenvectors=True,
            tol=1.0e-11, maxiter=max(1000, 20 * dimension), mode="normal",
        )
    except Exception as exc:
        raise ValueError(
            f"{context}, k={k}, radius={radius} eV, margin={margin} eV: "
            f"sparse eigsh failed without accepting partial Ritz pairs: {exc}"
        ) from exc
    try:
        values, vectors = _normalize_raw_ritz_pairs(
            values, vectors, dimension=dimension, k=k
        )
    except (TypeError, ValueError) as exc:
        raise ValueError(
            f"{context}, k={k}, radius={radius} eV, margin={margin} eV: {exc}"
        ) from exc
    try:
        q, r = np.linalg.qr(vectors, mode="reduced")
    except np.linalg.LinAlgError as exc:
        raise ValueError(
            f"{context}, k={k}, radius={radius} eV, margin={margin} eV: "
            f"sparse Ritz subspace QR failed: {exc}"
        ) from exc
    if q.shape != (dimension, k) or r.shape != (k, k) or not np.all(np.isfinite(q)) or not np.all(np.isfinite(r)):
        raise ValueError(
            f"{context}, k={k}, radius={radius} eV, margin={margin} eV: "
            "sparse Ritz subspace QR output is malformed"
        )
    rank = int(np.linalg.matrix_rank(r))
    if rank != k:
        raise ValueError(
            f"{context}, k={k}, radius={radius} eV, margin={margin} eV: "
            f"sparse Ritz subspace rank is deficient ({rank}/{k})"
        )
    q_orthogonality = q.conj().T @ q - np.eye(k, dtype=complex)
    q_orthogonality_norm = float(np.max(np.abs(q_orthogonality), initial=0.0))
    if not np.isfinite(q_orthogonality_norm) or q_orthogonality_norm > EIGENPAIR_TOLERANCE:
        raise ValueError(
            f"{context}, k={k}, radius={radius} eV, margin={margin} eV: "
            "sparse Ritz QR subspace orthogonality exceeds 1e-8"
        )
    projected = q.conj().T @ (matrix @ q)
    if projected.shape != (k, k) or not np.all(np.isfinite(projected)):
        raise ValueError(
            f"{context}, k={k}, radius={radius} eV, margin={margin} eV: "
            "sparse Ritz projected matrix is non-finite"
        )
    projected = 0.5 * (projected + projected.conj().T)
    try:
        values, rotation = np.linalg.eigh(projected)
    except np.linalg.LinAlgError as exc:
        raise ValueError(
            f"{context}, k={k}, radius={radius} eV, margin={margin} eV: "
            f"sparse Ritz projected solve failed: {exc}"
        ) from exc
    vectors = q @ rotation
    projected_vectors = matrix @ vectors
    values = np.real(np.diag(vectors.conj().T @ projected_vectors))
    order = np.argsort(values, kind="stable")
    values, vectors, projected_vectors = values[order], vectors[:, order], projected_vectors[:, order]
    values = _validate_ascending_values(values)
    for index in range(k):
        pivot = int(np.argmax(np.abs(vectors[:, index])))
        pivot_abs = abs(vectors[pivot, index])
        if not np.isfinite(pivot_abs) or pivot_abs == 0.0:
            raise ValueError(
                f"{context}, k={k}, radius={radius} eV, margin={margin} eV: "
                "sparse Ritz vector phase pivot is invalid"
            )
        phase = np.conj(vectors[pivot, index]) / pivot_abs
        vectors[:, index] *= phase
        projected_vectors[:, index] *= phase
    residual = projected_vectors - vectors * values[None, :]
    residual_abs = float(np.max(np.abs(residual), initial=0.0))
    matrix_scale = max(1.0, float(np.max(np.abs(matrix_data), initial=0.0)))
    residual_norm = residual_abs / matrix_scale
    if not np.isfinite(residual_norm) or residual_norm > EIGENPAIR_TOLERANCE:
        raise ValueError(
            f"{context}, k={k}, radius={radius} eV, margin={margin} eV, R={residual_abs}: "
            "sparse Ritz residual exceeds 1e-8"
        )
    orthogonality = vectors.conj().T @ vectors - np.eye(k, dtype=complex)
    orthogonality_norm = float(np.max(np.abs(orthogonality), initial=0.0))
    if not np.isfinite(orthogonality_norm) or orthogonality_norm > EIGENPAIR_TOLERANCE:
        raise ValueError(
            f"{context}, k={k}, radius={radius} eV, margin={margin} eV, R={residual_abs}: "
            "sparse Ritz orthogonality residual exceeds 1e-8"
        )
    endpoint_distance = np.minimum(np.abs(values - lower), np.abs(values - upper))
    if np.any(endpoint_distance <= residual_abs + margin):
        raise ValueError(
            f"{context}, k={k}, radius={radius} eV, margin={margin} eV, R={residual_abs}: "
            "sparse Ritz endpoint uncertainty rejects interval membership"
        )
    d_k = float(np.max(np.abs(values - sigma))) - radius
    if not np.isfinite(d_k) or d_k <= residual_abs + margin:
        raise ValueError(
            f"{context}, k={k}, radius={radius} eV, margin={margin} eV, R={residual_abs}, d_k={d_k}: "
            "sparse interval completeness margin is insufficient"
        )
    mask = (values >= lower) & (values <= upper)
    if not np.any(mask):
        raise ValueError(
            f"{context}, k={k}, radius={radius} eV, margin={margin} eV: sparse interval returned no states"
        )
    return values[mask], vectors[:, mask]


@dataclass(frozen=True)
class Candidate:
    energy: float
    cb_weight: float
    vb_weight: float
    ordinal: int
    vector: np.ndarray
    manifold: str

    @property
    def winning_weight(self) -> float:
        return self.cb_weight if self.manifold == "cb" else self.vb_weight

    @property
    def separation(self) -> float:
        return abs(self.cb_weight - self.vb_weight)


def _weights(vectors: np.ndarray) -> tuple[float, float]:
    vector = np.asarray(vectors, dtype=complex)
    if vector.ndim != 1 or vector.size % 8 != 0:
        raise ValueError("wire eigenvector has invalid band-major shape")
    ngrid = vector.size // 8
    probability = np.abs(vector.reshape(8, ngrid)) ** 2
    cb = float(np.sum(probability[6:8]))
    vb = float(np.sum(probability[:6]))
    return cb, vb


def classify_candidates(
    energies: Iterable[float], vectors: np.ndarray, *, minimum_weight: float = 0.5,
    minimum_separation: float = 0.1,
) -> list[Candidate]:
    values = np.asarray(list(energies), dtype=float)
    columns = np.asarray(vectors, dtype=complex)
    if columns.ndim != 2 or columns.shape[1] != values.size:
        raise ValueError("wire energies and eigenvectors have incompatible shapes")
    if not np.all(np.isfinite(values)) or not np.all(np.isfinite(columns)):
        raise ValueError("wire candidates are non-finite")
    result: list[Candidate] = []
    for index, energy in enumerate(values):
        vector = columns[:, index]
        norm = float(np.vdot(vector, vector).real)
        if not np.isfinite(norm) or abs(norm - 1.0) > 2.0e-8:
            raise ValueError("wire candidate eigenvector is not normalized")
        cb, vb = _weights(vector)
        if cb >= minimum_weight and cb - vb >= minimum_separation:
            manifold = "cb"
        elif vb >= minimum_weight and vb - cb >= minimum_separation:
            manifold = "vb"
        else:
            raise ValueError(
                f"ambiguous wire candidate ordinal={index + 1}: "
                f"cb_weight={cb:.6g}, vb_weight={vb:.6g}"
            )
        result.append(Candidate(float(energy), cb, vb, index + 1, vector.copy(), manifold))
    return result


def _candidate_sort_key(candidate: Candidate) -> tuple[float, float, int]:
    return candidate.energy, -candidate.winning_weight, candidate.ordinal


def _validate_candidate_clusters(
    candidates: list[Candidate], selected: list[Candidate], *, tolerance: float = 1.0e-8,
) -> None:
    ordered = sorted(candidates, key=lambda candidate: (candidate.energy, candidate.ordinal))
    selected_ids = {id(candidate) for candidate in selected}
    for group in _energy_clusters(np.asarray([candidate.energy for candidate in ordered]), tolerance):
        if len(group) < 2:
            continue
        cluster = [ordered[index] for index in group]
        labels = {candidate.manifold for candidate in cluster}
        ordinals = [candidate.ordinal for candidate in cluster]
        if len(labels) != 1:
            raise ValueError(
                f"wire near-degenerate candidate cluster crosses manifolds: ordinals={ordinals}"
            )
        try:
            basis = np.column_stack([candidate.vector for candidate in cluster])
        except ValueError as exc:
            raise ValueError(
                f"wire near-degenerate candidate cluster has incompatible vectors: ordinals={ordinals}"
            ) from exc
        projector = basis @ basis.conj().T
        if not np.allclose(projector, projector.conj().T, rtol=0.0, atol=1.0e-8) or \
                not np.allclose(projector @ projector, projector, rtol=0.0, atol=1.0e-7):
            raise ValueError(
                f"wire near-degenerate candidate projector is invalid: ordinals={ordinals}"
            )
        if selected_ids.intersection(id(candidate) for candidate in cluster) and \
                not all(id(candidate) in selected_ids for candidate in cluster):
            raise ValueError(
                f"wire near-degenerate cluster is cut at selection boundary: ordinals={ordinals}"
            )


def select_states(candidates: Iterable[Candidate], num_cb: int = 4, num_vb: int = 8) -> list[Candidate]:
    values = list(candidates)
    if num_cb < 1 or num_vb < 1:
        raise ValueError("wire selection cardinalities must be positive")
    conduction = sorted((c for c in values if c.manifold == "cb"), key=_candidate_sort_key)
    # Valence selection keeps the highest energies.  Reverse only the energy
    # direction for this ranking; winning weight and stable ordinal retain
    # their normal tie-break order at the selection boundary.
    valence = sorted(
        (c for c in values if c.manifold == "vb"),
        key=lambda candidate: (-candidate.energy, -candidate.winning_weight, candidate.ordinal),
    )
    if len(conduction) < num_cb or len(valence) < num_vb:
        raise ValueError(
            f"missing wire manifold: conduction={len(conduction)}, valence={len(valence)}"
        )
    selected = conduction[:num_cb] + valence[:num_vb]
    selected.sort(key=_candidate_sort_key)
    if len(selected) != num_cb + num_vb:
        raise ValueError("wire selected-state cardinality is incomplete")
    _validate_candidate_clusters(values, selected)
    return selected


def invariant_subspaces_equal(left: np.ndarray, right: np.ndarray, tolerance: float = 1.0e-10) -> bool:
    a, b = np.asarray(left, dtype=complex), np.asarray(right, dtype=complex)
    if a.ndim != 2 or b.ndim != 2 or a.shape != b.shape:
        return False
    pa, pb = a @ a.conj().T, b @ b.conj().T
    return bool(np.max(np.abs(pa - pb), initial=0.0) <= tolerance)


def aggregate_charge_density(vectors: np.ndarray, occupations: np.ndarray) -> np.ndarray:
    columns = np.asarray(vectors, dtype=complex)
    weights = np.asarray(occupations, dtype=float)
    if columns.ndim != 2 or weights.ndim != 1 or columns.shape[1] != weights.size:
        raise ValueError("aggregate charge inputs have incompatible shapes")
    if not np.all(np.isfinite(columns)) or not np.all(np.isfinite(weights)):
        raise ValueError("aggregate charge inputs are non-finite")
    return np.sum(np.abs(columns) ** 2 * weights[None, :], axis=1)


def validate_near_degenerate_clusters(
    energies_k: np.ndarray, vectors_k: np.ndarray,
    manifolds: Iterable[str] | Iterable[Iterable[str]] | None = None,
    *, tolerance: float = 1.0e-8,
) -> list[list[int]]:
    """Validate projector shape for each near-degenerate k-point cluster."""
    energies = np.asarray(energies_k, dtype=float)
    vectors = np.asarray(vectors_k, dtype=complex)
    if energies.ndim != 2 or vectors.ndim != 3 or vectors.shape[0] != energies.shape[0] or \
            vectors.shape[2] != energies.shape[1] or not np.all(np.isfinite(energies)) or \
            not np.all(np.isfinite(vectors)):
        raise ValueError("wire near-degenerate inputs are malformed")
    masks = _per_k_masks(energies.shape[1], energies.shape[0], manifolds)
    clusters: list[list[int]] = []
    for k_index, row in enumerate(energies):
        start = 0
        while start < row.size:
            stop = start + 1
            while stop < row.size and abs(row[stop] - row[start]) <= tolerance:
                stop += 1
            group = list(range(start, stop))
            if len(group) > 1:
                basis = vectors[k_index, :, group]
                projector = basis @ basis.conj().T
                if not np.allclose(projector, projector.conj().T, rtol=0.0, atol=1.0e-8) or \
                        not np.allclose(projector @ projector, projector, rtol=0.0, atol=1.0e-7):
                    raise ValueError(f"wire near-degenerate projector is invalid at k index {k_index}")
                labels = ["vb" if masks[k_index][0][index] else "cb" for index in group]
                if len(set(labels)) != 1:
                    raise ValueError(f"wire near-degenerate cluster crosses manifolds at k index {k_index}")
            clusters.append(group)
            start = stop
    return clusters


def _energy_clusters(energies: np.ndarray, tolerance: float = 1.0e-8) -> list[list[int]]:
    groups: list[list[int]] = []
    start = 0
    while start < energies.size:
        stop = start + 1
        while stop < energies.size and abs(energies[stop] - energies[start]) <= tolerance:
            stop += 1
        groups.append(list(range(start, stop)))
        start = stop
    return groups


def _manifold_mask(count: int, manifolds: Iterable[str] | None) -> tuple[np.ndarray, np.ndarray]:
    if manifolds is None:
        split = count // 2
        vb = np.arange(count) < split
    else:
        values = list(manifolds)
        if len(values) != count or any(value not in ("cb", "vb") for value in values):
            raise ValueError("wire manifold mask is malformed")
        vb = np.asarray([value == "vb" for value in values], dtype=bool)
    return vb, ~vb


def _per_k_masks(
    count: int, kpoints: int, manifolds: Iterable[str] | Iterable[Iterable[str]] | None,
) -> list[tuple[np.ndarray, np.ndarray]]:
    if manifolds is None:
        mask = _manifold_mask(count, None)
        return [mask] * kpoints
    values = list(manifolds)
    if len(values) == count and all(isinstance(value, str) for value in values):
        mask = _manifold_mask(count, values)  # type: ignore[arg-type]
        return [mask] * kpoints
    if len(values) != kpoints:
        raise ValueError("wire per-k manifold mask is malformed")
    return [_manifold_mask(count, row) for row in values]  # type: ignore[arg-type]


def find_charge_neutral_mu(
    energies_k: np.ndarray, kpar_values_A_inv: np.ndarray, temperature_K: float,
    *, quadrature_weights: np.ndarray | None = None,
    manifolds: Iterable[str] | Iterable[Iterable[str]] | None = None,
) -> float:
    energies = np.asarray(energies_k, dtype=float)
    kpoints = np.asarray(kpar_values_A_inv, dtype=float)
    if energies.ndim != 2 or energies.shape[0] != kpoints.size:
        raise ValueError("wire Fermi inputs have incompatible k_parallel shape")
    if not np.all(np.isfinite(energies)) or not np.all(np.isfinite(kpoints)):
        raise ValueError("wire Fermi inputs are non-finite")
    weights = np.ones(kpoints.size) if quadrature_weights is None else np.asarray(quadrature_weights, dtype=float)
    if weights.shape != kpoints.shape:
        raise ValueError("wire quadrature weights have incompatible shape")
    masks = _per_k_masks(energies.shape[1], energies.shape[0], manifolds)
    lo = float(np.min(energies) - 1.0)
    hi = float(np.max(energies) + 1.0)

    def charge(mu: float) -> float:
        occupations = fermi_dirac(energies, mu, temperature_K)
        electrons = sum(
            weights[index] * np.sum(occupations[index, cb])
            for index, (_, cb) in enumerate(masks)
        )
        holes = sum(
            weights[index] * np.sum(1.0 - occupations[index, vb])
            for index, (vb, _) in enumerate(masks)
        )
        return float(electrons - holes)

    if charge(lo) > 0.0 or charge(hi) < 0.0:
        raise ValueError("wire charge-neutrality Fermi bracket does not contain a root")
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if charge(mid) > 0.0:
            hi = mid
        else:
            lo = mid
        if hi - lo < 1.0e-12:
            break
    return 0.5 * (lo + hi)


def integrate_charge_density(
    energies_k: np.ndarray, vectors_k: np.ndarray, kpar_values_A_inv: np.ndarray,
    quadrature_weights: np.ndarray, mu_eV: float, temperature_K: float,
    *, nx: int, ny: int,
    manifolds: Iterable[str] | Iterable[Iterable[str]] | None = None,
) -> dict[str, Any]:
    energies = np.asarray(energies_k, dtype=float)
    vectors = np.asarray(vectors_k, dtype=complex)
    kpoints = np.asarray(kpar_values_A_inv, dtype=float)
    weights = np.asarray(quadrature_weights, dtype=float)
    ngrid = nx * ny
    if energies.ndim != 2 or vectors.ndim != 3 or energies.shape[0] != vectors.shape[0] or \
            energies.shape[1] != vectors.shape[2] or vectors.shape[1] != 8 * ngrid:
        raise ValueError("wire charge arrays have incompatible shapes")
    if kpoints.shape != weights.shape or kpoints.size != energies.shape[0]:
        raise ValueError("wire charge quadrature has incompatible shape")
    masks = _per_k_masks(energies.shape[1], energies.shape[0], manifolds)
    validate_near_degenerate_clusters(energies, vectors, manifolds)
    electrons = np.zeros(ngrid, dtype=float)
    holes = np.zeros(ngrid, dtype=float)
    for index in range(kpoints.size):
        occupation = fermi_dirac(energies[index], mu_eV, temperature_K)
        vb, cb = masks[index]
        probabilities = np.abs(vectors[index].reshape(8, ngrid, energies.shape[1])) ** 2
        for group in _energy_clusters(energies[index]):
            density = np.sum(probabilities[:, :, group], axis=(0, 2))
            mean_occupation = float(np.mean(occupation[group]))
            if cb[group[0]]:
                electrons += weights[index] * mean_occupation * density
            else:
                holes += weights[index] * (1.0 - mean_occupation) * density
    cell_area_A2 = (55.0 / nx) * (55.0 / ny)
    factor = 2.0 / (2.0 * PI) * 1.0e24 / cell_area_A2
    electrons *= factor
    holes *= factor
    line_charge = float(np.sum(electrons - holes) * cell_area_A2 * 1.0e-16)
    return {
        "electron_cm3": electrons.reshape(nx, ny),
        "hole_cm3": holes.reshape(nx, ny),
        "line_charge_cm1": line_charge,
    }


def _poisson_laplacian(phi: np.ndarray, dx_nm: float, dy_nm: float) -> np.ndarray:
    result = np.zeros_like(phi, dtype=float)
    result[1:-1, 1:-1] = (
        (phi[2:, 1:-1] - 2.0 * phi[1:-1, 1:-1] + phi[:-2, 1:-1]) / dx_nm**2
        + (phi[1:-1, 2:] - 2.0 * phi[1:-1, 1:-1] + phi[1:-1, :-2]) / dy_nm**2
    )
    return result


def solve_poisson_2d(
    rho_cm3: np.ndarray, width_A: float, height_A: float, dielectric: float,
) -> np.ndarray:
    if isinstance(dielectric, (bool, np.bool_)) or not isinstance(dielectric, (int, float, np.number)) or \
            not np.isfinite(dielectric) or dielectric <= 0.0:
        raise ValueError("wire dielectric must be finite and positive")
    rho = np.asarray(rho_cm3, dtype=float)
    if rho.ndim != 2 or min(rho.shape) < 3 or not np.all(np.isfinite(rho)):
        raise ValueError("wire Poisson charge is malformed or non-finite")
    nx, ny = rho.shape
    dx_nm, dy_nm = width_A / nx * 0.1, height_A / ny * 0.1
    interior = [(i, j) for i in range(1, nx - 1) for j in range(1, ny - 1)]
    if not interior:
        return np.zeros_like(rho)
    index = {point: number for number, point in enumerate(interior)}
    matrix = np.zeros((len(interior), len(interior)), dtype=float)
    rhs = np.zeros(len(interior), dtype=float)
    eps = dielectric * EPS0_C_V_NM
    for point, row in index.items():
        i, j = point
        matrix[row, row] = -2.0 / dx_nm**2 - 2.0 / dy_nm**2
        rhs[row] = -E_CHARGE_C * (rho[i, j] * 1.0e-21) / eps
        for neighbor, coefficient in (
            ((i - 1, j), 1.0 / dx_nm**2), ((i + 1, j), 1.0 / dx_nm**2),
            ((i, j - 1), 1.0 / dy_nm**2), ((i, j + 1), 1.0 / dy_nm**2),
        ):
            if neighbor in index:
                matrix[row, index[neighbor]] = coefficient
    phi = np.zeros_like(rho)
    phi_inner = np.linalg.solve(matrix, rhs)
    for point, row in index.items():
        phi[point] = phi_inner[row]
    if not np.all(np.isfinite(phi)):
        raise ValueError("wire Poisson solve returned non-finite potential")
    return phi


def poisson_residual(
    phi_eV: np.ndarray, rho_cm3: np.ndarray, width_A: float, height_A: float, dielectric: float,
) -> float:
    if isinstance(dielectric, (bool, np.bool_)) or not isinstance(dielectric, (int, float, np.number)) or \
            not np.isfinite(dielectric) or dielectric <= 0.0:
        raise ValueError("wire dielectric must be finite and positive")
    phi, rho = np.asarray(phi_eV, dtype=float), np.asarray(rho_cm3, dtype=float)
    if phi.shape != rho.shape or not np.all(np.isfinite(phi)) or not np.all(np.isfinite(rho)):
        raise ValueError("wire Poisson residual arrays are malformed")
    dx_nm, dy_nm = width_A / phi.shape[0] * 0.1, height_A / phi.shape[1] * 0.1
    equation = _poisson_laplacian(phi, dx_nm, dy_nm) + E_CHARGE_C * rho * 1.0e-21 / (dielectric * EPS0_C_V_NM)
    if min(phi.shape) > 2:
        return float(np.max(np.abs(equation[1:-1, 1:-1])))
    return 0.0


@dataclass(frozen=True)
class PreflightResult:
    grid_size: int
    offsets_eV: tuple[float, ...]
    kpar_values_A_inv: tuple[float, ...]
    returned_counts: tuple[int, ...]
    manifold_counts: tuple[tuple[int, int], ...]
    capacity: int | None = None

    def __post_init__(self) -> None:
        if self.capacity is None:
            maximum = max(self.returned_counts, default=0)
            object.__setattr__(self, "capacity", max(32, int(np.ceil(1.25 * maximum))))

    @property
    def maximum_returned_count(self) -> int:
        return max(self.returned_counts, default=0)

    def require_valid(self) -> None:
        expected = len(self.offsets_eV) * len(self.kpar_values_A_inv)
        if len(self.returned_counts) != expected or len(self.manifold_counts) != expected:
            raise ValueError("wire preflight coverage is incomplete")
        if not self.returned_counts or any(count <= 0 for count in self.returned_counts):
            raise ValueError("wire preflight returned-state count is missing")
        if any(cb < 4 or vb < 8 for cb, vb in self.manifold_counts):
            raise ValueError("wire preflight missing required manifold")
        expected_capacity = max(32, int(np.ceil(1.25 * self.maximum_returned_count)))
        if self.capacity != expected_capacity:
            raise ValueError("wire preflight capacity is not the checked-in 1.25 multiple")
        if any(count >= self.capacity for count in self.returned_counts):
            raise ValueError("wire preflight solver saturated capacity")


class PreflightFailure(ValueError):
    """A preflight rejection with the coordinates needed for diagnosis."""

    def __init__(
        self, *, grid_size: int, offset_eV: float | None, kpar_A_inv: float | None,
        cause: BaseException, backend: str | None = None,
    ) -> None:
        self.context = {
            "stage": "preflight",
            "grid_size": int(grid_size),
            "offset_eV": None if offset_eV is None else float(offset_eV),
            "kpar_A_inv": None if kpar_A_inv is None else float(kpar_A_inv),
            "exception_type": type(cause).__name__,
            "message": str(cause),
        }
        location = f"grid={grid_size}"
        if backend is not None:
            location = f"backend={backend}, " + location
        if offset_eV is not None:
            location += f", offset={offset_eV} eV"
        if kpar_A_inv is not None:
            location += f", kpar={kpar_A_inv} A^-1"
        super().__init__(f"wire preflight failed at {location}: {cause}")


def _spectrum_at(
    grid_size: int, kpar: float, potential: np.ndarray, config: WireSPConfig,
    *, backend: str, window: tuple[float, float] | None = None,
) -> tuple[list[Candidate], list[Candidate]]:
    selected_window = config.candidate_window_eV if window is None else window
    potential_range = (float(np.min(potential)), float(np.max(potential)))
    context = (
        f"backend={backend}, grid={grid_size}, kpar={kpar} A^-1, "
        f"potential=[{potential_range[0]},{potential_range[1]}] eV, "
        f"window=[{selected_window[0]},{selected_window[1]}] eV"
    )
    energies: np.ndarray | None = None
    try:
        hamiltonian = assemble_hamiltonian(grid_size, kpar, potential, config)
        energies, vectors = dense_eigensolve(hamiltonian, selected_window, backend=backend)
        returned_count = int(energies.size)
        if returned_count == 0:
            raise ValueError("candidate window returned no states")
        candidates = classify_candidates(energies, vectors)
        selected = select_states(candidates, config.num_cb, config.num_vb)
        return candidates, selected
    except Exception as exc:
        returned_count = "unknown" if energies is None else int(energies.size)
        raise ValueError(
            f"wire candidate/manifold failure ({context}, returned_count={returned_count}): {exc}"
        ) from exc


def _sparse_spectrum_at(
    grid_size: int, kpar: float, potential: np.ndarray, config: WireSPConfig,
    *, backend: str, capacity: int, iteration: int = 0,
) -> tuple[list[Candidate], list[Candidate]]:
    """Run one independent sparse interval solve for one actual potential."""
    if backend != "scipy":
        raise ValueError("sparse runtime requires the SciPy canonical backend")
    values = np.asarray(potential, dtype=float)
    lower, upper = config.candidate_window_eV
    radius = 0.5 * (upper - lower)
    margin = SPARSE_ENDPOINT_DELTA_EV
    if values.shape != (grid_size, grid_size) or not np.all(np.isfinite(values)):
        potential_text = "malformed"
    else:
        potential_text = f"[{float(np.min(values))},{float(np.max(values))}] eV"
    context = (
        f"solver={RUNTIME_BACKEND_ID}, backend={backend}, grid={grid_size}, iteration={iteration}, "
        f"kpar={kpar} A^-1, potential={potential_text}, k={capacity}, "
        f"radius={radius} eV, margin={margin} eV"
    )
    try:
        matrix = _assemble_sparse_hamiltonian(grid_size, kpar, values, config)
        energies, vectors = _sparse_eigensolve(
            matrix, config.candidate_window_eV, k=capacity, context=context
        )
        if energies.size == 0:
            raise ValueError("sparse candidate window returned no states")
        candidates = classify_candidates(energies, vectors)
        return candidates, select_states(candidates, config.num_cb, config.num_vb)
    except Exception as exc:
        if context in str(exc):
            raise ValueError(str(exc)) from exc
        raise ValueError(f"{context}: sparse candidate/manifold failure: {exc}") from exc


def _runtime_context(
    config: WireSPConfig, *, backend: str, grid_size: int, iteration: int,
    kpar: float | None, potential: np.ndarray, returned_count: object,
    capacity: int, status: str,
) -> str:
    potential_min = float(np.min(potential))
    potential_max = float(np.max(potential))
    kpar_text = "all" if kpar is None else f"{kpar} A^-1"
    return (
        f"backend={backend}, grid={grid_size}, iteration={iteration}, kpar={kpar_text}, "
        f"potential=[{potential_min},{potential_max}] eV, "
        f"window=[{config.candidate_window_eV[0]},{config.candidate_window_eV[1]}] eV, "
        f"returned_count={returned_count}, capacity={capacity}, status={status}"
    )


def _validate_runtime_potential(
    potential: np.ndarray, config: WireSPConfig, *, backend: str, grid_size: int,
    iteration: int, kpar: float | None, returned_count: object, capacity: int, status: str,
) -> None:
    context = _runtime_context(
        config, backend=backend, grid_size=grid_size, iteration=iteration, kpar=kpar,
        potential=potential, returned_count=returned_count, capacity=capacity, status=status,
    )
    if not np.all(np.isfinite(potential)):
        raise ValueError(f"{context}: non-finite wire potential")
    lower, upper = config.potential_bounds_eV
    minimum, maximum = float(np.min(potential)), float(np.max(potential))
    if minimum < lower or maximum > upper:
        raise ValueError(
            f"{context}: wire potential left certificate bounds [{lower},{upper}] eV"
        )


def _preflight_candidates_from_base(
    base_values: np.ndarray, base_vectors: np.ndarray, offset_eV: float,
    config: WireSPConfig,
) -> list[Candidate]:
    """Shift one zero-potential spectrum for an exact uniform offset."""
    shifted = np.asarray(base_values, dtype=float) - float(offset_eV)
    lower, upper = config.candidate_window_eV
    mask = (shifted >= lower) & (shifted <= upper)
    if not np.any(mask):
        raise ValueError("wire candidate window returned no states after uniform offset shift")
    return classify_candidates(shifted[mask], np.asarray(base_vectors)[:, mask])


def run_preflight(
    config: WireSPConfig, grid_size: int, *, backend: str,
    fragment_dir: Path | None = None,
) -> PreflightResult:
    kpoints = config.kpar_values
    offsets = tuple(float(value) for value in config.preflight_offsets_eV)
    counts_by_offset: list[list[int]] = [[] for _ in offsets]
    manifolds_by_offset: list[list[tuple[int, int]]] = [[] for _ in offsets]
    zero_potential = np.zeros((grid_size, grid_size), dtype=float)
    fragment_root = None if fragment_dir is None else Path(fragment_dir)
    backend_identity = _preflight_backend_identity(config, backend)
    progress_path = (
        None if fragment_root is None else _preflight_progress_path(fragment_root, grid_size)
    )
    completed: dict[int, str] = {}
    config_hash = _sha256(config.as_dict())
    if progress_path is not None and progress_path.exists():
        progress = _read_json(progress_path)
        if progress.get("schema") != PREFLIGHT_PROGRESS_SCHEMA or \
                progress.get("configuration_hash") != config_hash or \
                progress.get("grid_size") != grid_size or \
                progress.get("backend_identity") != backend_identity:
            raise ValueError("wire preflight progress is stale or mismatched")
        for item in progress.get("completed_k", []):
            if not isinstance(item, dict) or set(item) != {"k_index", "sha256"} or \
                    isinstance(item["k_index"], bool) or not isinstance(item["k_index"], int) or \
                    not 0 <= item["k_index"] < len(kpoints) or not isinstance(item["sha256"], str):
                raise ValueError("wire preflight progress manifest is malformed")
            completed[item["k_index"]] = item["sha256"]
    for offset in offsets:
        if offset < config.potential_bounds_eV[0] or offset > config.potential_bounds_eV[1]:
            raise PreflightFailure(
                grid_size=grid_size, offset_eV=offset, kpar_A_inv=None,
                cause=ValueError("wire preflight potential lies outside its certificate bound"),
                backend=backend,
            )
    for k_index, kpar in enumerate(kpoints):
        fragment_path = (
            None if fragment_root is None else
            _preflight_fragment_path(fragment_root, grid_size, k_index)
        )
        expected_metadata = {
            "schema": PREFLIGHT_FRAGMENT_SCHEMA,
            "configuration_hash": config_hash,
            "grid_size": int(grid_size),
            "k_index": int(k_index),
            "kpar_A_inv": float(kpar),
            "base_window_eV": list(PREFLIGHT_BASE_WINDOW_EV),
            "backend_identity": backend_identity,
        }
        base_values: np.ndarray
        base_vectors: np.ndarray
        reused = False
        if fragment_path is not None and k_index in completed:
            try:
                metadata, arrays = _read_runtime_fragment(
                    fragment_path, expected_digest=completed[k_index]
                )
                if dict(metadata) != expected_metadata or set(arrays) != {"values", "vectors"}:
                    raise ValueError("wire preflight fragment is stale or mismatched")
                base_values, base_vectors = arrays["values"], arrays["vectors"]
                reused = True
            except (OSError, ValueError, KeyError):
                completed.pop(k_index, None)
        if not reused:
            try:
                hamiltonian = assemble_hamiltonian(
                    grid_size, float(kpar), zero_potential, config
                )
                base_values, base_vectors = dense_eigensolve(
                    hamiltonian, PREFLIGHT_BASE_WINDOW_EV, backend=backend
                )
            except PreflightFailure:
                raise
            except Exception as exc:
                raise PreflightFailure(
                    grid_size=grid_size, offset_eV=None, kpar_A_inv=float(kpar), cause=exc,
                    backend=backend,
                ) from exc
            if fragment_path is not None:
                completed[k_index] = _write_runtime_fragment(
                    fragment_path, expected_metadata,
                    {"values": base_values, "vectors": base_vectors},
                )
        if progress_path is not None:
            _write_json_atomic(
                progress_path,
                {
                    "schema": PREFLIGHT_PROGRESS_SCHEMA,
                    "configuration_hash": config_hash,
                    "grid_size": int(grid_size),
                    "backend_identity": backend_identity,
                    "completed_k": [
                        {"k_index": index, "sha256": digest}
                        for index, digest in sorted(completed.items())
                    ],
                },
            )
        for offset_index, offset in enumerate(offsets):
            try:
                candidates = _preflight_candidates_from_base(
                    base_values, base_vectors, offset, config
                )
            except PreflightFailure:
                raise
            except Exception as exc:
                raise PreflightFailure(
                    grid_size=grid_size, offset_eV=float(offset), kpar_A_inv=float(kpar), cause=exc,
                    backend=backend,
                ) from exc
            manifold = (
                sum(candidate.manifold == "cb" for candidate in candidates),
                sum(candidate.manifold == "vb" for candidate in candidates),
            )
            if manifold[0] < 4 or manifold[1] < 8:
                raise PreflightFailure(
                    grid_size=grid_size, offset_eV=float(offset),
                    kpar_A_inv=float(kpar),
                    cause=ValueError(
                        f"missing wire manifold: conduction={manifold[0]}, "
                        f"valence={manifold[1]} (need 4 and 8)"
                    ),
                    backend=backend,
                )
            counts_by_offset[offset_index].append(len(candidates))
            manifolds_by_offset[offset_index].append(manifold)
        del base_values, base_vectors
    counts = [count for row in counts_by_offset for count in row]
    manifolds = [pair for row in manifolds_by_offset for pair in row]
    result = PreflightResult(
        grid_size=grid_size,
        offsets_eV=offsets,
        kpar_values_A_inv=tuple(float(v) for v in kpoints),
        returned_counts=tuple(counts),
        manifold_counts=tuple(manifolds),
    )
    result.require_valid()
    return result


def _blas_thread_context(limit: int) -> Any:
    """Bound BLAS workers for concurrent dense solves when threadpoolctl exists."""
    try:
        threadpoolctl = importlib.import_module("threadpoolctl")
    except (ImportError, ModuleNotFoundError):
        return nullcontext()
    return threadpoolctl.threadpool_limits(limits=limit)


def _single_blas_thread_context() -> Any:
    """Bound BLAS workers when independent preflight cases run concurrently."""
    return _blas_thread_context(1)


def _available_memory_bytes() -> int | None:
    """Return Linux MemAvailable, or None when the host does not expose it."""
    try:
        with Path("/proc/meminfo").open(encoding="utf-8") as stream:
            for line in stream:
                fields = line.split()
                if len(fields) >= 2 and fields[0] == "MemAvailable:":
                    value_kib = int(fields[1])
                    if value_kib >= 0:
                        return value_kib * 1024
    except (OSError, TypeError, ValueError):
        pass
    return None


def _peak_rss_bytes() -> int | None:
    """Return this process's peak resident set size in bytes."""
    try:
        value = int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    except (AttributeError, OSError, TypeError, ValueError):
        return None
    # Linux reports KiB while macOS reports bytes.
    return value * 1024 if sys.platform != "darwin" else value


def _runtime_execution_policy(
    *, workers: int, remaining_kpoints: int, measured_peak_rss_bytes: int | None = None,
    available_memory_bytes: int | None = None, stage: str = "iteration",
) -> dict[str, object]:
    available_cpu = os.cpu_count() or 1
    available_memory = _available_memory_bytes() if available_memory_bytes is None else available_memory_bytes
    policy: dict[str, object] = {
        "stage": stage,
        "workers": int(workers),
        "blas_threads": 1,
        "mode": "isolated-process-csr" if workers > 1 else "single-worker-csr",
        "remaining_kpoints": int(remaining_kpoints),
        "available_cpu": int(available_cpu),
        "mem_available_bytes": available_memory,
        "memory_reserve_bytes": RUNTIME_MEMORY_RESERVE_BYTES,
        "memory_safety_factor": RUNTIME_MEMORY_SAFETY_FACTOR,
        "measured_peak_rss_bytes": measured_peak_rss_bytes,
    }
    return policy


def _runtime_spectrum(
    grid_size: int, kpar: float, potential: np.ndarray, config: WireSPConfig,
    *, backend: str, blas_threads: int,
) -> tuple[list[Candidate], list[Candidate]]:
    with _blas_thread_context(blas_threads):
        return _spectrum_at(grid_size, kpar, potential, config, backend=backend)


def _run_runtime_spectrum(
    grid_size: int, kpar: float, potential: np.ndarray, config: WireSPConfig,
    *, backend: str, runtime_backend: str, capacity: int, iteration: int,
    blas_threads: int,
) -> tuple[list[Candidate], list[Candidate]]:
    with _blas_thread_context(blas_threads):
        if runtime_backend == "sparse":
            return _sparse_spectrum_at(
                grid_size, kpar, potential, config, backend=backend,
                capacity=capacity, iteration=iteration,
            )
        if runtime_backend == "dense":
            return _runtime_spectrum(
                grid_size, kpar, potential, config, backend=backend,
                blas_threads=blas_threads,
            )
    raise ValueError(f"unknown wire runtime backend: {runtime_backend}")


def _runtime_spectrum_job(
    index: int, grid_size: int, kpar: float, potential: np.ndarray, config: WireSPConfig,
    *, backend: str, runtime_backend: str, capacity: int, iteration: int,
) -> tuple[int, tuple[list[Candidate], list[Candidate]], dict[str, object]]:
    """Solve one k point in an isolated child and return auditable metrics."""
    started = time.perf_counter()
    pair = _run_runtime_spectrum(
        grid_size, kpar, potential, config, backend=backend,
        runtime_backend=runtime_backend, capacity=capacity, iteration=iteration,
        blas_threads=1,
    )
    elapsed = time.perf_counter() - started
    return index, pair, {
        "k_index": int(index),
        "wall_time_s": float(elapsed),
        "peak_rss_bytes": _peak_rss_bytes(),
    }


def _runtime_process_pool(max_workers: int) -> ProcessPoolExecutor:
    """Create a forked pool where supported, avoiding stdin/forkserver failures."""
    try:
        context = multiprocessing.get_context("fork")
    except ValueError:
        return ProcessPoolExecutor(max_workers=max_workers)
    return ProcessPoolExecutor(max_workers=max_workers, mp_context=context)


def _runtime_spectrum_batch(
    indices: Iterable[int], kpoints: np.ndarray, grid_size: int, potential: np.ndarray,
    config: WireSPConfig, *, backend: str, runtime_backend: str, capacity: int,
    iteration: int, workers: int, blas_threads: int = 1,
    on_before: Callable[[int], None] | None = None,
    on_result: Callable[
        [int, tuple[list[Candidate], list[Candidate]], dict[str, object]], None
    ] | None = None,
) -> tuple[dict[int, tuple[list[Candidate], list[Candidate]]], list[dict[str, object]]]:
    """Evaluate a sorted k-point batch with one bounded execution policy."""
    ordered = sorted({int(index) for index in indices})
    if any(index < 0 or index >= len(kpoints) for index in ordered):
        raise ValueError("wire runtime batch k-point index is malformed")
    if isinstance(workers, bool) or not isinstance(workers, int) or workers < 1:
        raise ValueError("wire runtime batch worker count is malformed")
    results: dict[int, tuple[list[Candidate], list[Candidate]]] = {}
    metrics: list[dict[str, object]] = []
    if workers == 1:
        for index in ordered:
            if on_before is not None:
                on_before(index)
            started = time.perf_counter()
            pair = _run_runtime_spectrum(
                grid_size, float(kpoints[index]), potential, config, backend=backend,
                runtime_backend=runtime_backend, capacity=capacity, iteration=iteration,
                blas_threads=blas_threads,
            )
            observation = {
                "k_index": int(index),
                "wall_time_s": float(time.perf_counter() - started),
                "peak_rss_bytes": _peak_rss_bytes(),
            }
            if on_result is not None:
                on_result(index, pair, observation)
            results[index] = pair
            metrics.append(observation)
        return results, metrics

    executor: ProcessPoolExecutor | None = None
    futures: dict[int, Any] = {}
    try:
        executor = _runtime_process_pool(max_workers=workers)
        for index in ordered:
            if on_before is not None:
                on_before(index)
            futures[index] = executor.submit(
                _runtime_spectrum_job, index, grid_size, float(kpoints[index]), potential, config,
                backend=backend, runtime_backend=runtime_backend, capacity=capacity,
                iteration=iteration,
            )
        for index in ordered:
            returned_index, pair, observation = futures[index].result()
            if returned_index != index:
                raise ValueError("wire runtime batch returned an unexpected k-point index")
            if on_result is not None:
                on_result(index, pair, observation)
            results[index] = pair
            metrics.append(observation)
    finally:
        if executor is not None:
            executor.shutdown(wait=True, cancel_futures=True)
    return results, metrics


def runtime_execution_plan(
    grid_size: int, kpoint_count: int, *, requested_workers: int = 1,
    remaining_kpoints: int | None = None, measured_peak_rss_bytes: int | None = None,
    available_memory_bytes: int | None = None, stage: str = "iteration",
) -> dict[str, object]:
    """Cap isolated sparse workers by CPU, remaining k points, and safe RAM."""
    if isinstance(grid_size, bool) or not isinstance(grid_size, int) or grid_size < 3:
        raise ValueError("wire runtime grid size is malformed")
    if isinstance(kpoint_count, bool) or not isinstance(kpoint_count, int) or kpoint_count < 1:
        raise ValueError("wire runtime k_parallel count is malformed")
    if isinstance(requested_workers, bool) or not isinstance(requested_workers, int) or \
            not 1 <= requested_workers <= RUNTIME_MAX_WORKERS:
        raise ValueError(f"wire runtime workers must be in [1, {RUNTIME_MAX_WORKERS}]")
    if remaining_kpoints is None:
        remaining_kpoints = kpoint_count
    if isinstance(remaining_kpoints, bool) or not isinstance(remaining_kpoints, int) or \
            not 0 <= remaining_kpoints <= kpoint_count:
        raise ValueError("wire runtime remaining k_parallel count is malformed")
    if stage not in ("iteration", "final-spectrum"):
        raise ValueError("wire runtime execution stage is malformed")
    available_cpu = os.cpu_count() or 1
    available_memory = _available_memory_bytes() if available_memory_bytes is None else available_memory_bytes
    if requested_workers > 1 and measured_peak_rss_bytes is None:
        raise ValueError("wire runtime measured RSS is required for parallel workers")
    if measured_peak_rss_bytes is not None:
        _validate_measured_peak_rss(measured_peak_rss_bytes)
    if requested_workers > 1 and available_memory is None:
        raise ValueError("wire runtime available memory is required for parallel workers")
    if available_memory is not None and (
        isinstance(available_memory, bool) or not isinstance(available_memory, int) or available_memory < 0
    ):
        raise ValueError("wire runtime available memory is malformed")
    memory_cap = RUNTIME_MAX_WORKERS
    if measured_peak_rss_bytes is not None:
        if available_memory is not None:
            safe_bytes = max(0, available_memory - RUNTIME_MEMORY_RESERVE_BYTES)
            memory_cap = safe_bytes // int(RUNTIME_MEMORY_SAFETY_FACTOR * measured_peak_rss_bytes)
    workers = min(requested_workers, available_cpu, kpoint_count, remaining_kpoints or 1, memory_cap or 1)
    return _runtime_execution_policy(
        workers=int(workers), remaining_kpoints=remaining_kpoints,
        measured_peak_rss_bytes=measured_peak_rss_bytes,
        available_memory_bytes=available_memory, stage=stage,
    )


def _run_preflight_case(
    config: WireSPConfig, grid_size: int, backend: str, fragment_dir: Path | None = None,
    *, blas_threads: int = 1,
) -> PreflightResult:
    # Each case owns its Hamiltonian/eigensolver arrays.  The optional worker
    # pool is deliberately capped by run_preflight_set and BLAS is kept at one
    # thread so workers cannot multiply memory or oversubscribe the host.
    with _blas_thread_context(blas_threads):
        if fragment_dir is None:
            return run_preflight(config, grid_size, backend=backend)
        return run_preflight(config, grid_size, backend=backend, fragment_dir=fragment_dir)


def run_preflight_set(
    config: WireSPConfig, *, backend: str, workers: int = 1,
    fragment_dir: Path | None = None,
) -> list[PreflightResult]:
    """Run independent grid preflights with a bounded worker count."""
    if isinstance(workers, bool) or not isinstance(workers, int) or not 1 <= workers <= 2:
        raise ValueError("wire preflight workers must be 1 or 2")
    grid_sizes = tuple(config.grid_sizes)
    if workers == 1 or len(grid_sizes) < 2:
        return [
            _run_preflight_case(
                config, size, backend, fragment_dir,
                blas_threads=int(runtime_execution_plan(size, config.kpar_points)["blas_threads"]),
            )
            for size in grid_sizes
        ]
    results: dict[int, PreflightResult] = {}
    with ThreadPoolExecutor(max_workers=min(workers, len(grid_sizes))) as executor:
        futures = {
            executor.submit(
                _run_preflight_case, config, size, backend, fragment_dir,
                blas_threads=1,
            ): size
            for size in grid_sizes
        }
        for future in as_completed(futures):
            size = futures[future]
            results[size] = future.result()
    return [results[size] for size in grid_sizes]


def _preflight_provenance(config: WireSPConfig, backend: str) -> dict[str, object]:
    identity = _preflight_backend_identity(config, backend)
    return {
        "oracle_version": ORACLE_VERSION,
        "configuration_hash": _sha256(config.as_dict()),
        **identity,
        "backend_identity": identity,
    }


def preflight_record_payload(
    config: WireSPConfig, results: Iterable[PreflightResult], *, backend: str,
) -> dict[str, object]:
    """Build the small checked-in record consumed before SC runtime cases."""
    rows = list(results)
    if [row.grid_size for row in rows] != list(config.grid_sizes):
        raise ValueError("wire preflight record requires one result per configured grid")
    for row in rows:
        row.require_valid()
        if row.offsets_eV != tuple(config.preflight_offsets_eV) or \
                row.kpar_values_A_inv != tuple(float(value) for value in config.kpar_values):
            raise ValueError("wire preflight record result coverage mismatches configuration")
    configuration = config.as_dict()
    return {
        "schema": PREFLIGHT_SCHEMA,
        "oracle_version": ORACLE_VERSION,
        "configuration": configuration,
        "candidate_window_eV": list(config.candidate_window_eV),
        "base_window_eV": list(PREFLIGHT_BASE_WINDOW_EV),
        "potential_bounds_eV": list(config.potential_bounds_eV),
        "offsets_eV": list(config.preflight_offsets_eV),
        "grid_sizes": list(config.grid_sizes),
        "kpar_points": config.kpar_points,
        "kpar_max_A_inv": config.kpar_max_A_inv,
        "grids": {str(row.grid_size): _preflight_dict(row) for row in rows},
        "provenance": _preflight_provenance(config, backend),
    }


def _validate_preflight_record_payload(
    payload: Mapping[str, object], config: WireSPConfig, *, backend: str,
) -> None:
    required = {
        "schema", "oracle_version", "configuration", "candidate_window_eV", "base_window_eV",
        "potential_bounds_eV", "offsets_eV", "grid_sizes", "kpar_points", "kpar_max_A_inv",
        "grids", "provenance",
    }
    if set(payload) != required or payload["schema"] != PREFLIGHT_SCHEMA or \
            payload["oracle_version"] != ORACLE_VERSION:
        raise ValueError("wire preflight record schema identity is malformed or stale")
    configuration = payload["configuration"]
    expected_configuration = config.as_dict()
    if configuration != expected_configuration:
        raise ValueError("wire preflight record configuration is stale or mismatched")
    if payload["candidate_window_eV"] != list(CANDIDATE_WINDOW_EV) or \
            payload["base_window_eV"] != list(PREFLIGHT_BASE_WINDOW_EV) or \
            payload["potential_bounds_eV"] != [-0.5, 0.5] or \
            payload["offsets_eV"] != [-0.5, 0.0, 0.5] or \
            payload["grid_sizes"] != list(config.grid_sizes) or \
            payload["kpar_points"] != config.kpar_points or \
            payload["kpar_max_A_inv"] != config.kpar_max_A_inv:
        raise ValueError("wire preflight record window, grid, k, or offset coverage is stale")
    if not isinstance(configuration, dict):
        raise ValueError("wire preflight record configuration is malformed")
    window = {
        "candidate_min_eV": payload["candidate_window_eV"][0],
        "candidate_max_eV": payload["candidate_window_eV"][1],
        "potential_min_eV": payload["potential_bounds_eV"][0],
        "potential_max_eV": payload["potential_bounds_eV"][1],
        "coverage": "all grids, all k_parallel points, offsets -0.5/0/+0.5 eV",
        "grids": payload["grids"],
    }
    _validate_preflight_window(window, configuration, config.grid_sizes)
    provenance = payload["provenance"]
    expected_provenance = _preflight_provenance(config, backend)
    if provenance != expected_provenance:
        raise ValueError("wire preflight record provenance is stale or mismatched")


def write_preflight_record(
    config: WireSPConfig, results: Iterable[PreflightResult], output: Path, *, backend: str,
) -> Path:
    payload = preflight_record_payload(config, results, backend=backend)
    _walk_nonfinite(payload)
    path = Path(output)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    return path


def _preflight_result_from_dict(value: Mapping[str, object]) -> PreflightResult:
    return PreflightResult(
        grid_size=int(value["grid_size"]),
        offsets_eV=tuple(float(item) for item in value["offsets_eV"]),
        kpar_values_A_inv=tuple(float(item) for item in value["kpar_values_A_inv"]),
        returned_counts=tuple(int(item) for item in value["returned_counts"]),
        manifold_counts=tuple(tuple(int(item) for item in pair) for pair in value["manifold_counts"]),
        capacity=int(value["capacity"]),
    )


def read_preflight_record(
    path: Path, config: WireSPConfig, *, backend: str,
) -> dict[str, object]:
    payload = _read_json(Path(path))
    _validate_preflight_record_payload(payload, config, backend=backend)
    return payload


def _diis_mix(
    old: np.ndarray, fixed: np.ndarray, history: list[np.ndarray], residuals: list[np.ndarray],
    alpha: float, maximum_history: int, iteration: int,
    diagnostics: dict[str, object] | None = None,
) -> np.ndarray:
    residual = fixed - old
    if diagnostics is not None:
        diagnostics.clear()
        diagnostics.update({
            "mode": "linear",
            "coefficient_norm": None,
            "objective": None,
        })
    if iteration <= maximum_history or maximum_history < 2:
        mixed = old + alpha * residual
    else:
        m = min(iteration - 1, maximum_history)
        coefficients = _diis_coefficients(residuals, maximum_history=m)
        if coefficients is None:
            if diagnostics is not None:
                diagnostics["mode"] = "linear-fallback"
            mixed = old + alpha * residual
        else:
            extrapolated = sum(
                coefficient * value for coefficient, value in zip(coefficients, history[-m:])
            )
            candidate = (1.0 - alpha) * old + alpha * extrapolated
            if np.all(np.isfinite(candidate)):
                mixed = candidate
                if diagnostics is not None:
                    matrix = np.column_stack([
                        np.asarray(value, dtype=float).reshape(-1)
                        for value in residuals[-m:]
                    ])
                    diagnostics.update({
                        "mode": "svd",
                        "coefficient_norm": float(np.linalg.norm(coefficients)),
                        "objective": float(np.linalg.norm(matrix @ coefficients)),
                    })
            else:
                mixed = old + alpha * residual
                if diagnostics is not None:
                    diagnostics["mode"] = "linear-fallback"
    if maximum_history > 0:
        history.append(old.copy())
        residuals.append(residual.copy())
        del history[:-maximum_history]
        del residuals[:-maximum_history]
    return mixed


def _diis_coefficients(
    residuals: list[np.ndarray], *, maximum_history: int,
) -> np.ndarray | None:
    """Return bounded constrained-Pulay coefficients or request linear fallback."""
    m = min(len(residuals), int(maximum_history))
    if m < 2:
        return None
    matrix = np.column_stack([
        np.asarray(value, dtype=float).reshape(-1) for value in residuals[-m:]
    ])
    if not np.all(np.isfinite(matrix)):
        return None
    c0 = np.full(m, 1.0 / m, dtype=float)
    try:
        _, _, nullspace_rows = np.linalg.svd(
            np.ones((1, m), dtype=float), full_matrices=True
        )
        nullspace = nullspace_rows[1:, :].T
        baseline = matrix @ c0
        projected = matrix @ nullspace
        left, singular_values, right = np.linalg.svd(projected, full_matrices=False)
    except np.linalg.LinAlgError:
        return None
    if not np.all(np.isfinite(singular_values)) or singular_values.size == 0:
        return None
    scale = float(singular_values[0])
    if not np.isfinite(scale) or scale <= 0.0:
        return None
    rank = int(np.count_nonzero(singular_values > DIIS_SVD_RCOND * scale))
    if rank < 1:
        return None
    condition = scale / float(singular_values[rank - 1])
    if not np.isfinite(condition) or condition > 1.0 / DIIS_SVD_RCOND:
        return None
    projected_left = left[:, :rank]
    projected_right = right[:rank, :].T
    gradient = projected_left.T @ -baseline
    solution = projected_right @ (gradient / singular_values[:rank])
    coefficient_limit = DIIS_COEFFICIENT_NORM_LIMIT * m
    radius_squared = coefficient_limit ** 2 - float(np.dot(c0, c0))
    if not np.isfinite(radius_squared) or radius_squared <= 0.0:
        return None
    radius = float(np.sqrt(radius_squared))

    def regularized_solution(lam: float) -> np.ndarray:
        factors = singular_values[:rank] / (singular_values[:rank] ** 2 + lam)
        return projected_right @ (factors * gradient)

    solution_norm = float(np.linalg.norm(solution))
    if not np.isfinite(solution_norm):
        return None
    if solution_norm > radius:
        lower, upper = 0.0, max(scale ** 2, 1.0)
        while float(np.linalg.norm(regularized_solution(upper))) > radius:
            upper *= 2.0
            if not np.isfinite(upper):
                return None
        for _ in range(80):
            midpoint = 0.5 * (lower + upper)
            if float(np.linalg.norm(regularized_solution(midpoint))) > radius:
                lower = midpoint
            else:
                upper = midpoint
        solution = regularized_solution(upper)
    coefficients = c0 + nullspace @ solution
    if not np.all(np.isfinite(coefficients)):
        return None
    if not np.isclose(np.sum(coefficients), 1.0, rtol=0.0, atol=1.0e-12):
        return None
    coefficient_norm = float(np.linalg.norm(coefficients))
    if coefficient_norm > coefficient_limit:
        if coefficient_norm <= coefficient_limit * (1.0 + 1.0e-12):
            solution_norm = float(np.linalg.norm(solution))
            if solution_norm <= 0.0 or not np.isfinite(solution_norm):
                return None
            coefficients = c0 + nullspace @ (solution * (radius / solution_norm))
        else:
            return None
    if not np.all(np.isfinite(coefficients)) or \
            np.linalg.norm(coefficients) > coefficient_limit:
        return None
    objective = float(np.linalg.norm(matrix @ coefficients))
    baseline_objective = float(np.linalg.norm(baseline))
    if not np.isfinite(objective) or not np.isfinite(baseline_objective) or \
            objective > baseline_objective * (1.0 + 1.0e-12):
        return None
    return coefficients


def _grid_record_unlocked(
    config: WireSPConfig, grid_size: int, capacity: int, *, backend: str,
    checkpoint_dir: Path | None = None, runtime_backend: str | None = None,
    runtime_workers: int = 1, measured_peak_rss_bytes: int | None = None,
) -> dict[str, object]:
    x, y = cell_center_coordinates(grid_size, config.width_A, config.height_A)
    potential = np.zeros((grid_size, grid_size), dtype=float)
    kpoints, kweights = config.kpar_values, config.kpar_weights
    history: list[np.ndarray] = []
    residuals: list[np.ndarray] = []
    mixer_history: list[dict[str, object]] = []
    checkpoint_root = None if checkpoint_dir is None else Path(checkpoint_dir)
    if runtime_backend is None:
        runtime_backend = "dense" if backend == "numpy" else "sparse"
    if runtime_backend not in ("dense", "sparse"):
        raise ValueError(f"unknown wire runtime backend: {runtime_backend}")
    progress_path = (
        None if checkpoint_root is None else _runtime_progress_path(checkpoint_root, grid_size)
    )
    config_hash = _sha256(config.as_dict())
    start_iteration = 1
    resume_completed: dict[int, str] = {}
    resume_final = False
    resume_final_iteration = 0
    resume_fixed_point_iteration = 0
    resume_converged = False
    resume_delta = float("inf")
    resume_stage = "iteration"
    resume_stage_status = "idle"
    resume_stage_k_index: int | None = None
    resume_runtime_execution: dict[str, object] = {}
    if progress_path is not None and progress_path.exists():
        try:
            progress = _read_json(progress_path)
            if progress.get("schema") != RUNTIME_PROGRESS_SCHEMA or \
                    progress.get("configuration_hash") != config_hash or \
                    progress.get("grid_size") != grid_size or \
                    progress.get("runtime_backend") != runtime_backend or \
                    progress.get("solver_identity") != (
                        RUNTIME_BACKEND_ID if runtime_backend == "sparse" else "numpy.linalg.eigh"
                    ) or progress.get("backend_identity") != _runtime_backend_identity(
                        config, runtime_backend
                    ) or progress.get("diis_algorithm") != DIIS_ALGORITHM_ID:
                raise ValueError("runtime progress is stale or mismatched")
            potential = np.asarray(progress["potential_eV"], dtype=float)
            history = [np.asarray(value, dtype=float) for value in progress["history"]]
            residuals = [np.asarray(value, dtype=float) for value in progress["residuals"]]
            mixer_history = [dict(value) for value in progress.get("mixer_history", [])]
            if len(history) != len(residuals):
                raise ValueError("runtime history and residual arrays must have equal lengths")
            if len(history) > config.diis_history:
                raise ValueError("runtime history exceeds configured diis_history")
            raw_runtime_execution = progress.get("runtime_execution", {})
            if not isinstance(raw_runtime_execution, dict):
                raise ValueError("runtime execution policy is malformed")
            resume_runtime_execution = dict(raw_runtime_execution)
            if "measured_peak_rss_bytes" in resume_runtime_execution and \
                    resume_runtime_execution["measured_peak_rss_bytes"] is not None:
                _validate_measured_peak_rss(
                    resume_runtime_execution["measured_peak_rss_bytes"]
                )
            raw_runtime_execution_history = resume_runtime_execution.get("iterations", [])
            if not isinstance(raw_runtime_execution_history, list):
                raise ValueError("runtime execution history is malformed")
            for historical_execution in raw_runtime_execution_history:
                if isinstance(historical_execution, Mapping) and \
                        historical_execution.get("measured_peak_rss_bytes") is not None:
                    _validate_measured_peak_rss(
                        historical_execution["measured_peak_rss_bytes"]
                    )
            if not all(
                isinstance(value, dict) and
                set(value) == {
                    "iteration", "mode", "coefficient_norm", "objective",
                    "potential_change_eV",
                }
                and isinstance(value["iteration"], int)
                and value["mode"] in ("linear", "svd", "linear-fallback")
                and all(
                    item is None or isinstance(item, (int, float))
                    for item in (
                        value["coefficient_norm"], value["objective"],
                        value["potential_change_eV"],
                    )
                )
                for value in mixer_history
            ):
                raise ValueError("runtime mixer history is malformed")
            if potential.shape != (grid_size, grid_size) or not np.all(np.isfinite(potential)) or \
                    not all(value.shape == potential.shape and np.all(np.isfinite(value))
                            for value in history + residuals):
                raise ValueError("runtime progress arrays are malformed")
            start_iteration = int(progress["iteration"])
            if start_iteration < 1 or start_iteration > config.max_iterations + 1:
                raise ValueError("runtime progress iteration is malformed")
            resume_stage = progress.get("stage", "iteration")
            resume_stage_status = progress.get("stage_status", "idle")
            resume_stage_k_index = progress.get("k_index")
            if resume_stage not in ("iteration", "final-spectrum") or \
                    not isinstance(resume_stage_status, str) or \
                    (resume_stage_k_index is not None and (
                        isinstance(resume_stage_k_index, bool) or
                        not isinstance(resume_stage_k_index, int) or
                        not 0 <= resume_stage_k_index < len(kpoints))):
                raise ValueError("runtime progress stage is malformed")
            expected_potential_hash = _sha256(potential.tolist())
            if progress.get("potential_hash") != expected_potential_hash:
                raise ValueError("runtime progress potential digest mismatch")
            for item in progress["completed_k"]:
                if not isinstance(item, dict) or set(item) != {"k_index", "sha256"}:
                    raise ValueError("runtime progress fragment manifest is malformed")
                index, digest = item["k_index"], item["sha256"]
                if isinstance(index, bool) or not isinstance(index, int) or not 0 <= index < len(kpoints) or \
                        not isinstance(digest, str):
                    raise ValueError("runtime progress fragment manifest is malformed")
                resume_completed[index] = digest
            # A process may be interrupted after an atomic fragment replace
            # but before the manifest replace.  Adopt only fragments whose
            # metadata, candidate arrays, and digest validate for this exact
            # iteration/potential; stale files remain ignored and are safely
            # recomputed below.
            if checkpoint_root is not None:
                resume_potential_hash = _sha256(potential.tolist())
                for index, kpar in enumerate(kpoints):
                    if index in resume_completed:
                        continue
                    fragment = _runtime_fragment_path(
                        checkpoint_root, grid_size, start_iteration, index
                    )
                    if not fragment.exists():
                        continue
                    expected_metadata = {
                        "schema": RUNTIME_FRAGMENT_SCHEMA,
                        "configuration_hash": config_hash,
                        "grid_size": int(grid_size),
                        "iteration": int(start_iteration),
                        "k_index": int(index),
                        "kpar_A_inv": float(kpar),
                        "potential_hash": resume_potential_hash,
                        "runtime_backend": runtime_backend,
                        "solver_identity": (
                            RUNTIME_BACKEND_ID if runtime_backend == "sparse"
                            else "numpy.linalg.eigh"
                        ),
                        "diis_algorithm": DIIS_ALGORITHM_ID,
                    }
                    try:
                        digest = _file_sha256(fragment)
                        metadata, arrays = _read_runtime_fragment(
                            fragment, expected_digest=digest
                        )
                        _candidates_from_runtime_fragment(
                            metadata, arrays, expected_metadata=expected_metadata, config=config
                        )
                    except (OSError, ValueError, KeyError):
                        continue
                    resume_completed[index] = digest
                if resume_completed:
                    _write_json_atomic(
                        progress_path,
                        _runtime_progress_payload(
                            config, grid_size, start_iteration, potential, history, residuals,
                            resume_completed, runtime_backend=runtime_backend,
                            stage=resume_stage, stage_status=resume_stage_status,
                            k_index=resume_stage_k_index,
                            mixer_history=mixer_history,
                            runtime_execution=resume_runtime_execution,
                        ),
                    )
            if resume_stage == "final-spectrum":
                resume_final = True
                resume_final_iteration = start_iteration
                resume_fixed_point_iteration = int(
                    progress.get("fixed_point_iteration", start_iteration - 1)
                )
                resume_converged = bool(progress.get("converged", True))
                resume_delta = float(progress.get("potential_change_eV", 0.0))
        except (OSError, TypeError, ValueError, KeyError) as exc:
            raise ValueError(f"wire runtime progress cannot be resumed: {exc}") from exc
    converged = False
    delta = float("inf")
    iterations = 0
    last = None
    raw_runtime_execution_history = resume_runtime_execution.get("iterations", [])
    if not isinstance(raw_runtime_execution_history, list):
        raise ValueError("runtime execution history is malformed")
    runtime_execution_history = _compact_runtime_execution_history(raw_runtime_execution_history)
    if resume_final:
        # Final-spectrum progress already follows a completed fixed-point loop;
        # reuse its fragments without re-entering the loop on resume.
        converged = resume_converged
        delta = resume_delta
        iterations = resume_fixed_point_iteration
        last = ([], [], None, None, None)
        start_iteration = config.max_iterations + 1
    for iterations in range(start_iteration, config.max_iterations + 1):
        iteration_started = time.perf_counter()
        _validate_runtime_potential(
            potential, config, backend=backend, grid_size=grid_size, iteration=iterations,
            kpar=None, returned_count=0, capacity=capacity, status="pre-solve",
        )
        spectra: list[list[Candidate]] = []
        selected: list[list[Candidate]] = []
        potential_hash = _sha256(potential.tolist())
        completed_k = dict(resume_completed) if iterations == start_iteration else {}
        iteration_spectra: dict[int, tuple[list[Candidate], list[Candidate]]] = {}
        iteration_metrics: list[dict[str, object]] = []
        expected_metadata_by_index: dict[int, dict[str, object]] = {}
        missing_indices: list[int] = []
        for k_index, kpar in enumerate(kpoints):
            expected_metadata = {
                "schema": RUNTIME_FRAGMENT_SCHEMA,
                "configuration_hash": config_hash,
                "grid_size": int(grid_size),
                "iteration": int(iterations),
                "k_index": int(k_index),
                "kpar_A_inv": float(kpar),
                "potential_hash": potential_hash,
                "runtime_backend": runtime_backend,
                "solver_identity": RUNTIME_BACKEND_ID if runtime_backend == "sparse" else "numpy.linalg.eigh",
                "diis_algorithm": DIIS_ALGORITHM_ID,
            }
            expected_metadata_by_index[k_index] = expected_metadata
            fragment_path = (
                None if checkpoint_root is None else
                _runtime_fragment_path(checkpoint_root, grid_size, iterations, k_index)
            )
            if fragment_path is not None and k_index in completed_k:
                try:
                    metadata, arrays = _read_runtime_fragment(
                        fragment_path, expected_digest=completed_k[k_index]
                    )
                    iteration_spectra[k_index] = _candidates_from_runtime_fragment(
                        metadata, arrays, expected_metadata=expected_metadata, config=config
                    )
                    continue
                except (OSError, ValueError, KeyError):
                    # A stale or interrupted fragment is recomputed and atomically replaced.
                    completed_k.pop(k_index, None)
            missing_indices.append(k_index)

        execution_plan = runtime_execution_plan(
            grid_size, len(kpoints), requested_workers=runtime_workers,
            remaining_kpoints=len(missing_indices),
            measured_peak_rss_bytes=measured_peak_rss_bytes,
        )
        runtime_execution = dict(execution_plan)
        runtime_execution["iterations"] = list(runtime_execution_history)
        runtime_execution["iteration"] = int(iterations)

        def on_iteration_result(
            index: int, pair: tuple[list[Candidate], list[Candidate]],
            metrics: dict[str, object],
        ) -> None:
            iteration_spectra[index] = pair
            iteration_metrics.append({**metrics, "iteration": int(iterations)})
            fragment_path = (
                None if checkpoint_root is None else
                _runtime_fragment_path(checkpoint_root, grid_size, iterations, index)
            )
            if fragment_path is not None:
                completed_k[index] = _write_runtime_fragment(
                    fragment_path, expected_metadata_by_index[index],
                    _runtime_fragment_arrays(pair[0]),
                )
            if progress_path is not None:
                runtime_execution["worker_observations"] = list(iteration_metrics)
                _write_json_atomic(
                    progress_path,
                    _runtime_progress_payload(
                        config, grid_size, iterations, potential, history, residuals, completed_k,
                        runtime_backend=runtime_backend,
                        mixer_history=mixer_history,
                        runtime_execution=runtime_execution,
                    ),
                )

        try:
            _runtime_spectrum_batch(
                missing_indices, kpoints, grid_size, potential, config,
                backend=backend, runtime_backend=runtime_backend, capacity=capacity,
                iteration=iterations, workers=int(execution_plan["workers"]),
                blas_threads=int(execution_plan["blas_threads"]),
                on_result=on_iteration_result,
            )
        except ValueError as exc:
            context = _runtime_context(
                config, backend=backend, grid_size=grid_size, iteration=iterations,
                kpar=None, potential=potential, returned_count="unknown",
                capacity=capacity, status="candidate-selection",
            )
            raise ValueError(f"{context}: {exc}") from exc
        for k_index in range(len(kpoints)):
            candidates, chosen = iteration_spectra[k_index]
            try:
                returned_count = len(candidates)
            except TypeError as exc:
                raise ValueError("wire runtime fragment candidate list is malformed") from exc
            if returned_count >= capacity:
                context = _runtime_context(
                    config, backend=backend, grid_size=grid_size, iteration=iterations,
                    kpar=float(kpoints[k_index]), potential=potential, returned_count=returned_count,
                    capacity=capacity, status="candidate-capacity",
                )
                raise ValueError(f"{context}: wire runtime candidate capacity saturated")
            spectra.append(candidates)
            selected.append(chosen)
        iteration_elapsed = float(time.perf_counter() - iteration_started)
        runtime_execution["iteration_wall_time_s"] = iteration_elapsed
        runtime_execution["worker_observations"] = list(iteration_metrics)
        runtime_execution_history.append(
            _runtime_execution_summary(runtime_execution, fallback_iteration=iterations)
            or {"iteration": int(iterations)}
        )
        runtime_execution_history = runtime_execution_history[-RUNTIME_EXECUTION_HISTORY_LIMIT:]
        runtime_execution["iterations"] = list(runtime_execution_history)
        resume_completed = {}
        energies = np.asarray([[c.energy for c in row] for row in selected])
        vectors = np.asarray([[c.vector for c in row] for row in selected]).transpose(0, 2, 1)
        manifolds = [[c.manifold for c in row] for row in selected]
        mu = find_charge_neutral_mu(
            energies, kpoints, config.temperature_K, quadrature_weights=kweights, manifolds=manifolds
        )
        charge = integrate_charge_density(
            energies, vectors, kpoints, kweights, mu, config.temperature_K,
            nx=grid_size, ny=grid_size, manifolds=manifolds,
        )
        rho = charge["hole_cm3"] - charge["electron_cm3"]
        poisson = solve_poisson_2d(rho, config.width_A, config.height_A, config.dielectric)
        _validate_runtime_potential(
            poisson, config, backend=backend, grid_size=grid_size, iteration=iterations,
            kpar=None, returned_count=max((len(row) for row in spectra), default=0),
            capacity=capacity, status="poisson-solved",
        )
        previous = potential.copy()
        mixer_diagnostics: dict[str, object] = {}
        potential = _diis_mix(
            previous, poisson, history, residuals, config.mixing_alpha,
            config.diis_history, iterations,
            diagnostics=mixer_diagnostics,
        )
        _validate_runtime_potential(
            potential, config, backend=backend, grid_size=grid_size, iteration=iterations,
            kpar=None, returned_count=max((len(row) for row in spectra), default=0),
            capacity=capacity, status="mixed-potential",
        )
        delta = float(np.max(np.abs(potential - previous)))
        mixer_history.append({
            "iteration": int(iterations),
            "mode": mixer_diagnostics["mode"],
            "coefficient_norm": mixer_diagnostics["coefficient_norm"],
            "objective": mixer_diagnostics["objective"],
            "potential_change_eV": delta,
        })
        last = (spectra, selected, charge, rho, mu)
        converged = delta < config.tolerance_eV
        final_stage = converged or iterations == config.max_iterations
        if progress_path is not None:
            next_iteration = iterations + 1
            if not final_stage and next_iteration > config.max_iterations:
                next_iteration = iterations
            _write_json_atomic(
                progress_path,
                _runtime_progress_payload(
                    config, grid_size, next_iteration, potential, history, residuals, {},
                    runtime_backend=runtime_backend,
                    stage="final-spectrum" if final_stage else "iteration",
                    stage_status="ready" if final_stage else "idle",
                    fixed_point_iteration=iterations, converged=converged,
                    potential_change_eV=delta,
                    mixer_history=mixer_history,
                    runtime_execution=runtime_execution,
                ),
            )
            for fragment in checkpoint_root.glob(
                f"grid_{grid_size}_iteration_{iterations:03d}_k_*.npz"
            ):
                try:
                    fragment.unlink()
                except FileNotFoundError:
                    pass
        if converged:
            break
    if last is None:
        raise ValueError("wire SP loop produced no iteration")

    # Re-evaluate the reported observables at the returned fixed-point potential.
    spectra_by_index: dict[int, list[Candidate]] = {}
    selected_by_index: dict[int, list[Candidate]] = {}
    final_iteration = resume_final_iteration if resume_final else iterations + 1
    final_potential_hash = _sha256(potential.tolist())
    final_completed: dict[int, str] = dict(resume_completed) if resume_final else {}
    expected_final_metadata: dict[int, dict[str, object]] = {}
    missing_final_indices: list[int] = []
    for k_index, kpar in enumerate(kpoints):
        expected_metadata = {
            "schema": RUNTIME_FRAGMENT_SCHEMA,
            "configuration_hash": config_hash,
            "grid_size": int(grid_size),
            "iteration": int(final_iteration),
            "k_index": int(k_index),
            "kpar_A_inv": float(kpar),
            "potential_hash": final_potential_hash,
            "runtime_backend": runtime_backend,
            "solver_identity": RUNTIME_BACKEND_ID if runtime_backend == "sparse" else "numpy.linalg.eigh",
            "diis_algorithm": DIIS_ALGORITHM_ID,
        }
        expected_final_metadata[k_index] = expected_metadata
        fragment_path = (
            None if checkpoint_root is None else
            _runtime_fragment_path(checkpoint_root, grid_size, final_iteration, k_index)
        )
        if fragment_path is not None and fragment_path.exists():
            progress_digest = _file_sha256(fragment_path)
            try:
                metadata, arrays = _read_runtime_fragment(
                    fragment_path, expected_digest=progress_digest
                )
                final_pair = _candidates_from_runtime_fragment(
                    metadata, arrays, expected_metadata=expected_metadata, config=config
                )
                spectra_by_index[k_index], selected_by_index[k_index] = final_pair
                final_completed[k_index] = progress_digest
                continue
            except (OSError, ValueError, KeyError):
                final_completed.pop(k_index, None)
        missing_final_indices.append(k_index)

    final_runtime_execution = runtime_execution_plan(
        grid_size, len(kpoints), requested_workers=runtime_workers,
        remaining_kpoints=len(missing_final_indices),
        measured_peak_rss_bytes=measured_peak_rss_bytes,
        stage="final-spectrum",
    )
    final_runtime_execution["iteration"] = int(final_iteration)
    final_runtime_execution["iterations"] = list(runtime_execution_history)
    final_iteration_metrics: list[dict[str, object]] = []
    final_stage_started = time.perf_counter()

    def on_final_before(index: int) -> None:
        if progress_path is not None:
            final_runtime_execution["worker_observations"] = list(final_iteration_metrics)
            _write_json_atomic(
                progress_path,
                _runtime_progress_payload(
                    config, grid_size, final_iteration, potential, history, residuals,
                    final_completed, runtime_backend=runtime_backend,
                    stage="final-spectrum", stage_status="before-solve", k_index=index,
                    fixed_point_iteration=iterations, converged=converged,
                    potential_change_eV=delta,
                    mixer_history=mixer_history,
                    runtime_execution=final_runtime_execution,
                ),
            )

    def on_final_result(
        index: int, pair: tuple[list[Candidate], list[Candidate]],
        metrics: dict[str, object],
    ) -> None:
        spectra_by_index[index], selected_by_index[index] = pair
        final_iteration_metrics.append({**metrics, "iteration": int(final_iteration), "stage": "final-spectrum"})
        fragment_path = (
            None if checkpoint_root is None else
            _runtime_fragment_path(checkpoint_root, grid_size, final_iteration, index)
        )
        if fragment_path is not None:
            final_completed[index] = _write_runtime_fragment(
                fragment_path, expected_final_metadata[index], _runtime_fragment_arrays(pair[0])
            )
        if progress_path is not None:
            final_runtime_execution["worker_observations"] = list(final_iteration_metrics)
            _write_json_atomic(
                progress_path,
                _runtime_progress_payload(
                    config, grid_size, final_iteration, potential, history, residuals,
                    final_completed, runtime_backend=runtime_backend,
                    stage="final-spectrum", stage_status="after-solve", k_index=index,
                    fixed_point_iteration=iterations, converged=converged,
                    potential_change_eV=delta,
                    mixer_history=mixer_history,
                    runtime_execution=final_runtime_execution,
                ),
            )

    try:
        _runtime_spectrum_batch(
            missing_final_indices, kpoints, grid_size, potential, config,
            backend=backend, runtime_backend=runtime_backend, capacity=capacity,
            iteration=final_iteration,
            workers=int(final_runtime_execution["workers"]),
            blas_threads=int(final_runtime_execution["blas_threads"]),
            on_before=on_final_before, on_result=on_final_result,
        )
    except ValueError as exc:
        context = _runtime_context(
            config, backend=backend, grid_size=grid_size, iteration=iterations,
            kpar=None, potential=potential, returned_count="unknown",
            capacity=capacity, status="final-candidate-selection",
        )
        raise ValueError(f"{context}: {exc}") from exc
    final_runtime_execution["iteration_wall_time_s"] = float(
        time.perf_counter() - final_stage_started
    )
    final_runtime_execution["worker_observations"] = list(final_iteration_metrics)
    final_runtime_execution["observed_kpoints"] = len(final_iteration_metrics)
    observed_peak_rss = [
        int(item["peak_rss_bytes"])
        for item in final_iteration_metrics
        if isinstance(item.get("peak_rss_bytes"), (int, float))
    ]
    if observed_peak_rss:
        final_runtime_execution["observed_peak_rss_bytes"] = max(
            observed_peak_rss
        )
    spectra = []
    selected = []
    for k_index, kpar in enumerate(kpoints):
        if k_index not in missing_final_indices and progress_path is not None:
            _write_json_atomic(
                progress_path,
                _runtime_progress_payload(
                    config, grid_size, final_iteration, potential, history, residuals,
                    final_completed, runtime_backend=runtime_backend,
                    stage="final-spectrum", stage_status="reused", k_index=k_index,
                    fixed_point_iteration=iterations, converged=converged,
                    potential_change_eV=delta,
                    mixer_history=mixer_history,
                    runtime_execution=final_runtime_execution,
                ),
            )
        candidates, chosen = spectra_by_index[k_index], selected_by_index[k_index]
        try:
            returned_count = len(candidates)
        except TypeError as exc:
            raise ValueError("wire runtime fragment candidate list is malformed") from exc
        if returned_count >= capacity:
            context = _runtime_context(
                config, backend=backend, grid_size=grid_size, iteration=iterations,
                kpar=float(kpar), potential=potential, returned_count=returned_count,
                capacity=capacity, status="final-candidate-capacity",
            )
            raise ValueError(f"{context}: wire runtime candidate capacity saturated")
        spectra.append(candidates)
        selected.append(chosen)
    if progress_path is not None:
        _write_json_atomic(
            progress_path,
            _runtime_progress_payload(
                config, grid_size, final_iteration, potential, history, residuals,
                final_completed, runtime_backend=runtime_backend,
                stage="final-spectrum", stage_status="complete", k_index=None,
                fixed_point_iteration=iterations, converged=converged,
                potential_change_eV=delta,
                mixer_history=mixer_history,
                runtime_execution=final_runtime_execution,
            ),
        )
    energies = np.asarray([[c.energy for c in row] for row in selected])
    vectors = np.asarray([[c.vector for c in row] for row in selected]).transpose(0, 2, 1)
    manifolds = [[c.manifold for c in row] for row in selected]
    mu = find_charge_neutral_mu(
        energies, kpoints, config.temperature_K, quadrature_weights=kweights, manifolds=manifolds
    )
    charge = integrate_charge_density(
        energies, vectors, kpoints, kweights, mu, config.temperature_K,
        nx=grid_size, ny=grid_size, manifolds=manifolds,
    )
    rho = charge["hole_cm3"] - charge["electron_cm3"]
    residual = poisson_residual(potential, rho, config.width_A, config.height_A, config.dielectric)
    boundary = float(np.max(np.abs(np.concatenate((potential[0], potential[-1], potential[:, 0], potential[:, -1])))))
    cb_energies = [c.energy for row in selected for c in row if c.manifold == "cb"]
    candidate_counts = [len(row) for row in spectra]
    selected_rows = []
    for k_index, row in enumerate(selected):
        selected_rows.append({
            "kpar_A_inv": float(kpoints[k_index]),
            "energies_eV": [float(c.energy) for c in row],
            "manifolds": [c.manifold for c in row],
            "cb_weights": [float(c.cb_weight) for c in row],
            "vb_weights": [float(c.vb_weight) for c in row],
        })
    return {
        "grid_size": grid_size,
        "status": "converged" if converged else "diagnostic-iteration-cap",
        "converged": converged,
        "iterations": iterations,
        "potential_change_eV": delta,
        "maximum_potential_eV": float(np.max(np.abs(potential))),
        "lowest_selected_cb_energy_eV": float(min(cb_energies)),
        "line_charge_cm1": float(charge["line_charge_cm1"]),
        "neutrality_residual_cm1": float(abs(charge["line_charge_cm1"])),
        "poisson_residual_V_nm2": float(residual),
        "boundary_max_eV": boundary,
        "candidate_count_max": int(max(candidate_counts)),
        "candidate_counts": [int(value) for value in candidate_counts],
        "capacity": int(capacity),
        "selected_count": int(config.num_cb + config.num_vb),
        "returned_state_status": "complete",
        "manifold_classification": "ok",
        "x_A": x.tolist(),
        "y_A": y.tolist(),
        "potential_eV": potential.tolist(),
        "electron_density_cm3": charge["electron_cm3"].tolist(),
        "hole_density_cm3": charge["hole_cm3"].tolist(),
        "selected_states": selected_rows,
        "kramers_language": "Gamma-only" if np.isclose(kpoints[0], 0.0) else "not-used",
        "units": {
            "coordinates": "Angstrom",
            "energies": "eV",
            "potential": "eV",
            "line_charge": "cm^-1",
            "neutrality": "cm^-1",
            "poisson_residual": "V/nm^2",
        },
    }


def _grid_record(
    config: WireSPConfig, grid_size: int, capacity: int, *, backend: str,
    checkpoint_dir: Path | None = None, runtime_backend: str | None = None,
    runtime_workers: int = 1, measured_peak_rss_bytes: int | None = None,
) -> dict[str, object]:
    with _runtime_checkpoint_lock(checkpoint_dir):
        return _grid_record_unlocked(
            config, grid_size, capacity, backend=backend, checkpoint_dir=checkpoint_dir,
            runtime_backend=runtime_backend, runtime_workers=runtime_workers,
            measured_peak_rss_bytes=measured_peak_rss_bytes,
        )


def _preflight_dict(result: PreflightResult) -> dict[str, object]:
    return {
        "grid_size": result.grid_size,
        "offsets_eV": list(result.offsets_eV),
        "kpar_values_A_inv": list(result.kpar_values_A_inv),
        "returned_counts": list(result.returned_counts),
        "manifold_counts": [list(pair) for pair in result.manifold_counts],
        "maximum_returned_count": result.maximum_returned_count,
        "capacity": result.capacity,
    }


def _expected_rejection_dict(
    grid_size: int, failure: Mapping[str, object], *, attempted: bool,
) -> dict[str, object]:
    return {
        "grid_size": int(grid_size),
        "status": "expected-rejection" if attempted else "not-run-after-preflight-rejection",
        "failure": dict(failure),
    }


def _expected_rejection_record(
    grid_size: int, failure: Mapping[str, object], *, attempted: bool,
) -> dict[str, object]:
    return {
        "grid_size": int(grid_size),
        "status": "diagnostic-expected-rejection" if attempted else "not-run-after-preflight-rejection",
        "converged": False,
        "failure": dict(failure),
    }


def run_oracle(
    config: WireSPConfig | None = None, *, run_preflight: bool = True,
    diagnostic: bool = False, allow_expensive_canonical: bool = False,
    eigensolver: str = "auto", preflight_record_path: Path | None = None,
    checkpoint_dir: Path | None = None, runtime_workers: int = 1,
    measured_peak_rss_bytes: int | None = None,
) -> dict[str, object]:
    config = WireSPConfig() if config is None else config
    if not run_preflight:
        raise ValueError("wire preflight is mandatory; bypass is disabled")
    if not diagnostic and config.grid_sizes != (11, 21, 31):
        raise ValueError("canonical wire evidence requires grid sizes 11, 21, and 31")
    if not diagnostic and config.kpar_points != 41:
        raise ValueError("canonical wire evidence requires kpar_points=41")
    if not diagnostic and not allow_expensive_canonical:
        estimate = estimate_dense_execution(config)
        raise ValueError(
            "canonical execution requires explicit opt-in "
            f"(preflight_dense_solves={estimate['preflight_dense_solves']}, "
            f"runtime_sparse_solves={estimate['runtime_sparse_solves']}, "
            f"eigensolves<={estimate['eigensolve_count_upper_bound']}, "
            f"max_dense_dimension={estimate['max_dense_dimension']}, "
            f"max_dense_matrix_bytes={estimate['max_dense_matrix_bytes']})"
        )
    backend = resolve_eigensolver(eigensolver, diagnostic=diagnostic)
    runtime_backend = "dense" if diagnostic else "sparse"
    scipy_version = _scipy_version() if backend == "scipy" else None
    checked_in_preflight: dict[str, object] | None = None
    if not diagnostic or preflight_record_path is not None:
        record_path = DEFAULT_PREFLIGHT_RECORD if preflight_record_path is None else Path(preflight_record_path)
        if preflight_record_path is not None and not record_path.exists():
            generated = run_preflight_set(
                config, backend=backend, workers=1, fragment_dir=checkpoint_dir
            )
            write_preflight_record(config, generated, record_path, backend=backend)
        checked_in_preflight = read_preflight_record(record_path, config, backend=backend)
    preflight: dict[str, dict[str, object]] = {}
    records: list[dict[str, object]] = []
    preflight_failure: dict[str, object] | None = None
    for grid_size in config.grid_sizes:
        try:
            if checked_in_preflight is None:
                preflight_result = run_preflight_fn(config, grid_size, backend=backend)
            else:
                grids = checked_in_preflight["grids"]
                if not isinstance(grids, dict) or str(grid_size) not in grids or \
                        not isinstance(grids[str(grid_size)], dict):
                    raise ValueError("wire preflight record grid coverage is incomplete")
                preflight_result = _preflight_result_from_dict(grids[str(grid_size)])
        except ValueError as exc:
            if not diagnostic:
                raise
            if isinstance(exc, PreflightFailure):
                failure = dict(exc.context)
            else:
                failure = PreflightFailure(
                    grid_size=grid_size, offset_eV=None, kpar_A_inv=None, cause=exc,
                    backend=backend,
                ).context
            preflight_failure = failure
            preflight = {
                str(size): _expected_rejection_dict(size, failure, attempted=size == grid_size)
                for size in config.grid_sizes
            }
            records = [
                _expected_rejection_record(size, failure, attempted=size == grid_size)
                for size in config.grid_sizes
            ]
            break
        preflight[str(grid_size)] = _preflight_dict(preflight_result)
        records.append(
            _grid_record(
                config, grid_size, int(preflight_result.capacity), backend=backend,
                checkpoint_dir=checkpoint_dir, runtime_backend=runtime_backend,
                runtime_workers=runtime_workers,
                measured_peak_rss_bytes=measured_peak_rss_bytes,
            )
        )
    status = (
        "diagnostic-expected-rejection" if preflight_failure is not None else
        "converged" if all(record["converged"] for record in records) else
        "diagnostic-iteration-cap"
    )
    configuration = config.as_dict()
    result: dict[str, object] = {
        "schema": SCHEMA,
        "oracle_version": ORACLE_VERSION,
        "evidence_mode": "diagnostic" if diagnostic else "canonical",
        "status": status,
        "configuration": configuration,
        "material": {key: float(value) if isinstance(value, (float, int)) else value for key, value in MATERIAL.items()},
        "geometry": {
            "shape": "rectangle",
            "width_A": config.width_A,
            "height_A": config.height_A,
            "boundary": "all-edge-zero-Dirichlet",
            "coordinates": "cell-centered",
        },
        "solver": {
            "eigensolve": (
                "SciPy sparse Hermitian eigsh (shift-invert)"
                if runtime_backend == "sparse" else "NumPy dense Hermitian eigh"
            ),
            "charge": "independent envelope integration",
            "poisson": "dense 2-D Dirichlet solve",
        },
        "preflight_window": {
            "candidate_min_eV": config.candidate_window_eV[0],
            "candidate_max_eV": config.candidate_window_eV[1],
            "potential_min_eV": config.potential_bounds_eV[0],
            "potential_max_eV": config.potential_bounds_eV[1],
            "coverage": "all grids, all k_parallel points, offsets -0.5/0/+0.5 eV",
            "grids": preflight,
        },
        "sc_controls": {
            "max_iterations": config.max_iterations,
            "tolerance_eV": config.tolerance_eV,
            "mixing_alpha": config.mixing_alpha,
            "diis_history": config.diis_history,
            "temperature_K": config.temperature_K,
            "fermi_mode": config.fermi_mode,
            "kpar_points": config.kpar_points,
            "kpar_max_A_inv": config.kpar_max_A_inv,
            "donor_density_cm3": 0.0,
            "acceptor_density_cm3": 0.0,
        },
        "grids": records,
        "provenance": {
            "oracle_version": ORACLE_VERSION,
            "parameter_source": MATERIAL["source"],
            "parameter_source_hash": _sha256(MATERIAL),
            "configuration_hash": _sha256(configuration),
            "independence": "standalone independent implementation",
            "diis_algorithm": DIIS_ALGORITHM_ID,
            "backend": backend,
            "preflight_backend": PREFLIGHT_BACKEND_ID if backend == "scipy" else "numpy.linalg.eigh",
            "runtime_backend": RUNTIME_BACKEND_ID if runtime_backend == "sparse" else "numpy.linalg.eigh",
            "ritz_order_policy": RITZ_ORDER_POLICY_ID,
            "scipy_version": scipy_version,
            "lapack_driver": "evr" if backend == "scipy" else "numpy.linalg.eigh",
            "interval_selection": (
                "scipy evr subset_by_value with nextafter bounds and exact inclusive filter"
                if backend == "scipy" else "numpy full eigh with exact inclusive filter"
            ),
            "preflight_reuse": {
                "rule": "H(V)=H(0)-V*I; E(V)=E(0)-V",
                "base_window_eV": list(PREFLIGHT_BASE_WINDOW_EV),
                "offsets_eV": [-0.5, 0.0, 0.5],
                "scope": "one zero-potential solve per grid and k_parallel; no cross-kpar or nonuniform reuse",
            },
            "formulas": {
                "band_weights": "CB=bands 7-8; VB=bands 1-6",
                "occupation": "Fermi-Dirac at charge neutrality",
                "charge": "2*Simpson(dk_parallel)/(2*pi) with cm^-3 conversion",
                "poisson": "Laplacian(phi)=-rho/(epsilon_r*epsilon_0)",
                "selection": "energy, descending winning weight, stable returned ordinal",
                "near_degenerate": "projector and aggregate charge",
            },
        },
    }
    if preflight_failure is not None:
        result["preflight_failure"] = preflight_failure
    return result


def run_preflight_fn(config: WireSPConfig, grid_size: int, *, backend: str) -> PreflightResult:
    """Name-stable alias used internally so the public flag stays readable."""
    return run_preflight(config, grid_size, backend=backend)


def _walk_nonfinite(value: object, path: str = "root") -> None:
    if isinstance(value, float) and not np.isfinite(value):
        raise ValueError(f"non-finite oracle value at {path}")
    if isinstance(value, dict):
        for key, child in value.items():
            _walk_nonfinite(child, f"{path}.{key}")
    elif isinstance(value, list):
        for index, child in enumerate(value):
            _walk_nonfinite(child, f"{path}[{index}]")


def write_result(result: Mapping[str, object], output_dir: Path) -> Path:
    _walk_nonfinite(dict(result))
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)
    path = output / "wire_sp_oracle_v1.json"
    path.write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    return path


def _read_json(path: Path) -> dict[str, object]:
    try:
        payload = json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as exc:
        raise ValueError(f"malformed wire oracle JSON: {exc}") from exc
    if not isinstance(payload, dict):
        raise ValueError("wire oracle record must be a JSON object")
    _walk_nonfinite(payload)
    return payload


def _validate_configuration(
    configuration: object, expected_grid_sizes: tuple[int, ...], diagnostic: bool,
) -> None:
    if not isinstance(configuration, dict):
        raise ValueError("wire oracle configuration is malformed")
    expected_keys = set(WireSPConfig().as_dict())
    if set(configuration) != expected_keys:
        raise ValueError("wire oracle configuration keys do not match the exact contract")
    grids = configuration["grid_sizes"]
    if not isinstance(grids, list) or any(isinstance(n, bool) or not isinstance(n, int) for n in grids):
        raise ValueError("wire oracle grid configuration is malformed")
    if tuple(grids) != tuple(expected_grid_sizes):
        raise ValueError("wire oracle grid coverage mismatch")
    if not diagnostic and tuple(grids) != (11, 21, 31):
        raise ValueError("canonical wire evidence requires grid sizes 11, 21, and 31")
    fixed = {
        "width_A": 55.0,
        "height_A": 55.0,
        "fd_order": 2,
        "candidate_window_eV": list(CANDIDATE_WINDOW_EV),
        "potential_bounds_eV": [-0.5, 0.5],
        "preflight_offsets_eV": [-0.5, 0.0, 0.5],
        "mixing_alpha": 0.3,
        "diis_history": 7,
        "temperature_K": 300.0,
        "fermi_mode": "charge_neutrality",
        "num_cb": 4,
        "num_vb": 8,
        "dielectric": MATERIAL["eps_r"],
    }
    if any(configuration[key] != value for key, value in fixed.items()):
        raise ValueError("wire oracle configuration controls mismatch")
    kpar_maximum = configuration["kpar_max_A_inv"]
    if isinstance(kpar_maximum, bool) or not isinstance(kpar_maximum, (int, float)) or \
            not np.isfinite(kpar_maximum) or not 0.0 < kpar_maximum <= KPAR_MAX_A_INV:
        raise ValueError("wire oracle k_parallel maximum is malformed")
    if not diagnostic and kpar_maximum != KPAR_MAX_A_INV:
        raise ValueError("canonical wire evidence requires kpar_max_A_inv=0.2")
    kpoints = configuration["kpar_points"]
    if isinstance(kpoints, bool) or not isinstance(kpoints, int) or kpoints < 3 or kpoints % 2 == 0:
        raise ValueError("wire oracle k_parallel control is malformed")
    if not diagnostic and kpoints != 41:
        raise ValueError("canonical wire evidence requires kpar_points=41")
    iterations = configuration["max_iterations"]
    if isinstance(iterations, bool) or not isinstance(iterations, int) or iterations < 1:
        raise ValueError("wire oracle iteration control is malformed")
    if not diagnostic and iterations != 100:
        raise ValueError("canonical wire evidence requires max_iterations=100")
    tolerance = configuration["tolerance_eV"]
    if not isinstance(tolerance, (int, float)) or isinstance(tolerance, bool) or \
            not np.isfinite(tolerance) or tolerance <= 0.0:
        raise ValueError("wire oracle tolerance control is malformed")
    if not diagnostic and tolerance != 1.0e-8:
        raise ValueError("canonical wire evidence requires tolerance=1e-8 eV")


def _validate_preflight_window(
    preflight_window: object, configuration: dict[str, object], expected_grid_sizes: tuple[int, ...],
) -> None:
    required = {
        "candidate_min_eV", "candidate_max_eV", "potential_min_eV", "potential_max_eV",
        "coverage", "grids",
    }
    if not isinstance(preflight_window, dict) or set(preflight_window) != required:
        raise ValueError("wire oracle preflight contract is malformed")
    expected_window = {
        "candidate_min_eV": CANDIDATE_WINDOW_EV[0],
        "candidate_max_eV": CANDIDATE_WINDOW_EV[1],
        "potential_min_eV": -0.5,
        "potential_max_eV": 0.5,
        "coverage": "all grids, all k_parallel points, offsets -0.5/0/+0.5 eV",
    }
    if any(preflight_window[key] != value for key, value in expected_window.items()):
        raise ValueError("wire oracle preflight controls mismatch")
    grids = preflight_window["grids"]
    if not isinstance(grids, dict) or set(grids) != {str(n) for n in expected_grid_sizes}:
        raise ValueError("wire oracle preflight grid coverage is incomplete")
    expected_offsets = configuration["preflight_offsets_eV"]
    expected_kpoints = np.linspace(
        0.0, float(configuration["kpar_max_A_inv"]), int(configuration["kpar_points"])
    ).tolist()
    for grid_size in expected_grid_sizes:
        result = grids[str(grid_size)]
        required_result = {
            "grid_size", "offsets_eV", "kpar_values_A_inv", "returned_counts",
            "manifold_counts", "maximum_returned_count", "capacity",
        }
        if not isinstance(result, dict) or set(result) != required_result:
            raise ValueError("wire oracle preflight record is malformed")
        if result["grid_size"] != grid_size or result["offsets_eV"] != expected_offsets:
            raise ValueError("wire oracle preflight offsets or grid mismatch")
        try:
            actual_kpoints = np.asarray(result["kpar_values_A_inv"], dtype=float)
        except (TypeError, ValueError) as exc:
            raise ValueError("wire oracle preflight k_parallel values are malformed") from exc
        if actual_kpoints.shape != (len(expected_kpoints),) or not np.allclose(
            actual_kpoints, expected_kpoints, rtol=0.0, atol=1.0e-15
        ):
            raise ValueError("wire oracle preflight k_parallel coverage is incomplete")
        counts = result["returned_counts"]
        manifolds = result["manifold_counts"]
        if not isinstance(counts, list) or not all(
            isinstance(count, int) and not isinstance(count, bool) and count > 0 for count in counts
        ) or not isinstance(manifolds, list) or not all(
            isinstance(pair, list) and len(pair) == 2 and all(
                isinstance(value, int) and not isinstance(value, bool) and value >= 0 for value in pair
            ) for pair in manifolds
        ):
            raise ValueError("wire oracle preflight observations are malformed")
        expected_count = len(expected_offsets) * len(expected_kpoints)
        if len(counts) != expected_count or len(manifolds) != expected_count:
            raise ValueError("wire oracle preflight coverage is incomplete")
        if any(cb < 4 or vb < 8 for cb, vb in manifolds):
            raise ValueError("wire oracle preflight missing required manifold")
        maximum = max(counts)
        if result["maximum_returned_count"] != maximum:
            raise ValueError("wire oracle preflight maximum count is malformed")
        expected_capacity = max(32, int(np.ceil(1.25 * maximum)))
        if result["capacity"] != expected_capacity:
            raise ValueError("wire oracle preflight capacity is not the checked-in 1.25 multiple")
        if any(count >= expected_capacity for count in counts):
            raise ValueError("wire oracle preflight solver saturated capacity")


def _validate_preflight_rejection(
    preflight_window: object, failure: object, configuration: dict[str, object],
    expected_grid_sizes: tuple[int, ...], records: object,
) -> None:
    if not isinstance(failure, dict) or set(failure) != {
        "stage", "grid_size", "offset_eV", "kpar_A_inv", "exception_type", "message",
    }:
        raise ValueError("wire oracle preflight failure context is malformed")
    if failure["stage"] != "preflight" or failure["grid_size"] not in expected_grid_sizes:
        raise ValueError("wire oracle preflight failure context is malformed")
    for key in ("offset_eV", "kpar_A_inv"):
        value = failure[key]
        if value is not None and (
            isinstance(value, bool) or not isinstance(value, (int, float)) or not np.isfinite(value)
        ):
            raise ValueError("wire oracle preflight failure context is malformed")
    if not isinstance(failure["exception_type"], str) or not failure["exception_type"] or \
            not isinstance(failure["message"], str) or not failure["message"]:
        raise ValueError("wire oracle preflight failure context is malformed")
    if not isinstance(preflight_window, dict):
        raise ValueError("wire oracle preflight contract is malformed")
    required_window = {
        "candidate_min_eV", "candidate_max_eV", "potential_min_eV", "potential_max_eV",
        "coverage", "grids",
    }
    if set(preflight_window) != required_window or any(
        preflight_window[key] != value for key, value in {
            "candidate_min_eV": CANDIDATE_WINDOW_EV[0],
            "candidate_max_eV": CANDIDATE_WINDOW_EV[1],
            "potential_min_eV": -0.5,
            "potential_max_eV": 0.5,
            "coverage": "all grids, all k_parallel points, offsets -0.5/0/+0.5 eV",
        }.items()
    ):
        raise ValueError("wire oracle preflight controls mismatch")
    grids = preflight_window.get("grids")
    if not isinstance(grids, dict) or set(grids) != {str(n) for n in expected_grid_sizes}:
        raise ValueError("wire oracle preflight grid coverage is incomplete")
    failed_grid = int(failure["grid_size"])
    for grid_size in expected_grid_sizes:
        item = grids[str(grid_size)]
        if not isinstance(item, dict) or set(item) != {"grid_size", "status", "failure"}:
            raise ValueError("wire oracle preflight rejection record is malformed")
        expected_status = "expected-rejection" if grid_size == failed_grid else "not-run-after-preflight-rejection"
        if item["grid_size"] != grid_size or item["status"] != expected_status or item["failure"] != failure:
            raise ValueError("wire oracle preflight rejection record is malformed")
    if not isinstance(records, list) or len(records) != len(expected_grid_sizes):
        raise ValueError("wire oracle rejection grid coverage is incomplete")
    by_grid = {record.get("grid_size"): record for record in records if isinstance(record, dict)}
    if set(by_grid) != set(expected_grid_sizes):
        raise ValueError("wire oracle rejection grid coverage is incomplete")
    for grid_size in expected_grid_sizes:
        item = by_grid[grid_size]
        expected_status = "diagnostic-expected-rejection" if grid_size == failed_grid else "not-run-after-preflight-rejection"
        if set(item) != {"grid_size", "status", "converged", "failure"} or \
                item["status"] != expected_status or item["converged"] is not False or item["failure"] != failure:
            raise ValueError("wire oracle rejection grid record is malformed")
    expected_offsets = configuration["preflight_offsets_eV"]
    expected_kpoints = np.linspace(
        0.0, float(configuration["kpar_max_A_inv"]), int(configuration["kpar_points"])
    ).tolist()
    if failure["offset_eV"] is not None and not any(
        np.isclose(failure["offset_eV"], offset, rtol=0.0, atol=1.0e-15) for offset in expected_offsets
    ):
        raise ValueError("wire oracle preflight failure offset is outside the contract")
    if failure["kpar_A_inv"] is not None and not any(
        np.isclose(failure["kpar_A_inv"], kpar, rtol=0.0, atol=1.0e-15) for kpar in expected_kpoints
    ):
        raise ValueError("wire oracle preflight failure k_parallel value is outside the contract")


def _validate_sc_controls(sc_controls: object, configuration: dict[str, object]) -> None:
    expected = {
        "max_iterations": configuration["max_iterations"],
        "tolerance_eV": configuration["tolerance_eV"],
        "mixing_alpha": configuration["mixing_alpha"],
        "diis_history": configuration["diis_history"],
        "temperature_K": configuration["temperature_K"],
        "fermi_mode": configuration["fermi_mode"],
        "kpar_points": configuration["kpar_points"],
        "kpar_max_A_inv": configuration["kpar_max_A_inv"],
        "donor_density_cm3": 0.0,
        "acceptor_density_cm3": 0.0,
    }
    if sc_controls != expected:
        raise ValueError("wire oracle self-consistency controls mismatch")


def _validate_provenance(
    provenance: object, configuration: dict[str, object], *, diagnostic: bool,
) -> None:
    backend = "numpy" if diagnostic else "scipy"
    scipy_version = None if diagnostic else _scipy_version()
    expected = {
        "oracle_version": ORACLE_VERSION,
        "parameter_source": MATERIAL["source"],
        "parameter_source_hash": _sha256(MATERIAL),
        "configuration_hash": _sha256(configuration),
        "independence": "standalone independent implementation",
        "diis_algorithm": DIIS_ALGORITHM_ID,
        "backend": backend,
        "preflight_backend": PREFLIGHT_BACKEND_ID if backend == "scipy" else "numpy.linalg.eigh",
        "runtime_backend": RUNTIME_BACKEND_ID if backend == "scipy" else "numpy.linalg.eigh",
        "ritz_order_policy": RITZ_ORDER_POLICY_ID,
        "scipy_version": scipy_version,
        "lapack_driver": "evr" if backend == "scipy" else "numpy.linalg.eigh",
        "interval_selection": (
            "scipy evr subset_by_value with nextafter bounds and exact inclusive filter"
            if backend == "scipy" else "numpy full eigh with exact inclusive filter"
        ),
        "preflight_reuse": {
            "rule": "H(V)=H(0)-V*I; E(V)=E(0)-V",
            "base_window_eV": list(PREFLIGHT_BASE_WINDOW_EV),
            "offsets_eV": [-0.5, 0.0, 0.5],
            "scope": "one zero-potential solve per grid and k_parallel; no cross-kpar or nonuniform reuse",
        },
        "formulas": {
            "band_weights": "CB=bands 7-8; VB=bands 1-6",
            "occupation": "Fermi-Dirac at charge neutrality",
            "charge": "2*Simpson(dk_parallel)/(2*pi) with cm^-3 conversion",
            "poisson": "Laplacian(phi)=-rho/(epsilon_r*epsilon_0)",
            "selection": "energy, descending winning weight, stable returned ordinal",
            "near_degenerate": "projector and aggregate charge",
        },
    }
    if provenance == expected:
        return
    # The tracked canonical JSON predates the temporary raw-order rejection
    # gate. Keep it readable by the strict reader while new runs publish the
    # explicit order-insensitive subspace policy above.
    legacy_expected = dict(expected)
    legacy_expected.pop("ritz_order_policy")
    if provenance == legacy_expected:
        return
    raise ValueError("wire oracle provenance is malformed or mismatched")


def _validate_grid_record(
    record: dict[str, object], configuration: dict[str, object],
    preflight: object, diagnostic: bool,
) -> None:
    n = record["grid_size"]
    if isinstance(n, bool) or not isinstance(n, int) or n < 3 or n % 2 == 0:
        raise ValueError("wire oracle grid record size is malformed")
    if not isinstance(preflight, dict) or not isinstance(preflight.get("capacity"), int):
        raise ValueError("wire oracle grid capacity is malformed")
    capacity = int(preflight["capacity"])
    scalar_fields = (
        "potential_change_eV", "maximum_potential_eV", "lowest_selected_cb_energy_eV",
        "line_charge_cm1", "neutrality_residual_cm1", "poisson_residual_V_nm2", "boundary_max_eV",
    )
    for field in scalar_fields:
        value = record[field]
        if not isinstance(value, (int, float)) or isinstance(value, bool) or not np.isfinite(value):
            raise ValueError(f"wire oracle grid observation {field} is non-finite")
    if record["potential_change_eV"] < 0.0:
        raise ValueError("wire oracle potential change cannot be negative")
    if not isinstance(record["iterations"], int) or isinstance(record["iterations"], bool) or record["iterations"] < 1:
        raise ValueError("wire oracle grid iteration count is malformed")
    if not isinstance(record["converged"], bool):
        raise ValueError("wire oracle grid convergence flag is malformed")
    if record["capacity"] != capacity or record["selected_count"] != 12:
        raise ValueError("wire oracle returned-state capacity or cardinality mismatch")
    if record["returned_state_status"] != "complete" or record["manifold_classification"] != "ok":
        raise ValueError("wire oracle returned-state or manifold classification is incomplete")
    if record["candidate_count_max"] != max(record["candidate_counts"], default=0):
        raise ValueError("wire oracle candidate count maximum is malformed")
    counts = record["candidate_counts"]
    if not isinstance(counts, list) or len(counts) != int(configuration["kpar_points"]) or not all(
        isinstance(count, int) and not isinstance(count, bool) and 12 <= count < capacity for count in counts
    ):
        raise ValueError("wire oracle candidate counts are malformed or saturated")
    if record["candidate_count_max"] >= capacity:
        raise ValueError("wire oracle candidate capacity saturated")
    potential = np.asarray(record["potential_eV"], dtype=float)
    electrons = np.asarray(record["electron_density_cm3"], dtype=float)
    holes = np.asarray(record["hole_density_cm3"], dtype=float)
    if any(array.shape != (n, n) or not np.all(np.isfinite(array)) for array in (potential, electrons, holes)):
        raise ValueError("wire oracle grid arrays are malformed or non-finite")
    if np.any(electrons < 0.0) or np.any(holes < 0.0):
        raise ValueError("wire oracle electron or hole density cannot be negative")
    if np.min(potential) < -0.5 or np.max(potential) > 0.5:
        raise ValueError("wire oracle potential left certificate bound")
    if not np.isclose(record["maximum_potential_eV"], np.max(np.abs(potential)), rtol=0.0, atol=1.0e-12):
        raise ValueError("wire oracle maximum potential observation is inconsistent")
    boundary_max = float(np.max(np.abs(np.concatenate((potential[0], potential[-1], potential[:, 0], potential[:, -1])))))
    if not np.isclose(record["boundary_max_eV"], boundary_max, rtol=0.0, atol=1.0e-12):
        raise ValueError("wire oracle boundary maximum observation is inconsistent")
    if boundary_max > 1.0e-12:
        raise ValueError("wire oracle Dirichlet boundary is nonzero")
    if not diagnostic and not record["converged"]:
        raise ValueError("wire oracle record is non-converged diagnostic output")
    if record["converged"] and record["potential_change_eV"] >= float(configuration["tolerance_eV"]):
        raise ValueError("wire oracle convergence change exceeds tolerance")
    selected = record["selected_states"]
    if not isinstance(selected, list) or len(selected) != int(configuration["kpar_points"]):
        raise ValueError("wire oracle selected-state shape is malformed")
    expected_kpoints = np.linspace(
        0.0, float(configuration["kpar_max_A_inv"]), int(configuration["kpar_points"])
    )
    lower, upper = CANDIDATE_WINDOW_EV
    for index, row in enumerate(selected):
        if not isinstance(row, dict) or set(row) != {
            "kpar_A_inv", "energies_eV", "manifolds", "cb_weights", "vb_weights",
        }:
            raise ValueError("wire oracle selected-state record is malformed")
        if not np.isclose(row["kpar_A_inv"], expected_kpoints[index], rtol=0.0, atol=1.0e-15):
            raise ValueError("wire oracle selected-state k_parallel order mismatch")
        energies = np.asarray(row["energies_eV"], dtype=float)
        cb_weights = np.asarray(row["cb_weights"], dtype=float)
        vb_weights = np.asarray(row["vb_weights"], dtype=float)
        labels = row["manifolds"]
        if energies.shape != (12,) or cb_weights.shape != (12,) or vb_weights.shape != (12,) or \
                not isinstance(labels, list) or len(labels) != 12 or not np.all(np.isfinite(energies)) or \
                not np.all(np.isfinite(cb_weights)) or not np.all(np.isfinite(vb_weights)):
            raise ValueError("wire oracle selected-state arrays are malformed or non-finite")
        if np.any(energies < lower) or np.any(energies > upper) or np.any(np.diff(energies) < 0.0):
            raise ValueError("wire oracle selected-state energies are not ascending in the candidate window")
        if labels.count("cb") != 4 or labels.count("vb") != 8 or any(label not in ("cb", "vb") for label in labels):
            raise ValueError("wire oracle selected-state manifold counts are malformed")
        if np.any(cb_weights < 0.0) or np.any(cb_weights > 1.0) or np.any(vb_weights < 0.0) or np.any(vb_weights > 1.0):
            raise ValueError("wire oracle selected-state weights are out of range")
        if not np.allclose(cb_weights + vb_weights, 1.0, rtol=0.0, atol=1.0e-8):
            raise ValueError("wire oracle selected-state CB/VB weights do not sum to one")
        winning = np.where(np.asarray(labels) == "cb", cb_weights, vb_weights)
        separation = np.abs(cb_weights - vb_weights)
        if np.any(winning < 0.5) or np.any(separation < 0.1):
            raise ValueError("wire oracle selected-state classification is ambiguous")
    units = record["units"]
    if units != {
        "coordinates": "Angstrom", "energies": "eV", "potential": "eV",
        "line_charge": "cm^-1", "neutrality": "cm^-1", "poisson_residual": "V/nm^2",
    }:
        raise ValueError("wire oracle units are malformed")
    if record["kramers_language"] != "Gamma-only":
        raise ValueError("wire oracle kramers language is not exactly Gamma-only")
    cell_area_A2 = (float(configuration["width_A"]) / n) * (float(configuration["height_A"]) / n)
    expected_line_charge = float(np.sum(electrons - holes) * cell_area_A2 * 1.0e-16)
    if not np.isclose(record["line_charge_cm1"], expected_line_charge, rtol=1.0e-10, atol=1.0e-12):
        raise ValueError("wire oracle line charge observation is inconsistent")
    if record["neutrality_residual_cm1"] < 0.0 or not np.isclose(
        record["neutrality_residual_cm1"], abs(expected_line_charge), rtol=1.0e-10, atol=1.0e-12
    ):
        raise ValueError("wire oracle neutrality residual observation is inconsistent")
    expected_poisson_residual = poisson_residual(
        potential, holes - electrons, 55.0, 55.0, float(configuration["dielectric"])
    )
    if record["poisson_residual_V_nm2"] < 0.0 or not np.isclose(
        record["poisson_residual_V_nm2"], expected_poisson_residual, rtol=1.0e-10, atol=1.0e-12
    ):
        raise ValueError("wire oracle Poisson residual observation is inconsistent")
    selected_cb_energies = [
        float(energy)
        for row in selected
        for energy, label in zip(row["energies_eV"], row["manifolds"])
        if label == "cb"
    ]
    if not selected_cb_energies or not np.isclose(
        record["lowest_selected_cb_energy_eV"], min(selected_cb_energies), rtol=1.0e-10, atol=1.0e-12
    ):
        raise ValueError("wire oracle lowest selected CB energy observation is inconsistent")


def read_result(
    path: Path, *, expected_grid_sizes: tuple[int, ...] = (11, 21, 31), require_converged: bool = True,
    diagnostic: bool = False,
) -> dict[str, object]:
    payload = _read_json(Path(path))
    status = payload.get("status")
    if status == "diagnostic-expected-rejection":
        if not diagnostic:
            raise ValueError("canonical reader rejects diagnostic expected-rejection output")
        if require_converged:
            raise ValueError("wire oracle expected-rejection is not converged evidence")
    required = {
        "schema", "oracle_version", "evidence_mode", "status", "configuration", "material", "geometry", "solver",
        "preflight_window", "sc_controls", "grids", "provenance",
    }
    if status == "diagnostic-expected-rejection":
        required.add("preflight_failure")
    if set(payload) != required:
        raise ValueError("wire oracle record keys do not match the exact contract")
    if payload["schema"] != SCHEMA or payload["oracle_version"] != ORACLE_VERSION:
        raise ValueError("wire oracle schema identity mismatch")
    expected_mode = "diagnostic" if diagnostic else "canonical"
    if payload["evidence_mode"] != expected_mode:
        raise ValueError("wire oracle evidence mode is not promotable to this reader")
    if payload["status"] not in (
        "converged", "diagnostic-iteration-cap", "diagnostic-expected-rejection"
    ):
        raise ValueError("wire oracle status is malformed")
    geometry = payload["geometry"]
    if not isinstance(geometry, dict) or geometry.get("shape") != "rectangle" or \
            geometry.get("width_A") != 55.0 or geometry.get("height_A") != 55.0 or \
            geometry.get("boundary") != "all-edge-zero-Dirichlet" or geometry.get("coordinates") != "cell-centered":
        raise ValueError("wire oracle geometry mismatch")
    configuration = payload["configuration"]
    _validate_configuration(configuration, expected_grid_sizes, diagnostic)
    material = payload["material"]
    expected_material = {
        key: float(value) if isinstance(value, (float, int)) else value
        for key, value in MATERIAL.items()
    }
    if material != expected_material:
        raise ValueError("wire oracle material provenance mismatch")
    solver = payload["solver"]
    expected_backend = "numpy" if diagnostic else "scipy"
    if solver != {
        "eigensolve": (
            "SciPy sparse Hermitian eigsh (shift-invert)"
            if expected_backend == "scipy" else "NumPy dense Hermitian eigh"
        ),
        "charge": "independent envelope integration",
        "poisson": "dense 2-D Dirichlet solve",
    }:
        raise ValueError("wire oracle solver provenance mismatch")
    _validate_sc_controls(payload["sc_controls"], configuration)
    _validate_provenance(payload["provenance"], configuration, diagnostic=diagnostic)
    if payload["status"] == "diagnostic-expected-rejection":
        _validate_preflight_rejection(
            payload["preflight_window"], payload["preflight_failure"], configuration,
            expected_grid_sizes, payload["grids"],
        )
        return payload
    _validate_preflight_window(payload["preflight_window"], configuration, expected_grid_sizes)
    records = payload["grids"]
    if not isinstance(records, list) or len(records) != len(expected_grid_sizes):
        raise ValueError("wire oracle requires exactly one grid record for each expected grid")
    record_grid_sizes = [record.get("grid_size") for record in records if isinstance(record, dict)]
    if len(record_grid_sizes) != len(records) or len(set(record_grid_sizes)) != len(records) or \
            set(record_grid_sizes) != set(expected_grid_sizes):
        raise ValueError("wire oracle requires exactly one grid record for each expected grid")
    expected_kpar_points = int(configuration["kpar_points"])
    preflight = payload["preflight_window"]["grids"]
    for record in records:
        if not isinstance(record, dict):
            raise ValueError("wire oracle grid record is malformed")
        required_record = {
            "grid_size", "status", "converged", "iterations", "potential_change_eV", "maximum_potential_eV",
            "lowest_selected_cb_energy_eV", "line_charge_cm1", "neutrality_residual_cm1",
            "poisson_residual_V_nm2", "boundary_max_eV", "candidate_count_max", "candidate_counts",
            "capacity", "selected_count", "returned_state_status", "manifold_classification", "x_A", "y_A",
            "potential_eV", "electron_density_cm3", "hole_density_cm3", "selected_states", "kramers_language", "units",
        }
        if set(record) != required_record:
            raise ValueError("wire oracle grid record keys do not match the exact contract")
        n = int(record["grid_size"])
        if n not in expected_grid_sizes:
            raise ValueError("wire oracle grid size mismatch")
        _validate_grid_record(record, configuration, preflight[str(n)], diagnostic)
        x, y = cell_center_coordinates(n, 55.0, 55.0)
        if not np.allclose(record["x_A"], x, rtol=0.0, atol=1.0e-12) or not np.allclose(record["y_A"], y, rtol=0.0, atol=1.0e-12):
            raise ValueError("wire oracle cell-center coordinates mismatch")
        if record["status"] not in ("converged", "diagnostic-iteration-cap") or \
                bool(record["converged"]) != (record["status"] == "converged"):
            raise ValueError("wire oracle convergence status is malformed")
    expected_status = "converged" if all(bool(record["converged"]) for record in records) else "diagnostic-iteration-cap"
    if payload["status"] != expected_status:
        raise ValueError("wire oracle top-level status is inconsistent with grid convergence gates")
    if (require_converged or not diagnostic) and any(not bool(record["converged"]) for record in records):
        raise ValueError("wire oracle record is non-converged diagnostic output")
    return payload


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=Path("output"))
    parser.add_argument("--grid-sizes", type=int, nargs="+", default=[11, 21, 31])
    parser.add_argument("--kpar-points", type=int, default=41)
    parser.add_argument("--max-iterations", type=int, default=100)
    parser.add_argument("--diagnostic", action="store_true", help="allow non-canonical bounded diagnostic grids")
    parser.add_argument(
        "--allow-expensive-canonical", action="store_true",
        help="opt in to the canonical preflight/runtime resource estimate",
    )
    parser.add_argument(
        "--eigensolver", choices=("auto", "numpy", "scipy"), default="auto",
        help="canonical auto/scipy interval solve or diagnostic numpy full solve",
    )
    parser.add_argument(
        "--preflight-only", action="store_true",
        help="generate the checked-in preflight record without running fixed-point cases",
    )
    parser.add_argument(
        "--preflight-record", type=Path, default=None,
        help="versioned preflight record path (default: repository record for canonical runs)",
    )
    parser.add_argument(
        "--preflight-workers", type=int, choices=(1, 2), default=1,
        help="bounded independent preflight workers (BLAS is limited to one thread)",
    )
    parser.add_argument(
        "--checkpoint-dir", type=Path, default=None,
        help="directory for atomic per-k/iteration fragments and resumable progress",
    )
    parser.add_argument(
        "--runtime-workers", type=int, choices=range(1, RUNTIME_MAX_WORKERS + 1), default=1,
        help=f"isolated sparse runtime workers (1-{RUNTIME_MAX_WORKERS}; BLAS remains single-threaded)",
    )
    parser.add_argument(
        "--runtime-peak-rss-bytes", type=int, default=None,
        help="measured peak RSS per runtime worker used for the safe memory cap",
    )
    args = parser.parse_args()
    config = WireSPConfig(grid_sizes=tuple(args.grid_sizes), kpar_points=args.kpar_points, max_iterations=args.max_iterations)
    if args.preflight_only:
        backend = resolve_eigensolver(args.eigensolver, diagnostic=args.diagnostic)
        if not args.diagnostic and config.grid_sizes != (11, 21, 31):
            raise ValueError("canonical wire preflight requires grid sizes 11, 21, and 31")
        if not args.diagnostic and config.kpar_points != 41:
            raise ValueError("canonical wire preflight requires kpar_points=41")
        results = run_preflight_set(
            config, backend=backend, workers=args.preflight_workers,
            fragment_dir=args.checkpoint_dir,
        )
        path = write_preflight_record(
            config, results,
            DEFAULT_PREFLIGHT_RECORD if args.preflight_record is None else args.preflight_record,
            backend=backend,
        )
        read_preflight_record(path, config, backend=backend)
        print(f"wrote {path}")
        print(f"backend={backend}")
        print(f"maximum_returned_count={max(result.maximum_returned_count for result in results)}")
        print(f"capacity={max(result.capacity for result in results)}")
        return 0
    result = run_oracle(
        config, diagnostic=args.diagnostic,
        allow_expensive_canonical=args.allow_expensive_canonical,
        eigensolver=args.eigensolver, preflight_record_path=args.preflight_record,
        checkpoint_dir=args.checkpoint_dir, runtime_workers=args.runtime_workers,
        measured_peak_rss_bytes=args.runtime_peak_rss_bytes,
    )
    path = write_result(result, args.output_dir)
    read_result(
        path, expected_grid_sizes=config.grid_sizes,
        require_converged=not args.diagnostic, diagnostic=args.diagnostic,
    )
    print(f"wrote {path}")
    print(f"status={result['status']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
