#!/usr/bin/env python3
"""Bounded production FEAST preflight for the SC-local wire candidates.

The Fortran executable is the production Hamiltonian/CSR/FEAST path.  This
module only stages its checked-in fixture, runs independent grid processes,
validates their CSV fragments, and writes the versioned machine-readable
preflight record.  Its optional canonical-launch mode is an orchestration
guard for an already-built bandStructure executable; it adds no production
TOML controls.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import os
import re
import signal
import threading
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time
import tomllib
from typing import Any


SCHEMA = "sp-wire-sc-candidate-preflight-v2"
BASE_WINDOW_EV = (-2.25, 6.0)
CANDIDATE_WINDOW_EV = (-1.75, 5.5)
POTENTIAL_BOUNDS_EV = (-0.5, 0.5)
OFFSETS_EV = (-0.5, 0.0, 0.5)
KPAR_MAX_A_INV = 0.2
SELECTED_CB = 4
SELECTED_VB = 8
SELECTED_STATES = 12
FULL_GRIDS = (11, 21, 31)
FULL_KPAR_POINTS = 41
EXPECTED_FULL_CASES = len(FULL_GRIDS) * FULL_KPAR_POINTS * len(OFFSETS_EV)
BOOTSTRAP_M0 = 256
CERTIFIED_CAPACITY = 188
FRAGMENT_SCHEMA = "sp-wire-sc-candidate-preflight-fragment-v2"
FINGERPRINT_SCHEMA = "sp-wire-sc-candidate-preflight-fingerprint-v1"
ACTIVE_CLOSURE_ROOTS = (
    "tests/integration/sc_wire_candidate_preflight.f90",
    "src/core/simulation_setup.f90",
    "src/physics/hamiltonian_wire.f90",
)
ACTIVE_SOURCE_CLOSURE = (
    "src/core/defs.f90",
    "src/core/parameters.f90",
    "src/core/simulation_setup.f90",
    "src/core/utils.f90",
    "src/io/input_parser.f90",
    "src/math/eigensolver.f90",
    "src/math/finitedifferences.f90",
    "src/math/geometry.f90",
    "src/math/linalg.f90",
    "src/math/sparse_matrices.f90",
    "src/physics/charge_density.f90",
    "src/physics/confinement_init.f90",
    "src/physics/hamiltonianConstructor.f90",
    "src/physics/hamiltonian_blocks.f90",
    "src/physics/hamiltonian_qw.f90",
    "src/physics/hamiltonian_wire.f90",
    "src/physics/magnetic_field.f90",
    "src/physics/poisson.f90",
    "src/physics/sc_loop.f90",
    "src/physics/strain_pde.f90",
    "src/physics/strain_solver.f90",
    "src/physics/strain_types.f90",
    "src/physics/velocity_observables.f90",
    "tests/integration/sc_wire_candidate_preflight.f90",
)
SOURCE_MANIFEST = (
    "src/core/defs.f90",
    "src/core/parameters.f90",
    "src/core/simulation_setup.f90",
    "src/core/utils.f90",
    "src/io/input_parser.f90",
    "src/math/eigensolver.f90",
    "src/math/finitedifferences.f90",
    "src/math/geometry.f90",
    "src/math/linalg.f90",
    "src/math/sparse_matrices.f90",
    "src/physics/charge_density.f90",
    "src/physics/confinement_init.f90",
    "src/physics/hamiltonianConstructor.f90",
    "src/physics/hamiltonian_blocks.f90",
    "src/physics/hamiltonian_qw.f90",
    "src/physics/hamiltonian_wire.f90",
    "src/physics/magnetic_field.f90",
    "src/physics/poisson.f90",
    "src/physics/sc_loop.f90",
    "src/physics/strain_pde.f90",
    "src/physics/strain_solver.f90",
    "src/physics/strain_types.f90",
    "src/physics/velocity_observables.f90",
    "tests/integration/sc_wire_candidate_preflight.f90",
)
EXTERNAL_FORTRAN_MODULES = frozenset({"omp_lib", "tomlf"})
_FORTRAN_MODULE_RE = re.compile(r"^\s*module\s+(?!procedure\b)([A-Za-z_]\w*)", re.IGNORECASE | re.MULTILINE)
_FORTRAN_USE_RE = re.compile(
    r"^\s*use\s+(?P<attrs>,\s*(?:intrinsic|non_intrinsic)\s*::|::)?\s*"
    r"(?P<module>[A-Za-z_]\w*)", re.IGNORECASE | re.MULTILINE,
)
DEFAULT_CHUNK_SIZE = 4
DEFAULT_WORKERS = 3
MAX_WORKERS = 4
DEFAULT_TIMEOUT_SECONDS = 900.0
CSV_FIELDS = (
    "grid_size", "k_index", "kpar_A_inv", "offset_eV", "returned_count", "cb_count", "vb_count",
)
_REPO_ROOT = Path(__file__).resolve().parents[2]
_ACTIVE_PROCESSES: set[subprocess.Popen[str]] = set()
_ACTIVE_PROCESSES_LOCK = threading.Lock()


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _sha256_bytes(value: bytes) -> str:
    return hashlib.sha256(value).hexdigest()


def _manifest_path(path: Path) -> str:
    resolved = path.resolve()
    try:
        return resolved.relative_to(_REPO_ROOT).as_posix()
    except ValueError:
        return f"external:{resolved}"


def source_manifest(*, config: Path, aggregator: Path) -> list[dict[str, str]]:
    """Hash only sources that can change this production certificate contract."""
    paths = [_REPO_ROOT / relative for relative in SOURCE_MANIFEST]
    paths.extend((config.resolve(), aggregator.resolve()))
    entries: dict[str, dict[str, str]] = {}
    for path in paths:
        if not path.is_file():
            raise ValueError(f"preflight fingerprint source is missing: {path}")
        relative = _manifest_path(path)
        entries[relative] = {"path": relative, "sha256": sha256_file(path)}
    return [entries[key] for key in sorted(entries)]


def preflight_fingerprint(*, config: Path, aggregator: Path) -> tuple[str, list[dict[str, str]]]:
    manifest = source_manifest(config=config, aggregator=aggregator)
    identity = {"schema": FINGERPRINT_SCHEMA, "sources": manifest}
    encoded = json.dumps(identity, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return _sha256_bytes(encoded), manifest


def active_dependency_closure() -> set[str]:
    """Return the source closure of the driver/setup/wire import seam.

    This deliberately follows only Fortran module imports in the production
    preflight seam; it is not a build-system or linker parser.  A newly added
    non-intrinsic import must be listed in ``ACTIVE_SOURCE_CLOSURE`` first, so
    omissions fail the completeness test instead of silently escaping the
    provenance manifest.
    """
    module_sources: dict[str, str] = {}
    for relative in ACTIVE_SOURCE_CLOSURE:
        path = _REPO_ROOT / relative
        if not path.is_file():
            raise ValueError(f"active preflight closure source is missing: {path}")
        modules = _FORTRAN_MODULE_RE.findall(path.read_text(encoding="utf-8"))
        if not modules and relative not in ACTIVE_CLOSURE_ROOTS:
            raise ValueError(f"active preflight closure source declares no module: {path}")
        for module in modules:
            key = module.lower()
            if key in module_sources and module_sources[key] != relative:
                raise ValueError(f"active preflight closure module is duplicated: {module}")
            module_sources[key] = relative

    closure: set[str] = set()
    pending = list(ACTIVE_CLOSURE_ROOTS)
    while pending:
        relative = pending.pop()
        if relative in closure:
            continue
        if relative not in ACTIVE_SOURCE_CLOSURE:
            raise ValueError(f"active preflight closure root is not listed: {relative}")
        closure.add(relative)
        path = _REPO_ROOT / relative
        for match in _FORTRAN_USE_RE.finditer(path.read_text(encoding="utf-8")):
            attrs = match.group("attrs") or ""
            module = match.group("module").lower()
            if "intrinsic" in attrs.lower() or module in EXTERNAL_FORTRAN_MODULES:
                continue
            dependency = module_sources.get(module)
            if dependency is None:
                raise ValueError(
                    f"active preflight closure import {module!r} from {relative} is not listed"
                )
            pending.append(dependency)
    return closure


def expected_kpar(k_index: int, kpar_points: int) -> float:
    return KPAR_MAX_A_INV * (k_index - 1) / (kpar_points - 1)


def _close(left: float, right: float, tolerance: float = 2.0e-10) -> bool:
    return math.isclose(left, right, rel_tol=0.0, abs_tol=tolerance)


def validate_fragment(
    rows: list[dict[str, Any]], grid_size: int, kpar_points: int,
    *, k_start: int = 1, k_end: int | None = None,
) -> None:
    if k_end is None:
        k_end = kpar_points
    expected_count = (k_end - k_start + 1) * len(OFFSETS_EV)
    if len(rows) != expected_count:
        raise ValueError(
            f"grid={grid_size}: fragment has {len(rows)} rows, expected {expected_count}"
        )
    seen: set[tuple[int, float]] = set()
    expected_offsets = set(OFFSETS_EV)
    for row in rows:
        try:
            row_grid = int(row["grid_size"])
            k_index = int(row["k_index"])
            kpar = float(row["kpar_A_inv"])
            offset = float(row["offset_eV"])
            returned = int(row["returned_count"])
            cb_count = int(row["cb_count"])
            vb_count = int(row["vb_count"])
        except (KeyError, TypeError, ValueError) as exc:
            raise ValueError(f"grid={grid_size}: malformed fragment row: {row}") from exc
        if row_grid != grid_size or not k_start <= k_index <= k_end:
            raise ValueError(f"grid={grid_size}: fragment row has invalid grid/k index: {row}")
        if not math.isfinite(kpar) or not _close(kpar, expected_kpar(k_index, kpar_points)):
            raise ValueError(f"grid={grid_size}: fragment row has invalid k_parallel: {row}")
        if offset not in expected_offsets or not math.isfinite(offset):
            raise ValueError(f"grid={grid_size}: fragment row has invalid potential offset: {row}")
        key = (k_index, offset)
        if key in seen:
            raise ValueError(f"grid={grid_size}: duplicate k/offset case: {row}")
        seen.add(key)
        if returned <= 0:
            raise ValueError(f"grid={grid_size}: empty returned candidate set: {row}")
        if returned >= BOOTSTRAP_M0:
            raise ValueError(
                f"grid={grid_size}: returned candidate count saturates bootstrap m0={BOOTSTRAP_M0}: {row}"
            )
        if cb_count < SELECTED_CB or vb_count < SELECTED_VB:
            raise ValueError(f"grid={grid_size}: incomplete candidate manifold: {row}")
    expected_keys = {(k, offset) for k in range(k_start, k_end + 1) for offset in OFFSETS_EV}
    if seen != expected_keys:
        raise ValueError(f"grid={grid_size}: fragment coverage is incomplete")


def read_fragment(
    path: Path, grid_size: int, kpar_points: int, *, k_start: int = 1,
    k_end: int | None = None,
) -> list[dict[str, Any]]:
    try:
        with path.open(newline="", encoding="utf-8") as stream:
            rows = list(csv.DictReader(stream))
    except (OSError, UnicodeError, csv.Error) as exc:
        raise ValueError(f"grid={grid_size}: cannot read fragment {path}: {exc}") from exc
    validate_fragment(rows, grid_size, kpar_points, k_start=k_start, k_end=k_end)
    return rows


def _thread_environment() -> dict[str, str]:
    environment = os.environ.copy()
    for name in (
        "OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "BLIS_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
    ):
        environment[name] = "1"
    environment["OMP_DYNAMIC"] = "FALSE"
    environment["MKL_DYNAMIC"] = "FALSE"
    return environment


def _fragment_metadata(
    *, grid_size: int, k_start: int, k_end: int, kpar_points: int,
    fingerprint_sha256: str,
) -> dict[str, str]:
    return {
        "schema": FRAGMENT_SCHEMA,
        "grid_size": str(grid_size),
        "k_start": str(k_start),
        "k_end": str(k_end),
        "kpar_points": str(kpar_points),
        "offsets_eV": ",".join(f"{offset:g}" for offset in OFFSETS_EV),
        "fingerprint_schema": FINGERPRINT_SCHEMA,
        "fingerprint_sha256": fingerprint_sha256,
    }


def _fragment_path(fragment_dir: Path, grid_size: int, k_start: int, k_end: int) -> Path:
    return fragment_dir / f"grid_{grid_size}_k_{k_start:03d}_{k_end:03d}.csv"


def _fragment_bounds(path: Path) -> tuple[int, int]:
    match = re.fullmatch(r"grid_\d+_k_(\d{3})_(\d{3})\.csv", path.name)
    if match is None:
        raise ValueError(f"fragment filename is malformed: {path}")
    return int(match.group(1)), int(match.group(2))


def _fragment_text(metadata: dict[str, str], rows: list[dict[str, Any]]) -> str:
    content_sha256 = _sha256_bytes(_csv_text(rows).encode("utf-8"))
    metadata = {**metadata, "content_sha256": content_sha256}
    stream = io.StringIO()
    for key, value in metadata.items():
        stream.write(f"# {key}={value}\n")
    writer = csv.DictWriter(
        stream,
        fieldnames=CSV_FIELDS,
        lineterminator="\n",
    )
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue()


def _csv_text(rows: list[dict[str, Any]]) -> str:
    stream = io.StringIO()
    writer = csv.DictWriter(stream, fieldnames=CSV_FIELDS, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue()


def _fragment_content_sha256(rows: list[dict[str, Any]]) -> str:
    return _sha256_bytes(_csv_text(rows).encode("utf-8"))


def _fsync_parent(path: Path) -> None:
    """Make an atomic rename durable when the filesystem exposes a directory fd."""
    try:
        descriptor = os.open(path.parent, os.O_RDONLY)
    except OSError:
        return
    try:
        os.fsync(descriptor)
    finally:
        os.close(descriptor)


def write_fragment_atomic(path: Path, metadata: dict[str, str], rows: list[dict[str, Any]]) -> None:
    """Publish a validated fragment atomically, outside the worker tempdir."""
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f".{path.name}.tmp-{os.getpid()}-{time.time_ns()}")
    try:
        with temporary.open("w", encoding="utf-8", newline="") as stream:
            stream.write(_fragment_text(metadata, rows))
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(temporary, path)
        _fsync_parent(path)
    finally:
        temporary.unlink(missing_ok=True)


def read_persisted_fragment(
    path: Path, *, grid_size: int, k_start: int, k_end: int, kpar_points: int,
    fingerprint_sha256: str,
) -> list[dict[str, Any]]:
    try:
        text = path.read_text(encoding="utf-8")
    except (OSError, UnicodeError) as exc:
        raise ValueError(f"cannot read persisted fragment {path}: {exc}") from exc
    metadata: dict[str, str] = {}
    data_lines: list[str] = []
    for line in text.splitlines():
        if line.startswith("# "):
            key, separator, value = line[2:].partition("=")
            if not separator:
                raise ValueError(f"persisted fragment {path} has malformed metadata")
            metadata[key] = value
        elif line.strip():
            data_lines.append(line)
    content_sha256 = metadata.pop("content_sha256", None)
    expected = _fragment_metadata(
        grid_size=grid_size, k_start=k_start, k_end=k_end, kpar_points=kpar_points,
        fingerprint_sha256=fingerprint_sha256,
    )
    if metadata != expected:
        raise ValueError(f"persisted fragment {path} is stale or mismatched")
    try:
        rows = list(csv.DictReader(io.StringIO("\n".join(data_lines) + "\n")))
    except csv.Error as exc:
        raise ValueError(f"persisted fragment {path} is malformed: {exc}") from exc
    validate_fragment(rows, grid_size, kpar_points, k_start=k_start, k_end=k_end)
    if content_sha256 != _fragment_content_sha256(rows):
        raise ValueError(f"persisted fragment {path} has a stale or mismatched content digest")
    return rows


def _register_process(process: subprocess.Popen[str]) -> None:
    with _ACTIVE_PROCESSES_LOCK:
        _ACTIVE_PROCESSES.add(process)


def _unregister_process(process: subprocess.Popen[str]) -> None:
    with _ACTIVE_PROCESSES_LOCK:
        _ACTIVE_PROCESSES.discard(process)


def _terminate_process(process: subprocess.Popen[str]) -> None:
    if process.poll() is not None:
        return
    try:
        os.killpg(process.pid, signal.SIGTERM)
    except (OSError, ProcessLookupError):
        process.terminate()
    try:
        process.wait(timeout=5.0)
    except subprocess.TimeoutExpired:
        try:
            os.killpg(process.pid, signal.SIGKILL)
        except (OSError, ProcessLookupError):
            process.kill()
        process.wait()


def _terminate_active_processes() -> None:
    with _ACTIVE_PROCESSES_LOCK:
        processes = tuple(_ACTIVE_PROCESSES)
    for process in processes:
        _terminate_process(process)


def _run_chunk(
    driver: Path, config: Path, fragment_dir: Path, grid_size: int, k_start: int,
    k_end: int, kpar_points: int, fingerprint_sha256: str,
    timeout_seconds: float,
) -> tuple[int, int, int, list[dict[str, Any]], float, bool]:
    path = _fragment_path(fragment_dir, grid_size, k_start, k_end)
    if path.exists():
        rows = read_persisted_fragment(
            path, grid_size=grid_size, k_start=k_start, k_end=k_end,
            kpar_points=kpar_points, fingerprint_sha256=fingerprint_sha256,
        )
        print(f"reuse grid={grid_size} k={k_start}:{k_end} fragment={path}", flush=True)
        return grid_size, k_start, k_end, rows, 0.0, True

    started = time.monotonic()
    with tempfile.TemporaryDirectory(prefix=f"sc-wire-preflight-{grid_size}-{k_start}-") as temporary:
        workdir = Path(temporary)
        shutil.copyfile(config, workdir / "input.toml")
        raw_fragment = workdir / f"wire_sp_candidate_grid_{grid_size}_{k_start}_{k_end}.csv"
        command = [str(driver), str(grid_size), str(kpar_points), str(k_start), str(k_end), str(raw_fragment)]
        print(f"start grid={grid_size} k={k_start}:{k_end}", flush=True)
        process = subprocess.Popen(
            command,
            cwd=workdir,
            env=_thread_environment(),
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            bufsize=1,
            start_new_session=True,
        )
        _register_process(process)
        try:
            try:
                output, _ = process.communicate(timeout=timeout_seconds)
            except subprocess.TimeoutExpired as exc:
                _terminate_process(process)
                process.communicate()
                raise RuntimeError(
                    f"production preflight timed out after {timeout_seconds:.1f}s for "
                    f"grid={grid_size} k={k_start}:{k_end}"
                ) from exc
        finally:
            if process.stdout is not None:
                process.stdout.close()
            _unregister_process(process)
        output_tail: list[str] = []
        for line in output.splitlines():
            line = line.rstrip()
            if line:
                print(f"[grid={grid_size} k={k_start}:{k_end}] {line}", flush=True)
                output_tail.append(line)
                del output_tail[:-30]
        return_code = process.returncode
        elapsed = time.monotonic() - started
        if return_code != 0:
            details = "\n".join(output_tail)
            raise RuntimeError(
                f"production preflight failed for grid={grid_size} k={k_start}:{k_end} "
                f"returncode={return_code}\n{details}"
            )
        rows = read_fragment(raw_fragment, grid_size, kpar_points, k_start=k_start, k_end=k_end)
        metadata = _fragment_metadata(
            grid_size=grid_size, k_start=k_start, k_end=k_end, kpar_points=kpar_points,
            fingerprint_sha256=fingerprint_sha256,
        )
        write_fragment_atomic(path, metadata, rows)
        print(
            f"complete grid={grid_size} k={k_start}:{k_end} cases={len(rows)} "
            f"max_returned_count={max(int(row['returned_count']) for row in rows)} "
            f"runtime_seconds={elapsed:.3f} fragment={path}",
            flush=True,
        )
        return grid_size, k_start, k_end, rows, elapsed, False


def build_record(
    rows_by_grid: dict[int, list[dict[str, Any]]],
    *,
    fragments_by_grid: dict[int, list[Path]] | None = None,
    fragment_dir: Path | None = None,
    grids: tuple[int, ...],
    kpar_points: int,
    driver: Path,
    config: Path,
    aggregator: Path,
    runtime_seconds: float,
) -> dict[str, Any]:
    if tuple(sorted(rows_by_grid)) != tuple(sorted(grids)):
        raise ValueError("production preflight record grid coverage is incomplete")
    if fragments_by_grid is None or any(not fragments_by_grid.get(grid) for grid in grids):
        raise ValueError("production preflight record fragment coverage is incomplete")
    max_returned = max(
        int(row["returned_count"])
        for rows in rows_by_grid.values()
        for row in rows
    )
    capacity = max(32, math.ceil(1.25 * max_returned))
    if capacity > 1000:
        raise ValueError(
            f"production preflight capacity={capacity} exceeds the hard 1000-state limit"
        )
    for grid_size, rows in rows_by_grid.items():
        validate_fragment(rows, grid_size, kpar_points)
    if any(int(row["returned_count"]) >= capacity for rows in rows_by_grid.values() for row in rows):
        raise ValueError("production preflight returned candidate count saturates capacity")
    logical_cases = len(grids) * kpar_points * len(OFFSETS_EV)
    if sum(len(rows) for rows in rows_by_grid.values()) != logical_cases:
        raise ValueError("production preflight logical case coverage is incomplete")
    fingerprint_sha256, manifest = preflight_fingerprint(config=config, aggregator=aggregator)

    def fragment_reference(fragment: Path, grid_size: int) -> dict[str, str]:
        k_start, k_end = _fragment_bounds(fragment)
        fragment_rows = read_persisted_fragment(
            fragment, grid_size=grid_size, k_start=k_start, k_end=k_end,
            kpar_points=kpar_points, fingerprint_sha256=fingerprint_sha256,
        )
        return {
            "path": fragment.name,
            "sha256": sha256_file(fragment),
            "content_sha256": _fragment_content_sha256(fragment_rows),
        }

    return {
        "schema": SCHEMA,
        "configuration": {
            "geometry": "wire",
            "material": "GaAs",
            "domain_A": [55.0, 55.0],
            "fd_order": 2,
            "base_window_eV": list(BASE_WINDOW_EV),
            "candidate_window_eV": list(CANDIDATE_WINDOW_EV),
            "potential_bounds_eV": list(POTENTIAL_BOUNDS_EV),
            "offsets_eV": list(OFFSETS_EV),
            "bootstrap_m0": BOOTSTRAP_M0,
            "grid_sizes": list(grids),
            "kpar_points": kpar_points,
            "kpar_max_A_inv": KPAR_MAX_A_INV,
            "selected_cb": SELECTED_CB,
            "selected_vb": SELECTED_VB,
            "selected_states": SELECTED_STATES,
        },
        "coverage": {
            "grid_sizes": list(grids),
            "kpar_points": kpar_points,
            "offsets_eV": list(OFFSETS_EV),
            "logical_case_count": logical_cases,
            "complete": True,
        },
        "maximum_returned_count": max_returned,
        "capacity": capacity,
        "grids": [
            {
                "grid_size": grid_size,
                "case_count": len(rows_by_grid[grid_size]),
                "maximum_returned_count": max(int(row["returned_count"]) for row in rows_by_grid[grid_size]),
                "capacity": capacity,
                "fragments": [
                    fragment_reference(fragment, grid_size)
                    for fragment in fragments_by_grid[grid_size]
                ],
                "cases": rows_by_grid[grid_size],
            }
            for grid_size in grids
        ],
        "provenance": {
            "backend": "FEAST",
            "fingerprint_schema": FINGERPRINT_SCHEMA,
            "fingerprint_sha256": fingerprint_sha256,
            "source_manifest": manifest,
            "zero_potential_solves_per_grid_k": 1,
            "bootstrap_m0": BOOTSTRAP_M0,
            "fragment_dir": fragment_dir.name if fragment_dir is not None else None,
            "rigid_energy_identity": "H(V)=H(0)-V*I; E(V)=E(0)-V",
            "thread_limits": {name: 1 for name in ("OMP", "MKL", "OPENBLAS", "BLIS")},
            "runtime_seconds": round(runtime_seconds, 6),
        },
    }


def _validate_record(
    payload: dict[str, Any],
    *,
    grids: tuple[int, ...],
    kpar_points: int,
    driver: Path,
    config: Path,
    aggregator: Path,
    fragment_dir: Path | None = None,
) -> None:
    required = {
        "schema", "configuration", "coverage", "maximum_returned_count", "capacity",
        "grids", "provenance",
    }
    if set(payload) != required or payload["schema"] != SCHEMA:
        raise ValueError("production preflight record schema identity is malformed or stale")
    expected_cases = len(grids) * kpar_points * len(OFFSETS_EV)
    configuration = payload["configuration"]
    if not isinstance(configuration, dict) or configuration != {
        "geometry": "wire", "material": "GaAs", "domain_A": [55.0, 55.0],
        "fd_order": 2, "base_window_eV": list(BASE_WINDOW_EV),
        "candidate_window_eV": list(CANDIDATE_WINDOW_EV),
        "potential_bounds_eV": list(POTENTIAL_BOUNDS_EV), "offsets_eV": list(OFFSETS_EV),
        "bootstrap_m0": BOOTSTRAP_M0,
        "grid_sizes": list(grids), "kpar_points": kpar_points,
        "kpar_max_A_inv": KPAR_MAX_A_INV, "selected_cb": SELECTED_CB,
        "selected_vb": SELECTED_VB, "selected_states": SELECTED_STATES,
    }:
        raise ValueError("production preflight record window/grid/k/offset configuration is stale")
    coverage = payload["coverage"]
    if coverage != {
        "grid_sizes": list(grids), "kpar_points": kpar_points,
        "offsets_eV": list(OFFSETS_EV), "logical_case_count": expected_cases,
        "complete": True,
    }:
        raise ValueError("production preflight record coverage is missing or stale")
    if not isinstance(payload["capacity"], int) or payload["capacity"] > 1000:
        raise ValueError("production preflight record capacity is invalid")
    if not isinstance(payload["grids"], list):
        raise ValueError("production preflight grid coverage is malformed")
    expected_fingerprint, expected_manifest = preflight_fingerprint(
        config=config, aggregator=aggregator,
    )
    rows_by_grid: dict[int, list[dict[str, Any]]] = {}
    for grid_record in payload["grids"]:
        if not isinstance(grid_record, dict):
            raise ValueError("production preflight grid record is malformed")
        try:
            grid_size = int(grid_record["grid_size"])
        except (KeyError, TypeError, ValueError) as exc:
            raise ValueError(
                f"production preflight record is malformed (invalid grid_size): {grid_record}"
            ) from exc
        rows = grid_record["cases"]
        if not isinstance(rows, list):
            raise ValueError(f"production preflight grid={grid_size} cases are malformed")
        validate_fragment(rows, grid_size, kpar_points)
        expected_grid_max = max(int(row["returned_count"]) for row in rows)
        if grid_record.get("case_count") != len(rows) or \
                grid_record.get("maximum_returned_count") != expected_grid_max or \
                grid_record.get("capacity") != payload["capacity"]:
            raise ValueError(f"production preflight grid={grid_size} summary is stale")
        fragments = grid_record.get("fragments")
        if not isinstance(fragments, list) or not fragments:
            raise ValueError(f"production preflight grid={grid_size} fragments are missing")
        record_cases = {
            (int(row["k_index"]), float(row["offset_eV"])): row for row in rows
        }
        fragment_cases: dict[tuple[int, float], dict[str, Any]] = {}
        if fragment_dir is not None:
            for fragment in fragments:
                if not isinstance(fragment, dict) or not isinstance(fragment.get("path"), str) or \
                        not isinstance(fragment.get("sha256"), str) or \
                        not isinstance(fragment.get("content_sha256"), str):
                    raise ValueError(f"production preflight grid={grid_size} fragment reference is malformed")
                path = fragment_dir / fragment["path"]
                if not path.is_file() or sha256_file(path) != fragment["sha256"]:
                    raise ValueError(f"production preflight grid={grid_size} fragment is missing or stale")
                try:
                    fragment_grid = int(re.fullmatch(
                        r"grid_(\d+)_k_\d{3}_\d{3}\.csv", path.name
                    ).group(1))
                    k_start, k_end = _fragment_bounds(path)
                except (AttributeError, ValueError) as exc:
                    raise ValueError(
                        f"production preflight grid={grid_size} fragment filename is malformed: {path}"
                    ) from exc
                if fragment_grid != grid_size or k_start < 1 or k_end > kpar_points:
                    raise ValueError(
                        f"production preflight grid={grid_size} fragment range is invalid: {path}"
                    )
                fragment_rows = read_persisted_fragment(
                    path, grid_size=grid_size, k_start=k_start, k_end=k_end,
                    kpar_points=kpar_points, fingerprint_sha256=expected_fingerprint,
                )
                if fragment["content_sha256"] != _fragment_content_sha256(fragment_rows):
                    raise ValueError(
                        f"production preflight grid={grid_size} fragment content digest is stale: {path}"
                    )
                for row in fragment_rows:
                    key = (int(row["k_index"]), float(row["offset_eV"]))
                    if key in fragment_cases or record_cases.get(key) != row:
                        raise ValueError(
                            f"production preflight grid={grid_size} fragment content does not match record: {path}"
                        )
                    fragment_cases[key] = row
            if set(fragment_cases) != set(record_cases):
                raise ValueError(
                    f"production preflight grid={grid_size} fragment coverage is incomplete or duplicated"
                )
        else:
            for fragment in fragments:
                if not isinstance(fragment, dict) or not isinstance(fragment.get("path"), str) or \
                        not isinstance(fragment.get("sha256"), str) or \
                        not isinstance(fragment.get("content_sha256"), str):
                    raise ValueError(f"production preflight grid={grid_size} fragment reference is malformed")
        rows_by_grid[grid_size] = rows
    if tuple(rows_by_grid) != grids or sum(len(rows) for rows in rows_by_grid.values()) != expected_cases:
        raise ValueError("production preflight record does not cover every logical case")
    max_returned = max(int(row["returned_count"]) for rows in rows_by_grid.values() for row in rows)
    expected_capacity = max(32, math.ceil(1.25 * max_returned))
    if payload["maximum_returned_count"] != max_returned or payload["capacity"] != expected_capacity:
        raise ValueError("production preflight record maximum/capacity is stale")
    if any(int(row["returned_count"]) >= payload["capacity"] for rows in rows_by_grid.values() for row in rows):
        raise ValueError("production preflight record contains capacity saturation")
    provenance = payload["provenance"]
    if not isinstance(provenance, dict) or provenance.get("backend") != "FEAST" or \
            provenance.get("bootstrap_m0") != BOOTSTRAP_M0 or \
            (fragment_dir is not None and provenance.get("fragment_dir") != fragment_dir.name) or \
            provenance.get("fingerprint_schema") != FINGERPRINT_SCHEMA or \
            provenance.get("fingerprint_sha256") != expected_fingerprint or \
            provenance.get("source_manifest") != expected_manifest:
        raise ValueError("production preflight record provenance is stale or mismatched")


def validate_record(
    payload: dict[str, Any],
    *,
    grids: tuple[int, ...],
    kpar_points: int,
    driver: Path,
    config: Path,
    aggregator: Path,
    fragment_dir: Path | None = None,
) -> None:
    """Validate a record and normalize malformed mapping failures to context."""
    try:
        _validate_record(
            payload, grids=grids, kpar_points=kpar_points, driver=driver,
            config=config, aggregator=aggregator, fragment_dir=fragment_dir,
        )
    except (KeyError, TypeError) as exc:
        raise ValueError(
            f"production preflight record is malformed (missing or wrong-typed field): {exc}"
        ) from exc


def _solver_m0(config: Path) -> int:
    """Read the canonical launch capacity without changing production TOML parsing."""
    try:
        with config.open("rb") as stream:
            document = tomllib.load(stream)
    except (OSError, tomllib.TOMLDecodeError) as exc:
        raise ValueError(f"canonical SC launch cannot read config {config}: {exc}") from exc
    solver = document.get("solver")
    if not isinstance(solver, dict) or isinstance(solver.get("m0"), bool) or \
            not isinstance(solver.get("m0"), int):
        raise ValueError(f"canonical SC launch config {config} is missing integer [solver].m0")
    return solver["m0"]


def prepare_canonical_sc_launch(
    *, record_path: Path, config: Path, driver: Path, bandstructure: Path,
    stage_dir: Path, fragment_dir: Path | None = None,
) -> tuple[list[str], Path, int]:
    """Validate and stage the certified capacity before a direct SC launch.

    This is intentionally a Python orchestration seam: production Fortran keeps
    its existing TOML and JSON-free interfaces, while a canonical launcher must
    prove that the checked-in FEAST evidence and the staged capacity agree.
    """
    record_path = record_path.resolve()
    config = config.resolve()
    driver = driver.resolve()
    bandstructure = bandstructure.resolve()
    stage_dir = stage_dir.resolve()
    for label, path in (
        ("record", record_path), ("config", config), ("driver", driver),
        ("bandStructure executable", bandstructure),
    ):
        if not path.is_file():
            raise ValueError(f"canonical SC launch is missing {label}: {path}")
    if not os.access(bandstructure, os.X_OK):
        raise ValueError(f"canonical SC launch executable is not runnable: {bandstructure}")
    m0 = _solver_m0(config)
    if m0 != CERTIFIED_CAPACITY:
        raise ValueError(
            f"canonical SC launch config solver.m0={m0} does not match certified capacity={CERTIFIED_CAPACITY}"
        )
    try:
        payload = json.loads(record_path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as exc:
        raise ValueError(f"canonical SC launch cannot read record {record_path}: {exc}") from exc
    if not isinstance(payload, dict):
        raise ValueError(f"canonical SC launch record is not a JSON object: {record_path}")
    checked_fragment_dir = (
        fragment_dir.resolve() if fragment_dir is not None else
        record_path.parent / f"{record_path.stem}.fragments"
    )
    try:
        validate_record(
            payload,
            grids=FULL_GRIDS,
            kpar_points=FULL_KPAR_POINTS,
            driver=driver,
            config=config,
            aggregator=Path(__file__).resolve(),
            fragment_dir=checked_fragment_dir,
        )
    except ValueError as exc:
        raise ValueError(f"canonical SC launch rejected stale/mismatched preflight record: {exc}") from exc
    capacity = payload["capacity"]
    if capacity != CERTIFIED_CAPACITY:
        raise ValueError(
            f"canonical SC launch requires certified capacity={CERTIFIED_CAPACITY}, got {capacity}"
        )
    if m0 != capacity:
        raise ValueError(
            f"canonical SC launch config solver.m0={m0} does not match recorded capacity={capacity}"
        )
    stage_dir.mkdir(parents=True, exist_ok=True)
    staged_config = stage_dir / "input.toml"
    shutil.copyfile(config, staged_config)
    return [str(bandstructure)], staged_config, capacity


def launch_canonical_sc(
    *, record_path: Path, config: Path, driver: Path, bandstructure: Path,
    stage_dir: Path, fragment_dir: Path | None = None, **run_kwargs: Any,
) -> subprocess.CompletedProcess[str]:
    """Run bandStructure only after :func:`prepare_canonical_sc_launch` passes."""
    command, _, _ = prepare_canonical_sc_launch(
        record_path=record_path, config=config, driver=driver,
        bandstructure=bandstructure, stage_dir=stage_dir, fragment_dir=fragment_dir,
    )
    return subprocess.run(command, cwd=stage_dir.resolve(), check=True, text=True, **run_kwargs)


def write_json_atomic(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f".{path.name}.tmp-{os.getpid()}-{time.time_ns()}")
    try:
        with temporary.open("w", encoding="utf-8") as stream:
            json.dump(payload, stream, indent=2, sort_keys=True)
            stream.write("\n")
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(temporary, path)
        _fsync_parent(path)
    finally:
        temporary.unlink(missing_ok=True)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--driver", type=Path)
    parser.add_argument("--config", type=Path)
    parser.add_argument("--grid-sizes", type=int, nargs="+")
    parser.add_argument("--kpar-points", type=int, default=FULL_KPAR_POINTS)
    parser.add_argument("--workers", type=int, choices=(1, 2, 3, 4), default=DEFAULT_WORKERS)
    parser.add_argument("--chunk-size", type=int, default=DEFAULT_CHUNK_SIZE)
    parser.add_argument("--timeout-seconds", type=float, default=DEFAULT_TIMEOUT_SECONDS)
    parser.add_argument("--fragment-dir", type=Path,
                        help="persistent chunk-fragment directory; defaults beside --output")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--validate-record", type=Path,
                        help="validate an existing checked-in record without running FEAST")
    parser.add_argument("--canonical-launch", action="store_true",
                        help="validate the checked-in wire certificate, stage input.toml, and run bandStructure")
    parser.add_argument("--record", type=Path,
                        help="checked-in production preflight record for --canonical-launch")
    parser.add_argument("--bandstructure", type=Path,
                        help="bandStructure executable for --canonical-launch")
    parser.add_argument("--stage-dir", type=Path,
                        help="isolated working directory for --canonical-launch")
    args = parser.parse_args(argv)

    aggregator = Path(__file__).resolve()
    if args.canonical_launch:
        missing = [
            option for option, value in (
                ("--driver", args.driver), ("--config", args.config),
                ("--record", args.record), ("--bandstructure", args.bandstructure),
                ("--stage-dir", args.stage_dir),
            ) if value is None
        ]
        if missing:
            raise SystemExit(f"--canonical-launch requires {', '.join(missing)}")
        try:
            result = launch_canonical_sc(
                record_path=args.record, config=args.config, driver=args.driver,
                bandstructure=args.bandstructure, stage_dir=args.stage_dir,
                fragment_dir=args.fragment_dir,
            )
        except (OSError, RuntimeError, ValueError, subprocess.SubprocessError) as exc:
            raise SystemExit(f"canonical SC launch rejected: {exc}") from exc
        print(f"canonical SC launch completed executable={args.bandstructure}", flush=True)
        return result.returncode

    if args.driver is None or args.config is None or args.grid_sizes is None:
        raise SystemExit("preflight generation/validation requires --driver, --config, and --grid-sizes")
    driver = args.driver.resolve()
    config = args.config.resolve()
    grids = tuple(args.grid_sizes)
    if not driver.is_file():
        raise SystemExit(f"missing production preflight driver: {driver}")
    if not config.is_file():
        raise SystemExit(f"missing production preflight config: {config}")
    if not grids or any(grid < 3 or grid % 2 == 0 for grid in grids) or len(set(grids)) != len(grids):
        raise SystemExit("grid sizes must be distinct odd integers >= 3")
    if args.kpar_points < 2:
        raise SystemExit("kpar-points must be >= 2")
    if args.chunk_size < 1:
        raise SystemExit("chunk-size must be >= 1")
    if not math.isfinite(args.timeout_seconds) or args.timeout_seconds <= 0.0:
        raise SystemExit("timeout-seconds must be finite and > 0")
    if args.workers > MAX_WORKERS:
        raise SystemExit(f"workers must be <= {MAX_WORKERS}")
    if args.output is None and args.validate_record is None and \
            (grids == FULL_GRIDS and args.kpar_points == FULL_KPAR_POINTS):
        raise SystemExit("canonical production preflight requires --output")

    if args.validate_record is not None:
        record_path = args.validate_record.resolve()
        try:
            payload = json.loads(record_path.read_text(encoding="utf-8"))
        except (OSError, UnicodeError, json.JSONDecodeError) as exc:
            raise SystemExit(f"cannot read production preflight record {record_path}: {exc}") from exc
        if not isinstance(payload, dict):
            raise SystemExit("production preflight record must be a JSON object")
        record_fragment_dir = (
            args.fragment_dir.resolve() if args.fragment_dir is not None else
            record_path.parent / f"{record_path.stem}.fragments"
        )
        validate_record(
            payload,
            grids=grids,
            kpar_points=args.kpar_points,
            driver=driver,
            config=config,
            aggregator=aggregator,
            fragment_dir=record_fragment_dir,
        )
        print(f"production preflight record valid={record_path}", flush=True)
        return 0

    started = time.monotonic()
    fingerprint_sha256, _ = preflight_fingerprint(config=config, aggregator=aggregator)
    temporary_fragments: tempfile.TemporaryDirectory[str] | None = None
    if args.fragment_dir is not None:
        fragment_dir = args.fragment_dir.resolve()
    elif args.output is not None:
        fragment_dir = args.output.resolve().parent / f"{args.output.stem}.fragments"
    else:
        temporary_fragments = tempfile.TemporaryDirectory(prefix="sc-wire-preflight-fragments-")
        fragment_dir = Path(temporary_fragments.name)
    fragment_dir.mkdir(parents=True, exist_ok=True)

    rows_by_grid: dict[int, list[dict[str, Any]]] = {grid: [] for grid in grids}
    fragments_by_grid: dict[int, list[Path]] = {grid: [] for grid in grids}
    jobs: list[tuple[int, int, int]] = []
    for grid in grids:
        for k_start in range(1, args.kpar_points + 1, args.chunk_size):
            k_end = min(args.kpar_points, k_start + args.chunk_size - 1)
            path = _fragment_path(fragment_dir, grid, k_start, k_end)
            if path.exists():
                rows = read_persisted_fragment(
                    path, grid_size=grid, k_start=k_start, k_end=k_end,
                    kpar_points=args.kpar_points, fingerprint_sha256=fingerprint_sha256,
                )
                rows_by_grid[grid].extend(rows)
                fragments_by_grid[grid].append(path)
                print(f"reuse grid={grid} k={k_start}:{k_end} fragment={path}", flush=True)
            else:
                jobs.append((grid, k_start, k_end))

    if jobs:
        executor = ThreadPoolExecutor(max_workers=min(args.workers, len(jobs), MAX_WORKERS))
        futures = {
            executor.submit(
                _run_chunk, driver, config, fragment_dir, grid, k_start, k_end,
                args.kpar_points, fingerprint_sha256, args.timeout_seconds,
            ): (grid, k_start, k_end)
            for grid, k_start, k_end in jobs
        }
        try:
            for future in as_completed(futures):
                grid_size, k_start, k_end, rows, _, _ = future.result()
                rows_by_grid[grid_size].extend(rows)
                fragments_by_grid[grid_size].append(
                    _fragment_path(fragment_dir, grid_size, k_start, k_end)
                )
        except BaseException:
            _terminate_active_processes()
            for future in futures:
                future.cancel()
            executor.shutdown(wait=True, cancel_futures=True)
            raise
        else:
            executor.shutdown(wait=True)

    for grid in grids:
        rows_by_grid[grid].sort(key=lambda row: (int(row["k_index"]), OFFSETS_EV.index(float(row["offset_eV"]))))
        fragments_by_grid[grid].sort(key=lambda path: path.name)

    elapsed = time.monotonic() - started
    payload = build_record(
        rows_by_grid,
        grids=grids,
        kpar_points=args.kpar_points,
        driver=driver,
        config=config,
        aggregator=aggregator,
        fragment_dir=fragment_dir,
        fragments_by_grid=fragments_by_grid,
        runtime_seconds=elapsed,
    )
    validate_record(
        payload,
        grids=grids,
        kpar_points=args.kpar_points,
        driver=driver,
        config=config,
        aggregator=aggregator,
        fragment_dir=fragment_dir,
    )
    print(
        f"production preflight complete logical_cases={payload['coverage']['logical_case_count']} "
        f"maximum_returned_count={payload['maximum_returned_count']} capacity={payload['capacity']} "
        f"runtime_seconds={elapsed:.3f}",
        flush=True,
    )
    if args.output is not None:
        output = args.output.resolve()
        output.parent.mkdir(parents=True, exist_ok=True)
        write_json_atomic(output, payload)
        print(f"production preflight record={output}", flush=True)
    if temporary_fragments is not None:
        temporary_fragments.cleanup()
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (RuntimeError, ValueError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        raise SystemExit(1) from exc
