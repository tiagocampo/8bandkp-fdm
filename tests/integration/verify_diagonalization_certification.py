#!/usr/bin/env python3
"""Run the executable diagonalization certification matrix.

The matrix deliberately exercises the public bandStructure executable rather
than importing solver internals.  Every successful cell must emit the exact
requested number of finite eigenvalues at every k-point.  Comparisons also
require equal cardinality before comparing values; a common-prefix match is
never accepted.

Usage: verify_diagonalization_certification.py <build_dir> <source_dir>

# COVERAGE: observable=eigensolver_certification geometry=bulk material=GaAs tier=matrix
# COVERAGE: observable=eigensolver_certification geometry=QW material=GaAs/AlGaAs tier=matrix
# COVERAGE: observable=eigensolver_certification geometry=wire material=GaAs tier=matrix
# COVERAGE: observable=eigensolver_rejection geometry=bulk material=GaAs tier=matrix
# COVERAGE: observable=eigensolver_rejection geometry=QW material=GaAs/AlGaAs tier=matrix
"""

from __future__ import annotations

import math
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

from star_helpers import parse_eigenvalues, run_exe


COMPARE_TOL = 2.0e-5  # eigenvalues.dat uses a six-significant-digit format
TIMEOUT = 120
EXPECTED_KPOINTS = 3
WIRE_EXPECTED = 24
WIRE_MATRIX_DIMENSION = 200
QW_MATRIX_DIMENSION = 88


def bulk_config(method: str, mode: str, *, energy: tuple[float, float] | None = None,
                 nsteps: int = EXPECTED_KPOINTS) -> str:
    solver = ["[solver]", f'method = "{method}"', f'mode = "{mode}"']
    if energy is not None:
        solver.extend([f"emin = {energy[0]}", f"emax = {energy[1]}"])
    return "\n".join([
        'confinement = "bulk"',
        "FDorder = 2",
        "fd_step = 1",
        "",
        "[wave_vector]",
        'mode = "kx"' if nsteps > 1 else 'mode = "k0"',
        "max = 0.02" if nsteps > 1 else "max = 0.0",
        f"nsteps = {nsteps}",
        "",
        "[bands]",
        "num_cb = 4",
        "num_vb = 4",
        "",
        "[[material]]",
        'name = "GaAs"',
        "",
        *solver,
        "",
    ])


def qw_config(method: str, mode: str, *, energy: tuple[float, float] | None = None) -> str:
    solver = ["[solver]", f'method = "{method}"', f'mode = "{mode}"']
    if method == "FEAST":
        solver.append(f"m0 = {QW_MATRIX_DIMENSION}")
    if energy is not None:
        solver.extend([f"emin = {energy[0]}", f"emax = {energy[1]}"])
    return "\n".join([
        'confinement = "qw"',
        "FDorder = 2",
        "fd_step = 11",
        "",
        "[wave_vector]",
        'mode = "kx"',
        "max = 0.02",
        f"nsteps = {EXPECTED_KPOINTS}",
        "",
        "[bands]",
        "num_cb = 2",
        "num_vb = 2",
        "",
        "[[material]]",
        'name = "Al30Ga70As"',
        "z_min = -200",
        "z_max = 200",
        "",
        "[[material]]",
        'name = "GaAs"',
        "z_min = -50",
        "z_max = 50",
        "",
        *solver,
        "",
    ])


def wire_config(method: str, mode: str, *, energy: tuple[float, float] | None = None) -> str:
    solver = ["[solver]", f'method = "{method}"', f'mode = "{mode}"']
    if method == "FEAST":
        solver.append(f"m0 = {WIRE_MATRIX_DIMENSION if mode == 'FULL' else 64}")
    if energy is not None:
        solver.extend([f"emin = {energy[0]}", f"emax = {energy[1]}"])
    return "\n".join([
        'confinement = "wire"',
        "FDorder = 2",
        "fd_step = 1",
        "which_band = 0",
        "band_idx = 1",
        "",
        "[wave_vector]",
        'mode = "kz"',
        "max = 0.1",
        f"nsteps = {EXPECTED_KPOINTS}",
        "",
        "[bands]",
        "num_cb = 8",
        "num_vb = 16",
        "",
        "[wire]",
        "nx = 5",
        "ny = 5",
        "dx = 3.0",
        "dy = 3.0",
        "",
        "[wire.geometry]",
        'shape = "rectangle"',
        "width = 12.0",
        "height = 12.0",
        "",
        "[[region]]",
        'material = "GaAs"',
        "inner = 0.0",
        "outer = 100.0",
        "",
        *solver,
        "",
    ])


def _write_config(work: Path, label: str, text: str) -> Path:
    path = work / f"{label}.toml"
    path.write_text(text, encoding="utf-8")
    return path


def _check_rows(rows, expected_count: int, expected_kpoints: int, label: str) -> bool:
    if len(rows) != expected_kpoints:
        print(f"  FAIL {label}: emitted {len(rows)} k-points, expected {expected_kpoints}")
        return False
    for point, (k_value, values) in enumerate(rows, start=1):
        if len(values) != expected_count:
            print(f"  FAIL {label}: point={point} k={k_value:g} emitted "
                  f"{len(values)} states, expected exactly {expected_count}")
            return False
        if not math.isfinite(k_value) or not all(math.isfinite(value) for value in values):
            print(f"  FAIL {label}: point={point} contains a non-finite k/eigenvalue")
            return False
    print(f"  PASS {label}: {expected_kpoints} k-points × {expected_count} finite states")
    return True


def _run_success(build_dir: Path, text: str, label: str, expected_count: int):
    with tempfile.TemporaryDirectory(prefix=f"cert_{label}_") as tmp:
        work = Path(tmp)
        config = _write_config(work, label, text)
        rc, output_dir = run_exe(str(build_dir), "bandStructure", str(config), str(work),
                                 timeout=TIMEOUT)
        eigenvalues = Path(output_dir) / "eigenvalues.dat"
        if rc != 0:
            print(f"  FAIL {label}: bandStructure returned {rc}")
            return None
        if not eigenvalues.is_file():
            print(f"  FAIL {label}: eigenvalues.dat was not produced")
            return None
        try:
            rows = parse_eigenvalues(eigenvalues)
        except (OSError, ValueError) as exc:
            print(f"  FAIL {label}: could not parse eigenvalues.dat ({exc})")
            return None
        if not _check_rows(rows, expected_count, EXPECTED_KPOINTS, label):
            return None
        return rows


def _run_success_with_threads(build_dir: Path, text: str, label: str,
                              expected_count: int, threads: int):
    """Run one certified QW cell under an explicit OpenMP thread count."""
    executable = build_dir / "src" / "bandStructure"
    with tempfile.TemporaryDirectory(prefix=f"cert_{label}_omp{threads}_") as tmp:
        work = Path(tmp)
        config = _write_config(work, label, text)
        shutil.copy2(config, work / "input.toml")
        env = dict(os.environ, OMP_NUM_THREADS=str(threads))
        try:
            result = subprocess.run(
                [str(executable)], cwd=work, env=env,
                capture_output=True, text=True, timeout=TIMEOUT,
            )
        except (OSError, subprocess.TimeoutExpired) as exc:
            print(f"  FAIL {label} OMP={threads}: runner failed ({exc})")
            return None
        eigenvalues = work / "output" / "eigenvalues.dat"
        if result.returncode != 0 or not eigenvalues.is_file():
            print(f"  FAIL {label} OMP={threads}: bandStructure returned "
                  f"{result.returncode}\n{(result.stdout + result.stderr)[-1200:]}")
            return None
        rows = parse_eigenvalues(eigenvalues)
        if not _check_rows(rows, expected_count, EXPECTED_KPOINTS,
                           f"{label} OMP={threads}"):
            return None
        return rows


def _compare_rows(left, right, label: str) -> bool:
    if len(left) != len(right):
        print(f"  FAIL {label}: k-point cardinality differs ({len(left)} vs {len(right)})")
        return False
    worst = 0.0
    for point, (row_left, row_right) in enumerate(zip(left, right), start=1):
        k_left, values_left = row_left
        k_right, values_right = row_right
        if len(values_left) != len(values_right):
            print(f"  FAIL {label}: point={point} state cardinality differs "
                  f"({len(values_left)} vs {len(values_right)})")
            return False
        if abs(k_left - k_right) > 1.0e-12:
            print(f"  FAIL {label}: point={point} k-point differs ({k_left:g} vs {k_right:g})")
            return False
        point_worst = max((abs(a - b) for a, b in zip(values_left, values_right)), default=0.0)
        worst = max(worst, point_worst)
        if point_worst > COMPARE_TOL:
            print(f"  FAIL {label}: point={point} eigenvalue mismatch {point_worst:.2e} "
                  f"> {COMPARE_TOL:.1e}")
            return False
    print(f"  PASS {label}: exact-cardinality eigenvalue agreement "
          f"(worst {worst:.2e})")
    return True


def _verify_qw_thread_determinism(build_dir: Path) -> bool:
    """Require identical certified QW output at 1, 2, and 4 OpenMP threads."""
    print("\n[QW: OpenMP thread determinism]")
    config = qw_config("DENSE", "INDEX")
    serial = _run_success_with_threads(build_dir, config, "qw_dense_index",
                                        4, 1)
    if serial is None:
        return False
    passed = True
    for threads in (2, 4):
        rows = _run_success_with_threads(build_dir, config, "qw_dense_index",
                                          4, threads)
        if rows is None or not _compare_rows(
                serial, rows, f"QW DENSE INDEX OMP=1 vs OMP={threads}"):
            passed = False
    if passed:
        print("  PASS QW certified eigenvalues are thread-deterministic at 1/2/4 threads")
    return passed


def _run_rejection(build_dir: Path, text: str, label: str, required: tuple[str, ...]) -> bool:
    executable = build_dir / "src" / "bandStructure"
    with tempfile.TemporaryDirectory(prefix=f"cert_reject_{label}_") as tmp:
        work = Path(tmp)
        config = _write_config(work, label, text)
        shutil.copy2(config, work / "input.toml")
        try:
            result = subprocess.run([str(executable)], cwd=work, capture_output=True,
                                    text=True, timeout=TIMEOUT)
        except (OSError, subprocess.TimeoutExpired) as exc:
            print(f"  FAIL {label}: rejection runner failed ({exc})")
            return False
        output = result.stdout + result.stderr
        if result.returncode == 0:
            print(f"  FAIL {label}: invalid configuration unexpectedly succeeded")
            return False
        missing = [field for field in required if field not in output]
        if missing:
            print(f"  FAIL {label}: diagnostic omitted {missing}\n{output[-1800:]}")
            return False
        print(f"  PASS {label}: rejected with diagnostic context ({', '.join(required)})")
        return True


def main() -> int:
    if len(sys.argv) != 3:
        print(f"Usage: {sys.argv[0]} <build_dir> <source_dir>")
        return 2

    build_dir = Path(sys.argv[1]).resolve()
    source_dir = Path(sys.argv[2]).resolve()
    executable = build_dir / "src" / "bandStructure"
    if not executable.is_file():
        print(f"ERROR: bandStructure executable not found: {executable}")
        return 2
    if not (source_dir / "tests" / "integration" / "star_helpers.py").is_file():
        print(f"ERROR: source tree does not contain integration helpers: {source_dir}")
        return 2

    print("Executable diagonalization certification matrix")
    print(f"  build_dir={build_dir}")
    print(f"  source_dir={source_dir}")

    failures = 0

    print("\n[bulk: DENSE FULL/INDEX/ENERGY]")
    bulk_rows = {}
    for mode, energy in (("FULL", None), ("INDEX", None), ("ENERGY", (-100.0, 100.0))):
        label = f"bulk_dense_{mode.lower()}"
        rows = _run_success(build_dir, bulk_config("DENSE", mode, energy=energy), label, 8)
        if rows is None:
            failures += 1
        else:
            bulk_rows[mode] = rows
    if len(bulk_rows) == 3:
        for mode in ("INDEX", "ENERGY"):
            if not _compare_rows(bulk_rows["FULL"], bulk_rows[mode],
                                 f"bulk DENSE FULL vs {mode}"):
                failures += 1

    print("\n[QW: DENSE FULL/INDEX/ENERGY and FEAST FULL/ENERGY]")
    qw_rows = {}
    qw_cases = (
        ("DENSE", "FULL", None),
        ("DENSE", "INDEX", None),
        ("DENSE", "ENERGY", (-100.0, 100.0)),
        ("FEAST", "FULL", None),
        ("FEAST", "ENERGY", None),
    )
    for method, mode, energy in qw_cases:
        label = f"qw_{method.lower()}_{mode.lower()}"
        rows = _run_success(build_dir, qw_config(method, mode, energy=energy), label, 4)
        if rows is None:
            failures += 1
        else:
            qw_rows[f"{method}_{mode}"] = rows
    if len(qw_rows) == len(qw_cases):
        for key in ("DENSE_INDEX", "DENSE_ENERGY", "FEAST_FULL", "FEAST_ENERGY"):
            if not _compare_rows(qw_rows["DENSE_FULL"], qw_rows[key],
                                 f"QW DENSE FULL vs {key}"):
                failures += 1
    if not _verify_qw_thread_determinism(build_dir):
        failures += 1

    print("\n[wire: DENSE FULL/INDEX/ENERGY and FEAST FULL/ENERGY]")
    wire_rows = {}
    # DENSE FULL at kz = 0 and ±0.1 places the highest 24th state
    # at -29.0111 eV and the lowest 25th at -28.5493 eV. The window
    # must select the same 24 global indices at all three points.
    wire_window = (-34.0, -28.8)
    wire_cases = (
        ("DENSE", "FULL", None),
        ("DENSE", "INDEX", None),
        ("DENSE", "ENERGY", wire_window),
        ("FEAST", "FULL", None),
        ("FEAST", "ENERGY", wire_window),
    )
    for method, mode, energy in wire_cases:
        label = f"wire_{method.lower()}_{mode.lower()}"
        rows = _run_success(build_dir, wire_config(method, mode, energy=energy), label,
                            WIRE_EXPECTED)
        if rows is None:
            failures += 1
        else:
            wire_rows[f"{method}_{mode}"] = rows
    if len(wire_rows) == len(wire_cases):
        for key in ("DENSE_INDEX", "DENSE_ENERGY", "FEAST_FULL", "FEAST_ENERGY"):
            if not _compare_rows(wire_rows["DENSE_FULL"], wire_rows[key],
                                 f"wire DENSE FULL vs {key}"):
                failures += 1

    print("\n[intentional rejections]")
    if not _run_rejection(
        build_dir,
        bulk_config("FEAST", "FULL", nsteps=1),
        "bulk_feast_rejection",
        ("bulk", "FEAST"),
    ):
        failures += 1
    if not _run_rejection(
        build_dir,
        qw_config("FEAST", "INDEX"),
        "feast_index_rejection",
        ("FEAST", "INDEX"),
    ):
        failures += 1
    if not _run_rejection(
        build_dir,
        bulk_config("DENSE", "ENERGY", energy=(0.1, 0.5), nsteps=1),
        "bulk_narrow_energy_rejection",
        ("geometry=bulk point=1", "backend=dense LAPACK", "mode=ENERGY",
         "requested global window=[1,8]", "requested energy window=["),
    ):
        failures += 1

    print()
    if failures:
        print(f"FAIL: diagonalization certification matrix ({failures} failed cell/checks)")
        return 1
    print("PASS: diagonalization certification matrix covered all requested cells")
    return 0


if __name__ == "__main__":
    sys.exit(main())
