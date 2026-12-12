#!/usr/bin/env python3
"""Measure three certified bandStructure diagonalization cases.

This is a manual performance-evidence benchmark, not a correctness gate.  It
reuses the certification matrix's configuration builders and the shared
eigenvalue parser, while recording wall-clock time and per-child peak RSS.

Usage: benchmark_diagonalization_certification.py <build_dir>
"""

from __future__ import annotations

import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time

try:
    import resource
except ImportError as exc:  # pragma: no cover - platform dependent
    resource = None
    _RESOURCE_IMPORT_ERROR = exc
else:
    _RESOURCE_IMPORT_ERROR = None

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

from verify_diagonalization_certification import (
    EXPECTED_KPOINTS,
    QW_MATRIX_DIMENSION,
    TIMEOUT,
    WIRE_EXPECTED,
    WIRE_MATRIX_DIMENSION,
    parse_eigenvalues,
    qw_config,
    wire_config,
)


class BenchmarkError(RuntimeError):
    """A benchmark case could not produce certified evidence."""


def _require_rusage_support() -> None:
    if resource is None or not hasattr(os, "wait4"):
        detail = str(_RESOURCE_IMPORT_ERROR) if _RESOURCE_IMPORT_ERROR else "os.wait4 is unavailable"
        raise BenchmarkError(
            "per-child peak RSS requires Python resource/os.wait4 support; "
            f"{detail}"
        )


def _exit_code(status: int) -> int:
    if os.WIFEXITED(status):
        return os.WEXITSTATUS(status)
    if os.WIFSIGNALED(status):
        return -os.WTERMSIG(status)
    return status


def _rss_kb(usage) -> int:
    """Normalize wait4's ru_maxrss value to kilobytes."""
    value = int(usage.ru_maxrss)
    if sys.platform == "darwin":
        return math.ceil(value / 1024)
    return value


def _read_tail(path: Path, limit: int = 2000) -> str:
    return path.read_bytes().decode("utf-8", errors="replace")[-limit:]


def _run_band_structure(executable: Path, work: Path) -> tuple[int, float, int, str, str]:
    """Run one child and return exit code, elapsed seconds, RSS KB, and logs."""
    _require_rusage_support()
    stdout_path = work / "stdout.log"
    stderr_path = work / "stderr.log"
    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    started = time.perf_counter()

    with stdout_path.open("wb") as stdout, stderr_path.open("wb") as stderr:
        try:
            child = subprocess.Popen(
                [str(executable)],
                cwd=work,
                env=env,
                stdin=subprocess.DEVNULL,
                stdout=stdout,
                stderr=stderr,
            )
        except OSError as exc:
            raise BenchmarkError(f"could not start {executable}: {exc}") from exc

        timed_out = False
        while True:
            try:
                waited_pid, status, usage = os.wait4(child.pid, os.WNOHANG)
            except InterruptedError:
                continue
            if waited_pid == child.pid:
                break
            if time.perf_counter() - started >= TIMEOUT:
                try:
                    child.kill()
                except ProcessLookupError:
                    pass
                waited_pid, status, usage = os.wait4(child.pid, 0)
                timed_out = True
                break
            time.sleep(0.01)

    elapsed = time.perf_counter() - started
    return_code = -1 if timed_out else _exit_code(status)
    child.returncode = return_code
    return (
        return_code,
        elapsed,
        _rss_kb(usage),
        _read_tail(stdout_path),
        _read_tail(stderr_path),
    )


def _certify_output(path: Path, expected_states: int, case: str) -> None:
    if not path.is_file():
        raise BenchmarkError(f"{case}: bandStructure did not produce {path.name}")
    try:
        rows = parse_eigenvalues(path)
    except (OSError, ValueError) as exc:
        raise BenchmarkError(f"{case}: could not parse {path.name}: {exc}") from exc

    if len(rows) != EXPECTED_KPOINTS:
        raise BenchmarkError(
            f"{case}: expected exactly {EXPECTED_KPOINTS} k-point rows, got {len(rows)}"
        )
    for point, (k_value, values) in enumerate(rows, start=1):
        if len(values) != expected_states:
            raise BenchmarkError(
                f"{case}: point {point} expected exactly {expected_states} states, "
                f"got {len(values)}"
            )
        if not math.isfinite(k_value) or not all(math.isfinite(value) for value in values):
            raise BenchmarkError(f"{case}: point {point} contains a non-finite value")


def _run_case(executable: Path, case: str, description: str,
              config: str, expected_states: int) -> dict[str, object]:
    with tempfile.TemporaryDirectory(prefix=f"benchmark_{case}_") as tmp:
        work = Path(tmp)
        (work / "input.toml").write_text(config, encoding="utf-8")
        return_code, elapsed, peak_rss_kb, stdout, stderr = _run_band_structure(
            executable, work
        )
        if return_code != 0:
            diagnostics = (stderr or stdout).strip()
            if len(diagnostics) > 1200:
                diagnostics = diagnostics[-1200:]
            suffix = f"\n{diagnostics}" if diagnostics else ""
            raise BenchmarkError(
                f"{case}: bandStructure returned {return_code}{suffix}"
            )
        _certify_output(work / "output" / "eigenvalues.dat", expected_states, case)
        return {
            "case": case,
            "matrix_backend": description,
            "elapsed_s": elapsed,
            "peak_rss_kb": peak_rss_kb,
            "kpoints": EXPECTED_KPOINTS,
            "states": expected_states,
        }


def _cases() -> tuple[tuple[str, str, str, int], ...]:
    return (
        (
            "qw_dense_index",
            f"QW {QW_MATRIX_DIMENSION}x{QW_MATRIX_DIMENSION} DENSE-LAPACK INDEX",
            qw_config("DENSE", "INDEX"),
            4,
        ),
        (
            "qw_feast_full",
            f"QW {QW_MATRIX_DIMENSION}x{QW_MATRIX_DIMENSION} FEAST FULL",
            qw_config("FEAST", "FULL"),
            4,
        ),
        (
            "wire_dense_index",
            f"wire {WIRE_MATRIX_DIMENSION}x{WIRE_MATRIX_DIMENSION} "
            "CSR-to-dense adapter / DENSE-LAPACK INDEX",
            wire_config("DENSE", "INDEX"),
            WIRE_EXPECTED,
        ),
    )


def main(argv: list[str]) -> int:
    if len(argv) != 2:
        print(f"Usage: {argv[0]} <build_dir>", file=sys.stderr)
        return 2

    build_dir = Path(argv[1]).resolve()
    executable = build_dir / "src" / "bandStructure"
    if not executable.is_file():
        print(f"ERROR: bandStructure executable not found: {executable}", file=sys.stderr)
        return 2

    try:
        results = [
            _run_case(executable, case, description, config, expected_states)
            for case, description, config, expected_states in _cases()
        ]
    except BenchmarkError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1

    json.dump(results, sys.stdout, indent=2)
    sys.stdout.write("\n")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
