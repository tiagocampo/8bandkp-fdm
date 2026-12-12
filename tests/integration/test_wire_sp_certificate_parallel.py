#!/usr/bin/env python3
"""Compare the serial and parallel DENSE wire certificate kz routes."""

from __future__ import annotations

import argparse
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from verify_wire_sp_certificate import _read_wire_kz_identity, _replace_config


def _run(executable: Path, config: str, omp_threads: int, lapack_threads: int, root: Path) -> Path:
    work = Path(tempfile.mkdtemp(prefix=f"wire-parallel-{lapack_threads}-", dir=root))
    (work / "input.toml").write_text(config, encoding="utf-8")
    environment = {
        **os.environ,
        "OMP_NUM_THREADS": str(omp_threads),
        "MKL_NUM_THREADS": str(lapack_threads),
        "OPENBLAS_NUM_THREADS": "1",
        "WIRE_CERTIFICATE_DENSE_LAPACK_THREADS": str(lapack_threads),
    }
    completed = subprocess.run(
        [str(executable)],
        cwd=work,
        env=environment,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        timeout=180,
    )
    if completed.returncode != 0:
        raise AssertionError(
            f"DENSE certificate failed with OMP_NUM_THREADS={omp_threads}, "
            f"WIRE_CERTIFICATE_DENSE_LAPACK_THREADS={lapack_threads}:\n"
            f"stdout:\n{completed.stdout}\nstderr:\n{completed.stderr}"
        )
    if "Wire certificate solve mode: ENERGY" not in completed.stdout:
        raise AssertionError("certificate did not execute its ENERGY kz route")
    policy = (
        f"Wire certificate thread policy: sc_outer={omp_threads} final_kz_outer=1 "
        f"lapack_threads={lapack_threads} lapack_linkage=gnu_thread"
    )
    if policy not in completed.stdout:
        raise AssertionError(f"certificate did not report requested final kz policy: {policy!r}")
    return work


def _compare(serial: Path, parallel: Path) -> None:
    serial_values = np.loadtxt(serial / "output/eigenvalues.dat")
    parallel_values = np.loadtxt(parallel / "output/eigenvalues.dat")
    if serial_values.shape != (21, 13) or parallel_values.shape != (21, 13):
        raise AssertionError("11² certificate did not emit the expected 21x12 spectrum")
    np.testing.assert_allclose(serial_values, parallel_values, rtol=0.0, atol=1.0e-10)

    serial_identity = _read_wire_kz_identity(
        serial / "output/wire_kz_identity.dat", 11, serial_values
    )
    parallel_identity = _read_wire_kz_identity(
        parallel / "output/wire_kz_identity.dat", 11, parallel_values
    )
    if len(serial_identity) != len(parallel_identity):
        raise AssertionError("serial and parallel identity row counts differ")
    map_fields = ("kz", "mirror_kz", "branch_index", "mirror_branch_index", "identity_status", "identity_reason")
    metric_fields = (
        "tr_overlap",
        "tr_projection",
        "cb_weight",
        "vb_weight",
        "mirror_cb_weight",
        "mirror_vb_weight",
    )
    for serial_row, parallel_row in zip(serial_identity, parallel_identity, strict=True):
        if tuple(serial_row[field] for field in map_fields) != tuple(parallel_row[field] for field in map_fields):
            raise AssertionError("serial and parallel signed-k identity mappings differ")
        np.testing.assert_allclose(
            [serial_row[field] for field in metric_fields],
            [parallel_row[field] for field in metric_fields],
            rtol=0.0,
            atol=1.0e-9,
        )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--source-dir", type=Path, required=True)
    args = parser.parse_args()
    executable = args.executable.resolve()
    source_dir = args.source_dir.resolve()
    if not executable.is_file():
        raise SystemExit(f"missing bandStructure executable: {executable}")
    config = _replace_config(
        (source_dir / "tests/regression/configs/sc_wire_gaas_certificate.toml").read_text(
            encoding="utf-8"
        ),
        11,
        "DENSE",
    )
    with tempfile.TemporaryDirectory(prefix="wire-parallel-test-") as directory:
        root = Path(directory)
        serial = _run(executable, config, 1, 1, root)
        threaded = _run(executable, config, 1, 4, root)
        _compare(serial, threaded)
    print("serial and parallel 11² DENSE ENERGY certificate outputs match")


if __name__ == "__main__":
    main()
