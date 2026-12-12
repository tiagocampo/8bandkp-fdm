#!/usr/bin/env python3
"""Run the bounded controlled-Majorana benchmark and record exact provenance."""

from __future__ import annotations

import argparse
import json
import os
import resource
import shutil
import socket
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Any, Mapping, Sequence

from verify_majorana_observables import (
    EXPECTED_ARTIFACTS,
    MAX_WALL_SECONDS,
    VerificationError,
    validate_stage1_artifact,
    validate_certificate,
    validate_certificate_shape,
    validate_execution_provenance,
)

_EXECUTION_KEYS = {
    "reference_host", "physical_cores", "workers_used", "blas_threads",
    "wall_seconds", "peak_rss_kib",
}


def finalize_certificate(path: Path, *, resource_error: str | None = None, **provenance: Any) -> dict[str, Any]:
    """Atomically add the post-exit measurements to a certificate JSON file."""

    if set(provenance) != _EXECUTION_KEYS:
        raise VerificationError("certificate finalizer requires all six execution fields")
    path = Path(path)
    try:
        certificate = json.loads(path.read_text(encoding="utf-8"))
        if not isinstance(certificate, dict) or not isinstance(certificate.get("metadata"), dict):
            raise TypeError
        metadata = certificate["metadata"]
    except (OSError, json.JSONDecodeError, KeyError, TypeError) as exc:
        raise VerificationError(f"cannot finalize malformed certificate {path}") from exc
    metadata.update(provenance)
    if resource_error is not None:
        certificate["status"] = "FAIL"
        certificate["verdict"] = "FAIL"
        certificate["overall_pass"] = False

    temporary: Path | None = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="w", encoding="utf-8", dir=path.parent, prefix=f".{path.name}.", delete=False
        ) as handle:
            temporary = Path(handle.name)
            json.dump(certificate, handle, indent=2)
            handle.write("\n")
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, path)
    finally:
        if temporary is not None and temporary.exists():
            temporary.unlink()
    return certificate


def _compare_json(left: Any, right: Any, path: tuple[str, ...] = ()) -> None:
    if len(path) == 2 and path[0] == "metadata" and path[1] in _EXECUTION_KEYS:
        return
    label = ".".join(path) or "certificate"
    if isinstance(left, Mapping) and isinstance(right, Mapping):
        if set(left) != set(right):
            raise VerificationError(f"serial/parallel certificate keys differ at {label}")
        for key in left:
            _compare_json(left[key], right[key], path + (str(key),))
        return
    if isinstance(left, list) and isinstance(right, list):
        if len(left) != len(right):
            raise VerificationError(f"serial/parallel certificate lengths differ at {label}")
        for index, (left_item, right_item) in enumerate(zip(left, right, strict=True)):
            _compare_json(left_item, right_item, path + (str(index),))
        return
    if type(left) is not type(right) or left != right:
        raise VerificationError(f"serial/parallel certificate values differ at {label}")


def _artifact_names(output: Path) -> set[str]:
    actual = {path.name for path in output.iterdir() if path.is_file()}
    lock = output / ".bdg_spectral.lock"
    if lock.is_file() and not lock.is_symlink() and lock.stat().st_size == 0:
        actual.remove(lock.name)
    return actual


def compare_runs(serial_output: Path, parallel_output: Path) -> None:
    """Compare every numeric certificate observable and artifact value."""

    serial_output = Path(serial_output)
    parallel_output = Path(parallel_output)
    certificate_name = EXPECTED_ARTIFACTS[-1]
    try:
        serial_certificate = validate_certificate_shape(serial_output / certificate_name)
        parallel_certificate = validate_certificate_shape(parallel_output / certificate_name)
    except (OSError, ValueError, VerificationError) as exc:
        raise VerificationError(f"cannot compare malformed certificate: {exc}") from exc
    _compare_json(serial_certificate, parallel_certificate)

    for output in (serial_output, parallel_output):
        if _artifact_names(output) != set(serial_certificate["artifacts"]):
            raise VerificationError(f"Stage 1 artifact manifest differs in {output}")
    for name in serial_certificate["artifacts"][:-1]:
        serial_path = serial_output / name
        parallel_path = parallel_output / name
        validate_stage1_artifact(serial_path, name, serial_certificate)
        validate_stage1_artifact(parallel_path, name, parallel_certificate)
        if serial_path.read_bytes() != parallel_path.read_bytes():
            raise VerificationError(f"serial/parallel bytes differ for {name}")


def format_measurement(measured: Mapping[str, Any]) -> str:
    """Format only values captured in the finalized certificate."""

    return (
        "MEASURED: execution/resources; "
        f"host={measured['reference_host']} physical_cores={measured['physical_cores']} "
        f"workers={measured['workers_used']} blas={measured['blas_threads']} "
        f"wall={measured['wall_seconds']:.3f}s peak_rss={measured['peak_rss_kib']}KiB"
    )


def comparison_skip_message(measured: Mapping[str, Any]) -> str | None:
    """Explain why numerical comparison cannot qualify a rejected parallel run."""

    if measured["resource_error"] is not None:
        return (
            "SKIP: serial/parallel equivalence is not claimed because the parallel "
            f"resource gate failed ({measured['resource_error']})"
        )
    if not measured["physical_pass"]:
        return (
            "SKIP: serial/parallel equivalence is not claimed because the "
            "scientific verdict is FAIL"
        )
    return None


def acceptance_failure(measured: Mapping[str, Any]) -> str | None:
    """Return only resource-gate failures; scientific status is reported separately."""

    if measured["resource_error"] is not None:
        return str(measured["resource_error"])
    return None


def _physical_cores() -> int:
    affinity = os.sched_getaffinity(0)
    cores: set[tuple[str, str]] = set()
    for cpu in affinity:
        topology = Path(f"/sys/devices/system/cpu/cpu{cpu}/topology")
        try:
            package = (topology / "physical_package_id").read_text(encoding="ascii").strip()
            core = (topology / "core_id").read_text(encoding="ascii").strip()
        except OSError as exc:
            raise VerificationError("cannot determine Linux physical-core topology") from exc
        cores.add((package, core))
    if not cores:
        raise VerificationError("Linux physical-core topology is empty")
    return len(cores)


def _validate_artifacts(output: Path) -> dict[str, Any]:
    certificate = validate_certificate_shape(output / EXPECTED_ARTIFACTS[-1])
    actual = _artifact_names(output)
    if "error" in certificate and certificate.get("artifacts") == []:
        if actual != {EXPECTED_ARTIFACTS[-1]}:
            raise VerificationError(
                "operational failure certificate must be the only Stage 1 artifact"
            )
        return certificate
    expected = set(certificate["artifacts"])
    if actual != expected:
        raise VerificationError(
            f"Stage 1 artifact manifest differs: missing={sorted(expected - actual)}, "
            f"unexpected={sorted(actual - expected)}"
        )
    for name in certificate["artifacts"][:-1]:
        validate_stage1_artifact(output / name, name, certificate)
    try:
        validate_certificate(certificate)
    except VerificationError:
        if certificate["overall_pass"]:
            raise
    return certificate


def _benchmark_environment(workers: int, base: Mapping[str, str] | None = None) -> dict[str, str]:
    """Set bounded OpenMP and enforce one thread for every BLAS family.

    ``blas_threads=1`` in the certificate is enforcement provenance, not a
    runtime measurement: the wrapper sets these variables and production
    sweeps also call ``mkl_set_num_threads_local(1)`` around each ``zheev``.
    """

    if not 1 <= workers <= 12:
        raise VerificationError(f"workers={workers} outside the bounded range 1..12")
    env = dict(os.environ if base is None else base)
    env.pop("MKL_DOMAIN_NUM_THREADS", None)
    env.update({
        "OMP_NUM_THREADS": str(workers),
        "OMP_THREAD_LIMIT": str(workers),
        "OMP_DYNAMIC": "FALSE",
        "MKL_NUM_THREADS": "1",
        "MKL_DYNAMIC": "FALSE",
        "OPENBLAS_NUM_THREADS": "1",
        "BLAS_NUM_THREADS": "1",
        "GOTO_NUM_THREADS": "1",
        "BLIS_NUM_THREADS": "1",
        "VECLIB_MAXIMUM_THREADS": "1",
    })
    return env


def _run_once(executable: Path, config: Path, run_dir: Path, workers: int) -> dict[str, Any]:
    run_dir.mkdir()
    shutil.copy2(config, run_dir / "input.toml")
    env = _benchmark_environment(workers)
    start = time.monotonic()
    with (run_dir / "stdout.log").open("w", encoding="utf-8") as stdout, \
         (run_dir / "stderr.log").open("w", encoding="utf-8") as stderr:
        try:
            completed = subprocess.run(
                [str(executable)], cwd=run_dir, env=env, stdout=stdout, stderr=stderr,
                check=False, timeout=60.0,
            )
        except subprocess.TimeoutExpired as exc:
            raise VerificationError("benchmark child exceeded 60 seconds") from exc
    wall_seconds = time.monotonic() - start
    if completed.returncode != 0:
        raise VerificationError(f"topologicalAnalysis exited with status {completed.returncode}")
    if not sys.platform.startswith("linux"):
        raise VerificationError("ru_maxrss KiB accounting is defined here only for Linux")
    # Acceptance mode starts in a fresh harness and has exactly one executable
    # child, so RUSAGE_CHILDREN is the benchmark's peak RSS in KiB on Linux.
    # A comparison-mode second run sees the cumulative child maximum; that
    # second-run RSS is informational only and never qualifies the parallel gate.
    peak_rss_kib = int(resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
    output = run_dir / "output"
    base_certificate = validate_certificate_shape(output / EXPECTED_ARTIFACTS[-1])
    physical_pass = bool(base_certificate["overall_pass"])
    if "error" in base_certificate and base_certificate.get("artifacts") == []:
        # No physical sweep ran, so there is no production worker count to
        # finalize.  Keep the exact skeletal operational certificate intact.
        _validate_artifacts(output)
        return {
            "output": output,
            "physical_pass": False,
            "wall_seconds": wall_seconds,
            "peak_rss_kib": peak_rss_kib,
            "workers_used": 0,
            "reference_host": socket.gethostname().split(".", 1)[0],
            "physical_cores": _physical_cores(),
            "blas_threads": 1,
            "resource_error": None,
        }
    metadata = base_certificate["metadata"]
    if not isinstance(metadata, Mapping) or type(metadata.get("workers_used")) is not int:
        raise VerificationError("base certificate workers_used is not an integer")
    workers_used = metadata["workers_used"]
    reference_host = socket.gethostname().split(".", 1)[0]
    physical_cores = _physical_cores()
    blas_threads = 1
    measured_metadata = {
        "reference_host": reference_host,
        "physical_cores": physical_cores,
        "workers_used": workers_used,
        "blas_threads": blas_threads,
        "wall_seconds": wall_seconds,
        "peak_rss_kib": peak_rss_kib,
    }
    resource_error: str | None = None
    try:
        validate_execution_provenance(measured_metadata)
    except VerificationError as exc:
        resource_error = str(exc)
    finalize_certificate(
        output / EXPECTED_ARTIFACTS[-1],
        resource_error=resource_error,
        **measured_metadata,
    )
    certificate = _validate_artifacts(output)
    return {
        "output": output,
        "physical_pass": physical_pass,
        "wall_seconds": wall_seconds,
        "peak_rss_kib": peak_rss_kib,
        "workers_used": workers_used,
        "reference_host": reference_host,
        "physical_cores": physical_cores,
        "blas_threads": blas_threads,
        "resource_error": resource_error,
    }


def _main(argv: Sequence[str] | None = None) -> int:
    project = Path(__file__).resolve().parents[2]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build-dir", type=Path, default=Path("build"))
    parser.add_argument(
        "--workers", type=int, choices=(1, 12),
        default=int(os.environ.get("OMP_NUM_THREADS", "12")),
    )
    parser.add_argument("--compare-serial", action="store_true")
    args = parser.parse_args(argv)

    executable = args.build_dir.resolve() / "src" / "topologicalAnalysis"
    config = project / "tests" / "regression" / "configs" / "wire_inas_controlled_majorana_stage1.toml"
    if not executable.is_file() or not os.access(executable, os.X_OK):
        print(f"FAIL: missing executable: {executable}")
        return 1
    try:
        with tempfile.TemporaryDirectory(prefix="controlled-majorana-benchmark-") as directory:
            root = Path(directory)
            measured = _run_once(executable, config, root / f"workers-{args.workers}", args.workers)
            if args.compare_serial:
                skip_message = comparison_skip_message(measured)
                if skip_message is not None:
                    print(skip_message)
                else:
                    other_workers = 12 if args.workers == 1 else 1
                    other = _run_once(executable, config, root / f"workers-{other_workers}", other_workers)
                    serial = measured if args.workers == 1 else other
                    parallel = measured if args.workers == 12 else other
                    compare_runs(serial["output"], parallel["output"])
                    print("PASS: serial/parallel numeric observables agree")
            print(format_measurement(measured))
            print(f"PHYSICAL: {'PASS' if measured['physical_pass'] else 'FAIL'}")
            if not measured["physical_pass"]:
                print("SCIENTIFIC: FAIL (expected-rejection short control; resource gate evaluated separately)")
            failure = acceptance_failure(measured)
            if failure is not None:
                raise VerificationError(failure)
            print("PASS: fixed execution/resource gates")
    except (OSError, ValueError, VerificationError) as exc:
        print(f"FAIL: {exc}")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(_main())
