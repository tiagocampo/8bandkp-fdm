"""One approved auxiliary point attempt, never a global/physical certificate.

Caller supplies independently reviewed context/pins and explicit human execution
approval. Importing this module launches nothing; the concrete runner owns its
approval gate and quota check. Parent provenance remains conditional when noted.
"""
import hashlib
import json
import math
import os
from pathlib import Path
import resource
import shutil
import subprocess
import time

from tests.integration.full_wire_gap_provenance import (
    context_identity, producer_context, verified_resume_environment,
    validate_point_cache_extension, write_manifest,
)

THREADS = dict(OMP_NUM_THREADS="2", MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
ABI = "gfortran-little-i32-real64-complex128"


def supervise_point_append(executable, config, expected_context, parent_manifest,
                           parent_pin, parent_context, parent_snapshot, work,
                           theta, hard_seconds, *, omp_threads=2, address_limit_bytes=8 * 1024**3):
    """Run once per exclusive work directory; seal only a validated extension.

    The approved concrete runner must fix that directory; choosing a fresh
    directory is a new attempt requiring separate human authorization. Refusal
    before directory creation leaves existing state untouched.
    """
    if not math.isfinite(theta) or abs(theta) > 4:
        raise ValueError("invalid requested phase")
    if not math.isfinite(hard_seconds) or not 1 <= hard_seconds <= 90:
        raise ValueError("hard deadline must lie in [1,90] seconds")
    args = expected_context["arguments"]
    if len(args) != 4 or args[2] != "--append-gap-point" or float(args[3]) != theta:
        raise ValueError("reviewed arguments do not request the single point")
    if omp_threads not in (1, 2) or not 0 < address_limit_bytes <= 8 * 1024**3:
        raise ValueError("unsupported thread count or address-space limit")
    environment = dict(THREADS, OMP_NUM_THREADS=str(omp_threads), FULL_WIRE_GAP_MAX_NEW="1")
    available = int(next(x.split()[1] for x in Path("/proc/meminfo").read_text().splitlines()
                         if x.startswith("MemAvailable:"))) * 1024
    if available < 12 * 1024**3:
        raise ValueError("insufficient available memory")
    work = Path(work).resolve()
    work.mkdir(mode=0o700, exist_ok=False)
    try:
        resume = verified_resume_environment(parent_manifest, parent_pin, parent_context,
                                             parent_snapshot, work / "cache.bin")
        shutil.copyfile(executable, work / "producer")
        (work / "producer").chmod(0o700)
        shutil.copyfile(config, work / "input.toml")
        actual = producer_context(work / "producer", work / "input.toml", args, environment, ABI)
        actual.update(parent_manifest_sha256=parent_pin,
                      conditional_deterministic_replay=parent_context.get("conditional_deterministic_replay", False))
        if actual != expected_context:
            raise ValueError("reviewed producer/config/arguments/environment/ABI mismatch")
        (work / "context.json").write_text(json.dumps(actual, indent=2) + "\n")
        with (work / "cache.bin").open("rb") as source:
            staged_digest = hashlib.file_digest(source, "sha256").digest()
    except (OSError, ValueError) as error:
        (work / "setup_failure.json").write_text(json.dumps(dict(
            execution_started=False, sealed=False, error=str(error)), indent=2) + "\n")
        raise
    env = {k: v for k, v in os.environ.items() if not k.startswith("FULL_WIRE_GAP_")}
    env.update(environment)
    env.update(resume)
    env["FULL_WIRE_GAP_PROVENANCE"] = context_identity(actual)

    def limits():
        resource.setrlimit(resource.RLIMIT_AS, (address_limit_bytes,) * 2)

    result = dict(returncode=None, timed_out=False, sealed=False, physical_acceptance=False,
                  address_limit_bytes=address_limit_bytes, omp_threads=omp_threads)
    started = time.monotonic()
    try:
        with (work / "stdout.txt").open("w") as out, (work / "stderr.txt").open("w") as err:
            try:
                result["returncode"] = subprocess.run(
                    [str(work / "producer"), *args], cwd=work, env=env, stdout=out,
                    stderr=err, timeout=hard_seconds, preexec_fn=limits).returncode
            except subprocess.TimeoutExpired:
                result["timed_out"] = True
        if result["timed_out"] or result["returncode"] != 0:
            return result
        lines = (work / "full_wire_gap_point.dat").read_text().splitlines()
        for key, value in (("total_new_point_attempts", "1"),
                           ("total_physical_point_attempts_including_anchor", "1"),
                           ("point_status", "0"), ("cache_snapshot_status", "0")):
            rows = [x for x in lines if x.startswith("# " + key + "=")]
            if rows != ["# " + key + "=" + value]:
                raise ValueError("missing/duplicate/invalid completion counter: " + key)
        if lines.count("# new_point_limit=1 anchor_point_attempts=0; incomplete until final status") != 1:
            raise ValueError("missing single-point/zero-anchor declaration")
        if (work / "full_wire_global_gap.dat").exists():
            raise ValueError("unexpected global coverage output")
        with (work / "cache.bin").open("rb") as source:
            if hashlib.file_digest(source, "sha256").digest() != staged_digest:
                raise ValueError("verified parent bytes changed during execution")
        snapshot = work / "full_wire_global_gap_cache.bin"
        result["extension"] = validate_point_cache_extension(
            work / "cache.bin", snapshot, resume["FULL_WIRE_GAP_RESUME_ID"],
            context_identity(actual), theta, ABI)
        result["manifest_sha256"] = write_manifest(work / "manifest.json", actual, snapshot)
        result["sealed"] = True
        return result
    except (OSError, ValueError) as error:
        result["validation_error"] = str(error)
        return result
    finally:
        result["seconds"] = time.monotonic() - started
        (work / "run.json").write_text(json.dumps(result, indent=2) + "\n")
