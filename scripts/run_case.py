#!/usr/bin/env python3
"""Run one 8bandkp application without replacing earlier inputs or results."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time
import tomllib

SCRIPT = Path(__file__).resolve()
APPS = ("bandStructure", "gfactorCalculation", "opticalProperties", "topologicalAnalysis")


def digest(path):
    sha = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            sha.update(chunk)
    return sha.hexdigest()


def export_bands(case):
    """Preserve the native |k| ordering and the printed precision."""
    destination = case / "bands.csv"
    pending = case / "bands.csv.tmp"
    width = None
    try:
        with (case / "output/eigenvalues.dat").open() as source, pending.open("x", newline="") as out:
            writer = csv.writer(out)
            for line in source:
                if not line.strip() or line.lstrip().startswith("#"):
                    continue
                row = line.split()
                if width is None:
                    width = len(row)
                    writer.writerow(["k_abs_A^-1"] + [f"E{i}_eV" for i in range(1, width)])
                if width < 2 or len(row) != width or not all(map(math.isfinite, map(float, row))):
                    raise ValueError("invalid eigenvalue row")
                writer.writerow(row)
            if width is None:
                raise ValueError("empty eigenvalue table")
        pending.replace(destination)
    finally:
        pending.unlink(missing_ok=True)
    print(f"Band table: {destination}")


def run(executable, config, runs, bands_csv):
    runs.mkdir(parents=True, exist_ok=True)
    # Reserve a private directory atomically, even for concurrent identical runs.
    case = Path(tempfile.mkdtemp(prefix=f"{executable.name}-", dir=runs))
    log = case / "run.log"
    print(f"Run directory: {case}", flush=True)
    print(f"Log: {log}", flush=True)
    with tempfile.TemporaryDirectory(dir=case) as scratch:
        work = Path(scratch)
        shutil.copyfile(config, work / "input.toml")
        (work / "output").mkdir()
        binary = executable.stat()
        record = {
            "app": executable.name,
            "executable_sha256": digest(executable),
            "input_sha256": digest(work / "input.toml"),
            "thread_environment": {k: os.environ[k] for k in
                                   ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OMP_DYNAMIC")
                                   if k in os.environ},
        }
        start = time.monotonic()
        try:
            with log.open("wb") as stream:
                result = subprocess.run([executable], cwd=work, stdout=stream,
                                        stderr=subprocess.STDOUT)
        finally:
            # Move on the same filesystem. Keep diagnostics even after a rejection.
            for name in ("input.toml", "output"):
                (work / name).rename(case / name)

    record.update(elapsed_seconds=time.monotonic() - start, solver_exit=result.returncode)
    status = check_result(case, executable.name, result.returncode)
    current = executable.stat()
    if not os.path.samestat(binary, current) or binary.st_mtime_ns != current.st_mtime_ns:
        print("Executable changed during calculation. Rerun after building.", file=sys.stderr)
        record["executable_sha256"] = None
        status = 1
    if bands_csv and status == 0:
        try:
            export_bands(case)
        except (ValueError, OSError) as exc:
            print(f"Cannot export band table: {exc}", file=sys.stderr)
            status = 1
    record["runner_exit"] = status
    pending = case / "run.json.tmp"
    pending.write_text(json.dumps(record, indent=2) + "\n")
    pending.replace(case / "run.json")
    return status


def check_result(case, app, code):
    log = case / "run.log"
    if code:
        with log.open("rb") as stream:
            stream.seek(max(0, log.stat().st_size - 4096))
            tail = stream.read().decode(errors="replace")
            diagnostic, marker, _ = tail.partition("\nError termination. Backtrace:")
            if marker and "Failed to parse input.toml:" in diagnostic:
                tail = diagnostic.rstrip()
            print(tail, file=sys.stderr)
        if (code == 127 and ": error while loading shared libraries: libmkl_" in tail
                and ": cannot open shared object file: No such file or directory" in tail):
            print("Check the Intel oneAPI MKL runtime version and load its environment "
                  "in this shell. With MKLROOT set, run source \"$MKLROOT/env/vars.sh\".",
                  file=sys.stderr)
        print(f"Solver failed ({code}). See {log}", file=sys.stderr)
        return code if code > 0 else 128 - code

    output = case / "output"
    if not any(p.is_file() and p.stat().st_size for p in output.rglob("*")):
        print(f"No nonempty result files. See {log}", file=sys.stderr)
        return 1
    summary = output / "sc_summary.dat"
    if app != "bandStructure":
        print(f"Results: {output}")
        return 0
    try:
        with (case / "input.toml").open("rb") as stream:
            sc = tomllib.load(stream).get("sc")
    except tomllib.TOMLDecodeError as exc:
        print(f"Cannot verify input: {exc}", file=sys.stderr)
        return 1
    if sc is not None and not summary.is_file():
        print(f"Missing self-consistency summary: {summary}", file=sys.stderr)
        return 1
    if summary.is_file():
        text = summary.read_text()
        print(text, end="")
        try:
            header, row = text.splitlines()
            flag, iterations, delta, fermi = row.split()
            tolerance = float((sc or {}).get("tolerance", 1e-6))
            if flag not in ("T", "F") or int(iterations) < 1 or float(delta) < 0 or not all(
                    math.isfinite(float(v)) for v in (delta, fermi, tolerance)):
                raise ValueError
        except (IndexError, ValueError):
            print(f"Invalid self-consistency summary: {summary}", file=sys.stderr)
            return 1
        if flag == "F" or float(delta) >= tolerance:
            print(f"Self-consistency did not converge. Partial results: {output}", file=sys.stderr)
            return 3
    print(f"Results: {output}")
    return 0


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog="Each run saves input.toml, run.log and output/ in a new directory. "
               "A zero exit confirms execution and file production only. "
               "Check the log, convergence and applicable physical criteria before use.",
    )
    parser.add_argument("app", choices=APPS)
    parser.add_argument("config", type=Path, help="TOML input, relative to your working directory")
    parser.add_argument("--build", type=Path,
                        help="CMake build directory (default: repository build/ or installed binaries)")
    parser.add_argument("--runs", type=Path, default=Path("output/runs"),
                        help="parent for new runs (default: ./output/runs)")
    parser.add_argument("--bands-csv", action="store_true",
                        help="export bandStructure eigenvalues to bands.csv with units")
    args = parser.parse_args()
    if args.bands_csv and args.app != "bandStructure":
        parser.error("--bands-csv requires bandStructure")
    if not args.config.is_file():
        parser.error(f"configuration file not found: {args.config}")
    if args.build is not None:
        binary_dir = args.build.resolve() / "src"
    elif SCRIPT.name == "8bandkp-run":
        binary_dir = SCRIPT.parent
    else:
        binary_dir = SCRIPT.parents[1] / "build" / "src"
    executable = binary_dir / args.app
    if not executable.is_file() or not os.access(executable, os.X_OK):
        parser.error(f"missing or non-executable {executable}. Build the target or check --build.")
    try:
        return run(executable, args.config, args.runs.resolve(), args.bands_csv)
    except OSError as exc:
        parser.error(str(exc))
    except KeyboardInterrupt:
        print("Run interrupted. Output may be incomplete.", file=sys.stderr)
        return 130


if __name__ == "__main__":
    sys.exit(main())
