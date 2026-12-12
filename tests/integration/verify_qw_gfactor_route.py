#!/usr/bin/env python3
"""Check the QW g-factor route without treating old golden numbers as physics."""

# COVERAGE: observable=g*_cb geometry=QW material=InAsW/GaSbW/AlSbW ref=operator-contract
# COVERAGE: observable=g*_vb geometry=QW material=InAsW/GaSbW/AlSbW ref=operator-contract

from __future__ import annotations

import math
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


def parse_certificate(path: Path) -> dict[str, str]:
    values: dict[str, str] = {}
    for line in path.read_text().splitlines():
        if "=" in line:
            key, value = line.split("=", 1)
            values[key.strip()] = value.strip()
    return values


def require(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def main() -> int:
    if len(sys.argv) != 4:
        print("usage: verify_qw_gfactor_route.py <gfactor-exe> <config> <target>")
        return 2

    executable = Path(sys.argv[1]).resolve()
    config = Path(sys.argv[2]).resolve()
    expected_target = sys.argv[3]
    workdir = Path(tempfile.mkdtemp(prefix="qw-gfactor-route-"))
    try:
        shutil.copy2(config, workdir / "input.toml")
        (workdir / "output").mkdir()
        env = os.environ.copy()
        env["OMP_NUM_THREADS"] = "1"
        completed = subprocess.run(
            [str(executable)], cwd=workdir, env=env,
            capture_output=True, text=True, timeout=300,
        )
        require(completed.returncode == 0,
                "gfactorCalculation failed:\n" + completed.stdout[-2000:] + completed.stderr[-2000:])
        certificate_path = workdir / "output" / "gfactor_certificate.dat"
        require(certificate_path.is_file(), "missing gfactor_certificate.dat")
        certificate = parse_certificate(certificate_path)
        require(certificate.get("status") == "certified", "QW result is not certified")
        require(certificate.get("target_identity") == expected_target,
                f"target identity is {certificate.get('target_identity')!r}")
        require(certificate.get("complete_complement") == "true",
                "QW result does not include the complete complement")
        require(certificate.get("solver_complete") == "true",
                "QW result does not certify the solver spectrum")

        provenance = certificate.get("operator_provenance", "")
        for axis in "xyz":
            expected = f"{axis}:conf=qw,adapter=k-derivative,units=eV Angstrom"
            require(expected in provenance, f"missing canonical QW provenance: {expected}")

        values = [float(certificate[f"g_{axis}"]) for axis in "xyz"]
        require(all(math.isfinite(value) for value in values),
                f"non-finite QW g tensor: {values}")
        require(abs(values[0] - values[1]) <= 1.0e-8,
                f"[001] in-plane isotropy failed: {values[0]} vs {values[1]}")
        print(f"PASS: QW {expected_target} certified with canonical k-derivatives; g={values}")
        return 0
    except (AssertionError, OSError, subprocess.TimeoutExpired, ValueError) as error:
        print(f"FAIL: {error}")
        return 1
    finally:
        shutil.rmtree(workdir, ignore_errors=True)


if __name__ == "__main__":
    raise SystemExit(main())
