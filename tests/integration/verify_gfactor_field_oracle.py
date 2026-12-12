#!/usr/bin/env python3
"""Compare the certified wire g-factor with a direct finite-field oracle.

The oracle projects a field-dependent 2x2 Hamiltonian built from the direct
orbital moment ``r x v`` onto the certified Kramers pair.  It deliberately
does not reuse the Löwdin denominator sum.  This check is limited to the wire
axial component, where both transverse coordinates are represented explicitly.
The QW in-plane comparison requires a gauge-complete magnetic-field model and
is validated separately against the published GaAs/AlGaAs benchmark.
"""

# COVERAGE: observable=g*_cb geometry=wire material=GaAs ref=finite-field-rxv

from __future__ import annotations

import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


def parse_kv(path: Path) -> dict[str, str]:
    values: dict[str, str] = {}
    for line in path.read_text().splitlines():
        if "=" in line:
            key, value = line.split("=", 1)
            values[key.strip()] = value.strip()
    return values


def run(executable: Path, config: Path, prefix: str) -> tuple[int, str, Path]:
    workdir = Path(tempfile.mkdtemp(prefix=prefix))
    shutil.copy2(config, workdir / "input.toml")
    (workdir / "output").mkdir()
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    completed = subprocess.run(
        [str(executable)], cwd=workdir, env=env,
        capture_output=True, text=True, timeout=600,
    )
    return completed.returncode, completed.stdout + completed.stderr, workdir


def require(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def main() -> int:
    if len(sys.argv) != 3:
        print(f"Usage: {sys.argv[0]} <build_dir> <source_dir>")
        return 2

    build_dir = Path(sys.argv[1]).resolve()
    source_dir = Path(sys.argv[2]).resolve()
    field_exe = build_dir / "tests" / "gfactor_field_oracle"
    gfactor_exe = build_dir / "src" / "gfactorCalculation"
    config_dir = source_dir / "tests" / "regression" / "configs"
    require(field_exe.is_file(), f"missing finite-field oracle: {field_exe}")
    require(gfactor_exe.is_file(), f"missing g-factor executable: {gfactor_exe}")

    cases = (("wire", "wire_gaas_k0_complete.toml", ("z",), 0.05),)
    for geometry, filename, axes, tolerance in cases:
        config = config_dir / filename
        require(config.is_file(), f"missing fixture: {config}")
        rc_ref, ref_output, ref_workdir = run(field_exe, config, f"gf-field-{geometry}-")
        rc_cert, cert_output, cert_workdir = run(gfactor_exe, config, f"gf-cert-{geometry}-")
        try:
            require(rc_ref == 0, f"{geometry} field oracle failed:\n{ref_output}")
            require(rc_cert == 0, f"{geometry} certified route failed:\n{cert_output}")
            reference = parse_kv(ref_workdir / "output" / "gfactor_field_reference.dat")
            certificate = parse_kv(cert_workdir / "output" / "gfactor_certificate.dat")
            require(reference.get("status") == "finite-field-reference",
                    f"{geometry}: missing finite-field status")
            require(certificate.get("status") == "certified",
                    f"{geometry}: route is not certified")
            for axis in axes:
                direct = float(reference[f"g_{axis}"])
                lowdin = float(certificate[f"g_{axis}"])
                relative = abs(abs(direct) - abs(lowdin)) / max(abs(direct), abs(lowdin), 1.0e-12)
                # Retain the historical mixed-observable 5% gate. The direct
                # gap and signed spin-projection coefficient differ with
                # projected spin radius; compare matching observables below.
                require(relative < tolerance,
                        f"{geometry} g_{axis}: finite-field={direct} lowdin={lowdin} "
                        f"relative difference={relative:.3e}")
                # Preserve the historical 5% mixed-observable gate above.
                # Add comparisons of the same observables from the same finite
                # Hamiltonian; these algebraic identities should be at roundoff.
                direct_coefficient = float(reference[f'g_spin_normalized_{axis}'])
                lowdin_splitting = float(certificate[f'g_splitting_{axis}'])
                for label, lhs, rhs in [('coefficient', lowdin, direct_coefficient),
                                        ('linear splitting', lowdin_splitting, direct)]:
                    residual = abs(lhs-rhs)/max(abs(lhs), abs(rhs), 1e-12)
                    require(residual < 1e-10,
                            f'{geometry} {label} oracle mismatch on {axis}: {residual:.3e}')
                require(reference.get('g_component_definition') == 'spin-projection-coefficient',
                        'field oracle lacks coefficient definition')
                require(reference.get('g_splitting_definition') == 'linear-response-eigenvalue-gap',
                        'field oracle lacks splitting definition')
                print(f"{geometry} g_{axis}: finite-field={direct:.8f} "
                      f"lowdin={lowdin:.8f} rel={relative:.3e}")
        finally:
            shutil.rmtree(ref_workdir, ignore_errors=True)
            shutil.rmtree(cert_workdir, ignore_errors=True)

    print("PASS: direct finite-field r×v oracle agrees with certified Löwdin route")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (AssertionError, KeyError, ValueError) as error:
        print(f"FAIL: {error}")
        raise SystemExit(1)
