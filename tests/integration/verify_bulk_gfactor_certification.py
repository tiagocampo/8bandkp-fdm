#!/usr/bin/env python3
"""Certify the public bulk g-factor route and its expected rejection."""

# COVERAGE: observable=g*_cb geometry=bulk material=GaAs ref=Roth1959
# COVERAGE: observable=g*_cb geometry=bulk material=InAsW ref=Roth1959
# COVERAGE: observable=g*_cb geometry=bulk material=InSb ref=Roth1959
# COVERAGE: observable=g*_cb geometry=bulk material=GaSb ref=Roth1959
# COVERAGE: observable=g*_vb geometry=bulk material=GaAs strain=biaxial ref=BirPikus

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from star_helpers import read_fortran_material_parameters, roth_gfactor


BULK_CB = {
    "GaAs": "gfactor_bulk_gaas_cb.toml",
    "InAsW": "gfactor_bulk_inasw_cb.toml",
    "InSb": "gfactor_bulk_insb_cb.toml",
    "GaSb": "gfactor_bulk_gasb_cb.toml",
}


def run_case(executable: Path, config: Path) -> tuple[int, str, Path]:
    workdir = Path(tempfile.mkdtemp(prefix="bulk-gfactor-cert-"))
    shutil.copy2(config, workdir / "input.toml")
    (workdir / "output").mkdir()
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    completed = subprocess.run(
        [str(executable)],
        cwd=workdir,
        env=env,
        capture_output=True,
        text=True,
        timeout=300,
    )
    return completed.returncode, completed.stdout + completed.stderr, workdir


def read_certificate(path: Path) -> dict[str, str]:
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
    if len(sys.argv) != 3:
        print(f"Usage: {sys.argv[0]} <build_dir> <source_dir>")
        return 2

    build_dir = Path(sys.argv[1]).resolve()
    source_dir = Path(sys.argv[2]).resolve()
    executable = build_dir / "src" / "gfactorCalculation"
    config_dir = source_dir / "tests" / "regression" / "configs"
    require(executable.is_file(), f"missing executable: {executable}")

    try:
        reference_path = Path(__file__).with_name("gfactor_literature_references.json")
        literature = json.loads(reference_path.read_text(encoding="utf-8"))
        for material, filename in BULK_CB.items():
            reference = literature[material]
            implementation = read_fortran_material_parameters(source_dir, material)
            for implementation_field, literature_field in (("EP", "EP"), ("Eg", "Eg"), ("deltaSO", "DeltaSO")):
                require(
                    abs(implementation[implementation_field] - reference[literature_field]) <= 1.0e-12,
                    f"{material}: {literature_field} differs from literature manifest "
                    f"({implementation[implementation_field]} vs {reference[literature_field]})",
                )
            ep, eg, delta_so = (reference["EP"], reference["Eg"], reference["DeltaSO"])
            rc, output, workdir = run_case(executable, config_dir / filename)
            try:
                require(rc == 0, f"{material}: executable failed:\n{output}")
                certificate = workdir / "output" / "gfactor_certificate.dat"
                require(certificate.is_file(), f"{material}: missing certification report")
                metadata = read_certificate(certificate)
                require(metadata.get("status") == "certified", f"{material}: not certified")
                require(metadata.get("target_identity") == "CB-leading", f"{material}: wrong target")
                require(metadata.get("complete_complement") == "true", f"{material}: incomplete complement")
                require(metadata.get("complement_count") == "6", f"{material}: wrong complement count")
                require(metadata.get("solver_complete") == "true", f"{material}: solver not complete")
                require(metadata.get("completeness_certificate", "").startswith("full-spectrum"),
                        f"{material}: missing full-spectrum certificate")
                require(metadata.get("context", "").startswith("geometry=bulk;"),
                        f"{material}: missing bulk context")
                require("adapter=k-derivative" in metadata.get("operator_provenance", ""),
                        f"{material}: missing k-derivative provenance")
                require("units=eV Angstrom" in metadata.get("operator_provenance", ""),
                        f"{material}: missing raw-unit provenance")
                require("format=CSR" in metadata.get("operator_provenance", ""),
                        f"{material}: missing matrix-format provenance")
                require(metadata.get("target_state_indices") == "7 8",
                        f"{material}: wrong physical target indices")
                g_values = [float(metadata[f"g_{axis}"]) for axis in "xyz"]
                g_roth = roth_gfactor(ep, eg, delta_so)
                for axis, value in zip("xyz", g_values):
                    require(
                        abs(value - g_roth) / max(abs(g_roth), 1.0e-14) <= 0.02,
                        f"{material}: g_{axis}={value} differs from Roth={g_roth}",
                    )
                require(max(g_values) - min(g_values) <= 1.0e-10, f"{material}: cubic isotropy failed")
            finally:
                shutil.rmtree(workdir, ignore_errors=True)

        rc, output, workdir = run_case(
            executable, config_dir / "gfactor_bulk_gaas_strained_vb.toml"
        )
        try:
            require(rc == 0, f"strained GaAs VB case failed:\n{output}")
            metadata = read_certificate(workdir / "output" / "gfactor_certificate.dat")
            require(metadata.get("status") == "certified", "strained GaAs VB is not certified")
            require(metadata.get("target_identity") == "VB-leading", "strained GaAs selected wrong target")
            require(metadata.get("complete_complement") == "true", "strained GaAs complement incomplete")
            require(metadata.get("solver_complete") == "true", "strained GaAs solver not complete")
            require(metadata.get("symmetry_zero_spin_axes") == "x,y",
                    "strained GaAs did not record its symmetry-zero axes")
            for axis in "xyz":
                require(float(metadata[f"g_{axis}"]) == float(metadata[f"g_{axis}"]),
                        f"strained GaAs g_{axis} is non-finite")
        finally:
            shutil.rmtree(workdir, ignore_errors=True)

        rc, output, workdir = run_case(
            executable, config_dir / "gfactor_bulk_gaas_vb.toml"
        )
        try:
            require(rc != 0, "unstrained GaAs VB should be an expected rejection")
            require("unresolved" in output.lower(), "VB rejection lacks unresolved HH/LH reason")
            certificate = workdir / "output" / "gfactor_certificate.dat"
            require(certificate.is_file(), "VB rejection lacks certification report")
            metadata = read_certificate(certificate)
            require(metadata.get("status") == "expected-rejection", "VB rejection has wrong evidence status")
            require("unresolved" in metadata.get("diagnostic", "").lower(),
                    "VB rejection report lacks unresolved-cluster reason")
        finally:
            shutil.rmtree(workdir, ignore_errors=True)
    except (AssertionError, OSError, subprocess.TimeoutExpired, ValueError) as error:
        print(f"FAIL: {error}")
        return 1

    print("PASS: bulk CB Roth, strained VB certification, and unstrained VB rejection")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
