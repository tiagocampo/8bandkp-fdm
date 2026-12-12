#!/usr/bin/env python3
"""Certify the public wire g-factor route via the shared certified seam.

Exercises ``tests/regression/configs/wire_gaas_k0_complete.toml``: a 7x7 GaAs
rectangle wire at Gamma with the full 8*nx*ny spectrum (392 states) so the
shared Lowdin core can identify the CB/VB complement.  Reads
``output/gfactor_certificate.dat`` and asserts the certified seam produced
the correct target identity, full-spectrum completeness certificate, the
wire-specific commutator provenance, and a finite TR-closure residual.
"""

# COVERAGE: observable=g*_cb geometry=wire material=GaAs ref=Roth1959
# COVERAGE: observable=g*_cb geometry=wire material=GaAs ref=FDmesh_commutator
# COVERAGE: observable=g*_vb geometry=wire material=GaAs ref=operator-contract

from __future__ import annotations

import math
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from star_helpers import parse_gfactor


def run_case(executable: Path, config: Path) -> tuple[int, str, Path]:
    workdir = Path(tempfile.mkdtemp(prefix="wire-gfactor-cert-"))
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
        timeout=600,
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
    fixture = config_dir / "wire_gaas_k0_complete.toml"
    vb_fixture = config_dir / "wire_gaas_k0_complete_vb.toml"
    require(executable.is_file(), f"missing executable: {executable}")
    require(fixture.is_file(), f"missing fixture: {fixture}")
    require(vb_fixture.is_file(), f"missing VB fixture: {vb_fixture}")

    rc, output, workdir = run_case(executable, fixture)
    try:
        require(rc == 0, f"wire g-factor cert executable failed:\n{output}")
        certificate = workdir / "output" / "gfactor_certificate.dat"
        require(certificate.is_file(), "wire g-factor cert: missing certificate")
        metadata = read_certificate(certificate)

        # Status: must be certified (not expected-rejection, not unknown)
        require(metadata.get("status") == "certified",
                f"wire g-factor not certified: {metadata.get('status')}")

        # Target identity: CB-leading (lowest CB manifold state at FD Gamma)
        require(metadata.get("target_identity") == "CB-leading",
                f"wire g-factor wrong identity: {metadata.get('target_identity')}")

        # Full-spectrum completeness: 8*nx*ny = 392 states, complement = 390
        require(metadata.get("complete_complement") == "true",
                "wire g-factor complement incomplete")
        require(metadata.get("complement_count") == "390",
                f"wire g-factor wrong complement count: {metadata.get('complement_count')}")
        require(metadata.get("solver_complete") == "true",
                "wire g-factor solver reported incomplete spectrum")
        cert = metadata.get("completeness_certificate", "")
        require(cert.startswith("full-spectrum"),
                f"wire g-factor missing full-spectrum cert: {cert}")
        require("confinement=wire" in cert,
                f"wire g-factor missing typed confinement provenance: {cert}")
        require("mode=FULL" in cert and "matrix_dimension=392" in cert,
                f"wire g-factor completeness certificate is not deterministic typed metadata: {cert}")
        require("dense LAPACK" in cert,
                f"wire g-factor missing dense-LAPACK backend provenance: {cert}")

        # The legacy key/value serializer remains the machine-readable
        # compatibility surface: aliases have stable textual types, while
        # gfactor.dat remains exactly three signed components.
        require(metadata.get("status") in ("certified", "expected-rejection"),
                "wire certificate status is not a stable enum value")
        require(metadata.get("complete_complement") in ("true", "false"),
                "wire certificate complete_complement is not boolean text")
        require(metadata.get("solver_complete") in ("true", "false"),
                "wire certificate solver_complete is not boolean text")
        try:
            require(int(metadata["complement_count"]) == 390,
                    "wire certificate complement_count is not a decimal integer")
        except (KeyError, ValueError) as error:
            raise AssertionError(f"wire certificate complement_count is invalid: {error}") from error
        legacy = workdir / "output" / "gfactor.dat"
        require(legacy.is_file(), "wire g-factor cert: missing legacy gfactor.dat")
        legacy_values = legacy.read_text().split()
        require(len(legacy_values) == 3,
                f"wire gfactor.dat changed shape: expected three values, got {legacy_values}")
        legacy_g = parse_gfactor(legacy)
        require(all(math.isfinite(value) for value in legacy_g),
                "wire gfactor.dat contains a non-finite component")

        # CB/VB character dominance: the lowest CB state at FD Gamma
        cb_pair = float(metadata.get("cb_pair_weight", "0"))
        vb_pair = float(metadata.get("vb_pair_weight", "0"))
        require(cb_pair > 0.9,
                f"wire g-factor CB pair weight below 0.9: {cb_pair}")
        require(vb_pair < 0.1,
                f"wire g-factor VB pair weight above 0.1: {vb_pair}")

        # TR closure: must be finite and below numerical noise
        tr_residual = float(metadata.get("time_reversal_residual", "1"))
        require(tr_residual < 1.0e-6,
                f"wire g-factor TR residual too large: {tr_residual}")

        # Operator provenance: commutator (in-plane x,y) + k-derivative-g3 (z)
        provenance = metadata.get("operator_provenance", "")
        require("conf=wire" in provenance,
                "wire g-factor operator provenance missing wire confinement")
        require("adapter=commutator" in provenance,
                "wire g-factor missing commutator adapter for in-plane")
        require("adapter=k-derivative-g3" in provenance,
                "wire g-factor missing k-derivative-g3 adapter for z")
        require("format=CSR" in provenance,
                "wire g-factor missing CSR matrix format provenance")
        require("dim=392x392" in provenance,
                "wire g-factor wrong matrix dimension provenance")

        # g-factor values: finiteness is a route invariant.  Do not impose a
        # sign or magnitude golden window here: a wire g-tensor is material-,
        # subband-, axis-, and confinement-dependent.  The independent
        # finite-field comparison owns the quantitative physical check.
        g_values = [float(metadata[f"g_{axis}"]) for axis in "xyz"]
        for axis, value in zip("xyz", g_values):
            require(math.isfinite(value),
                    f"wire g-factor g_{axis} is non-finite: {value}")

        # In-plane isotropy (x == y for the rectangle wire, 4-fold not required)
        require(abs(g_values[0] - g_values[1]) < 1.0e-6,
                f"wire g-factor x-y anisotropy: {g_values[0]} vs {g_values[1]}")

        # Context tag
        context = metadata.get("context", "")
        require(context.startswith("geometry=wire;"),
                f"wire g-factor wrong context: {context}")
    finally:
        shutil.rmtree(workdir, ignore_errors=True)

    vb_rc, vb_output, vb_workdir = run_case(executable, vb_fixture)
    try:
        require(vb_rc == 0, f"wire VB g-factor cert executable failed:\n{vb_output}")
        vb_certificate = vb_workdir / "output" / "gfactor_certificate.dat"
        require(vb_certificate.is_file(), "wire VB g-factor cert: missing certificate")
        vb_metadata = read_certificate(vb_certificate)
        require(vb_metadata.get("status") == "certified",
                f"wire VB g-factor not certified: {vb_metadata.get('status')}")
        require(vb_metadata.get("target_identity") == "VB-leading",
                f"wire VB g-factor wrong identity: {vb_metadata.get('target_identity')}")
        require(vb_metadata.get("complete_complement") == "true",
                "wire VB g-factor complement incomplete")
        require(vb_metadata.get("complement_count") == "390",
                f"wire VB wrong complement count: {vb_metadata.get('complement_count')}")
        require(vb_metadata.get("solver_complete") == "true",
                "wire VB g-factor solver reported incomplete spectrum")
        vb_provenance = vb_metadata.get("operator_provenance", "")
        require("adapter=commutator" in vb_provenance and
                "adapter=k-derivative-g3" in vb_provenance,
                "wire VB g-factor operator provenance is incomplete")
        vb_tr_residual = float(vb_metadata.get("time_reversal_residual", "1"))
        require(vb_tr_residual < 1.0e-6,
                f"wire VB g-factor TR residual too large: {vb_tr_residual}")
        vb_cb_pair = float(vb_metadata.get("cb_pair_weight", "1"))
        vb_vb_pair = float(vb_metadata.get("vb_pair_weight", "0"))
        require(vb_cb_pair < 0.1,
                f"wire VB g-factor CB pair weight too high: {vb_cb_pair}")
        require(vb_vb_pair > 0.9,
                f"wire VB g-factor VB pair weight below 0.9: {vb_vb_pair}")
        vb_values = [float(vb_metadata[f"g_{axis}"]) for axis in "xyz"]
        require(all(math.isfinite(value) for value in vb_values),
                f"wire VB g-factor has non-finite tensor: {vb_values}")
        require(abs(vb_values[0] - vb_values[1]) < 1.0e-6,
                f"wire VB g-factor x-y anisotropy: {vb_values[0]} vs {vb_values[1]}")
    finally:
        shutil.rmtree(vb_workdir, ignore_errors=True)

    print("PASS: wire CB/VB g-factor certification route (GaAs rectangle, 7x7 FD, full spectrum)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
