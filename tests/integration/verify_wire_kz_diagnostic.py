#!/usr/bin/env python3
"""Verify the finite-kz wire diagnostic and g-factor rejection contract."""

from __future__ import annotations

import math
import os
import subprocess
import sys
import tempfile
from contextlib import contextmanager
from pathlib import Path
from typing import Iterator


@contextmanager
def run_case(
    executable: Path, config: Path, config_text: str | None = None
) -> Iterator[tuple[int, str, Path]]:
    with tempfile.TemporaryDirectory(prefix="wire-kz-diagnostic-") as temporary:
        workdir = Path(temporary)
        if config_text is None:
            config_text = config.read_text(encoding="utf-8")
        yield (*run_in_workdir(executable, workdir, config_text), workdir)


def run_in_workdir(executable: Path, workdir: Path, config_text: str) -> tuple[int, str]:
    (workdir / "input.toml").write_text(config_text, encoding="utf-8")
    (workdir / "output").mkdir(exist_ok=True)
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
    return completed.returncode, completed.stdout + completed.stderr


def require(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def parse_rows(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    lines = path.read_text(encoding="utf-8").splitlines()
    header = next(line for line in lines if line.strip().startswith("#"))
    fields = header.lstrip("#").split()
    rows = [line.split() for line in lines if line.strip() and not line.strip().startswith("#")]
    return fields, [dict(zip(fields, row, strict=True)) for row in rows]


def parse_certificate(path: Path) -> dict[str, str]:
    return {
        key.strip(): value.strip()
        for line in path.read_text(encoding="utf-8").splitlines()
        if "=" in line
        for key, value in [line.split("=", 1)]
    }


def main() -> int:
    if len(sys.argv) != 3:
        print(f"Usage: {sys.argv[0]} <build_dir> <source_dir>")
        return 2

    build_dir = Path(sys.argv[1]).resolve()
    source_dir = Path(sys.argv[2]).resolve()
    band_exe = build_dir / "src" / "bandStructure"
    gfactor_exe = build_dir / "src" / "gfactorCalculation"
    fixture = source_dir / "tests" / "regression" / "configs" / "wire_gaas_dense_sparse_dense.toml"
    require(band_exe.is_file(), f"missing executable: {band_exe}")
    require(gfactor_exe.is_file(), f"missing executable: {gfactor_exe}")
    require(fixture.is_file(), f"missing fixture: {fixture}")

    with run_case(band_exe, fixture) as (band_rc, band_output, band_workdir):
        require(band_rc == 0, f"wire kz band run failed:\n{band_output}")
        eigen_path = band_workdir / "output" / "eigenvalues.dat"
        identity_path = band_workdir / "output" / "wire_kz_identity.dat"
        require(eigen_path.is_file(), "wire kz diagnostic: missing eigenvalues.dat")
        require(identity_path.is_file(), "wire kz diagnostic: missing wire_kz_identity.dat")

        eigen_rows = [
            [float(value) for value in line.split()]
            for line in eigen_path.read_text(encoding="utf-8").splitlines()
            if line.strip() and not line.strip().startswith("#")
        ]
        require(len(eigen_rows) == 9, f"expected 9 kz samples, got {len(eigen_rows)}")
        require(all(len(row) == 25 for row in eigen_rows),
                "wire eigenvalue rows changed shape")

        header, identity_rows = parse_rows(identity_path)
        expected_fields = {
            "kz", "mirror_kz", "branch_index", "mirror_branch_index",
            "tr_overlap", "tr_projection", "cb_weight", "vb_weight",
            "mirror_cb_weight", "mirror_vb_weight", "identity_status",
            "identity_reason",
        }
        require(expected_fields.issubset(set(header)), f"diagnostic header is incomplete: {header}")
        require(len(identity_rows) == 9 * 24,
                f"expected one diagnostic row per sample/branch, got {len(identity_rows)}")
        statuses = {"identity_resolved", "identity_unresolved"}
        kz_values = []
        for row_number, row in enumerate(identity_rows, start=1):
            kz = float(row["kz"])
            mirror_kz = float(row["mirror_kz"])
            require(abs(kz + mirror_kz) < 1.0e-10,
                    f"diagnostic row {row_number} is not paired with -kz")
            branch = int(row["branch_index"])
            mirror_branch = int(row["mirror_branch_index"])
            require(1 <= branch <= 24 and 1 <= mirror_branch <= 24,
                    f"invalid branch pair in row {row_number}")
            for field in ("tr_overlap", "tr_projection", "cb_weight", "vb_weight",
                          "mirror_cb_weight", "mirror_vb_weight"):
                value = float(row[field])
                require(math.isfinite(value), f"non-finite {field} in row {row_number}")
                require(-1.0e-12 <= value <= 1.0 + 1.0e-12,
                        f"out-of-range {field} in row {row_number}: {value}")
            require(row["identity_status"] in statuses,
                    f"unknown identity status in row {row_number}")
            require(0.0 <= float(row["tr_projection"]) <= 1.0,
                    f"projection outside [0, 1] in row {row_number}")
            require(abs(float(row["tr_projection"]) - float(row["tr_overlap"]) ** 2) < 1.0e-9,
                    f"projection is inconsistent with overlap in row {row_number}")
            require(abs(float(row["cb_weight"]) + float(row["vb_weight"]) - 1.0) < 1.0e-8,
                    f"band weights do not sum to one in row {row_number}")
            require(abs(float(row["mirror_cb_weight"]) + float(row["mirror_vb_weight"]) - 1.0) < 1.0e-8,
                    f"mirror band weights do not sum to one in row {row_number}")
            if branch == 1:
                kz_values.append(kz)
        require(len(kz_values) == 9, f"expected one branch-1 row per kz sample, got {len(kz_values)}")
        kz_values.sort()
        require(abs(kz_values[0] + 0.1) < 1.0e-12, f"wrong first kz sample: {kz_values[0]}")
        require(abs(kz_values[4]) < 1.0e-12, f"wrong center kz sample: {kz_values[4]}")
        require(abs(kz_values[-1] - 0.1) < 1.0e-12, f"wrong last kz sample: {kz_values[-1]}")

        by_kz: dict[float, list[dict[str, str]]] = {}
        for row in identity_rows:
            by_kz.setdefault(round(float(row["kz"]), 12), []).append(row)
        require(len(by_kz) == 9, f"expected 9 distinct signed kz groups, got {len(by_kz)}")
        for kz, rows in by_kz.items():
            require({int(row["branch_index"]) for row in rows} == set(range(1, 25)),
                    f"kz={kz} does not contain every source branch exactly once")
            require(len({int(row["mirror_branch_index"]) for row in rows}) == 24,
                    f"kz={kz} mapping is not one-to-one")
            require({int(row["mirror_branch_index"]) for row in rows} == set(range(1, 25)),
                    f"kz={kz} mapping is not a complete permutation")
            if abs(kz) < 1.0e-12:
                continue
            for row in rows:
                mirror_rows = by_kz[round(-kz, 12)]
                reciprocal = next(item for item in mirror_rows
                                  if int(item["branch_index"]) == int(row["mirror_branch_index"]))
                require(int(reciprocal["mirror_branch_index"]) == int(row["branch_index"]),
                        f"kz={kz} pairing is not reciprocal")
        require(any(row["identity_status"] == "identity_unresolved" for row in identity_rows),
                "diagnostic did not expose an unresolved identity")
        require(any(row["identity_reason"] in {"unresolved_degeneracy", "crossing", "ambiguous_assignment"}
                    for row in identity_rows),
                "diagnostic did not expose a degeneracy/crossing/assignment ambiguity")
        center_rows = by_kz[0.0]
        require(any(row["identity_reason"] in {"missing_partner", "unresolved_degeneracy"}
                    for row in center_rows),
                "Gamma pair ambiguity/degeneracy was not left unresolved")
        require("positional" not in identity_path.read_text(encoding="utf-8").lower(),
                "identity diagnostic exposes a positional fallback")

        stale_config = fixture.read_text(encoding="utf-8").replace("nsteps = 9", "nsteps = 8")
        stale_rc, stale_output = run_in_workdir(band_exe, band_workdir, stale_config)
        require(stale_rc != 0, "same-directory invalid nsteps unexpectedly succeeded")
        require("odd wave_vector nsteps >= 3" in stale_output,
                f"same-directory invalid nsteps rejection was not explicit: {stale_output}")
        require(not identity_path.exists(),
                "invalid same-directory rerun left a stale wire_kz_identity.dat")

    # Keep the original degenerate doublets as a control. The wider sweep
    # reverses the order of the first two tracked doublets at Gamma.
    small_wire = fixture.read_text(encoding="utf-8").replace(
        "nx = 5", "nx = 3"
    ).replace("ny = 5", "ny = 3").replace("nsteps = 9", "nsteps = 3")
    for limit, expect_crossing in ((0.1, False), (0.2, True)):
        config = small_wire.replace("max = 0.1", f"max = {limit}")
        with run_case(band_exe, fixture, config) as (rc, output, workdir):
            require(rc == 0, f"wire kz={limit} case failed:\n{output}")
            _, rows = parse_rows(workdir / "output" / "wire_kz_identity.dat")
            require(len(rows) == 3 * 24, "small wire has the wrong row count")
            spectrum = [
                list(map(float, line.split()))
                for line in (workdir / "output" / "eigenvalues.dat").read_text().splitlines()
                if line.strip() and not line.lstrip().startswith("#")
            ]
            require(len(spectrum) == 3 and all(len(row) == 25 for row in spectrum),
                    "expected three samples with 24 tracked branches")
            gaps = [row[1] - row[3] for row in spectrum]
            expected_sign = -1 if expect_crossing else 1
            require(all(expected_sign * edge * gaps[1] > 0 for edge in (gaps[0], gaps[2])),
                    f"unexpected doublet ordering at kz={limit}: {gaps}")
            doublets = [row for row in rows if int(row["branch_index"]) in range(1, 5)]
            require(len(doublets) == 12 and all(row["identity_status"] == "identity_unresolved"
                                                for row in doublets),
                    "small-wire doublet identity must remain unresolved")
            crossing = [row for row in doublets if row["identity_reason"] == "crossing"]
            require(bool(crossing) == expect_crossing,
                    f"crossing diagnostic disagrees with measured gaps at kz={limit}: {gaps}")

    with run_case(gfactor_exe, fixture) as (gfactor_rc, gfactor_output, gfactor_workdir):
        require(gfactor_rc != 0, "finite-kz g-factor request unexpectedly succeeded")
        certificate_path = gfactor_workdir / "output" / "gfactor_certificate.dat"
        require(certificate_path.is_file(), "finite-kz g-factor rejection missing certificate")
        certificate = parse_certificate(certificate_path)
        require(certificate.get("status") == "expected-rejection",
                f"wrong finite-kz rejection status: {certificate.get('status')}")
        reason = certificate.get("diagnostic", "").lower()
        require("finite-kz" in reason and "field model" in reason,
                f"finite-kz rejection reason is incomplete: {reason}")
        require(not (gfactor_workdir / "output" / "gfactor.dat").exists(),
                "finite-kz rejection produced gfactor.dat")

    for bad_nsteps in (8, 1):
        bad_config = fixture.read_text(encoding="utf-8").replace("nsteps = 9", f"nsteps = {bad_nsteps}")
        with run_case(band_exe, fixture, bad_config) as (bad_rc, bad_output, bad_workdir):
            require(bad_rc != 0, f"invalid nsteps={bad_nsteps} unexpectedly succeeded")
            expected_error = ("odd wave_vector nsteps >= 3" if bad_nsteps != 1
                              else "one-point wave-vector sweep is invalid")
            require(expected_error in bad_output,
                    f"invalid nsteps={bad_nsteps} rejection was not explicit: {bad_output}")
            require(not (bad_workdir / "output" / "wire_kz_identity.dat").exists(),
                    f"invalid nsteps={bad_nsteps} produced an identity artifact")

    # A narrow DENSE ENERGY request returns fewer than the required public
    # wire set. The application must preserve that solver-quality failure in
    # the diagnostic before exiting nonzero.
    rejected_config = fixture.read_text(encoding="utf-8").replace(
        'mode = "FULL"', 'mode = "ENERGY"\nemin = -0.001\nemax = 0.001'
    )
    with run_case(band_exe, fixture, rejected_config) as (reject_rc, reject_output, reject_workdir):
        require(reject_rc != 0, "solver-quality rejection case unexpectedly succeeded")
        reject_identity = reject_workdir / "output" / "wire_kz_identity.dat"
        require(reject_identity.is_file(), "solver failure did not emit wire identity diagnostics")
        text = reject_identity.read_text(encoding="utf-8")
        require("# solver_failure sample=" in text, "solver failure metadata is missing")
        _, reject_rows = parse_rows(reject_identity)
        require(reject_rows and all(row["identity_status"] == "identity_unresolved" for row in reject_rows),
                "solver failure rows were not unresolved")
        require(all(row["identity_reason"] == "solver_quality_failed" for row in reject_rows),
                "solver failure rows have the wrong reason")

    print("PASS: symmetric wire kz identity diagnostic and finite-kz g-factor rejection")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (AssertionError, OSError, ValueError, StopIteration, subprocess.TimeoutExpired) as error:
        print(f"FAIL: {error}")
        raise SystemExit(1)
