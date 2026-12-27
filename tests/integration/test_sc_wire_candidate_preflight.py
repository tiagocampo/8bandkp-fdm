#!/usr/bin/env python3
"""Fast, no-FEAST contract tests for production preflight fragments."""

from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import sc_wire_candidate_preflight as preflight

REPO_ROOT = Path(__file__).resolve().parents[2]


def rows_for(k_start: int, k_end: int, returned: int = 150) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for k_index in range(k_start, k_end + 1):
        for offset in preflight.OFFSETS_EV:
            rows.append({
                "grid_size": "11",
                "k_index": str(k_index),
                "kpar_A_inv": str(preflight.expected_kpar(k_index, 3)),
                "offset_eV": str(offset),
                "returned_count": str(returned),
                "cb_count": "4",
                "vb_count": "8",
            })
    return rows


class TestProductionPreflightContracts(unittest.TestCase):
    def setUp(self) -> None:
        # The contract gate validates persisted evidence without invoking FEAST.
        directory = tempfile.TemporaryDirectory(prefix="preflight-contract-")
        self.addCleanup(directory.cleanup)
        self.driver = Path(directory.name) / "driver"
        self.driver.write_text("#!/bin/sh\nexit 99\n", encoding="utf-8")
        self.driver.chmod(0o755)

    def test_non_intrinsic_use_requires_a_manifest_entry(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory) / "driver.f90"
            source.write_text("use,intrinsic :: iso_fortran_env\nuse, non_intrinsic :: unlisted\n")
            with patch.object(preflight, "_REPO_ROOT", Path(directory)), \
                    patch.object(preflight, "ACTIVE_CLOSURE_ROOTS", (source.name,)), \
                    patch.object(preflight, "ACTIVE_SOURCE_CLOSURE", (source.name,)):
                with self.assertRaisesRegex(ValueError, "import 'unlisted'"):
                    preflight.active_dependency_closure()

    def test_source_manifest_covers_actual_wire_import_closure(self) -> None:
        closure = preflight.active_dependency_closure()
        self.assertEqual(closure, set(preflight.ACTIVE_SOURCE_CLOSURE))
        missing = closure - set(preflight.SOURCE_MANIFEST)
        self.assertFalse(missing, f"source-manifest omissions: {sorted(missing)}")
        for required in (
            "src/math/geometry.f90", "src/physics/confinement_init.f90",
            "src/math/finitedifferences.f90", "src/core/parameters.f90",
            "src/core/utils.f90", "src/math/linalg.f90",
            "src/physics/strain_solver.f90", "src/physics/magnetic_field.f90",
            "src/physics/kramers_convention.f90", "src/math/pfaffian_bounds.f90",
        ):
            self.assertIn(required, closure)

    def test_bootstrap_saturation_is_rejected_before_capacity(self) -> None:
        rows = rows_for(1, 1, returned=preflight.BOOTSTRAP_M0)
        with self.assertRaisesRegex(ValueError, "bootstrap"):
            preflight.validate_fragment(rows, 11, 3, k_start=1, k_end=1)

    def test_persisted_fragment_requires_exact_metadata_and_resumes(self) -> None:
        config = REPO_ROOT / "tests/regression/configs/sc_wire_gaas_certificate.toml"
        aggregator = Path(__file__).resolve().parent / "sc_wire_candidate_preflight.py"
        fingerprint, _ = preflight.preflight_fingerprint(config=config, aggregator=aggregator)
        rows = rows_for(1, 1)
        with tempfile.TemporaryDirectory(prefix="sc-wire-fragment-test-") as temporary:
            directory = Path(temporary)
            path = directory / "grid_11_k_001_001.csv"
            metadata = preflight._fragment_metadata(
                grid_size=11, k_start=1, k_end=1, kpar_points=3,
                fingerprint_sha256=fingerprint,
            )
            preflight.write_fragment_atomic(path, metadata, rows)
            loaded = preflight.read_persisted_fragment(
                path, grid_size=11, k_start=1, k_end=1, kpar_points=3,
                fingerprint_sha256=fingerprint,
            )
            self.assertEqual(loaded, rows)
            path.write_text(path.read_text(encoding="utf-8").replace("k_end=1", "k_end=2"), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "stale or mismatched"):
                preflight.read_persisted_fragment(
                    path, grid_size=11, k_start=1, k_end=1, kpar_points=3,
                    fingerprint_sha256=fingerprint,
                )
            path = directory / "grid_11_k_001_001.csv"
            preflight.write_fragment_atomic(path, metadata, rows)
            path.write_text(path.read_text(encoding="utf-8").replace(",150,", ",149,", 1), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "content digest"):
                preflight.read_persisted_fragment(
                    path, grid_size=11, k_start=1, k_end=1, kpar_points=3,
                    fingerprint_sha256=fingerprint,
                )

    def test_record_merge_is_deterministic_and_capacity_is_post_coverage(self) -> None:
        config = REPO_ROOT / "tests/regression/configs/sc_wire_gaas_certificate.toml"
        aggregator = Path(__file__).resolve().parent / "sc_wire_candidate_preflight.py"
        fingerprint, _ = preflight.preflight_fingerprint(config=config, aggregator=aggregator)
        rows = rows_for(1, 3)
        with tempfile.TemporaryDirectory(prefix="sc-wire-merge-test-") as temporary:
            directory = Path(temporary)
            path = directory / "grid_11_k_001_003.csv"
            metadata = preflight._fragment_metadata(
                grid_size=11, k_start=1, k_end=3, kpar_points=3,
                fingerprint_sha256=fingerprint,
            )
            preflight.write_fragment_atomic(path, metadata, rows)
            record = preflight.build_record(
                {11: rows}, fragments_by_grid={11: [path]}, grids=(11,), kpar_points=3,
                driver=self.driver, config=config, aggregator=aggregator,
                fragment_dir=directory, runtime_seconds=0.0,
            )
            preflight.validate_record(
                record, grids=(11,), kpar_points=3, driver=self.driver, config=config,
                aggregator=aggregator, fragment_dir=directory,
            )
            self.assertEqual(record["coverage"]["logical_case_count"], 9)
            self.assertEqual(record["maximum_returned_count"], 150)
            self.assertEqual(record["capacity"], 188)
            self.assertEqual([int(row["k_index"]) for row in record["grids"][0]["cases"]], [1] * 3 + [2] * 3 + [3] * 3)

    def test_canonical_launch_prepares_certified_capacity_before_execution(self) -> None:
        config = REPO_ROOT / "tests/regression/configs/sc_wire_gaas_certificate.toml"
        record = REPO_ROOT / "tests/regression/data/wire_sp_candidate_preflight_v2.json"
        fragments = REPO_ROOT / "tests/regression/data/wire_sp_candidate_preflight_v2.fragments"
        with tempfile.TemporaryDirectory(prefix="sc-wire-launch-test-") as temporary:
            directory = Path(temporary)
            fake = directory / "bandStructure"
            fake.write_text("#!/bin/sh\nprintf '%s' ready > invoked\n", encoding="utf-8")
            fake.chmod(0o755)
            command, staged, capacity = preflight.prepare_canonical_sc_launch(
                record_path=record, config=config, driver=self.driver,
                bandstructure=fake, stage_dir=directory / "stage", fragment_dir=fragments,
            )
            self.assertEqual(command, [str(fake.resolve())])
            self.assertEqual(capacity, preflight.CERTIFIED_CAPACITY)
            self.assertEqual(staged.read_text(encoding="utf-8"), config.read_text(encoding="utf-8"))
            self.assertIn("m0 = 188", staged.read_text(encoding="utf-8"))
            result = preflight.launch_canonical_sc(
                record_path=record, config=config, driver=self.driver,
                bandstructure=fake, stage_dir=directory / "stage", fragment_dir=fragments,
            )
            self.assertEqual(result.returncode, 0)
            self.assertEqual((directory / "stage" / "invoked").read_text(encoding="utf-8"), "ready")
            cli_result = subprocess.run(
                [sys.executable, str(REPO_ROOT / "tests/integration/sc_wire_candidate_preflight.py"),
                 "--canonical-launch", "--record", str(record), "--config", str(config),
                 "--driver", str(self.driver), "--bandstructure", str(fake),
                 "--stage-dir", str(directory / "cli-stage"), "--fragment-dir", str(fragments)],
                capture_output=True, text=True, check=False,
            )
            self.assertEqual(cli_result.returncode, 0, cli_result.stderr)
            self.assertEqual((directory / "cli-stage" / "invoked").read_text(encoding="utf-8"), "ready")

    def test_canonical_launch_rejects_missing_or_stale_record(self) -> None:
        config = REPO_ROOT / "tests/regression/configs/sc_wire_gaas_certificate.toml"
        record = REPO_ROOT / "tests/regression/data/wire_sp_candidate_preflight_v2.json"
        fragments = REPO_ROOT / "tests/regression/data/wire_sp_candidate_preflight_v2.fragments"
        with tempfile.TemporaryDirectory(prefix="sc-wire-launch-stale-") as temporary:
            directory = Path(temporary)
            fake = directory / "bandStructure"
            fake.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
            fake.chmod(0o755)
            with self.assertRaisesRegex(ValueError, "missing record"):
                preflight.prepare_canonical_sc_launch(
                    record_path=directory / "missing.json", config=config, driver=self.driver,
                    bandstructure=fake, stage_dir=directory / "stage", fragment_dir=fragments,
                )
            stale = json.loads(record.read_text(encoding="utf-8"))
            stale["provenance"]["fingerprint_sha256"] = "0" * 64
            stale_path = directory / "stale.json"
            stale_path.write_text(json.dumps(stale), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "stale/mismatched preflight record"):
                preflight.prepare_canonical_sc_launch(
                    record_path=stale_path, config=config, driver=self.driver,
                    bandstructure=fake, stage_dir=directory / "stage", fragment_dir=fragments,
                )

    def test_canonical_launch_rejects_capacity_mismatch(self) -> None:
        config = REPO_ROOT / "tests/regression/configs/sc_wire_gaas_certificate.toml"
        record = REPO_ROOT / "tests/regression/data/wire_sp_candidate_preflight_v2.json"
        fragments = REPO_ROOT / "tests/regression/data/wire_sp_candidate_preflight_v2.fragments"
        with tempfile.TemporaryDirectory(prefix="sc-wire-launch-capacity-") as temporary:
            directory = Path(temporary)
            bad_config = directory / "config.toml"
            bad_config.write_text(config.read_text(encoding="utf-8").replace("m0 = 188", "m0 = 187"), encoding="utf-8")
            bad_record = json.loads(record.read_text(encoding="utf-8"))
            bad_fingerprint, bad_manifest = preflight.preflight_fingerprint(
                config=bad_config, aggregator=Path(__file__).resolve().parent / "sc_wire_candidate_preflight.py",
            )
            bad_record["provenance"]["fingerprint_sha256"] = bad_fingerprint
            bad_record["provenance"]["source_manifest"] = bad_manifest
            bad_record_path = directory / "record.json"
            bad_record_path.write_text(json.dumps(bad_record), encoding="utf-8")
            fake = directory / "bandStructure"
            fake.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
            fake.chmod(0o755)
            with self.assertRaisesRegex(ValueError, "solver.m0=187.*certified capacity=188"):
                preflight.prepare_canonical_sc_launch(
                    record_path=bad_record_path, config=bad_config, driver=self.driver,
                    bandstructure=fake, stage_dir=directory / "stage", fragment_dir=fragments,
                )

    def test_canonical_launcher_cli_blocks_before_bandstructure(self) -> None:
        config = REPO_ROOT / "tests/regression/configs/sc_wire_gaas_certificate.toml"
        fragments = REPO_ROOT / "tests/regression/data/wire_sp_candidate_preflight_v2.fragments"
        script = REPO_ROOT / "tests/integration/sc_wire_candidate_preflight.py"
        with tempfile.TemporaryDirectory(prefix="sc-wire-launch-cli-") as temporary:
            directory = Path(temporary)
            marker = directory / "invoked"
            fake = directory / "bandStructure"
            fake.write_text(f"#!/bin/sh\nprintf ready > {marker}\n", encoding="utf-8")
            fake.chmod(0o755)
            result = subprocess.run(
                [sys.executable, str(script), "--canonical-launch",
                 "--record", str(directory / "missing.json"), "--config", str(config),
                 "--driver", str(self.driver), "--bandstructure", str(fake),
                 "--stage-dir", str(directory / "stage"), "--fragment-dir", str(fragments)],
                capture_output=True, text=True, check=False,
            )
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("missing record", result.stderr)
            self.assertFalse(marker.exists())

    def test_record_rejects_fragment_case_drift(self) -> None:
        config = REPO_ROOT / "tests/regression/configs/sc_wire_gaas_certificate.toml"
        record = REPO_ROOT / "tests/regression/data/wire_sp_candidate_preflight_v2.json"
        fragments = REPO_ROOT / "tests/regression/data/wire_sp_candidate_preflight_v2.fragments"
        aggregator = Path(__file__).resolve().parent / "sc_wire_candidate_preflight.py"
        payload = json.loads(record.read_text(encoding="utf-8"))
        case = payload["grids"][0]["cases"][0]
        case["returned_count"] = str(int(case["returned_count"]) - 1)
        with self.assertRaisesRegex(ValueError, "fragment content does not match record"):
            preflight.validate_record(
                payload, grids=preflight.FULL_GRIDS, kpar_points=preflight.FULL_KPAR_POINTS,
                driver=self.driver, config=config, aggregator=aggregator, fragment_dir=fragments,
            )

    def test_record_malformed_dict_fields_are_contextual(self) -> None:
        config = REPO_ROOT / "tests/regression/configs/sc_wire_gaas_certificate.toml"
        record = REPO_ROOT / "tests/regression/data/wire_sp_candidate_preflight_v2.json"
        fragments = REPO_ROOT / "tests/regression/data/wire_sp_candidate_preflight_v2.fragments"
        aggregator = Path(__file__).resolve().parent / "sc_wire_candidate_preflight.py"
        payload = json.loads(record.read_text(encoding="utf-8"))
        del payload["grids"][0]["cases"]
        with self.assertRaisesRegex(ValueError, "record is malformed"):
            preflight.validate_record(
                payload, grids=preflight.FULL_GRIDS, kpar_points=preflight.FULL_KPAR_POINTS,
                driver=self.driver, config=config, aggregator=aggregator, fragment_dir=fragments,
            )
        payload = json.loads(record.read_text(encoding="utf-8"))
        payload["grids"][0]["grid_size"] = None
        with self.assertRaisesRegex(ValueError, "record is malformed"):
            preflight.validate_record(
                payload, grids=preflight.FULL_GRIDS, kpar_points=preflight.FULL_KPAR_POINTS,
                driver=self.driver, config=config, aggregator=aggregator, fragment_dir=fragments,
            )
        payload = json.loads(record.read_text(encoding="utf-8"))
        payload["grids"][0]["grid_size"] = "bad"
        with self.assertRaisesRegex(ValueError, "record is malformed"):
            preflight.validate_record(
                payload, grids=preflight.FULL_GRIDS, kpar_points=preflight.FULL_KPAR_POINTS,
                driver=self.driver, config=config, aggregator=aggregator, fragment_dir=fragments,
            )

    def test_preflight_chunk_timeout_terminates_process_group(self) -> None:
        config = REPO_ROOT / "tests/regression/configs/sc_wire_gaas_certificate.toml"
        aggregator = Path(__file__).resolve().parent / "sc_wire_candidate_preflight.py"
        fingerprint, _ = preflight.preflight_fingerprint(config=config, aggregator=aggregator)
        with tempfile.TemporaryDirectory(prefix="sc-wire-timeout-") as temporary:
            directory = Path(temporary)
            fake_driver = directory / "driver"
            fake_driver.write_text("#!/bin/sh\nsleep 10\n", encoding="utf-8")
            fake_driver.chmod(0o755)
            with self.assertRaisesRegex(RuntimeError, "timed out"):
                preflight._run_chunk(
                    fake_driver, config, directory / "fragments", 11, 1, 1, 3,
                    fingerprint, 0.05,
                )

    def test_generic_and_wire_kpar_fallback_contracts_are_distinct(self) -> None:
        source = (REPO_ROOT / "src/physics/sc_loop.f90").read_text(encoding="utf-8")
        generic = source.split("subroutine self_consistent_loop_wire", 1)[0]
        wire = source.split("subroutine self_consistent_loop_wire", 1)[1]
        self.assertIn("if (kpar_max_val < tolerance) then", generic)
        self.assertIn("if (kpar_max_val < tolerance) kpar_max_val = 0.5_dp", generic)
        self.assertIn("if (kpar_max_val == 0.0_dp) then", wire)
        self.assertIn("if (kpar_max_val == 0.0_dp) kpar_max_val = 0.5_dp", wire)
        self.assertIn("kpar_max_val > SC_WIRE_KPAR_MAX) then", wire)
        self.assertIn("minval(kx_grid) < 0.0_dp .or. maxval(kx_grid) > SC_WIRE_KPAR_MAX", wire)
        self.assertIn("eigen_res_sc%m0_used /= sc_capacity", wire)
        self.assertIn("retry widening is forbidden", wire)
        self.assertIn("classified_cb=", source)
        self.assertIn("classified_vb=", source)
        driver = (REPO_ROOT / "tests/integration/sc_wire_candidate_preflight.f90").read_text(encoding="utf-8")
        self.assertIn("candidate_energy >= SC_WIRE_CANDIDATE_EMIN .and.", driver)
        self.assertNotIn("SC_WIRE_CANDIDATE_EMIN - OFFSET_TOL", driver)
        self.assertNotIn("SC_WIRE_CANDIDATE_EMAX + OFFSET_TOL", driver)


if __name__ == "__main__":
    unittest.main()
