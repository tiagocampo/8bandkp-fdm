#!/usr/bin/env python3
"""Fast contract checks for the direct wire Schrödinger–Poisson certificate."""

from __future__ import annotations

import os
from pathlib import Path
import tempfile
import unittest

import numpy as np

try:
    from .verify_wire_sp_certificate import (
        ARTIFACT_MANIFEST,
        CERTIFICATE_DENSE_SC_THREADS,
        CERTIFICATE_DENSE_LAPACK_THREADS,
        CERTIFICATE_MEDIUM_DENSE_SC_THREADS,
        SCHEMA,
        _REQUIRED_RUN_ARTIFACTS,
        _SOURCE_CLOSURE,
        SUMMARY_TOP_LEVEL_KEYS,
        _artifact_hashes,
        _child_thread_count,
        _read_wire_kz_identity,
        _run_binding_matches,
        compare_with_oracle,
        refinement_gates,
    )
except ImportError:  # Direct CTest/script execution from tests/integration.
    from verify_wire_sp_certificate import (
        ARTIFACT_MANIFEST,
        CERTIFICATE_DENSE_SC_THREADS,
        CERTIFICATE_DENSE_LAPACK_THREADS,
        CERTIFICATE_MEDIUM_DENSE_SC_THREADS,
        SCHEMA,
        _REQUIRED_RUN_ARTIFACTS,
        _SOURCE_CLOSURE,
        SUMMARY_TOP_LEVEL_KEYS,
        _artifact_hashes,
        _child_thread_count,
        _read_wire_kz_identity,
        _run_binding_matches,
        compare_with_oracle,
        refinement_gates,
    )


class WireSPCertificateContractTests(unittest.TestCase):
    def test_schema_manifest_and_source_closure_include_signed_kz_identity(self) -> None:
        self.assertEqual(SCHEMA, "sp-wire-fixed-point-certificate-v1")
        self.assertEqual(
            SUMMARY_TOP_LEVEL_KEYS,
            ("schema", "status", "configuration", "executable", "material", "geometry",
             "solver", "preflight_window", "sc_controls", "grids", "refinement", "gates", "artifacts"),
        )
        self.assertEqual(len(ARTIFACT_MANIFEST), 8)
        self.assertIn("wire_kz_identity.dat", ARTIFACT_MANIFEST)
        self.assertEqual(ARTIFACT_MANIFEST[-2:], ("sc_wire_certificate.json", "wire_sp_oracle_v1.json"))
        self.assertIn("src/physics/hamiltonian_wire.f90", _SOURCE_CLOSURE)
        self.assertIn("src/physics/confinement_init.f90", _SOURCE_CLOSURE)
        self.assertIn("wire_kz_identity.dat", _REQUIRED_RUN_ARTIFACTS)

    def test_run_artifact_hashes_include_signed_kz_identity(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory)
            for name in _REQUIRED_RUN_ARTIFACTS:
                (output / name).write_text(name, encoding="utf-8")
            hashes = _artifact_hashes(output)
        self.assertEqual(set(hashes), set(_REQUIRED_RUN_ARTIFACTS))

    def test_completed_production_binding_survives_oracle_revalidation(self) -> None:
        expected = {
            "schema": "wire-sp-run-binding-v1", "grid_size": 11,
            "expected_backend": "DENSE", "actual_backend": "dense LAPACK",
            "actual_mode": "ENERGY", "executable_sha256": "e" * 64,
            "config_sha256": "c" * 64, "preflight_sha256": "p" * 64,
            "oracle_sha256": "a" * 64, "source_fingerprint": "s" * 64,
            "thread_policy": {
                "sc_outer_threads": 1, "final_kz_outer_threads": 1,
                "lapack_threads": 1, "lapack_linkage": "sequential",
            },
        }
        actual = {**expected, "oracle_sha256": "b" * 64}
        self.assertTrue(_run_binding_matches(actual, expected))
        self.assertFalse(_run_binding_matches({**actual, "oracle_sha256": "stale"}, expected))

    def test_signed_kz_identity_rejects_wrong_pair_order(self) -> None:
        header = "# kz mirror_kz branch_index mirror_branch_index tr_overlap tr_projection cb_weight vb_weight mirror_cb_weight mirror_vb_weight identity_status identity_reason"
        signed = np.linspace(-0.1, 0.1, 21)
        groups = []
        for left in range(11):
            right = 20 - left
            groups.append((left, right))
            if left != right:
                groups.append((right, left))

        def identity_text(first_group: tuple[int, int]) -> str:
            rows = [header]
            for group_index, group in enumerate(groups):
                source, mirror = first_group if group_index == 0 else group
                for branch in range(1, 13):
                    rows.append(
                        f" {signed[source]:.16E} {signed[mirror]:.16E} {branch} {branch}"
                        " 5.0000000000000000E-01 2.5000000000000000E-01"
                        " 5.0000000000000000E-01 5.0000000000000000E-01"
                        " 5.0000000000000000E-01 5.0000000000000000E-01"
                        " identity_resolved none"
                    )
            return "\n".join(rows) + "\n"

        eigenvalues = np.column_stack((np.abs(signed), np.zeros((21, 12))))
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "wire_kz_identity.dat"
            path.write_text(identity_text(groups[0]), encoding="utf-8")
            self.assertEqual(len(_read_wire_kz_identity(path, 11, eigenvalues)), 252)
            path.write_text(identity_text((1, 19)), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "signed grid/order"):
                _read_wire_kz_identity(path, 11, eigenvalues)
            path.write_text(identity_text(groups[0]), encoding="utf-8")
            mismatched_eigenvalues = eigenvalues.copy()
            mismatched_eigenvalues[-1, 1] = 1.0
            with self.assertRaisesRegex(ValueError, "signed kz pair"):
                _read_wire_kz_identity(path, 11, mismatched_eigenvalues)

    def test_refinement_uses_five_percent_potential_and_absolute_line_charge(self) -> None:
        records = [
            {"grid_size": 11, "maximum_potential_eV": 0.30, "lowest_selected_cb_energy_eV": 0.20, "line_charge_cm1": 9.0},
            {"grid_size": 21, "maximum_potential_eV": 0.20, "lowest_selected_cb_energy_eV": 0.15, "line_charge_cm1": 4.0},
            {"grid_size": 31, "maximum_potential_eV": 0.195, "lowest_selected_cb_energy_eV": 0.149, "line_charge_cm1": 9.0},
        ]
        result = refinement_gates(records)
        self.assertTrue(result["maximum_potential"]["pass"])
        self.assertTrue(result["maximum_potential"]["final_difference_ratio_at_most_5_percent"])
        self.assertTrue(result["lowest_selected_cb"]["pass"])
        self.assertTrue(result["line_charge"]["pass"])
        self.assertNotIn("nonincreasing_magnitude", result["line_charge"])

    def test_oracle_relative_error_uses_one_e_minus_eight_floor(self) -> None:
        self.assertEqual(compare_with_oracle(1.0e-10, 0.0), 1.0e-2)
        self.assertAlmostEqual(compare_with_oracle(1.01, 1.0), 1.0e-2)
        self.assertGreater(compare_with_oracle(1.02, 1.0), 1.0e-2)

    def test_dense_kz_thread_policy_and_index_order_contract(self) -> None:
        self.assertEqual(_child_thread_count("DENSE", 11), 1)
        self.assertLessEqual(_child_thread_count("DENSE", 21), 4)
        self.assertLessEqual(_child_thread_count("DENSE", 31), os.cpu_count() or 1)
        self.assertEqual(_child_thread_count("FEAST", 31), 1)
        self.assertLessEqual(CERTIFICATE_MEDIUM_DENSE_SC_THREADS, 4)
        self.assertGreaterEqual(CERTIFICATE_DENSE_SC_THREADS, 1)
        self.assertGreaterEqual(CERTIFICATE_DENSE_LAPACK_THREADS, 1)
        self.assertLessEqual(CERTIFICATE_DENSE_LAPACK_THREADS, min(24, os.cpu_count() or 1))

        source = (Path(__file__).resolve().parents[2] / "src/apps/main.f90").read_text(
            encoding="utf-8"
        )
        self.assertIn("Wire certificate kz sweep: OpenMP parallel", source)
        self.assertIn("!$omp do schedule(static)", source)
        self.assertIn(
            "writeEigenfunctions2d(cfg%grid, eig_wire(:, kpoint), wire_evec(:, :, kpoint)",
            source,
        )
        self.assertIn("write_parts=kpoint == 1", source)


if __name__ == "__main__":
    unittest.main()
