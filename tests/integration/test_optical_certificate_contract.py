#!/usr/bin/env python3
"""Contract tests for the finite-kx optical certificate table."""

from __future__ import annotations

import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from verify_qw_optical_certificate import (
    FEAST_CANDIDATE_PROVENANCE,
    TABLE_HEADER,
    _prepare_artifacts,
    _validate_stdout_checks,
    read_feast_candidate_contract,
    read_spectrum,
    read_transition_table,
)


MAIN_OPTICS = Path(__file__).resolve().parents[2] / "src" / "apps" / "main_optics.f90"


class TestOpticalCertificateContract(unittest.TestCase):
    def test_accepts_exact_four_rows_per_kx(self) -> None:
        points = np.linspace(0.0, 0.1, 3)
        rows = []
        for kx in points:
            rows.extend(
                [
                    [kx, 1, 1, 1.0, 2.0, 0.0],
                    [kx, 1, 2, 1.1, 3.0, 0.1],
                    [kx, 2, 1, 1.2, 4.0, 0.2],
                    [kx, 2, 2, 1.3, 5.0, 0.3],
                ]
            )
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "table.dat"
            np.savetxt(path, np.asarray(rows), header=TABLE_HEADER[2:], comments="# ")
            parsed = read_transition_table(path, expected_kx_grid=points)
        np.testing.assert_allclose(parsed, rows)

    def test_rejects_missing_duplicate_extra_and_nonfinite_rows(self) -> None:
        points = np.linspace(0.0, 0.1, 3)
        valid = []
        for kx in points:
            valid.extend(
                [
                    [kx, 1, 1, 1.0, 2.0, 0.0],
                    [kx, 1, 2, 1.1, 3.0, 0.1],
                    [kx, 2, 1, 1.2, 4.0, 0.2],
                    [kx, 2, 2, 1.3, 5.0, 0.3],
                ]
            )
        cases = {
            "missing": valid[:-1],
            "duplicate": valid[:8] + [valid[7]] + valid[8:],
            "extra": valid + [[0.0, 1, 1, 1.0, 2.0, 0.0]],
            "nonfinite": valid[:]
        }
        cases["nonfinite"][0] = [np.nan, 1, 1, 1.0, 2.0, 0.0]
        with tempfile.TemporaryDirectory() as temp:
            for name, rows in cases.items():
                path = Path(temp) / f"{name}.dat"
                np.savetxt(path, np.asarray(rows), header=TABLE_HEADER[2:], comments="# ")
                with self.assertRaises(ValueError, msg=name):
                    read_transition_table(path, expected_kx_grid=points)

    def test_rejects_wrong_columns_and_noncanonical_ordinals(self) -> None:
        points = np.linspace(0.0, 0.1, 3)
        rows = np.asarray(
            [[kx, 1, 1, 1.0, 2.0, 0.0] for kx in points for _ in range(4)]
        )
        with tempfile.TemporaryDirectory() as temp:
            wrong = Path(temp) / "wrong.dat"
            np.savetxt(wrong, rows[:, :5], header=TABLE_HEADER[2:], comments="# ")
            with self.assertRaises(ValueError):
                read_transition_table(wrong, expected_kx_grid=points)

            bad_ordinals = Path(temp) / "bad_ordinals.dat"
            np.savetxt(bad_ordinals, rows, header=TABLE_HEADER[2:], comments="# ")
            with self.assertRaises(ValueError):
                read_transition_table(bad_ordinals, expected_kx_grid=points)

    def test_reads_bounded_feast_candidate_contract_evidence(self) -> None:
        stdout = (
            " QW optics FEAST candidate contract: window=[ -9.5000E-01,  1.8500E+00] "
            f"capacity=64 provenance={FEAST_CANDIDATE_PROVENANCE}\n"
        )
        self.assertEqual(
            read_feast_candidate_contract(stdout),
            {
                "window_emin_eV": -0.95,
                "window_emax_eV": 1.85,
                "capacity": 64,
                "provenance": FEAST_CANDIDATE_PROVENANCE,
            },
        )

        with self.assertRaisesRegex(ValueError, "missing or duplicated"):
            read_feast_candidate_contract("QW optics eigensolver: FEAST backend\n")

    def test_artifact_cleanup_requires_verifier_ownership(self) -> None:
        with tempfile.TemporaryDirectory() as temp:
            foreign = Path(temp) / "foreign"
            foreign.mkdir()
            (foreign / "keep.txt").write_text("not ours", encoding="utf-8")
            with self.assertRaisesRegex(AssertionError, "non-verifier-owned"):
                _prepare_artifacts(foreign)

            owned = _prepare_artifacts(Path(temp) / "owned")
            (owned / "run_dense").mkdir()
            (owned / "run_dense" / "old.log").write_text("old", encoding="utf-8")
            _prepare_artifacts(owned)
            self.assertFalse((owned / "run_dense").exists())

    def test_spectrum_requires_canonical_energy_grid(self) -> None:
        expected = np.linspace(1.3, 2.0, 3)
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "spectrum.dat"
            np.savetxt(path, np.column_stack((expected, [1.0, 2.0, 3.0])))
            np.testing.assert_allclose(
                read_spectrum(path, expected),
                [[1.3, 1.0], [1.65, 2.0], [2.0, 3.0]],
            )

            bad = Path(temp) / "bad.dat"
            np.savetxt(bad, np.column_stack((expected[[0, 2, 1]], [1.0, 2.0, 3.0])))
            with self.assertRaisesRegex(ValueError, "energy grid"):
                read_spectrum(bad, expected)

    def test_canonical_scope_rejects_tiny_presence_sensitive_overrides(self) -> None:
        source = MAIN_OPTICS.read_text(encoding="utf-8")
        body = source.split("logical function is_canonical_certificate_config", 1)[1].split(
            "end function is_canonical_certificate_config", 1
        )[0]
        self.assertIn("certificate_enabled = is_canonical_certificate_config(cfg)", source)
        for expression in (
            "any(cfg%b_field%components /= 0.0_dp)",
            "any(cfg%bdg%B_vec /= 0.0_dp)",
            "cfg%optics%carrier_density /= 0.0_dp",
            "cfg%optics%gain_carrier_density /= 0.0_dp",
            "cfg%solver%emin /= 0.0_dp",
            "cfg%solver%emax /= 0.0_dp",
        ):
            self.assertIn(expression, body)
        for expression in (
            "abs(cfg%b_field%components)",
            "abs(cfg%bdg%B_vec)",
            "abs(cfg%optics%carrier_density)",
            "abs(cfg%optics%gain_carrier_density)",
            "abs(cfg%solver%emin)",
            "abs(cfg%solver%emax)",
        ):
            self.assertNotIn(expression, body)

    def test_verifier_rejects_missing_stdout_backend_evidence(self) -> None:
        dense = " QW optics eigensolver: DENSE backend\n"
        feast = " QW optics eigensolver: FEAST backend\n"
        self.assertEqual(
            _validate_stdout_checks(dense, feast),
            {"dense_backend": True, "feast_backend": True},
        )
        with self.assertRaisesRegex(AssertionError, "stdout backend evidence"):
            _validate_stdout_checks(dense, "")


if __name__ == "__main__":
    unittest.main(verbosity=2)
