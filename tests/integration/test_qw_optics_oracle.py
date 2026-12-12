#!/usr/bin/env python3
"""Focused stdlib contract tests for the independent QW optics oracle."""

from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import qw_optics_oracle as oracle


class TestQwOpticsOracle(unittest.TestCase):
    def test_gamma_matches_fixed_energy_and_strength_reference(self) -> None:
        reference = json.loads(
            (Path(__file__).with_name("qw_optics_oracle_reference.json")).read_text()
        )
        profile, terms = oracle._profile_and_terms()
        hamiltonian = oracle._assemble(oracle._blocks(0.0, terms), profile)
        energies, _ = oracle._selected_eigenpairs(hamiltonian)
        np.testing.assert_allclose(
            energies,
            reference["gamma_selected_energies_eV"],
            rtol=0.0,
            atol=2.0e-12,
        )

        result = oracle.run_oracle(kx_grid=np.array([0.0]))
        self.assertAlmostEqual(
            result.transitions[:, 4].sum(), reference["gamma_fTE_sum"], places=9
        )
        self.assertLessEqual(
            result.transitions[:, 5].sum(), reference["gamma_fTM_sum_max"]
        )

        finite_k = oracle.run_oracle(np.array([reference["kx_reference_A_inv"]]))
        self.assertAlmostEqual(
            finite_k.transitions[:, 4].sum(), reference["kx_reference_fTE_sum"], places=9
        )
        self.assertAlmostEqual(
            finite_k.transitions[:, 5].sum(), reference["kx_reference_fTM_sum"], places=9
        )

    def test_canonical_fixture_is_exactly_specified(self) -> None:
        self.assertEqual(oracle.Z_GRID.shape, (201,))
        self.assertEqual(oracle.Z_GRID[0], -200.0)
        self.assertEqual(oracle.Z_GRID[-1], 200.0)
        self.assertEqual(oracle.INTERFACES, (-50.0, 50.0))
        self.assertEqual(oracle.FD_ORDER, 4)
        self.assertEqual(oracle.KX_GRID.size, 101)
        self.assertEqual(oracle.KX_GRID[0], 0.0)
        self.assertEqual(oracle.KX_GRID[-1], 0.1)
        self.assertEqual(oracle.KX_QUADRATURE_GRID.size, 51)

    def test_small_run_has_four_rows_per_k_and_exact_provenance(self) -> None:
        points = np.linspace(0.0, 0.1, 3)
        result = oracle.run_oracle(kx_grid=points)
        self.assertEqual(result.transitions.shape, (12, 6))
        self.assertTrue(np.all(np.isfinite(result.transitions)))
        self.assertTrue(np.all(result.transitions[:, 3] > 0.0))
        np.testing.assert_array_equal(result.transitions[:, 1], np.tile([1, 1, 2, 2], 3))
        np.testing.assert_array_equal(result.transitions[:, 2], np.tile([1, 2, 1, 2], 3))

        expected_keys = {
            "oracle_version",
            "parameter_source_hash",
            "configuration_hash",
            "grid",
            "boundaries",
            "formulas",
        }
        self.assertEqual(set(result.provenance), expected_keys)
        self.assertEqual(result.provenance["grid"]["points"], 201)
        self.assertEqual(result.provenance["grid"]["kx_values"], points.tolist())
        self.assertEqual(result.provenance["grid"]["quadrature_control_points"], 51)
        self.assertIn("ordinary-dkx", result.provenance["formulas"]["I_TE"])
        self.assertEqual(
            result.provenance["boundaries"],
            {"left": "zero_wavefunction", "right": "zero_wavefunction"},
        )

        with tempfile.TemporaryDirectory() as temp:
            out = oracle.write_result(result, Path(temp))
            data = np.loadtxt(out["transition_table"])
            self.assertEqual(data.shape, (12, 6))
            self.assertEqual(set(json.loads(out["provenance"].read_text())), expected_keys)
            oracle.read_transition_table(out["transition_table"], expected_kx_grid=points)
            oracle.read_provenance(out["provenance"], expected_kx_grid=points)

    def test_output_parser_fails_closed_for_wrong_column_count(self) -> None:
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "bad.dat"
            np.savetxt(path, np.zeros((1, 5)), header=oracle.TABLE_HEADER[2:], comments="# ")
            with self.assertRaisesRegex(ValueError, "six columns"):
                oracle.read_transition_table(path, expected_kx_points=1)

    def test_output_parser_fails_closed_for_missing_nonfinite_and_mismatched(self) -> None:
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            with self.assertRaisesRegex(ValueError, "missing transition"):
                oracle.read_transition_table(root / "missing.dat", expected_kx_points=1)

            data = np.array([[0.0, 1.0, 1.0, 1.0, 1.0, 0.0]] * 4)
            data[0, 3] = np.nan
            nonfinite = root / "nonfinite.dat"
            np.savetxt(nonfinite, data, header=oracle.TABLE_HEADER[2:], comments="# ")
            with self.assertRaisesRegex(ValueError, "non-finite"):
                oracle.read_transition_table(nonfinite, expected_kx_points=1)

            data[0, 3] = 1.0
            data[:, 0] = 0.1
            mismatched = root / "mismatched.dat"
            np.savetxt(mismatched, data, header=oracle.TABLE_HEADER[2:], comments="# ")
            with self.assertRaisesRegex(ValueError, "canonical"):
                oracle.read_transition_table(mismatched, expected_kx_points=1)

    def test_provenance_rejects_non_object_json(self) -> None:
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "array.json"
            path.write_text("[]\n")
            with self.assertRaisesRegex(ValueError, "JSON object"):
                oracle.read_provenance(path)

    def test_analytic_in_plane_derivatives_match_dense_hamiltonian_difference(self) -> None:
        profile, terms = oracle._profile_and_terms()
        kx = 0.037
        step = 1.0e-7
        plus = oracle._assemble(oracle._blocks(kx + step, terms), profile)
        minus = oracle._assemble(oracle._blocks(kx - step, terms), profile)
        dx, dy = oracle._derivative_blocks(kx, terms)
        np.testing.assert_allclose(
            oracle._assemble_derivative(dx, profile.shape[0]),
            (plus - minus) / (2.0 * step),
            rtol=0.0,
            atol=2.0e-8,
        )

        plus_y = oracle._assemble(oracle._blocks(kx, terms, step), profile)
        minus_y = oracle._assemble(oracle._blocks(kx, terms, -step), profile)
        np.testing.assert_allclose(
            oracle._assemble_derivative(dy, profile.shape[0]),
            (plus_y - minus_y) / (2.0 * step),
            rtol=0.0,
            atol=2.0e-8,
        )

    def test_oracle_has_no_production_dependency(self) -> None:
        source = Path(oracle.__file__).read_text()
        self.assertNotIn("src/", source)
        self.assertNotIn("Fortran", source)
        self.assertNotIn("subprocess", source)

    def test_supported_eigensolvers_have_stable_transition_rows(self) -> None:
        if oracle._dense_eigh is None:
            self.skipTest("SciPy is unavailable; NumPy fallback is the only path")
        scipy_eigh = oracle._dense_eigh
        try:
            points = np.array([0.0, 0.05, 0.1])
            scipy_result = oracle.run_oracle(kx_grid=points)
            oracle._dense_eigh = None
            numpy_result = oracle.run_oracle(kx_grid=points)
        finally:
            oracle._dense_eigh = scipy_eigh
        np.testing.assert_allclose(
            scipy_result.transitions,
            numpy_result.transitions,
            # Near-zero channels differ at eigensolver roundoff; this tighter
            # tolerance than the certificate gate still rejects a Kramers swap.
            rtol=1.0e-8,
            atol=1.0e-20,
        )


if __name__ == "__main__":
    unittest.main(verbosity=2)
