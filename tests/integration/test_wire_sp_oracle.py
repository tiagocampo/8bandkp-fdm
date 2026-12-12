#!/usr/bin/env python3
"""Focused contract tests for the independent wire Schrödinger–Poisson oracle."""

from __future__ import annotations

import json
import sys
import tempfile
import unittest
import weakref
from types import SimpleNamespace
from unittest.mock import patch
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import wire_sp_oracle as oracle


def synthetic_wire_hamiltonian(
    grid_size: int, kpar: float, potential: np.ndarray,
    config: oracle.WireSPConfig,
) -> np.ndarray:
    """Small band-major diagonal fixture with complete CB/VB manifolds."""
    del kpar, config
    dimension = 8 * grid_size * grid_size
    diagonal = np.full(dimension, 100.0, dtype=float)
    diagonal[:8] = -1.0 + 0.01 * np.arange(8, dtype=float)
    first_cb = 6 * grid_size * grid_size
    diagonal[first_cb:first_cb + 4] = 1.0 + 0.01 * np.arange(4, dtype=float)
    diagonal -= np.asarray(potential, dtype=float).reshape(-1).repeat(8)
    return np.diag(diagonal).astype(complex)


class TestWireSPOracle(unittest.TestCase):
    def test_numpy_backend_filters_full_eigh_and_includes_exact_window_edges(self) -> None:
        lower, upper = oracle.CANDIDATE_WINDOW_EV
        matrix = np.diag(np.array([lower - 0.5, lower, 0.0, upper, upper + 0.5], dtype=float)).astype(complex)
        values, vectors = oracle.dense_eigensolve(
            matrix, oracle.CANDIDATE_WINDOW_EV, backend="numpy"
        )
        np.testing.assert_allclose(values, [lower, 0.0, upper])
        self.assertEqual(vectors.shape, (5, 3))

    def test_scipy_backend_uses_outward_value_range_and_evr(self) -> None:
        calls: list[dict[str, object]] = []

        def fake_eigh(matrix: np.ndarray, **kwargs: object) -> tuple[np.ndarray, np.ndarray]:
            calls.append(kwargs)
            return np.linalg.eigh(matrix)

        fake_linalg = SimpleNamespace(eigh=fake_eigh)
        lower, upper = oracle.CANDIDATE_WINDOW_EV
        matrix = np.diag(np.array([lower, 0.0, upper], dtype=float)).astype(complex)
        with patch.object(oracle.importlib, "import_module", return_value=fake_linalg):
            values, vectors = oracle.dense_eigensolve(
                matrix, oracle.CANDIDATE_WINDOW_EV, backend="scipy"
            )
        np.testing.assert_allclose(values, [lower, 0.0, upper])
        self.assertEqual(calls[0]["driver"], "evr")
        self.assertEqual(
            calls[0]["subset_by_value"],
            (np.nextafter(lower, -np.inf), np.nextafter(upper, np.inf)),
        )
        self.assertEqual(vectors.shape, (3, 3))

    def test_bad_residual_orthogonality_shape_and_order_fail_closed(self) -> None:
        matrix = np.diag(np.array([-1.0, 0.0, 1.0], dtype=float)).astype(complex)
        cases = (
            (matrix, np.array([0.0, -1.0]), np.eye(3, 2, dtype=complex), "ascending"),
            (np.diag(np.full(3, -1.0)).astype(complex), np.array([-1.0, -1.0]), np.ones((3, 2), dtype=complex), "orthogonality"),
            (matrix, np.array([-1.0, 0.0]), np.eye(3, 1, dtype=complex), "shape"),
            (matrix, np.array([-0.5, 0.0]), np.eye(3, 2, dtype=complex), "residual"),
        )
        for matrix, values, vectors, message in cases:
            with self.subTest(message=message), patch.object(
                oracle, "_eigh_backend", return_value=(values, vectors)
            ), self.assertRaisesRegex(ValueError, message):
                oracle.dense_eigensolve(matrix, (-1.0, 0.0), backend="scipy")

    def test_dense_eigensolve_rejects_nonfinite_inputs(self) -> None:
        matrix = np.eye(3, dtype=complex)
        matrix[0, 0] = np.nan
        with self.assertRaisesRegex(ValueError, "finite"):
            oracle.dense_eigensolve(matrix, (0.5, 1.5), backend="numpy")
        with self.assertRaisesRegex(ValueError, "window"):
            oracle.dense_eigensolve(np.eye(3, dtype=complex), (np.nan, 1.5), backend="numpy")

    def test_dense_eigensolve_rejects_complex_backend_eigenvalues(self) -> None:
        matrix = np.eye(2, dtype=complex)
        values = np.array([0.0 + 1.0e-12j, 1.0 + 0.0j])
        with patch.object(oracle, "_eigh_backend", return_value=(values, np.eye(2, dtype=complex))):
            with self.assertRaisesRegex(ValueError, "imaginary"):
                oracle.dense_eigensolve(matrix, (0.0, 1.0), backend="numpy")

    def test_dense_eigensolve_scales_extreme_finite_residuals_before_checking(self) -> None:
        maximum = np.finfo(float).max
        matrix = np.full((2, 2), maximum, dtype=complex)
        values = np.array([-maximum, maximum], dtype=float)
        vectors = np.eye(2, dtype=complex)
        with patch.object(oracle, "_eigh_backend", return_value=(values, vectors)):
            with self.assertRaisesRegex(ValueError, "residual"):
                oracle.dense_eigensolve(matrix, (-maximum, maximum), backend="numpy")

    def test_missing_scipy_is_a_canonical_failure_and_numpy_never_imports_it(self) -> None:
        matrix = np.eye(3, dtype=complex)
        with patch.object(
            oracle.importlib, "import_module", side_effect=ModuleNotFoundError("scipy")
        ), self.assertRaisesRegex(
            RuntimeError, "SciPy is required for canonical wire evidence.*--diagnostic --eigensolver numpy"
        ):
            oracle.dense_eigensolve(matrix, (0.5, 1.5), backend="scipy")
        with patch.object(
            oracle.importlib, "import_module", side_effect=AssertionError("unexpected SciPy import")
        ):
            values, _ = oracle.dense_eigensolve(matrix, (0.5, 1.5), backend="numpy")
        self.assertEqual(values.size, 3)

    def test_eigensolver_routing_distinguishes_diagnostic_and_canonical(self) -> None:
        self.assertEqual(oracle.resolve_eigensolver("auto", diagnostic=True), "numpy")
        self.assertEqual(oracle.resolve_eigensolver("auto", diagnostic=False), "scipy")
        self.assertEqual(oracle.resolve_eigensolver("numpy", diagnostic=True), "numpy")
        with self.assertRaisesRegex(ValueError, "diagnostic.*numpy"):
            oracle.resolve_eigensolver("scipy", diagnostic=True)
        with self.assertRaisesRegex(ValueError, "canonical"):
            oracle.resolve_eigensolver("numpy", diagnostic=False)
        config = oracle.WireSPConfig(grid_sizes=(3,), kpar_points=3)
        with self.assertRaisesRegex(ValueError, "canonical"):
            oracle.run_oracle(config, diagnostic=False, eigensolver="numpy")
        with self.assertRaisesRegex(ValueError, "diagnostic.*numpy"):
            oracle.run_oracle(config, diagnostic=True, eigensolver="scipy")

    def test_reader_rejects_mismatched_backend_provenance(self) -> None:
        fields = (
            ("oracle_version", "wrong-version"),
            ("backend", "scipy"),
            ("scipy_version", "1.0.0"),
            ("lapack_driver", "evd"),
            ("interval_selection", "full diagonalization"),
            ("diis_algorithm", "legacy-kkt-v1"),
        )
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "wire_sp_oracle_v1.json"
            for field, value in fields:
                payload = self._diagnostic_payload()
                payload["provenance"][field] = value
                path.write_text(json.dumps(payload), encoding="utf-8")
                with self.subTest(field=field), self.assertRaisesRegex(ValueError, "provenance"):
                    oracle.read_result(
                        path, expected_grid_sizes=(3,), diagnostic=True, require_converged=False
                    )

    def test_reader_rejects_mismatched_preflight_reuse_provenance(self) -> None:
        fields = (
            ("rule", "H(V)=H(0)+V*I; E(V)=E(0)+V"),
            ("base_window_eV", [-2.5, 6.0]),
            ("offsets_eV", [-0.25, 0.0, 0.25]),
            ("scope", "reuse all potentials across all kpar values"),
        )
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "wire_sp_oracle_v1.json"
            for field, value in fields:
                payload = self._diagnostic_payload()
                payload["provenance"]["preflight_reuse"][field] = value
                path.write_text(json.dumps(payload), encoding="utf-8")
                with self.subTest(field=field), self.assertRaisesRegex(ValueError, "provenance"):
                    oracle.read_result(
                        path, expected_grid_sizes=(3,), diagnostic=True, require_converged=False
                    )

    def _diagnostic_payload(self) -> dict[str, object]:
        config = oracle.WireSPConfig(grid_sizes=(3,), kpar_points=3, max_iterations=1)
        kpoints = config.kpar_values
        preflight = oracle.PreflightResult(
            grid_size=3,
            offsets_eV=config.preflight_offsets_eV,
            kpar_values_A_inv=tuple(float(value) for value in kpoints),
            returned_counts=(12,) * (len(config.preflight_offsets_eV) * len(kpoints)),
            manifold_counts=((4, 8),) * (len(config.preflight_offsets_eV) * len(kpoints)),
        )
        selected_states = [
            {
                "kpar_A_inv": float(kpar),
                "energies_eV": [0.0] * 12,
                "manifolds": ["cb"] * 4 + ["vb"] * 8,
                "cb_weights": [1.0] * 4 + [0.0] * 8,
                "vb_weights": [0.0] * 4 + [1.0] * 8,
            }
            for kpar in kpoints
        ]
        record = {
            "grid_size": 3,
            "status": "diagnostic-iteration-cap",
            "converged": False,
            "iterations": 1,
            "potential_change_eV": 1.0,
            "maximum_potential_eV": 0.0,
            "lowest_selected_cb_energy_eV": 0.0,
            "line_charge_cm1": 0.0,
            "neutrality_residual_cm1": 0.0,
            "poisson_residual_V_nm2": 0.0,
            "boundary_max_eV": 0.0,
            "candidate_count_max": 12,
            "candidate_counts": [12] * len(kpoints),
            "capacity": 32,
            "selected_count": 12,
            "returned_state_status": "complete",
            "manifold_classification": "ok",
            "x_A": oracle.cell_center_coordinates(3, 55.0, 55.0)[0].tolist(),
            "y_A": oracle.cell_center_coordinates(3, 55.0, 55.0)[1].tolist(),
            "potential_eV": np.zeros((3, 3)).tolist(),
            "electron_density_cm3": np.zeros((3, 3)).tolist(),
            "hole_density_cm3": np.zeros((3, 3)).tolist(),
            "selected_states": selected_states,
            "kramers_language": "Gamma-only",
            "units": {
                "coordinates": "Angstrom", "energies": "eV", "potential": "eV",
                "line_charge": "cm^-1", "neutrality": "cm^-1", "poisson_residual": "V/nm^2",
            },
        }
        configuration = config.as_dict()
        return {
            "schema": oracle.SCHEMA,
            "oracle_version": oracle.ORACLE_VERSION,
            "evidence_mode": "diagnostic",
            "status": "diagnostic-iteration-cap",
            "configuration": configuration,
            "material": {
                key: float(value) if isinstance(value, (float, int)) else value
                for key, value in oracle.MATERIAL.items()
            },
            "geometry": {
                "shape": "rectangle", "width_A": 55.0, "height_A": 55.0,
                "boundary": "all-edge-zero-Dirichlet", "coordinates": "cell-centered",
            },
            "solver": {
                "eigensolve": "NumPy dense Hermitian eigh",
                "charge": "independent envelope integration",
                "poisson": "dense 2-D Dirichlet solve",
            },
            "preflight_window": {
                "candidate_min_eV": oracle.CANDIDATE_WINDOW_EV[0],
                "candidate_max_eV": oracle.CANDIDATE_WINDOW_EV[1],
                "potential_min_eV": -0.5, "potential_max_eV": 0.5,
                "coverage": "all grids, all k_parallel points, offsets -0.5/0/+0.5 eV",
                "grids": {"3": oracle._preflight_dict(preflight)},
            },
            "sc_controls": {
                "max_iterations": 1, "tolerance_eV": 1.0e-8,
                "mixing_alpha": 0.3, "diis_history": 7, "temperature_K": 300.0,
                "fermi_mode": "charge_neutrality", "kpar_points": 3,
                "kpar_max_A_inv": 0.2, "donor_density_cm3": 0.0, "acceptor_density_cm3": 0.0,
            },
            "grids": [record],
            "provenance": {
                "oracle_version": oracle.ORACLE_VERSION,
                "parameter_source": oracle.MATERIAL["source"],
                "parameter_source_hash": oracle._sha256(oracle.MATERIAL),
                "configuration_hash": oracle._sha256(configuration),
                "independence": "standalone independent implementation",
                "diis_algorithm": oracle.DIIS_ALGORITHM_ID,
                "backend": "numpy",
                "preflight_backend": "numpy.linalg.eigh",
                "runtime_backend": "numpy.linalg.eigh",
                "scipy_version": None,
                "lapack_driver": "numpy.linalg.eigh",
                "interval_selection": "numpy full eigh with exact inclusive filter",
                "preflight_reuse": {
                    "rule": "H(V)=H(0)-V*I; E(V)=E(0)-V",
                    "base_window_eV": list(oracle.PREFLIGHT_BASE_WINDOW_EV),
                    "offsets_eV": [-0.5, 0.0, 0.5],
                    "scope": "one zero-potential solve per grid and k_parallel; no cross-kpar or nonuniform reuse",
                },
                "formulas": {
                    "band_weights": "CB=bands 7-8; VB=bands 1-6",
                    "occupation": "Fermi-Dirac at charge neutrality",
                    "charge": "2*Simpson(dk_parallel)/(2*pi) with cm^-3 conversion",
                    "poisson": "Laplacian(phi)=-rho/(epsilon_r*epsilon_0)",
                    "selection": "energy, descending winning weight, stable returned ordinal",
                    "near_degenerate": "projector and aggregate charge",
                },
            },
        }

    def test_canonical_contract_constants_and_cell_centers(self) -> None:
        config = oracle.WireSPConfig()
        self.assertEqual(config.schema, "sp-wire-fixed-point-certificate-v1")
        self.assertEqual(config.width_A, 55.0)
        self.assertEqual(config.height_A, 55.0)
        self.assertEqual(config.grid_sizes, (11, 21, 31))
        self.assertEqual(config.fd_order, 2)
        self.assertEqual(config.kpar_points, 41)
        self.assertEqual(config.kpar_max_A_inv, 0.2)
        self.assertEqual(config.candidate_window_eV, oracle.CANDIDATE_WINDOW_EV)
        self.assertEqual(config.potential_bounds_eV, (-0.5, 0.5))
        x, y = oracle.cell_center_coordinates(3, 55.0, 55.0)
        np.testing.assert_allclose(x, [-55.0 / 3.0, 0.0, 55.0 / 3.0])
        np.testing.assert_allclose(y, x)

    def test_kpar_bound_defaults_only_when_absent_and_rejects_explicit_widening(self) -> None:
        self.assertEqual(oracle.WireSPConfig().kpar_max_A_inv, 0.2)
        self.assertEqual(oracle.WireSPConfig(kpar_max_A_inv=None).kpar_max_A_inv, 0.2)
        with self.assertRaisesRegex(ValueError, r"in \(0, 0.2\]"):
            oracle.WireSPConfig(kpar_max_A_inv=0.2000001)

    def test_diagnostic_reader_round_trips_configured_kpar_maximum(self) -> None:
        payload = self._diagnostic_payload()
        configured_maximum = 0.1
        payload["configuration"]["kpar_max_A_inv"] = configured_maximum
        payload["sc_controls"]["kpar_max_A_inv"] = configured_maximum
        payload["provenance"]["configuration_hash"] = oracle._sha256(payload["configuration"])
        expected_kpoints = np.linspace(0.0, configured_maximum, 3).tolist()
        payload["preflight_window"]["grids"]["3"]["kpar_values_A_inv"] = expected_kpoints
        for row, kpar in zip(payload["grids"][0]["selected_states"], expected_kpoints):
            row["kpar_A_inv"] = kpar
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "wire_sp_oracle_v1.json"
            path.write_text(json.dumps(payload), encoding="utf-8")
            loaded = oracle.read_result(
                path, expected_grid_sizes=(3,), diagnostic=True, require_converged=False
            )
        self.assertEqual(loaded["configuration"]["kpar_max_A_inv"], configured_maximum)

    def test_canonical_validation_requires_exact_kpar_points(self) -> None:
        configuration = oracle.WireSPConfig().as_dict()
        configuration["kpar_points"] = 39
        with self.assertRaisesRegex(ValueError, "kpar_points=41"):
            oracle._validate_configuration(configuration, (11, 21, 31), diagnostic=False)

        payload = self._diagnostic_payload()
        payload["evidence_mode"] = "canonical"
        payload["configuration"]["grid_sizes"] = [11, 21, 31]
        payload["configuration"]["kpar_points"] = 39
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "wire_sp_oracle_v1.json"
            path.write_text(json.dumps(payload), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "kpar_points=41"):
                oracle.read_result(path, expected_grid_sizes=(11, 21, 31))

    def test_reader_recomputes_and_rejects_boundary_observation(self) -> None:
        payload = self._diagnostic_payload()
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "wire_sp_oracle_v1.json"
            payload["grids"][0]["boundary_max_eV"] = -0.1
            path.write_text(json.dumps(payload), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "boundary maximum"):
                oracle.read_result(path, expected_grid_sizes=(3,), diagnostic=True, require_converged=False)

            payload["grids"][0]["potential_eV"][0][0] = 0.1
            payload["grids"][0]["maximum_potential_eV"] = 0.1
            payload["grids"][0]["boundary_max_eV"] = 0.1
            path.write_text(json.dumps(payload), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "Dirichlet boundary"):
                oracle.read_result(path, expected_grid_sizes=(3,), diagnostic=True, require_converged=False)

    def test_reader_requires_complete_return_state_and_manifold_classification(self) -> None:
        payload = self._diagnostic_payload()
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "wire_sp_oracle_v1.json"
            payload["grids"][0]["returned_state_status"] = "partial"
            path.write_text(json.dumps(payload), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "returned-state"):
                oracle.read_result(path, expected_grid_sizes=(3,), diagnostic=True, require_converged=False)

            payload["grids"][0]["returned_state_status"] = "complete"
            payload["grids"][0]["manifold_classification"] = "ambiguous"
            path.write_text(json.dumps(payload), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "manifold"):
                oracle.read_result(path, expected_grid_sizes=(3,), diagnostic=True, require_converged=False)

    def test_reader_requires_gamma_language_and_normalized_selected_weights(self) -> None:
        payload = self._diagnostic_payload()
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "wire_sp_oracle_v1.json"
            payload["grids"][0]["kramers_language"] = "not-used"
            path.write_text(json.dumps(payload), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "kramers"):
                oracle.read_result(path, expected_grid_sizes=(3,), diagnostic=True, require_converged=False)

            payload = self._diagnostic_payload()
            payload["grids"][0]["selected_states"][0]["cb_weights"][0] = 0.7
            path.write_text(json.dumps(payload), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "sum"):
                oracle.read_result(path, expected_grid_sizes=(3,), diagnostic=True, require_converged=False)

    def test_reader_requires_one_record_per_grid_without_duplicates(self) -> None:
        payload = self._diagnostic_payload()
        payload["grids"].append(dict(payload["grids"][0]))
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "wire_sp_oracle_v1.json"
            path.write_text(json.dumps(payload), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "exactly one"):
                oracle.read_result(path, expected_grid_sizes=(3,), diagnostic=True, require_converged=False)

    def test_diis_warmup_stores_input_potentials_before_transition(self) -> None:
        history: list[np.ndarray] = []
        residuals: list[np.ndarray] = []
        mix = oracle._diis_mix
        np.testing.assert_allclose(
            mix(np.array([0.0, 0.0]), np.array([1.0, 0.0]), history, residuals,
                alpha=0.5, maximum_history=2, iteration=1), [0.5, 0.0]
        )
        np.testing.assert_allclose(history[0], [0.0, 0.0])
        np.testing.assert_allclose(
            mix(np.array([0.5, 0.0]), np.array([0.5, 1.0]), history, residuals,
                alpha=0.5, maximum_history=2, iteration=2), [0.5, 0.5]
        )
        np.testing.assert_allclose(history[1], [0.5, 0.0])
        mixed = mix(
            np.array([0.5, 0.5]), np.array([1.5, 1.0]), history, residuals,
            alpha=0.5, maximum_history=2, iteration=3,
        )
        np.testing.assert_allclose(mixed, [0.375, 0.25])
        np.testing.assert_allclose(history, [[0.5, 0.0], [0.5, 0.5]])

    def test_diis_svd_matches_well_conditioned_constrained_pulay(self) -> None:
        history = [np.array([0.0, 0.0]), np.array([1.0, 0.0])]
        residuals = [np.array([1.0, 0.0]), np.array([0.0, 1.0])]
        diagnostics: dict[str, object] = {}
        mixed = oracle._diis_mix(
            np.array([2.0, 2.0]), np.array([3.0, 4.0]), history, residuals,
            alpha=0.2, maximum_history=2, iteration=3,
            diagnostics=diagnostics,
        )
        np.testing.assert_allclose(mixed, [1.7, 1.6], rtol=0.0, atol=1.0e-14)
        self.assertEqual(diagnostics["mode"], "svd")
        self.assertIsInstance(diagnostics["coefficient_norm"], float)
        self.assertIsInstance(diagnostics["objective"], float)

    def test_diis_diagnostics_identify_linear_fallback(self) -> None:
        diagnostics: dict[str, object] = {}
        mixed = oracle._diis_mix(
            np.array([2.0, 3.0]), np.array([4.0, 7.0]),
            [np.array([1.0, 0.0]), np.array([0.0, 1.0])],
            [np.array([np.nan, 0.0]), np.array([0.0, 1.0])],
            alpha=0.25, maximum_history=2, iteration=3,
            diagnostics=diagnostics,
        )
        np.testing.assert_allclose(mixed, [2.5, 4.0])
        self.assertEqual(diagnostics["mode"], "linear-fallback")
        self.assertIsNone(diagnostics["coefficient_norm"])
        self.assertIsNone(diagnostics["objective"])

    def test_diis_svd_accepts_bounded_exact_collinear_acceleration(self) -> None:
        history = [np.array([0.0, 0.0]), np.array([1.0, 0.0])]
        residuals = [np.array([1.0, 0.0]), np.array([0.5, 0.0])]
        coefficients = oracle._diis_coefficients(residuals, maximum_history=2)
        np.testing.assert_allclose(coefficients, [-1.0, 2.0], rtol=0.0, atol=1.0e-14)
        self.assertLessEqual(np.linalg.norm(coefficients), 4.0)
        mixed = oracle._diis_mix(
            np.array([1.0, 1.0]), np.array([2.0, 2.0]), history, residuals,
            alpha=0.3, maximum_history=2, iteration=3,
        )
        np.testing.assert_allclose(mixed, [1.3, 0.7], rtol=0.0, atol=1.0e-14)
        self.assertEqual(sum(residuals[-1]), 2.0)

    def test_diis_svd_accelerates_near_collinear_history7(self) -> None:
        residuals = [
            np.array([0.7 ** index, 1.0e-12 * (index + 1)])
            for index in range(7)
        ]
        coefficients = oracle._diis_coefficients(residuals, maximum_history=7)
        self.assertIsNotNone(coefficients)
        assert coefficients is not None
        matrix = np.column_stack(residuals)
        baseline = matrix @ np.full(7, 1.0 / 7.0)
        accelerated = matrix @ coefficients
        self.assertTrue(np.all(np.isfinite(coefficients)))
        self.assertAlmostEqual(float(np.sum(coefficients)), 1.0, places=12)
        self.assertLessEqual(np.linalg.norm(coefficients), 14.0)
        self.assertLess(np.linalg.norm(accelerated), np.linalg.norm(baseline))

    def test_diis_svd_bounds_unconstrained_collinear_solution(self) -> None:
        residuals = [
            np.array([1.0 + 0.001 * index, 0.2 + 0.001 * index])
            for index in range(7)
        ]
        matrix = np.column_stack(residuals)
        c0 = np.full(7, 1.0 / 7.0)
        _, _, basis_rows = np.linalg.svd(np.ones((1, 7)), full_matrices=True)
        nullspace = basis_rows[1:, :].T
        left, singular_values, right = np.linalg.svd(matrix @ nullspace, full_matrices=False)
        rank = int(np.count_nonzero(singular_values > singular_values[0] * oracle.DIIS_SVD_RCOND))
        unconstrained = c0 + nullspace @ (
            right[:rank, :].T @ (
                (left[:, :rank].T @ -(matrix @ c0)) / singular_values[:rank]
            )
        )
        bounded = oracle._diis_coefficients(residuals, maximum_history=7)
        self.assertGreater(np.linalg.norm(unconstrained), 14.0)
        self.assertIsNotNone(bounded)
        assert bounded is not None
        np.testing.assert_array_equal(
            bounded, oracle._diis_coefficients(residuals, maximum_history=7)
        )
        self.assertLessEqual(np.linalg.norm(bounded), 14.0)
        self.assertAlmostEqual(float(np.sum(bounded)), 1.0, places=12)
        self.assertLess(np.linalg.norm(matrix @ bounded), np.linalg.norm(matrix @ c0))

    def test_diis_svd_falls_back_deterministically_for_invalid_history(self) -> None:
        for bad in (
            [np.array([0.0, 0.0]), np.array([0.0, 0.0])],
            [np.array([np.nan, 0.0]), np.array([0.0, 1.0])],
        ):
            with self.subTest(bad=bad):
                history = [np.array([1.0, 0.0]), np.array([0.0, 1.0])]
                residuals = [np.array(value, copy=True) for value in bad]
                mixed = oracle._diis_mix(
                    np.array([2.0, 3.0]), np.array([4.0, 7.0]), history, residuals,
                    alpha=0.25, maximum_history=2, iteration=3,
                )
                np.testing.assert_allclose(mixed, [2.5, 4.0])

    def test_diis_svd_is_deterministic_and_preserves_history_invariants(self) -> None:
        def run() -> tuple[np.ndarray, list[np.ndarray], list[np.ndarray]]:
            history = [np.array([0.0, 0.0]), np.array([1.0, 0.0])]
            residuals = [np.array([1.0, 0.0]), np.array([0.0, 1.0])]
            mixed = oracle._diis_mix(
                np.array([2.0, 2.0]), np.array([3.0, 4.0]), history, residuals,
                alpha=0.2, maximum_history=2, iteration=3,
            )
            return mixed, history, residuals

        first = run()
        second = run()
        np.testing.assert_array_equal(first[0], second[0])
        np.testing.assert_array_equal(first[1], second[1])
        np.testing.assert_array_equal(first[2], second[2])
        np.testing.assert_allclose(first[1], [[1.0, 0.0], [2.0, 2.0]])
        np.testing.assert_allclose(first[2], [[0.0, 1.0], [1.0, 2.0]])

    def test_fd_dirichlet_operators_and_poisson_zero_source(self) -> None:
        d2 = oracle.dirichlet_second_derivative(3, 5.0)
        d1 = oracle.dirichlet_first_derivative(3, 5.0)
        np.testing.assert_allclose(d2, d2.T)
        np.testing.assert_allclose(np.diag(d2), [-3.0 / 25.0, -2.0 / 25.0, -3.0 / 25.0])
        np.testing.assert_allclose(d1[0], [0.1, 0.1, 0.0])
        np.testing.assert_allclose(d1[-1], [0.0, -0.1, -0.1])
        np.testing.assert_allclose(d1[1], [-0.1, 0.0, 0.1])
        np.testing.assert_allclose(
            oracle.solve_poisson_2d(np.zeros((3, 3)), 5.0, 5.0, 12.9), 0.0
        )

    def test_wire_terms_use_full_standard_eight_band_topology(self) -> None:
        terms = oracle.wire_kp_terms(3, 0.1)
        self.assertEqual(
            set(terms), {"Q", "T", "S", "SC", "R", "RC", "PP", "PM", "PZ", "A"}
        )
        for key, value in terms.items():
            self.assertEqual(value.shape, (9, 9), key)
            self.assertTrue(np.all(np.isfinite(value)), key)
        self.assertGreater(float(np.linalg.norm(terms["S"])), 0.0)
        self.assertGreater(float(np.linalg.norm(terms["R"])), 0.0)
        self.assertGreater(float(np.linalg.norm(terms["PP"])), 0.0)
        self.assertAlmostEqual(oracle.MATERIAL["gamma3"], 2.93)

    def test_wire_kp_terms_reuses_cached_spatial_operators(self) -> None:
        oracle._wire_spatial_operators.cache_clear()
        with patch.object(
            oracle, "dirichlet_second_derivative",
            wraps=oracle.dirichlet_second_derivative,
        ) as second_derivative, patch.object(
            oracle, "dirichlet_first_derivative",
            wraps=oracle.dirichlet_first_derivative,
        ) as first_derivative:
            oracle.wire_kp_terms(3, 0.0)
            oracle.wire_kp_terms(3, 0.1)
        self.assertEqual(second_derivative.call_count, 2)
        self.assertEqual(first_derivative.call_count, 2)

    def test_wire_r_mixed_derivative_sign_matches_canonical_bulk_substitution(self) -> None:
        """The independent dense and CSR oracles must use R's canonical Dxy sign."""
        grid_size, kpar = 3, 0.1
        spacing = 55.0 / grid_size
        g3 = oracle.MATERIAL["gamma3"] * oracle.CONST_EVA2

        # For the known 3-point boundary stencil, (D_y D_x)[0, 4] is
        # (1/(2h))**2.  Bulk R with kx,ky -> -i Dx,Dy is
        # sqrt(3) * [g2(D2x-D2y) - 2i*g3*Dxy - g2*kz**2].
        expected_mixed_entry = -2j * np.sqrt(3.0) * g3 / (4.0 * spacing**2)
        dense_r = oracle.wire_kp_terms(grid_size, kpar)["R"]
        sparse_r = oracle._sparse_wire_kp_terms(
            grid_size, kpar, oracle.WireSPConfig(grid_sizes=(grid_size,))
        )["R"].toarray()

        np.testing.assert_allclose(dense_r[0, 4], expected_mixed_entry, rtol=0.0, atol=1.0e-14)
        np.testing.assert_allclose(sparse_r[0, 4], expected_mixed_entry, rtol=0.0, atol=1.0e-14)
        np.testing.assert_allclose(sparse_r, dense_r, rtol=0.0, atol=2.0e-11)

    def test_runtime_fragments_are_atomic_hashed_and_resumable(self) -> None:
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "grid_3_iteration_1_k_001.npz"
            metadata = {"grid_size": 3, "iteration": 1, "k_index": 1}
            arrays = {
                "energies": np.array([-1.0, 1.0]),
                "vectors": np.eye(2, dtype=complex),
            }
            digest = oracle._write_runtime_fragment(path, metadata, arrays)
            loaded_metadata, loaded_arrays = oracle._read_runtime_fragment(
                path, expected_digest=digest
            )
            self.assertEqual(loaded_metadata, metadata)
            np.testing.assert_array_equal(loaded_arrays["energies"], arrays["energies"])
            np.testing.assert_array_equal(loaded_arrays["vectors"], arrays["vectors"])
            path.write_bytes(path.read_bytes() + b"tampered")
            with self.assertRaisesRegex(ValueError, "digest"):
                oracle._read_runtime_fragment(path, expected_digest=digest)

    def test_nonuniform_runtime_potentials_never_reuse_spectra(self) -> None:
        config = oracle.WireSPConfig(
            grid_sizes=(3,), kpar_points=3, max_iterations=2, tolerance_eV=1.0e-30
        )
        vectors = np.eye(8 * 3 * 3, 12, dtype=complex)
        candidates = [
            oracle.Candidate(
                -1.0 + 0.01 * index if index < 8 else 1.0 + 0.01 * index,
                0.0 if index < 8 else 1.0,
                1.0 if index < 8 else 0.0,
                index + 1,
                vectors[:, index],
                "vb" if index < 8 else "cb",
            )
            for index in range(12)
        ]
        potentials: list[np.ndarray] = []
        target = np.zeros((3, 3), dtype=float)
        target[1, 1] = 0.1

        def capture_spectrum(
            grid_size: int, kpar: float, potential: np.ndarray,
            candidate_config: oracle.WireSPConfig, *, backend: str,
        ) -> tuple[list[oracle.Candidate], list[oracle.Candidate]]:
            del grid_size, kpar, candidate_config, backend
            potentials.append(np.array(potential, copy=True))
            return list(candidates), list(candidates)

        charge = {
            "electron_cm3": np.zeros((3, 3), dtype=float),
            "hole_cm3": np.zeros((3, 3), dtype=float),
            "line_charge_cm1": 0.0,
        }
        with patch.object(oracle, "_spectrum_at", side_effect=capture_spectrum), \
                patch.object(oracle, "find_charge_neutral_mu", return_value=0.0), \
                patch.object(oracle, "integrate_charge_density", return_value=charge), \
                patch.object(oracle, "solve_poisson_2d", return_value=target), \
                patch.object(oracle, "poisson_residual", return_value=0.0):
            oracle._grid_record(config, 3, 32, backend="numpy")
        self.assertGreater(len(potentials), config.kpar_points)
        self.assertTrue(any(not np.allclose(value, potentials[0]) for value in potentials))
        self.assertTrue(any(not np.allclose(value, value.flat[0]) for value in potentials))

    def test_canonical_run_can_create_missing_preflight_atomically(self) -> None:
        config = oracle.WireSPConfig()
        results = [
            oracle.PreflightResult(
                grid_size=grid_size,
                offsets_eV=config.preflight_offsets_eV,
                kpar_values_A_inv=tuple(float(value) for value in config.kpar_values),
                returned_counts=(12,) * (3 * config.kpar_points),
                manifold_counts=((4, 8),) * (3 * config.kpar_points),
            )
            for grid_size in config.grid_sizes
        ]
        stub_record = {
            "converged": True,
            "grid_size": 11,
        }
        with tempfile.TemporaryDirectory() as temp, patch.object(
            oracle, "run_preflight_set", return_value=results
        ) as preflight, patch.object(
            oracle, "_grid_record", return_value=stub_record
        ):
            path = Path(temp) / "wire_sp_preflight_v2.json"
            result = oracle.run_oracle(
                config, diagnostic=False, allow_expensive_canonical=True,
                eigensolver="scipy", preflight_record_path=path,
            )
            self.assertTrue(path.is_file())
            self.assertEqual(
                result["provenance"]["preflight_backend"], oracle.PREFLIGHT_BACKEND_ID
            )
            self.assertEqual(
                result["provenance"]["runtime_backend"], oracle.RUNTIME_BACKEND_ID
            )
            self.assertEqual(
                result["provenance"]["ritz_order_policy"], oracle.RITZ_ORDER_POLICY_ID
            )
            self.assertEqual(
                result["solver"]["eigensolve"], "SciPy sparse Hermitian eigsh (shift-invert)"
            )
        preflight.assert_called_once()

    def test_runtime_execution_plan_bounds_concurrency_by_dense_grid_size(self) -> None:
        small = oracle.runtime_execution_plan(21, 41)
        large = oracle.runtime_execution_plan(31, 41)
        self.assertEqual(small["workers"], 1)
        self.assertEqual(small["blas_threads"], 1)
        self.assertEqual(large["workers"], 1)
        self.assertEqual(large["blas_threads"], 1)

    def test_runtime_execution_plan_caps_workers_by_remaining_points_and_safe_memory(self) -> None:
        per_worker = 4 * 1024**3
        plan = oracle.runtime_execution_plan(
            21, 41, requested_workers=16, remaining_kpoints=10,
            measured_peak_rss_bytes=per_worker,
            available_memory_bytes=oracle.RUNTIME_MEMORY_RESERVE_BYTES + 2 * int(
                oracle.RUNTIME_MEMORY_SAFETY_FACTOR * per_worker
            ),
        )
        self.assertEqual(plan["workers"], 2)
        self.assertEqual(plan["mode"], "isolated-process-csr")
        self.assertEqual(plan["blas_threads"], 1)
        self.assertEqual(plan["measured_peak_rss_bytes"], per_worker)

    def test_runtime_execution_plan_requires_measured_rss_for_parallel_workers(self) -> None:
        with self.assertRaisesRegex(ValueError, "measured RSS is required"):
            oracle.runtime_execution_plan(21, 41, requested_workers=2)

    def test_runtime_execution_plan_rejects_rss_below_historical_peak(self) -> None:
        with self.assertRaisesRegex(ValueError, "historical peak"):
            oracle.runtime_execution_plan(
                21, 41, requested_workers=2,
                measured_peak_rss_bytes=oracle.RUNTIME_OBSERVED_PEAK_RSS_BYTES - 1,
            )

    def test_runtime_resume_rejects_stale_underreported_peak_rss(self) -> None:
        config = oracle.WireSPConfig(grid_sizes=(3,), kpar_points=3, max_iterations=1)
        with tempfile.TemporaryDirectory() as temp:
            checkpoint = Path(temp)
            oracle._write_json_atomic(
                oracle._runtime_progress_path(checkpoint, 3),
                oracle._runtime_progress_payload(
                    config, 3, 1, np.zeros((3, 3)), [], [], {}, runtime_backend="sparse",
                    runtime_execution={
                        "workers": 2,
                        "measured_peak_rss_bytes": oracle.RUNTIME_OBSERVED_PEAK_RSS_BYTES - 1,
                    },
                ),
            )
            with self.assertRaisesRegex(ValueError, "historical peak"):
                oracle._grid_record(
                    config, 3, 32, backend="scipy", runtime_backend="sparse",
                    checkpoint_dir=checkpoint,
                )

    def test_runtime_spectrum_batch_serial_and_pool_have_same_indexed_results(self) -> None:
        config = oracle.WireSPConfig(grid_sizes=(3,), kpar_points=3)
        pair = ([], [])

        class ImmediateFuture:
            def __init__(self, value: object) -> None:
                self.value = value

            def result(self) -> object:
                return self.value

        class ImmediateExecutor:
            def __init__(self, *, max_workers: int, **kwargs: object) -> None:
                del max_workers, kwargs

            def submit(self, function: object, *args: object, **kwargs: object) -> ImmediateFuture:
                return ImmediateFuture(function(*args, **kwargs))

            def shutdown(self, **kwargs: object) -> None:
                del kwargs

        common = dict(
            kpoints=config.kpar_values, grid_size=3, potential=np.zeros((3, 3)),
            config=config, backend="scipy", runtime_backend="sparse", capacity=32,
            iteration=1,
        )
        with patch.object(oracle, "_run_runtime_spectrum", return_value=pair):
            serial, _ = oracle._runtime_spectrum_batch([2, 0], workers=1, **common)
        with patch.object(oracle, "_runtime_process_pool", ImmediateExecutor), \
                patch.object(oracle, "_run_runtime_spectrum", return_value=pair):
            pooled, _ = oracle._runtime_spectrum_batch([2, 0], workers=2, **common)
        self.assertEqual(list(serial), [0, 2])
        self.assertEqual(list(pooled), [0, 2])
        self.assertEqual(serial, pooled)

    def test_runtime_spectrum_batch_submit_failure_shuts_down_pool(self) -> None:
        config = oracle.WireSPConfig(grid_sizes=(3,), kpar_points=3)

        class FailingExecutor:
            shutdown_called = False

            def __init__(self, *, max_workers: int, **kwargs: object) -> None:
                del max_workers, kwargs

            def submit(self, *args: object, **kwargs: object) -> object:
                del args, kwargs
                raise RuntimeError("synthetic submit failure")

            def shutdown(self, **kwargs: object) -> None:
                del kwargs
                type(self).shutdown_called = True

        with patch.object(oracle, "_runtime_process_pool", FailingExecutor), \
                self.assertRaisesRegex(RuntimeError, "synthetic submit failure"):
            oracle._runtime_spectrum_batch(
                [0], config.kpar_values, 3, np.zeros((3, 3)), config,
                backend="scipy", runtime_backend="sparse", capacity=32,
                iteration=1, workers=2,
            )
        self.assertTrue(FailingExecutor.shutdown_called)

    def test_corrupt_runtime_fragment_is_normalized_to_value_error(self) -> None:
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "corrupt.npz"
            path.write_bytes(b"not a zip archive")
            with self.assertRaisesRegex(ValueError, "malformed"):
                oracle._read_runtime_fragment(path, expected_digest=oracle._file_sha256(path))

    def test_runtime_resume_rejects_mismatched_or_oversized_mixer_histories(self) -> None:
        config = oracle.WireSPConfig(grid_sizes=(3,), kpar_points=3, max_iterations=1)
        cases = (([np.zeros((3, 3))], [], "history and residual"),
                 ([np.zeros((3, 3))] * (config.diis_history + 1),
                  [np.zeros((3, 3))] * (config.diis_history + 1), "diis_history"))
        for history, residuals, message in cases:
            with self.subTest(message=message), tempfile.TemporaryDirectory() as temp:
                oracle._write_json_atomic(
                    oracle._runtime_progress_path(Path(temp), 3),
                    oracle._runtime_progress_payload(
                        config, 3, 1, np.zeros((3, 3)), history, residuals, {},
                        runtime_backend="sparse",
                    ),
                )
                with self.assertRaisesRegex(ValueError, message):
                    oracle._grid_record(
                        config, 3, 32, backend="scipy", runtime_backend="sparse",
                        checkpoint_dir=Path(temp),
                    )

    def test_runtime_spectrum_job_reports_deterministic_index_and_metrics(self) -> None:
        config = oracle.WireSPConfig(grid_sizes=(3,), kpar_points=3)
        pair = ([], [])
        with patch.object(oracle, "_run_runtime_spectrum", return_value=pair), \
                patch.object(oracle, "_peak_rss_bytes", return_value=1234), \
                patch.object(oracle.time, "perf_counter", side_effect=(1.0, 1.25)):
            index, returned, metrics = oracle._runtime_spectrum_job(
                2, 3, 0.1, np.zeros((3, 3)), config,
                backend="scipy", runtime_backend="sparse", capacity=32, iteration=4,
            )
        self.assertEqual(index, 2)
        self.assertIs(returned, pair)
        self.assertEqual(metrics, {"k_index": 2, "wall_time_s": 0.25, "peak_rss_bytes": 1234})

    def test_runtime_checkpoint_lock_rejects_concurrent_writer(self) -> None:
        with tempfile.TemporaryDirectory() as temp:
            checkpoint = Path(temp)
            with oracle._runtime_checkpoint_lock(checkpoint):
                with self.assertRaisesRegex(ValueError, "already active"):
                    with oracle._runtime_checkpoint_lock(checkpoint):
                        pass

    def test_isolated_runtime_merge_is_k_ordered_and_shuts_down_cleanly(self) -> None:
        config = oracle.WireSPConfig(grid_sizes=(3,), kpar_points=3, max_iterations=1)
        vectors = np.eye(8 * 3 * 3, 12, dtype=complex)
        candidates = [
            oracle.Candidate(
                -1.0 + 0.01 * index if index < 8 else 1.0 + 0.01 * index,
                0.0 if index < 8 else 1.0, 1.0 if index < 8 else 0.0,
                index + 1, vectors[:, index], "vb" if index < 8 else "cb",
            ) for index in range(12)
        ]
        charge = {
            "electron_cm3": np.zeros((3, 3), dtype=float),
            "hole_cm3": np.zeros((3, 3), dtype=float), "line_charge_cm1": 0.0,
        }
        calls: list[int] = []

        def sparse_spectrum(grid_size: int, kpar: float, potential: np.ndarray,
                            candidate_config: oracle.WireSPConfig, *, backend: str,
                            capacity: int, iteration: int) -> tuple[list[oracle.Candidate], list[oracle.Candidate]]:
            del grid_size, potential, candidate_config, backend, capacity, iteration
            calls.append(int(round(kpar * 1000.0)))
            return list(candidates), list(candidates)

        class ImmediateFuture:
            def __init__(self, value: object) -> None:
                self.value = value

            def result(self) -> object:
                return self.value

        class FakeExecutor:
            submitted: list[int] = []
            shutdown_args: tuple[object, ...] | None = None

            def __init__(self, *, max_workers: int, **kwargs: object) -> None:
                self.max_workers = max_workers
                del kwargs

            def submit(self, function: object, index: int, *args: object, **kwargs: object) -> ImmediateFuture:
                self.submitted.append(index)
                return ImmediateFuture(function(index, *args, **kwargs))

            def shutdown(self, **kwargs: object) -> None:
                type(self).shutdown_args = tuple(kwargs[key] for key in ("wait", "cancel_futures"))

        target = np.zeros((3, 3), dtype=float)
        target[1, 1] = 0.1
        with tempfile.TemporaryDirectory() as temp, patch.object(oracle, "ProcessPoolExecutor", FakeExecutor), \
                patch.object(oracle, "_sparse_spectrum_at", side_effect=sparse_spectrum), \
                patch.object(oracle, "find_charge_neutral_mu", return_value=0.0), \
                patch.object(oracle, "integrate_charge_density", return_value=charge), \
                patch.object(oracle, "solve_poisson_2d", return_value=target), \
                patch.object(oracle, "poisson_residual", return_value=0.0):
            oracle._grid_record(
                config, 3, 32, backend="scipy", runtime_backend="sparse", runtime_workers=2,
                measured_peak_rss_bytes=oracle.RUNTIME_OBSERVED_PEAK_RSS_BYTES,
                checkpoint_dir=Path(temp),
            )
            progress = json.loads(
                (Path(temp) / "grid_3.progress.json").read_text(encoding="utf-8")
            )
        self.assertEqual(FakeExecutor.submitted, [0, 1, 2, 0, 1, 2])
        self.assertEqual(FakeExecutor.shutdown_args, (True, True))
        self.assertEqual(calls[:3], [0, 100, 200])
        self.assertEqual(progress["runtime_execution"]["stage"], "final-spectrum")
        self.assertEqual(progress["runtime_execution"]["workers"], 2)
        self.assertEqual(progress["runtime_execution"]["observed_kpoints"], 3)

    def test_isolated_runtime_failure_cleans_up_pool_without_publishing_fragment(self) -> None:
        config = oracle.WireSPConfig(grid_sizes=(3,), kpar_points=3, max_iterations=1)

        class FailedFuture:
            def result(self) -> object:
                raise ValueError("synthetic worker failure")

        class FailingExecutor:
            shutdown_args: tuple[object, ...] | None = None

            def __init__(self, *, max_workers: int, **kwargs: object) -> None:
                self.max_workers = max_workers
                del kwargs

            def submit(self, function: object, *args: object, **kwargs: object) -> FailedFuture:
                del function, args, kwargs
                return FailedFuture()

            def shutdown(self, **kwargs: object) -> None:
                type(self).shutdown_args = tuple(kwargs[key] for key in ("wait", "cancel_futures"))

        with patch.object(oracle, "ProcessPoolExecutor", FailingExecutor), \
                self.assertRaisesRegex(ValueError, "candidate-selection"):
            oracle._grid_record(
                config, 3, 32, backend="scipy", runtime_backend="sparse", runtime_workers=2,
                measured_peak_rss_bytes=oracle.RUNTIME_OBSERVED_PEAK_RSS_BYTES,
            )
        self.assertEqual(FailingExecutor.shutdown_args, (True, True))

    def test_private_csr_assembler_matches_dense_and_has_sorted_nonzero_structure(self) -> None:
        config = oracle.WireSPConfig(grid_sizes=(3,), kpar_points=3)
        potential = np.zeros((3, 3), dtype=float)
        potential[1, 1] = 0.125
        dense = oracle.assemble_hamiltonian(3, 0.1, potential, config)
        sparse = oracle._assemble_sparse_hamiltonian(3, 0.1, potential, config)
        self.assertEqual(sparse.format, "csr")
        self.assertTrue(sparse.has_sorted_indices)
        self.assertTrue(np.all(np.isfinite(sparse.data)))
        self.assertTrue(np.all(sparse.data != 0.0))
        np.testing.assert_allclose(sparse.toarray(), dense, rtol=0.0, atol=2.0e-11)

    def test_sparse_eigensolve_uses_shift_invert_and_exact_inclusive_filter(self) -> None:
        scipy_sparse = oracle._load_scipy_sparse()
        matrix = scipy_sparse.diags(np.arange(-2.0, 6.0), format="csr")
        calls: list[dict[str, object]] = []

        def fake_eigsh(matrix_arg: object, **kwargs: object) -> tuple[np.ndarray, np.ndarray]:
            calls.append(kwargs)
            values = np.array([-2.0, -1.0, 0.0, 1.0, 2.0])
            vectors = np.eye(8, 5, dtype=complex)
            return values, vectors

        with patch.object(
            oracle, "_load_scipy_sparse_linalg",
            return_value=SimpleNamespace(eigsh=fake_eigsh),
        ):
            values, vectors = oracle._sparse_eigensolve(
                matrix, (-1.5, 1.5), k=5, context="spot"
            )
        np.testing.assert_array_equal(values, [-1.0, 0.0, 1.0])
        self.assertEqual(vectors.shape, (8, 3))
        self.assertEqual(calls[0]["k"], 5)
        self.assertEqual(calls[0]["which"], "LM")
        self.assertEqual(calls[0]["return_eigenvectors"], True)
        self.assertEqual(calls[0]["sigma"], np.nextafter(0.0, 1.5))

    def test_sparse_eigensolve_rejects_incomplete_and_endpoint_uncertain_results(self) -> None:
        scipy_sparse = oracle._load_scipy_sparse()
        matrix = scipy_sparse.diags(np.arange(-2.0, 6.0), format="csr")

        def incomplete(*args: object, **kwargs: object) -> tuple[np.ndarray, np.ndarray]:
            del args, kwargs
            return np.array([-0.5, -0.25, 0.0, 0.25, 0.5]), np.eye(8, 5, dtype=complex)

        with patch.object(
            oracle, "_load_scipy_sparse_linalg", return_value=SimpleNamespace(eigsh=incomplete),
        ), self.assertRaisesRegex(ValueError, "completeness"):
            oracle._sparse_eigensolve(
                scipy_sparse.diags([-0.5, -0.25, 0.0, 0.25, 0.5, 2.0, 3.0, 4.0], format="csr"),
                (-1.0, 1.0), k=5, context="grid=3"
            )

        def endpoint(*args: object, **kwargs: object) -> tuple[np.ndarray, np.ndarray]:
            del args, kwargs
            return np.array([-2.0, -1.0, 0.0, 1.0, 2.0]), np.eye(8, 5, dtype=complex)

        with patch.object(
            oracle, "_load_scipy_sparse_linalg", return_value=SimpleNamespace(eigsh=endpoint),
        ), self.assertRaisesRegex(ValueError, "endpoint"):
            oracle._sparse_eigensolve(matrix, (-1.0, 1.0), k=5, context="grid=3")

    def test_sparse_eigensolve_stably_sorts_permuted_raw_ritz_pairs(self) -> None:
        scipy_sparse = oracle._load_scipy_sparse()
        matrix = scipy_sparse.diags(np.arange(-2.0, 6.0), format="csr")
        values = np.array([-2.0, -1.0, 0.0, 1.0, 2.0])
        basis = np.eye(8, 5, dtype=complex)
        mixing = np.array(
            [[1.0, 0.2, 0.0, 0.0, 0.0],
             [0.0, 1.0, 0.3, 0.0, 0.0],
             [0.0, 0.0, 1.0, 0.4, 0.0],
             [0.0, 0.0, 0.0, 1.0, 0.5],
             [0.1, 0.0, 0.0, 0.0, 1.0]], dtype=complex
        )
        vectors = basis @ mixing
        permutation = np.array([2, 0, 4, 1, 3])

        def solve(raw_values: np.ndarray, raw_vectors: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
            with patch.object(
                oracle, "_load_scipy_sparse_linalg",
                return_value=SimpleNamespace(
                    eigsh=lambda *args, **kwargs: (raw_values, raw_vectors)
                ),
            ):
                return oracle._sparse_eigensolve(
                    matrix, (-1.5, 1.5), k=5, context="solver=runtime"
                )

        ordered_values, ordered_vectors = solve(values, vectors)
        permuted_values, permuted_vectors = solve(values[permutation], vectors[:, permutation])
        np.testing.assert_allclose(permuted_values, ordered_values, rtol=0.0, atol=1.0e-12)
        np.testing.assert_allclose(
            permuted_vectors @ permuted_vectors.conj().T,
            ordered_vectors @ ordered_vectors.conj().T,
            rtol=0.0, atol=1.0e-12,
        )
        np.testing.assert_allclose(
            permuted_vectors.conj().T @ permuted_vectors, np.eye(3), rtol=0.0, atol=1.0e-12
        )

    def test_sparse_eigensolve_rejects_nonfinite_raw_ritz_pairs(self) -> None:
        scipy_sparse = oracle._load_scipy_sparse()
        matrix = scipy_sparse.diags(np.arange(-2.0, 6.0), format="csr")
        with patch.object(
            oracle, "_load_scipy_sparse_linalg",
            return_value=SimpleNamespace(
                eigsh=lambda *args, **kwargs: (
                    np.array([-2.0, -1.0, np.nan, 1.0, 2.0]), np.eye(8, 5, dtype=complex)
                )
            ),
        ), self.assertRaisesRegex(ValueError, "non-finite"):
            oracle._sparse_eigensolve(matrix, (-1.5, 1.5), k=5, context="solver=runtime")

    def test_sparse_eigensolve_rejects_partial_arpack_and_bad_orthogonality(self) -> None:
        scipy_sparse = oracle._load_scipy_sparse()
        matrix = scipy_sparse.diags(np.arange(-2.0, 6.0), format="csr")

        def partial(*args: object, **kwargs: object) -> None:
            del args, kwargs
            raise RuntimeError("ArpackNoConvergence: partial result")

        with patch.object(
            oracle, "_load_scipy_sparse_linalg", return_value=SimpleNamespace(eigsh=partial),
        ), self.assertRaisesRegex(ValueError, "partial Ritz"):
            oracle._sparse_eigensolve(matrix, (-1.5, 1.5), k=5, context="solver=runtime")

        def bad_orthogonality(*args: object, **kwargs: object) -> tuple[np.ndarray, np.ndarray]:
            del args, kwargs
            return np.zeros(5), np.ones((8, 5), dtype=complex) / np.sqrt(8.0)

        with patch.object(
            oracle, "_load_scipy_sparse_linalg",
            return_value=SimpleNamespace(eigsh=bad_orthogonality),
        ), self.assertRaisesRegex(ValueError, "rank"):
            oracle._sparse_eigensolve(
                scipy_sparse.csr_matrix((8, 8)), (-1.5, 1.5), k=5, context="solver=runtime"
            )

    def test_sparse_eigensolve_repairs_full_rank_ritz_subspace_without_dense_runtime_helper(self) -> None:
        scipy_sparse = oracle._load_scipy_sparse()
        matrix = scipy_sparse.diags(
            np.array([-2.0, -1.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0]), format="csr"
        )
        exact_values = np.array([-2.0, -1.0, 0.0, 1.0, 2.0])
        basis = np.eye(8, 5, dtype=complex)
        mixing = np.array(
            [[1.0, 0.2, 0.0, 0.0, 0.0],
             [0.0, 1.0, 0.3, 0.0, 0.0],
             [0.0, 0.0, 1.0, 0.4, 0.0],
             [0.0, 0.0, 0.0, 1.0, 0.5],
             [0.1, 0.0, 0.0, 0.0, 1.0]], dtype=complex
        )
        returned_vectors = basis @ mixing

        with patch.object(
            oracle, "_load_scipy_sparse_linalg",
            return_value=SimpleNamespace(
                eigsh=lambda *args, **kwargs: (exact_values, returned_vectors)
            ),
        ), patch.object(oracle, "_eigh_backend", side_effect=AssertionError("dense runtime helper")):
            values, vectors = oracle._sparse_eigensolve(
                matrix, (-1.5, 1.5), k=5, context="solver=runtime"
            )

        np.testing.assert_allclose(values, [-1.0, 0.0, 1.0], rtol=0.0, atol=1.0e-12)
        np.testing.assert_allclose(vectors.conj().T @ vectors, np.eye(3), rtol=0.0, atol=1.0e-12)
        expected_projector = basis[:, 1:4] @ basis[:, 1:4].conj().T
        np.testing.assert_allclose(
            vectors @ vectors.conj().T, expected_projector, rtol=0.0, atol=1.0e-12
        )
        np.testing.assert_allclose(
            oracle.aggregate_charge_density(vectors, np.ones(3)),
            oracle.aggregate_charge_density(basis[:, 1:4], np.ones(3)),
            rtol=0.0, atol=1.0e-12,
        )
        for column in vectors.T:
            pivot = column[np.argmax(np.abs(column))]
            self.assertGreaterEqual(float(pivot.real), 0.0)
            self.assertAlmostEqual(float(pivot.imag), 0.0, places=12)

    def test_sparse_eigensolve_rejects_full_rank_bad_ritz_subspace_after_repair(self) -> None:
        scipy_sparse = oracle._load_scipy_sparse()
        matrix = scipy_sparse.diags(
            np.array([-2.0, -1.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0]), format="csr"
        )
        vectors = np.eye(8, 5, dtype=complex)
        vectors[:, 0] = 0.0
        vectors[0, 0] = 1.0 / np.sqrt(2.0)
        vectors[5, 0] = 1.0 / np.sqrt(2.0)

        with patch.object(
            oracle, "_load_scipy_sparse_linalg",
            return_value=SimpleNamespace(
                eigsh=lambda *args, **kwargs: (
                    np.array([-2.0, -1.0, 0.0, 1.0, 2.0]), vectors
                )
            ),
        ), self.assertRaisesRegex(ValueError, "residual"):
            oracle._sparse_eigensolve(
                matrix, (-1.5, 1.5), k=5, context="solver=runtime"
            )

    def test_sparse_spot_normalizes_real_arpack_order_and_matches_dense(self) -> None:
        config = oracle.WireSPConfig(grid_sizes=(3,), kpar_points=3)
        dense_matrix = oracle.assemble_hamiltonian(3, 0.1, np.zeros((3, 3)), config)
        dense_values, dense_vectors = oracle.dense_eigensolve(
            dense_matrix, oracle.CANDIDATE_WINDOW_EV, backend="numpy"
        )
        sparse_matrix = oracle._assemble_sparse_hamiltonian(3, 0.1, np.zeros((3, 3)), config)
        raw_values, raw_vectors = oracle._load_scipy_sparse_linalg().eigsh(
            sparse_matrix, k=60,
            sigma=np.nextafter(sum(oracle.CANDIDATE_WINDOW_EV) / 2.0, oracle.CANDIDATE_WINDOW_EV[1]),
            which="LM", return_eigenvectors=True, tol=1.0e-11, maxiter=2000, mode="normal",
        )
        self.assertTrue(np.any(np.diff(raw_values) < 0.0))
        normalized_values, normalized_vectors = oracle._normalize_raw_ritz_pairs(
            raw_values, raw_vectors, dimension=72, k=60
        )
        self.assertTrue(np.all(np.diff(normalized_values) >= 0.0))
        sparse_values, sparse_vectors = oracle._sparse_eigensolve(
            sparse_matrix, oracle.CANDIDATE_WINDOW_EV, k=60, context="grid=3 spot"
        )
        self.assertEqual(sparse_values.size, dense_values.size)
        np.testing.assert_allclose(sparse_values, dense_values, rtol=0.0, atol=1.0e-7)
        self.assertEqual(sparse_vectors.shape, (72, sparse_values.size))
        np.testing.assert_allclose(
            sparse_vectors.conj().T @ sparse_vectors, np.eye(sparse_values.size), rtol=0.0, atol=1.0e-12
        )
        self.assertTrue(np.all(np.diff(sparse_values) >= 0.0))
        np.testing.assert_allclose(
            sparse_vectors @ sparse_vectors.conj().T,
            dense_vectors @ dense_vectors.conj().T,
            rtol=0.0, atol=1.0e-10,
        )
        scale = max(1.0, float(np.max(np.abs(sparse_matrix.data))))
        sparse_residual = np.max(np.abs(sparse_matrix @ sparse_vectors - sparse_vectors * sparse_values[None, :])) / scale
        dense_residual = np.max(np.abs(dense_matrix @ dense_vectors - dense_vectors * dense_values[None, :])) / scale
        self.assertLessEqual(float(sparse_residual), oracle.EIGENPAIR_TOLERANCE)
        self.assertLessEqual(float(dense_residual), oracle.EIGENPAIR_TOLERANCE)

    def test_sparse_runtime_routes_without_dense_fallback_and_uses_capacity(self) -> None:
        config = oracle.WireSPConfig(grid_sizes=(3,), kpar_points=3, max_iterations=1)
        vectors = np.eye(8 * 3 * 3, 12, dtype=complex)
        candidates = [
            oracle.Candidate(
                -1.0 + 0.01 * index if index < 8 else 1.0 + 0.01 * index,
                0.0 if index < 8 else 1.0,
                1.0 if index < 8 else 0.0,
                index + 1,
                vectors[:, index],
                "vb" if index < 8 else "cb",
            )
            for index in range(12)
        ]
        calls: list[tuple[float, np.ndarray, int]] = []

        def sparse_spectrum(
            grid_size: int, kpar: float, potential: np.ndarray,
            candidate_config: oracle.WireSPConfig, *, backend: str, capacity: int, iteration: int,
        ) -> tuple[list[oracle.Candidate], list[oracle.Candidate]]:
            del grid_size, candidate_config, backend, iteration
            calls.append((kpar, np.array(potential, copy=True), capacity))
            return list(candidates), list(candidates)

        charge = {
            "electron_cm3": np.zeros((3, 3), dtype=float),
            "hole_cm3": np.zeros((3, 3), dtype=float),
            "line_charge_cm1": 0.0,
        }
        target = np.zeros((3, 3), dtype=float)
        target[1, 1] = 0.1
        with patch.object(oracle, "_sparse_spectrum_at", side_effect=sparse_spectrum), \
                patch.object(oracle, "_spectrum_at", side_effect=AssertionError("dense fallback")), \
                patch.object(oracle, "find_charge_neutral_mu", return_value=0.0), \
                patch.object(oracle, "integrate_charge_density", return_value=charge), \
                patch.object(oracle, "solve_poisson_2d", return_value=target), \
                patch.object(oracle, "poisson_residual", return_value=0.0):
            oracle._grid_record(
                config, 3, 32, backend="scipy", runtime_backend="sparse"
            )
        self.assertEqual(len(calls), 2 * config.kpar_points)
        self.assertTrue(all(call[2] == 32 for call in calls))
        self.assertTrue(any(not np.allclose(call[1], 0.0) for call in calls))

    def test_sparse_and_preflight_backend_ids_are_separate(self) -> None:
        self.assertEqual(oracle.PREFLIGHT_BACKEND_ID, "scipy.linalg.eigh/evr")
        self.assertEqual(
            oracle.RUNTIME_BACKEND_ID, "scipy.sparse.linalg.eigsh/shift-invert"
        )

    def test_runtime_progress_binds_sparse_solver_identity(self) -> None:
        config = oracle.WireSPConfig(grid_sizes=(3,), kpar_points=3)
        payload = oracle._runtime_progress_payload(
            config, 3, 1, np.zeros((3, 3)), [], [], {}, runtime_backend="sparse"
        )
        self.assertEqual(payload["runtime_backend"], "sparse")
        self.assertEqual(payload["solver_identity"], oracle.RUNTIME_BACKEND_ID)
        self.assertEqual(payload["schema"], oracle.RUNTIME_PROGRESS_SCHEMA)
        self.assertEqual(payload["diis_algorithm"], oracle.DIIS_ALGORITHM_ID)
        self.assertEqual(payload["mixer_history"], [])
        identity = payload["backend_identity"]
        self.assertEqual(identity["backend"], "scipy")
        self.assertEqual(identity["scipy_version"], oracle._scipy_version())
        self.assertEqual(identity["runtime_solver"], oracle.RUNTIME_BACKEND_ID)
        self.assertEqual(identity["preflight_reuse"]["rule"], "H(V)=H(0)-V*I; E(V)=E(0)-V")

    def test_runtime_progress_rejects_cross_backend_identity(self) -> None:
        config = oracle.WireSPConfig(grid_sizes=(3,), kpar_points=3)
        payload = oracle._runtime_progress_payload(
            config, 3, 1, np.zeros((3, 3)), [], [], {}, runtime_backend="sparse"
        )
        identity = dict(payload["backend_identity"])
        identity["backend"] = "numpy"
        payload["backend_identity"] = identity
        with tempfile.TemporaryDirectory() as temp:
            checkpoint = Path(temp)
            oracle._write_json_atomic(oracle._runtime_progress_path(checkpoint, 3), payload)
            with self.assertRaisesRegex(ValueError, "stale or mismatched"):
                oracle._grid_record(
                    config, 3, 32, backend="scipy", runtime_backend="sparse",
                    checkpoint_dir=checkpoint,
                )

    def test_tracked_checkpoint_snapshots_are_immutable_evidence_only(self) -> None:
        root = Path(__file__).resolve().parents[1] / "regression/data/wire_sp_oracle_v2_evidence/checkpoint"
        for source in sorted(root.glob("grid_*.progress.json")):
            snapshot = json.loads(source.read_text(encoding="utf-8"))
            self.assertEqual(snapshot["schema"], "wire-sp-evidence-checkpoint-snapshot-v1")
            self.assertTrue(snapshot["evidence_only"])
            self.assertFalse(snapshot["resumable"])
            self.assertFalse(snapshot["resume_input"])
            self.assertEqual(snapshot["solver_identity"], oracle.RUNTIME_BACKEND_ID)
            self.assertEqual(
                snapshot["provenance"]["ritz_order_policy"], oracle.RITZ_ORDER_POLICY_ID
            )
            with self.subTest(grid=source.name), tempfile.TemporaryDirectory() as temp:
                checkpoint = Path(temp)
                oracle._write_json_atomic(oracle._runtime_progress_path(checkpoint, 3), snapshot)
                config = oracle.WireSPConfig(grid_sizes=(3,), kpar_points=3, max_iterations=1)
                with self.assertRaisesRegex(ValueError, "stale or mismatched"):
                    oracle._grid_record(
                        config, 3, 32, backend="scipy", runtime_backend="sparse",
                        checkpoint_dir=checkpoint,
                    )

    def test_runtime_execution_history_is_flat_bounded_and_size_safe(self) -> None:
        config = oracle.WireSPConfig(grid_sizes=(3,), kpar_points=3)
        observation = {"k_index": 0, "wall_time_s": 0.25, "peak_rss_bytes": 1234}
        nested: dict[str, object] = {
            "workers": 8,
            "blas_threads": 1,
            "mode": "isolated-process-csr",
            "worker_observations": [observation],
            "iterations": [],
        }
        for index in range(oracle.RUNTIME_EXECUTION_HISTORY_LIMIT + 7):
            nested = {
                **nested,
                "iteration_wall_time_s": 1.0,
                "iterations": [nested],
            }
        payload = oracle._runtime_progress_payload(
            config, 3, 1, np.zeros((3, 3)), [], [], {}, runtime_backend="sparse",
            runtime_execution=nested,
        )
        runtime = payload["runtime_execution"]
        self.assertLessEqual(
            len(runtime["iterations"]), oracle.RUNTIME_EXECUTION_HISTORY_LIMIT
        )
        self.assertTrue(all("iterations" not in item for item in runtime["iterations"]))
        self.assertEqual(len(runtime["worker_observations"]), 1)
        self.assertLess(len(json.dumps(payload)), 100_000)

    def test_runtime_progress_rejects_old_mixer_checkpoint(self) -> None:
        config = oracle.WireSPConfig(grid_sizes=(3,), kpar_points=3)
        payload = oracle._runtime_progress_payload(
            config, 3, 1, np.zeros((3, 3)), [], [], {}, runtime_backend="sparse"
        )
        payload["schema"] = "wire-sp-runtime-progress-v1"
        with tempfile.TemporaryDirectory() as temp:
            checkpoint = Path(temp)
            oracle._write_json_atomic(
                oracle._runtime_progress_path(checkpoint, 3), payload
            )
            with self.assertRaisesRegex(ValueError, "stale or mismatched"):
                oracle._grid_record(
                    config, 3, 32, backend="scipy", runtime_backend="sparse",
                    checkpoint_dir=checkpoint,
                )

    def test_runtime_progress_rejects_v1_mixer_identity(self) -> None:
        config = oracle.WireSPConfig(grid_sizes=(3,), kpar_points=3)
        payload = oracle._runtime_progress_payload(
            config, 3, 1, np.zeros((3, 3)), [], [], {}, runtime_backend="sparse"
        )
        payload["diis_algorithm"] = "constrained-nullspace-svd-v1"
        with tempfile.TemporaryDirectory() as temp:
            checkpoint = Path(temp)
            oracle._write_json_atomic(
                oracle._runtime_progress_path(checkpoint, 3), payload
            )
            with self.assertRaisesRegex(ValueError, "stale or mismatched"):
                oracle._grid_record(
                    config, 3, 32, backend="scipy", runtime_backend="sparse",
                    checkpoint_dir=checkpoint,
                )

    def test_runtime_fragment_identity_rejects_old_mixer(self) -> None:
        config = oracle.WireSPConfig(grid_sizes=(3,), kpar_points=3)
        expected = {
            "schema": oracle.RUNTIME_FRAGMENT_SCHEMA,
            "configuration_hash": oracle._sha256(config.as_dict()),
            "grid_size": 3,
            "iteration": 1,
            "k_index": 0,
            "kpar_A_inv": float(config.kpar_values[0]),
            "potential_hash": oracle._sha256(np.zeros((3, 3)).tolist()),
            "runtime_backend": "sparse",
            "solver_identity": oracle.RUNTIME_BACKEND_ID,
            "diis_algorithm": oracle.DIIS_ALGORITHM_ID,
        }
        old = dict(expected)
        old["schema"] = "wire-sp-runtime-fragment-v1"
        with self.assertRaisesRegex(ValueError, "stale or mismatched"):
            oracle._candidates_from_runtime_fragment(
                old,
                {
                    "energies": np.array([-1.0] * 12),
                    "cb_weights": np.array([0.0] * 8 + [1.0] * 4),
                    "vb_weights": np.array([1.0] * 8 + [0.0] * 4),
                    "ordinals": np.arange(1, 13),
                    "manifolds": np.array(["vb"] * 8 + ["cb"] * 4),
                    "vectors": np.eye(72, 12, dtype=complex),
                },
                expected_metadata=expected,
                config=config,
            )

    def test_runtime_progress_publishes_each_completed_k_before_next_solve(self) -> None:
        config = oracle.WireSPConfig(grid_sizes=(3,), kpar_points=3, max_iterations=1)
        vectors = np.eye(8 * 3 * 3, 12, dtype=complex)
        candidates = [
            oracle.Candidate(
                -1.0 + 0.01 * index if index < 8 else 1.0 + 0.01 * index,
                0.0 if index < 8 else 1.0,
                1.0 if index < 8 else 0.0,
                index + 1,
                vectors[:, index],
                "vb" if index < 8 else "cb",
            )
            for index in range(12)
        ]
        calls = 0

        def interrupt_after_first(*args: object, **kwargs: object) -> tuple[list[oracle.Candidate], list[oracle.Candidate]]:
            nonlocal calls
            calls += 1
            if calls > 1:
                raise ValueError("intentional checkpoint interruption")
            return list(candidates), list(candidates)

        charge = {
            "electron_cm3": np.zeros((3, 3), dtype=float),
            "hole_cm3": np.zeros((3, 3), dtype=float),
            "line_charge_cm1": 0.0,
        }
        with tempfile.TemporaryDirectory() as temp, patch.object(
            oracle, "_sparse_spectrum_at", side_effect=interrupt_after_first
        ), patch.object(oracle, "find_charge_neutral_mu", return_value=0.0), patch.object(
            oracle, "integrate_charge_density", return_value=charge
        ):
            with self.assertRaisesRegex(ValueError, "intentional checkpoint interruption"):
                oracle._grid_record(
                    config, 3, 32, backend="scipy", runtime_backend="sparse",
                    checkpoint_dir=Path(temp),
                )
            progress = json.loads(
                (Path(temp) / "grid_3.progress.json").read_text(encoding="utf-8")
            )
            self.assertEqual(progress["iteration"], 1)
            self.assertEqual([item["k_index"] for item in progress["completed_k"]], [0])
            self.assertEqual(progress["solver_identity"], oracle.RUNTIME_BACKEND_ID)

    def test_runtime_progress_restarts_each_iteration_with_empty_manifest(self) -> None:
        config = oracle.WireSPConfig(
            grid_sizes=(3,), kpar_points=3, max_iterations=2, tolerance_eV=1.0e-30
        )
        vectors = np.eye(8 * 3 * 3, 12, dtype=complex)
        candidates = [
            oracle.Candidate(
                -1.0 + 0.01 * index if index < 8 else 1.0 + 0.01 * index,
                0.0 if index < 8 else 1.0,
                1.0 if index < 8 else 0.0,
                index + 1,
                vectors[:, index],
                "vb" if index < 8 else "cb",
            )
            for index in range(12)
        ]
        charge = {
            "electron_cm3": np.zeros((3, 3), dtype=float),
            "hole_cm3": np.zeros((3, 3), dtype=float),
            "line_charge_cm1": 0.0,
        }
        target = np.zeros((3, 3), dtype=float)
        target[1, 1] = 0.1
        with tempfile.TemporaryDirectory() as temp, patch.object(
            oracle, "_sparse_spectrum_at", return_value=(list(candidates), list(candidates))
        ), patch.object(oracle, "find_charge_neutral_mu", return_value=0.0), patch.object(
            oracle, "integrate_charge_density", return_value=charge
        ), patch.object(oracle, "solve_poisson_2d", return_value=target), patch.object(
            oracle, "poisson_residual", return_value=0.0
        ):
            oracle._grid_record(
                config, 3, 32, backend="scipy", runtime_backend="sparse",
                checkpoint_dir=Path(temp),
            )
            progress = json.loads(
                (Path(temp) / "grid_3.progress.json").read_text(encoding="utf-8")
            )
            self.assertEqual(progress["iteration"], 3)
            self.assertEqual(progress["stage"], "final-spectrum")
            self.assertEqual(progress["stage_status"], "complete")
            self.assertEqual(
                [item["k_index"] for item in progress["completed_k"]], [0, 1, 2]
            )
            self.assertEqual(progress["solver_identity"], oracle.RUNTIME_BACKEND_ID)

    def test_final_spectrum_progress_marks_each_solver_before_and_after(self) -> None:
        config = oracle.WireSPConfig(grid_sizes=(3,), kpar_points=3, max_iterations=1)
        vectors = np.eye(8 * 3 * 3, 12, dtype=complex)
        candidates = [
            oracle.Candidate(
                -1.0 + 0.01 * index if index < 8 else 1.0 + 0.01 * index,
                0.0 if index < 8 else 1.0,
                1.0 if index < 8 else 0.0,
                index + 1,
                vectors[:, index],
                "vb" if index < 8 else "cb",
            )
            for index in range(12)
        ]
        charge = {
            "electron_cm3": np.zeros((3, 3), dtype=float),
            "hole_cm3": np.zeros((3, 3), dtype=float),
            "line_charge_cm1": 0.0,
        }
        events: list[dict[str, object]] = []
        real_write_json_atomic = oracle._write_json_atomic

        def capture_progress(path: Path, payload: dict[str, object]) -> None:
            if path.name == "grid_3.progress.json":
                events.append(dict(payload))
            real_write_json_atomic(path, payload)

        with tempfile.TemporaryDirectory() as temp, patch.object(
            oracle, "_sparse_spectrum_at", return_value=(list(candidates), list(candidates))
        ), patch.object(oracle, "find_charge_neutral_mu", return_value=0.0), patch.object(
            oracle, "integrate_charge_density", return_value=charge
        ), patch.object(oracle, "solve_poisson_2d", return_value=np.zeros((3, 3))), patch.object(
            oracle, "poisson_residual", return_value=0.0
        ), patch.object(oracle, "_write_json_atomic", side_effect=capture_progress):
            oracle._grid_record(
                config, 3, 32, backend="scipy", runtime_backend="sparse",
                checkpoint_dir=Path(temp),
            )
        final_events = [
            event for event in events
            if event.get("stage") == "final-spectrum" and event.get("k_index") is not None
        ]
        self.assertEqual(
            [(event["stage_status"], event["k_index"]) for event in final_events],
            [("before-solve", 0), ("after-solve", 0),
             ("before-solve", 1), ("after-solve", 1),
             ("before-solve", 2), ("after-solve", 2)],
        )

    def test_completed_final_spectrum_checkpoint_skips_fixed_point_recompute(self) -> None:
        config = oracle.WireSPConfig(grid_sizes=(3,), kpar_points=3, max_iterations=3)
        vectors = np.zeros((8 * 3 * 3, 12), dtype=complex)
        for index in range(8):
            vectors[index, index] = 1.0
        for index in range(4):
            vectors[6 * 3 * 3 + index, 8 + index] = 1.0
        candidates = [
            oracle.Candidate(
                -1.0 + 0.01 * index if index < 8 else 1.0 + 0.01 * index,
                0.0 if index < 8 else 1.0,
                1.0 if index < 8 else 0.0,
                index + 1,
                vectors[:, index],
                "vb" if index < 8 else "cb",
            )
            for index in range(12)
        ]
        charge = {
            "electron_cm3": np.zeros((3, 3), dtype=float),
            "hole_cm3": np.zeros((3, 3), dtype=float),
            "line_charge_cm1": 0.0,
        }
        with tempfile.TemporaryDirectory() as temp:
            checkpoint = Path(temp)
            completed: dict[int, str] = {}
            potential = np.zeros((3, 3), dtype=float)
            for index, kpar in enumerate(config.kpar_values):
                metadata = {
                    "schema": oracle.RUNTIME_FRAGMENT_SCHEMA,
                    "configuration_hash": oracle._sha256(config.as_dict()),
                    "grid_size": 3,
                    "iteration": 2,
                    "k_index": index,
                    "kpar_A_inv": float(kpar),
                    "potential_hash": oracle._sha256(potential.tolist()),
                    "runtime_backend": "sparse",
                    "solver_identity": oracle.RUNTIME_BACKEND_ID,
                    "diis_algorithm": oracle.DIIS_ALGORITHM_ID,
                }
                completed[index] = oracle._write_runtime_fragment(
                    oracle._runtime_fragment_path(checkpoint, 3, 2, index),
                    metadata, oracle._runtime_fragment_arrays(candidates),
                )
            oracle._write_json_atomic(
                oracle._runtime_progress_path(checkpoint, 3),
                oracle._runtime_progress_payload(
                    config, 3, 2, potential, [], [], completed, runtime_backend="sparse",
                    stage="final-spectrum", stage_status="complete",
                    fixed_point_iteration=1, converged=True, potential_change_eV=0.0,
                ),
            )
            with patch.object(
                oracle, "_sparse_spectrum_at", side_effect=AssertionError("unexpected solve")
            ), patch.object(oracle, "find_charge_neutral_mu", return_value=0.0), patch.object(
                oracle, "integrate_charge_density", return_value=charge
            ):
                record = oracle._grid_record(
                    config, 3, 32, backend="scipy", runtime_backend="sparse",
                    checkpoint_dir=checkpoint,
                )
            self.assertTrue(record["converged"])
            self.assertEqual(record["iterations"], 1)

    def test_runtime_resume_adopts_valid_orphan_fragment_after_manifest_interrupt(self) -> None:
        config = oracle.WireSPConfig(grid_sizes=(3,), kpar_points=3, max_iterations=1)
        vectors = np.zeros((8 * 3 * 3, 12), dtype=complex)
        for index in range(8):
            vectors[index, index] = 1.0
        for index in range(4):
            vectors[6 * 3 * 3 + index, 8 + index] = 1.0
        candidates = [
            oracle.Candidate(
                -1.0 + 0.01 * index if index < 8 else 1.0 + 0.01 * index,
                0.0 if index < 8 else 1.0,
                1.0 if index < 8 else 0.0,
                index + 1,
                vectors[:, index],
                "vb" if index < 8 else "cb",
            )
            for index in range(12)
        ]
        charge = {
            "electron_cm3": np.zeros((3, 3), dtype=float),
            "hole_cm3": np.zeros((3, 3), dtype=float),
            "line_charge_cm1": 0.0,
        }
        calls: list[int] = []

        def fail_on_new_k(*args: object, **kwargs: object) -> object:
            del args, kwargs
            calls.append(1)
            raise ValueError("stop after orphan recovery")

        with tempfile.TemporaryDirectory() as temp, patch.object(
            oracle, "_sparse_spectrum_at", side_effect=fail_on_new_k
        ), patch.object(oracle, "find_charge_neutral_mu", return_value=0.0), patch.object(
            oracle, "integrate_charge_density", return_value=charge
        ):
            checkpoint = Path(temp)
            metadata = {
                "schema": oracle.RUNTIME_FRAGMENT_SCHEMA,
                "configuration_hash": oracle._sha256(config.as_dict()),
                "grid_size": 3,
                "iteration": 1,
                "k_index": 0,
                "kpar_A_inv": float(config.kpar_values[0]),
                "potential_hash": oracle._sha256(np.zeros((3, 3)).tolist()),
                "runtime_backend": "sparse",
                "solver_identity": oracle.RUNTIME_BACKEND_ID,
                "diis_algorithm": oracle.DIIS_ALGORITHM_ID,
            }
            fragment = oracle._runtime_fragment_path(checkpoint, 3, 1, 0)
            oracle._write_runtime_fragment(
                fragment, metadata, oracle._runtime_fragment_arrays(candidates)
            )
            oracle._write_json_atomic(
                oracle._runtime_progress_path(checkpoint, 3),
                oracle._runtime_progress_payload(
                    config, 3, 1, np.zeros((3, 3)), [], [], {}, runtime_backend="sparse"
                ),
            )
            with self.assertRaisesRegex(ValueError, "stop after orphan recovery"):
                oracle._grid_record(
                    config, 3, 32, backend="scipy", runtime_backend="sparse",
                    checkpoint_dir=checkpoint,
                )
            progress = json.loads(
                (checkpoint / "grid_3.progress.json").read_text(encoding="utf-8")
            )
            self.assertEqual([item["k_index"] for item in progress["completed_k"]], [0])
            self.assertEqual(len(calls), 1)

    def test_wire_terms_match_settled_transverse_and_axial_formulas(self) -> None:
        n, kpar = 3, 0.1
        terms = oracle.wire_kp_terms(n, kpar)
        dx = dy = 55.0 / n
        identity = np.eye(n * n, dtype=complex)
        d2x = np.kron(oracle.dirichlet_second_derivative(n, dx), np.eye(n))
        d2y = np.kron(np.eye(n), oracle.dirichlet_second_derivative(n, dy))
        d1x = np.kron(oracle.dirichlet_first_derivative(n, dx), np.eye(n))
        d1y = np.kron(np.eye(n), oracle.dirichlet_first_derivative(n, dy))
        laplacian = d2x + d2y
        cross = d1y @ d1x
        g1 = oracle.MATERIAL["gamma1"] * oracle.CONST_EVA2
        g2 = oracle.MATERIAL["gamma2"] * oracle.CONST_EVA2
        g3 = oracle.MATERIAL["gamma3"] * oracle.CONST_EVA2
        kp7 = -(g1 - 2.0 * g2) * laplacian
        kp8 = -(g1 + 2.0 * g2) * laplacian
        expected_q = -(0.25 * kp7 + 0.75 * kp8 + (g1 - 2.0 * g2) * kpar**2 * identity)
        expected_t = -(0.75 * kp7 + 0.25 * kp8 + (g1 + 2.0 * g2) * kpar**2 * identity)
        expected_r = -np.sqrt(3.0) * (
            (-g2 * d2x + g2 * d2y) + 2j * g3 * cross + g2 * kpar**2 * identity
        )
        np.testing.assert_allclose(terms["Q"], expected_q)
        np.testing.assert_allclose(terms["T"], expected_t)
        np.testing.assert_allclose(terms["R"], expected_r)

    def test_potential_is_subtracted_from_band_profile(self) -> None:
        config = oracle.WireSPConfig(grid_sizes=(3,))
        base = oracle.assemble_hamiltonian(3, 0.0, np.zeros((3, 3)), config)
        shifted = oracle.assemble_hamiltonian(3, 0.0, np.full((3, 3), 0.2), config)
        np.testing.assert_allclose(np.diag(shifted - base).real, -0.2)

    def test_candidate_classification_selection_and_ambiguity_fail_closed(self) -> None:
        vectors = np.eye(8, dtype=complex)
        energies = np.arange(8, dtype=float)
        classified = oracle.classify_candidates(energies, vectors)
        self.assertEqual(sum(c.manifold == "cb" for c in classified), 2)
        self.assertEqual(sum(c.manifold == "vb" for c in classified), 6)
        selected = oracle.select_states(classified, num_cb=1, num_vb=2)
        self.assertEqual(len(selected), 3)
        self.assertEqual([c.energy for c in selected], [4.0, 5.0, 6.0])
        ambiguous = vectors.copy()
        ambiguous[:, 0] = 0.0
        ambiguous[[0, 1, 2], 0] = 1.0 / np.sqrt(6.0)
        ambiguous[[6, 7], 0] = 0.5
        with self.assertRaisesRegex(ValueError, "ambiguous"):
            oracle.classify_candidates(energies, ambiguous)

    def test_valence_selection_ties_use_winning_weight_then_ordinal(self) -> None:
        vectors = np.eye(16, dtype=complex)
        candidates = [
            oracle.Candidate(0.5 + index * 0.1, 1.0, 0.0, index + 1,
                             vectors[:, index], "cb")
            for index in range(4)
        ]
        candidates.extend([
            oracle.Candidate(-0.8 + index * 0.1, 0.1, 0.9, 5 + index,
                             vectors[:, 4 + index], "vb")
            for index in range(7)
        ])
        candidates.extend([
            oracle.Candidate(-0.1, 0.2, 0.8, 12, vectors[:, 11], "vb"),
            oracle.Candidate(-0.1, 0.1, 0.9, 13, vectors[:, 12], "vb"),
        ])
        selected = oracle.select_states(candidates, num_cb=4, num_vb=8)
        self.assertEqual(len(selected), 12)
        tie_ordinals = [candidate.ordinal for candidate in selected if candidate.energy == -0.1]
        self.assertEqual(tie_ordinals, [13, 12])

    def test_selection_rejects_a_near_degenerate_cluster_cut_at_manifold_boundary(self) -> None:
        vectors = np.eye(16, dtype=complex)
        candidates = [
            oracle.Candidate(float(index), 0.8, 0.2, index + 1, vectors[:, index], "cb")
            for index in range(3)
        ]
        candidates.extend([
            oracle.Candidate(3.0, 0.8, 0.2, 4, vectors[:, 3], "cb"),
            oracle.Candidate(3.0 + 1.0e-10, 0.8, 0.2, 5, vectors[:, 4], "cb"),
        ])
        candidates.extend([
            oracle.Candidate(-8.0 + index, 0.2, 0.8, 6 + index, vectors[:, 5 + index], "vb")
            for index in range(8)
        ])
        with self.assertRaisesRegex(ValueError, "selection boundary"):
            oracle.select_states(candidates, num_cb=4, num_vb=8)

    def test_canonical_execution_requires_opt_in_and_reports_solve_estimate(self) -> None:
        estimate = oracle.estimate_dense_execution(oracle.WireSPConfig())
        self.assertEqual(estimate["max_dense_dimension"], 8 * 31 * 31)
        self.assertGreater(estimate["max_dense_matrix_bytes"], 900_000_000)
        self.assertEqual(estimate["preflight_dense_solves"], 123)
        self.assertEqual(estimate["runtime_sparse_solves"], 3 * 101 * 41)
        self.assertEqual(estimate["eigensolve_count_upper_bound"], 12546)
        self.assertGreater(estimate["eigensolve_count_upper_bound"], 10_000)
        with self.assertRaisesRegex(ValueError, "explicit opt-in"):
            oracle.run_oracle(oracle.WireSPConfig(), diagnostic=False)

    def test_direct_api_rejects_nonintegral_and_invalid_dielectric_controls(self) -> None:
        with self.assertRaisesRegex(ValueError, "integer"):
            oracle.WireSPConfig(grid_sizes=(3.5,))
        with self.assertRaisesRegex(ValueError, "integer"):
            oracle.WireSPConfig(kpar_points=41.0)
        for dielectric in (float("nan"), float("inf"), 0.0, -1.0):
            with self.assertRaisesRegex(ValueError, "dielectric"):
                oracle.WireSPConfig(dielectric=dielectric)
            with self.assertRaisesRegex(ValueError, "dielectric"):
                oracle.solve_poisson_2d(np.zeros((3, 3)), 55.0, 55.0, dielectric)
            with self.assertRaisesRegex(ValueError, "dielectric"):
                oracle.poisson_residual(np.zeros((3, 3)), np.zeros((3, 3)), 55.0, 55.0, dielectric)

    def test_reader_recomputes_physical_observations_and_rejects_tampering(self) -> None:
        cases = (
            ("line_charge_cm1", 1.0, "line charge"),
            ("neutrality_residual_cm1", 1.0, "neutrality"),
            ("poisson_residual_V_nm2", 1.0, "Poisson residual"),
            ("lowest_selected_cb_energy_eV", 1.0, "lowest selected CB"),
        )
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "wire_sp_oracle_v1.json"
            for field, value, message in cases:
                payload = self._diagnostic_payload()
                payload["grids"][0][field] = value
                path.write_text(json.dumps(payload), encoding="utf-8")
                with self.assertRaisesRegex(ValueError, message):
                    oracle.read_result(path, expected_grid_sizes=(3,), diagnostic=True, require_converged=False)

            payload = self._diagnostic_payload()
            payload["grids"][0]["electron_density_cm3"][0][0] = -1.0
            path.write_text(json.dumps(payload), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "density"):
                oracle.read_result(path, expected_grid_sizes=(3,), diagnostic=True, require_converged=False)

            payload = self._diagnostic_payload()
            payload["grids"][0]["potential_change_eV"] = -1.0
            path.write_text(json.dumps(payload), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "potential change"):
                oracle.read_result(path, expected_grid_sizes=(3,), diagnostic=True, require_converged=False)

    def test_reader_rejects_inconsistent_top_level_status_gate(self) -> None:
        payload = self._diagnostic_payload()
        payload["status"] = "converged"
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "wire_sp_oracle_v1.json"
            path.write_text(json.dumps(payload), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "top-level status"):
                oracle.read_result(path, expected_grid_sizes=(3,), diagnostic=True, require_converged=False)

    def test_near_degenerate_projector_and_aggregate_charge_are_basis_invariant(self) -> None:
        basis = np.eye(4, 2, dtype=complex)
        angle = 0.37
        rotation = np.array(
            [[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]],
            dtype=complex,
        )
        rotated = basis @ rotation
        self.assertTrue(oracle.invariant_subspaces_equal(basis, rotated, tolerance=1.0e-12))
        weights = np.array([0.2, 0.8])
        expected = np.sum(np.abs(basis) ** 2 * weights[None, :], axis=1)
        np.testing.assert_allclose(
            oracle.aggregate_charge_density(basis, weights), expected
        )

    def test_near_degenerate_validation_is_used_by_charge_path(self) -> None:
        vectors = np.zeros((1, 8, 2), dtype=complex)
        vectors[0, 6, 0] = 1.0
        vectors[0, 7, 1] = 1.0
        energies = np.array([[0.7, 0.7 + 1.0e-12]])
        clusters = oracle.validate_near_degenerate_clusters(
            energies, vectors, [["cb", "cb"]]
        )
        self.assertEqual(clusters, [[0, 1]])
        kpoints, kweights = oracle.simpson_grid(3, 0.2)
        repeated_e = np.repeat(energies, 3, axis=0)
        repeated_v = np.repeat(vectors, 3, axis=0)
        charge = oracle.integrate_charge_density(
            repeated_e, repeated_v, kpoints, kweights, 0.7, 300.0,
            nx=1, ny=1, manifolds=[["cb", "cb"]] * 3
        )
        self.assertTrue(np.all(np.isfinite(charge["electron_cm3"])))

    def test_charge_path_preserves_per_k_manifold_labels(self) -> None:
        energies = np.repeat(np.array([[-0.8, 0.7]]), 3, axis=0)
        vectors = np.zeros((3, 8, 2), dtype=complex)
        vectors[:, 0, 0] = 1.0
        vectors[:, 6, 1] = 1.0
        vectors[1, :, :] = vectors[1, :, ::-1]
        kpoints, kweights = oracle.simpson_grid(3, 0.2)
        labels = [["vb", "cb"], ["cb", "vb"], ["vb", "cb"]]
        charge = oracle.integrate_charge_density(
            energies, vectors, kpoints, kweights, 0.0, 300.0,
            nx=1, ny=1, manifolds=labels
        )
        self.assertTrue(np.all(np.isfinite(charge["electron_cm3"])))

    def test_charge_neutrality_and_poisson_residual(self) -> None:
        energies = np.array([-0.8, 0.7], dtype=float)
        vectors = np.zeros((8, 2), dtype=complex)
        vectors[0, 0] = 1.0
        vectors[6, 1] = 1.0
        kpoints, kweights = oracle.simpson_grid(5, 0.2)
        energies_k = np.repeat(energies[None, :], kpoints.size, axis=0)
        mu = oracle.find_charge_neutral_mu(energies_k, kpoints, 300.0)
        self.assertGreater(mu, energies[0])
        self.assertLess(mu, energies[1])
        charge = oracle.integrate_charge_density(
            energies_k, np.repeat(vectors[None, :, :], kpoints.size, axis=0),
            kpoints, kweights, mu, 300.0,
            nx=1, ny=1
        )
        self.assertEqual(set(charge), {"electron_cm3", "hole_cm3", "line_charge_cm1"})
        self.assertLess(abs(charge["line_charge_cm1"]), 1.0e6)
        rho = np.zeros((5, 5), dtype=float)
        rho[2, 2] = 1.0e-4
        phi = oracle.solve_poisson_2d(rho, 5.5, 5.5, 12.9)
        self.assertTrue(np.all(np.isfinite(phi)))
        self.assertEqual(float(np.max(np.abs(phi[[0, -1], :]))), 0.0)
        self.assertEqual(float(np.max(np.abs(phi[:, [0, -1]]))), 0.0)
        self.assertLess(oracle.poisson_residual(phi, rho, 5.5, 5.5, 12.9), 1.0e-12)

    def test_one_particle_charge_normalization_is_grid_refinement_invariant(self) -> None:
        kpoints, kweights = oracle.simpson_grid(3, 0.2)
        expected_line = 2.0 / (2.0 * np.pi) * 0.2 * 1.0e8
        integrated_lines = []
        for n in (3, 5):
            vectors = np.zeros((kpoints.size, 8 * n * n, 2), dtype=complex)
            vectors[:, 0, 0] = 1.0
            vectors[:, 6 * n * n, 1] = 1.0
            energies = np.repeat(np.array([[-1.0, 0.0]]), kpoints.size, axis=0)
            charge = oracle.integrate_charge_density(
                energies, vectors, kpoints, kweights, 5.0, 300.0,
                nx=n, ny=n, manifolds=[["vb", "cb"]] * kpoints.size,
            )
            cell_area_A2 = (55.0 / n) ** 2
            integrated_lines.append(
                float(np.sum(charge["electron_cm3"]) * cell_area_A2 * 1.0e-16)
            )
            self.assertAlmostEqual(
                float(charge["electron_cm3"][0, 0] * cell_area_A2 * 1.0e-16),
                expected_line,
                places=5,
            )
            self.assertLess(float(np.sum(charge["hole_cm3"])), 1.0e-80)
        np.testing.assert_allclose(integrated_lines, [expected_line, expected_line], rtol=1.0e-12)

    def test_preflight_capacity_and_saturation_rejection(self) -> None:
        result = oracle.PreflightResult(
            grid_size=3,
            offsets_eV=(-0.5, 0.0, 0.5),
            kpar_values_A_inv=(0.0, 0.1),
            returned_counts=(10, 12, 11, 9, 12, 11),
            manifold_counts=((4, 8),) * 6,
        )
        self.assertEqual(result.maximum_returned_count, 12)
        self.assertEqual(result.capacity, 32)
        result.require_valid()
        saturated = oracle.PreflightResult(
            grid_size=3,
            offsets_eV=(-0.5,),
            kpar_values_A_inv=(0.0,),
            returned_counts=(32,),
            manifold_counts=((4, 8),),
            capacity=32,
        )
        with self.assertRaisesRegex(ValueError, "capacity"):
            saturated.require_valid()

    def test_checked_in_preflight_record_is_versioned_and_exact(self) -> None:
        config = oracle.WireSPConfig(grid_sizes=(3,), kpar_points=3)
        result = oracle.PreflightResult(
            grid_size=3,
            offsets_eV=config.preflight_offsets_eV,
            kpar_values_A_inv=tuple(float(value) for value in config.kpar_values),
            returned_counts=(12,) * 9,
            manifold_counts=((4, 8),) * 9,
        )
        with tempfile.TemporaryDirectory() as temp:
            path = oracle.write_preflight_record(
                config, [result], Path(temp) / "wire_sp_preflight_v2.json", backend="numpy"
            )
            loaded = oracle.read_preflight_record(path, config, backend="numpy")
            self.assertEqual(loaded["schema"], "sp-wire-preflight-v2")
            self.assertEqual(loaded["grids"]["3"]["capacity"], 32)

            malformed = json.loads(path.read_text(encoding="utf-8"))
            malformed["offsets_eV"] = [-0.25, 0.0, 0.25]
            path.write_text(json.dumps(malformed), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "stale"):
                oracle.read_preflight_record(path, config, backend="numpy")

    def test_preflight_progress_rejects_cross_backend_identity(self) -> None:
        config = oracle.WireSPConfig(grid_sizes=(3,), kpar_points=3)
        with patch.object(
            oracle, "assemble_hamiltonian", side_effect=synthetic_wire_hamiltonian
        ), tempfile.TemporaryDirectory() as temp:
            checkpoint = Path(temp)
            oracle.run_preflight(config, 3, backend="numpy", fragment_dir=checkpoint)
            path = oracle._preflight_progress_path(checkpoint, 3)
            payload = json.loads(path.read_text(encoding="utf-8"))
            self.assertEqual(payload["backend_identity"]["backend"], "numpy")
            identity = dict(payload["backend_identity"])
            identity["backend"] = "scipy"
            payload["backend_identity"] = identity
            oracle._write_json_atomic(path, payload)
            with self.assertRaisesRegex(ValueError, "stale or mismatched"):
                oracle.run_preflight(config, 3, backend="numpy", fragment_dir=checkpoint)

    def test_preflight_reuses_one_zero_potential_solve_per_kpar(self) -> None:
        config = oracle.WireSPConfig(grid_sizes=(3,), kpar_points=3)
        with patch.object(
            oracle, "assemble_hamiltonian", side_effect=synthetic_wire_hamiltonian
        ) as assemble:
            result = oracle.run_preflight(config, 3, backend="numpy")
        self.assertEqual(assemble.call_count, config.kpar_points)
        self.assertEqual(
            len(result.returned_counts),
            len(config.preflight_offsets_eV) * config.kpar_points,
        )
        self.assertTrue(all(count == 12 for count in result.returned_counts))
        self.assertTrue(all(pair == (4, 8) for pair in result.manifold_counts))

    def test_preflight_shifted_records_equal_direct_offset_solves(self) -> None:
        config = oracle.WireSPConfig(grid_sizes=(3,), kpar_points=3)
        reused_candidates: list[list[oracle.Candidate]] = []
        original_preflight_helper = oracle._preflight_candidates_from_base

        def capture_reused(
            base_values: np.ndarray, base_vectors: np.ndarray, offset_eV: float,
            candidate_config: oracle.WireSPConfig,
        ) -> list[oracle.Candidate]:
            candidates = original_preflight_helper(
                base_values, base_vectors, offset_eV, candidate_config
            )
            reused_candidates.append(candidates)
            return candidates

        with patch.object(
            oracle, "assemble_hamiltonian", side_effect=synthetic_wire_hamiltonian
        ), patch.object(
            oracle, "_preflight_candidates_from_base", side_effect=capture_reused
        ):
            reused = oracle.run_preflight(config, 3, backend="numpy")
            direct_counts: list[int] = []
            direct_manifolds: list[tuple[int, int]] = []
            direct_candidates: list[list[oracle.Candidate]] = []
            direct_selected: list[list[oracle.Candidate]] = []
            for offset in config.preflight_offsets_eV:
                for kpar in config.kpar_values:
                    candidates, selected = oracle._spectrum_at(
                        3, float(kpar), np.full((3, 3), offset), config,
                        backend="numpy",
                    )
                    direct_counts.append(len(candidates))
                    direct_candidates.append(candidates)
                    direct_selected.append(selected)
                    direct_manifolds.append((
                        sum(candidate.manifold == "cb" for candidate in candidates),
                        sum(candidate.manifold == "vb" for candidate in candidates),
                    ))
                    self.assertEqual(len(selected), config.num_cb + config.num_vb)
        self.assertEqual(reused.returned_counts, tuple(direct_counts))
        self.assertEqual(reused.manifold_counts, tuple(direct_manifolds))
        self.assertEqual(len(reused_candidates), len(direct_candidates))
        for offset_index, offset in enumerate(config.preflight_offsets_eV):
            for k_index in range(config.kpar_points):
                reused_index = k_index * len(config.preflight_offsets_eV) + offset_index
                direct_index = offset_index * config.kpar_points + k_index
                reused_row = reused_candidates[reused_index]
                direct_row = direct_candidates[direct_index]
                np.testing.assert_allclose(
                    [candidate.energy for candidate in reused_row],
                    [candidate.energy for candidate in direct_row],
                    rtol=0.0,
                    atol=1.0e-14,
                )
                self.assertEqual(
                    [(candidate.manifold, candidate.ordinal) for candidate in reused_row],
                    [(candidate.manifold, candidate.ordinal) for candidate in direct_row],
                )
                reused_vectors = np.column_stack([candidate.vector for candidate in reused_row])
                direct_vectors = np.column_stack([candidate.vector for candidate in direct_row])
                np.testing.assert_allclose(
                    np.abs(reused_vectors.conj().T @ direct_vectors),
                    np.eye(len(reused_row)),
                    rtol=0.0,
                    atol=1.0e-12,
                )
                reused_selected = oracle.select_states(
                    reused_row, config.num_cb, config.num_vb
                )
                selected_row = direct_selected[direct_index]
                np.testing.assert_allclose(
                    [candidate.energy for candidate in reused_selected],
                    [candidate.energy for candidate in selected_row],
                    rtol=0.0,
                    atol=1.0e-14,
                )
                reused_selected_vectors = np.column_stack(
                    [candidate.vector for candidate in reused_selected]
                )
                direct_selected_vectors = np.column_stack(
                    [candidate.vector for candidate in selected_row]
                )
                np.testing.assert_allclose(
                    np.abs(reused_selected_vectors.conj().T @ direct_selected_vectors),
                    np.eye(len(reused_selected)),
                    rtol=0.0,
                    atol=1.0e-12,
                )
        self.assertAlmostEqual(
            reused_candidates[2][0].energy, oracle.CANDIDATE_WINDOW_EV[0] + 0.25
        )

    def test_preflight_streams_one_base_spectrum_and_preserves_offset_major_records(self) -> None:
        config = oracle.WireSPConfig(grid_sizes=(3,), kpar_points=3)
        live_value_refs: list[weakref.ReferenceType[np.ndarray]] = []
        live_vector_refs: list[weakref.ReferenceType[np.ndarray]] = []
        live_counts: list[int] = []
        helper_offsets: list[float] = []

        def fake_dense(
            matrix: np.ndarray, window: tuple[float, float], *, backend: str,
        ) -> tuple[np.ndarray, np.ndarray]:
            del matrix, window, backend
            values = np.arange(12, dtype=float)
            vectors = np.eye(72, 12, dtype=complex)
            live_value_refs.append(weakref.ref(values))
            live_vector_refs.append(weakref.ref(vectors))
            return values, vectors

        def fake_helper(
            base_values: np.ndarray, base_vectors: np.ndarray, offset_eV: float,
            candidate_config: oracle.WireSPConfig,
        ) -> list[SimpleNamespace]:
            del base_values, base_vectors, candidate_config
            live_counts.append(sum(reference() is not None for reference in live_vector_refs))
            helper_offsets.append(float(offset_eV))
            return [
                *(SimpleNamespace(manifold="cb") for _ in range(4)),
                *(SimpleNamespace(manifold="vb") for _ in range(8)),
            ]

        with patch.object(
            oracle, "assemble_hamiltonian", new=lambda *args, **kwargs: np.zeros((72, 72))
        ), patch.object(oracle, "dense_eigensolve", new=fake_dense), patch.object(
            oracle, "_preflight_candidates_from_base", new=fake_helper
        ):
            result = oracle.run_preflight(config, 3, backend="numpy")

        self.assertEqual(live_counts, [1] * (config.kpar_points * len(config.preflight_offsets_eV)))
        self.assertTrue(all(reference() is None for reference in live_value_refs))
        self.assertTrue(all(reference() is None for reference in live_vector_refs))
        self.assertEqual(
            helper_offsets,
            list(config.preflight_offsets_eV) * config.kpar_points,
        )
        self.assertEqual(result.returned_counts, (12,) * (config.kpar_points * 3))
        self.assertEqual(result.manifold_counts, ((4, 8),) * (config.kpar_points * 3))

    def test_preflight_base_and_shift_windows_keep_endpoints_and_reject_one_ulp_outside(self) -> None:
        base_edges = np.array([
            np.nextafter(oracle.PREFLIGHT_BASE_WINDOW_EV[0], -np.inf),
            oracle.PREFLIGHT_BASE_WINDOW_EV[0], oracle.PREFLIGHT_BASE_WINDOW_EV[1],
            np.nextafter(oracle.PREFLIGHT_BASE_WINDOW_EV[1], np.inf),
        ])
        values, _ = oracle.dense_eigensolve(
            np.diag(base_edges).astype(complex), oracle.PREFLIGHT_BASE_WINDOW_EV, backend="numpy"
        )
        np.testing.assert_array_equal(values, list(oracle.PREFLIGHT_BASE_WINDOW_EV))

        config = oracle.WireSPConfig(grid_sizes=(3,), kpar_points=3)
        vectors = np.eye(8, 4, dtype=complex)
        lower_candidates = oracle._preflight_candidates_from_base(
            np.array([
                np.nextafter(oracle.CANDIDATE_WINDOW_EV[0] + 0.5, -np.inf),
                oracle.CANDIDATE_WINDOW_EV[0] + 0.5,
            ]), vectors[:, :2], 0.5, config
        )
        np.testing.assert_array_equal(
            [candidate.energy for candidate in lower_candidates], [oracle.CANDIDATE_WINDOW_EV[0]]
        )
        upper_candidates = oracle._preflight_candidates_from_base(
            np.array([5.0, np.nextafter(5.0, np.inf)]), vectors[:, :2], -0.5, config
        )
        np.testing.assert_array_equal(
            [candidate.energy for candidate in upper_candidates], [5.5]
        )

    def test_preflight_backend_failures_are_contextual_and_chain_their_causes(self) -> None:
        config = oracle.WireSPConfig(grid_sizes=(3,), kpar_points=3)
        with patch.object(
            oracle, "assemble_hamiltonian", side_effect=RuntimeError("backend unavailable")
        ):
            with self.assertRaises(oracle.PreflightFailure) as raised:
                oracle.run_preflight(config, 3, backend="numpy")
        self.assertIsInstance(raised.exception.__cause__, RuntimeError)
        self.assertEqual(raised.exception.context["offset_eV"], None)
        self.assertEqual(raised.exception.context["kpar_A_inv"], 0.0)

        with patch.object(
            oracle, "assemble_hamiltonian", side_effect=synthetic_wire_hamiltonian
        ), patch.object(
            oracle, "_preflight_candidates_from_base", side_effect=LookupError("shift failed")
        ):
            with self.assertRaises(oracle.PreflightFailure) as raised:
                oracle.run_preflight(config, 3, backend="numpy")
        self.assertIsInstance(raised.exception.__cause__, LookupError)
        self.assertEqual(raised.exception.context["offset_eV"], -0.5)
        self.assertEqual(raised.exception.context["kpar_A_inv"], 0.0)

    def test_preflight_reuse_provenance_states_exact_rule_and_scope(self) -> None:
        payload = self._diagnostic_payload()
        self.assertEqual(
            payload["provenance"].get("preflight_reuse"),
            {
                "rule": "H(V)=H(0)-V*I; E(V)=E(0)-V",
                "base_window_eV": list(oracle.PREFLIGHT_BASE_WINDOW_EV),
                "offsets_eV": [-0.5, 0.0, 0.5],
                "scope": "one zero-potential solve per grid and k_parallel; no cross-kpar or nonuniform reuse",
            },
        )

    def test_uniform_offset_assembly_is_scalar_identity_shift(self) -> None:
        config = oracle.WireSPConfig(grid_sizes=(3,), kpar_points=3)
        offset = 0.5
        base = oracle.assemble_hamiltonian(3, 0.0, np.zeros((3, 3)), config)
        shifted = oracle.assemble_hamiltonian(3, 0.0, np.full((3, 3), offset), config)
        np.testing.assert_allclose(
            shifted - base,
            -offset * np.eye(8 * 3 * 3, dtype=complex),
            rtol=0.0,
            atol=2.0e-11,
        )

    def test_small_oracle_record_and_diagnostic_iteration_cap(self) -> None:
        config = oracle.WireSPConfig(
            grid_sizes=(3,), kpar_points=3, max_iterations=1, tolerance_eV=1.0e-30
        )
        result = oracle.run_oracle(config, run_preflight=True, diagnostic=True)
        self.assertEqual(result["schema"], "sp-wire-fixed-point-certificate-v1")
        self.assertEqual(result["status"], "diagnostic-iteration-cap")
        self.assertEqual(result["grids"][0]["status"], "diagnostic-iteration-cap")
        self.assertFalse(result["grids"][0]["converged"])
        self.assertNotIn("preflight_failure", result)
        with tempfile.TemporaryDirectory() as temp:
            path = oracle.write_result(result, Path(temp))
            loaded = oracle.read_result(
                path, expected_grid_sizes=(3,), require_converged=False, diagnostic=True
            )
            self.assertEqual(loaded["schema"], result["schema"])
            with self.assertRaisesRegex(ValueError, "evidence mode"):
                oracle.read_result(path, expected_grid_sizes=(3,))
            with self.assertRaisesRegex(ValueError, "converged"):
                oracle.read_result(path, expected_grid_sizes=(3,), diagnostic=True)

    def test_read_result_rejects_nonfinite_geometry_and_nonconverged_by_default(self) -> None:
        config = oracle.WireSPConfig(
            grid_sizes=(3,), kpar_points=3, max_iterations=1, tolerance_eV=1.0e-30
        )
        result = oracle.run_oracle(config, diagnostic=True)
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "wire_sp_oracle_v1.json"
            path.write_text(json.dumps(result), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "converged"):
                oracle.read_result(path, expected_grid_sizes=(3,), diagnostic=True)
            malformed = dict(result)
            malformed["geometry"] = {**result["geometry"], "width_A": float("nan")}
            path.write_text(json.dumps(malformed), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "non-finite"):
                oracle.read_result(
                    path, expected_grid_sizes=(3,), require_converged=False, diagnostic=True
                )

    def test_canonical_evidence_rejects_tiny_diagnostic_iteration_cap(self) -> None:
        config = oracle.WireSPConfig(
            grid_sizes=(3,), kpar_points=3, max_iterations=1, tolerance_eV=1.0e-30
        )
        result = oracle.run_oracle(config, diagnostic=True)
        with tempfile.TemporaryDirectory() as temp:
            path = oracle.write_result(result, Path(temp))
            with self.assertRaisesRegex(ValueError, "evidence mode"):
                oracle.read_result(path, expected_grid_sizes=(3,))
            with self.assertRaisesRegex(ValueError, "converged"):
                oracle.read_result(path, expected_grid_sizes=(3,), diagnostic=True)
            loaded = oracle.read_result(
                path, expected_grid_sizes=(3,), diagnostic=True, require_converged=False
            )
            preflight = loaded["preflight_window"]["grids"]["3"]
            self.assertIn("maximum_returned_count", preflight)
            self.assertIn("capacity", preflight)

    def test_equal_energy_selection_uses_weight_then_returned_ordinal(self) -> None:
        vectors = np.eye(8, dtype=complex)
        candidates = [
            oracle.Candidate(1.0, 0.8, 0.2, 2, vectors[:, 6], "cb"),
            oracle.Candidate(1.0, 0.8, 0.2, 1, vectors[:, 7], "cb"),
            oracle.Candidate(0.0, 0.0, 1.0, 3, vectors[:, 0], "vb"),
        ]
        chosen = oracle.select_states(candidates, num_cb=2, num_vb=1)
        self.assertEqual([candidate.ordinal for candidate in chosen[-2:]], [1, 2])

    def test_oracle_has_no_production_dependency(self) -> None:
        source = Path(oracle.__file__).read_text(encoding="utf-8")
        self.assertNotIn("src/", source)
        self.assertNotIn("Fortran", source)
        self.assertNotIn("subprocess", source)


if __name__ == "__main__":
    unittest.main(verbosity=2)
