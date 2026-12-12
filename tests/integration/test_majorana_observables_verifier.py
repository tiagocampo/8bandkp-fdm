#!/usr/bin/env python3
"""Focused, dependency-free checks for the Stage 1 observable verifier."""

from __future__ import annotations

import json
import sys
import unittest
from copy import deepcopy
from pathlib import Path
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parent))

from verify_majorana_observables import (
    CERTIFICATE_SCHEMA,
    VerificationError,
    check_end_resolved_ldos,
    check_nambu_phs_residual,
    parse_ldos,
    parse_end_ldos,
    validate_certificate,
    validate_certificate_shape,
    validate_execution_provenance,
    validate_operational_failure_certificate,
    validate_stage1_artifact,
    verify_outputs,
)
from benchmark_controlled_majorana_stage1 import (
    acceptance_failure,
    compare_runs,
    comparison_skip_message,
    _benchmark_environment,
    _validate_artifacts,
    finalize_certificate,
    format_measurement,
)

EXPECTED_ARTIFACTS = (
    "bulk_bdg_dispersion.dat",
    "bulk_bdg_spectral.dat",
    "bulk_bdg_minigap_sweep.dat",
    "finite_wire_spectrum.dat",
    "finite_wire_majorana_profiles.dat",
    "finite_wire_ldos_ends.dat",
    "topology_stage1_numerical_certificate.json",
)

def test_three_column_ldos_preserves_the_ldos_value() -> None:
    """The U9 parser must retain all three values instead of truncating LDOS."""
    with TemporaryDirectory(prefix="majorana-ldos-red-") as directory:
        path = Path(directory) / "ldos.dat"
        path.write_text("# Columns: r E LDOS\n1 0.0 42.0\n", encoding="utf-8")
        rows = parse_ldos(path)

    assert rows == [(1.0, 0.0, 42.0)], (
        "three-column parser dropped LDOS: expected (r, E, LDOS)"
    )


def test_three_column_ldos_rejects_extra_columns_and_nonfinite_values() -> None:
    with TemporaryDirectory(prefix="majorana-ldos-strict-") as directory:
        extra = Path(directory) / "extra.dat"
        extra.write_text("1 0.0 42.0 99.0\n", encoding="utf-8")
        try:
            parse_ldos(extra)
        except VerificationError:
            pass
        else:
            raise AssertionError("extra LDOS columns must fail closed")

        nonfinite = Path(directory) / "nonfinite.dat"
        nonfinite.write_text("1 0.0 nan\n", encoding="utf-8")
        try:
            parse_ldos(nonfinite)
        except VerificationError:
            pass
        else:
            raise AssertionError("non-finite LDOS must fail closed")


def test_zero_bias_end_peak_is_distinguished_from_hard_gapped_center() -> None:
    rows = [
        (0.0, 0.0, 10.0),
        (1.0, 0.0, 0.0),
        (2.0, 0.0, 8.0),
    ]
    summary = check_end_resolved_ldos(rows)
    assert summary["left_zero_bias_ldos"] == 10.0
    assert summary["right_zero_bias_ldos"] == 8.0
    assert summary["center_to_end_ratio"] == 0.0
    assert summary["center_gap_max_ldos"] == 0.0


def test_center_gap_is_checked_through_the_declared_energy_window() -> None:
    rows = [
        (-0.001, 10.0, 1.0, 8.0),
        (0.0, 10.0, 0.0, 8.0),
        (0.001, 10.0, 0.0, 8.0),
    ]
    try:
        check_end_resolved_ldos(rows, bulk_gap_window=(-0.001, 0.001))
    except VerificationError as exc:
        assert "gap" in str(exc)
    else:
        raise AssertionError("a center LDOS peak away from zero must fail")


def test_zero_bias_check_is_not_vacuous() -> None:
    rows = [(0.0, 0.001, 10.0), (1.0, 0.001, 0.0), (2.0, 0.001, 8.0)]
    try:
        check_end_resolved_ldos(rows)
    except VerificationError as exc:
        assert "sampled energy" in str(exc)
    else:
        raise AssertionError("an LDOS grid without E=0 must not pass")


def test_nambu_phs_check_is_not_vacuous() -> None:
    rows = [(1.0, 2.0, 0.0), (2.0, 0.0, 2.0)]
    assert check_nambu_phs_residual(rows) == 0.0
    try:
        check_nambu_phs_residual([(1.0, 2.0, 0.0)])
    except VerificationError as exc:
        assert "both sectors" in str(exc)
    else:
        raise AssertionError("an empty Nambu sector must not pass vacuously")


def _certificate() -> dict[str, object]:
    return {
        "schema": CERTIFICATE_SCHEMA,
        "stage": 1,
        "status": "PASS",
        "verdict": "PASS",
        "overall_pass": True,
        "metadata": {
            "material": "InAs",
            "confinement": "controlled_wire",
            "solver": "dense LAPACK zheev",
            "magnetic_field_axis": "x",
            "orbital_coupling": "disabled",
            "length_unit": "Angstrom",
            "energy_unit": "eV",
            "length_z_A": 20000.0,
            "a_z_A": 100.0,
            "num_modes": 2,
            "B_cert_T": 0.631,
            "B_c_T": 0.620,
            "alpha_rashba_eV_A": 0.2,
            "delta_zero_meV": 0.2,
            "chemical_potential_offset_meV": 0.5,
            "reference_host": "broly",
            "physical_cores": 12,
            "workers_used": 12,
            "blas_threads": 1,
            "wall_seconds": 59.0,
            "peak_rss_kib": 512000,
        },
        "tier1_normal_state": {
            "hermiticity_residual_eV": 0.0,
            "kramers_residual_eV": 0.0,
            "minimum_cb_purity": 0.95,
            "tolerances": {
                "hermiticity_residual_eV_lt": 1.0e-12,
                "kramers_residual_eV_lt": 1.0e-6,
                "minimum_cb_purity_ge": 0.9,
            },
            "pass": True,
        },
        "tier2_bulk_bdg": {
            "cross_momentum_phs_residual_eV": 0.0,
            "pfaffian_low_zero": 1.0,
            "pfaffian_low_pi": 1.0,
            "pfaffian_high_zero": -1.0,
            "pfaffian_high_pi": 1.0,
            "invariant_low": 1,
            "invariant_high": -1,
            "tolerances": {
                "cross_momentum_phs_residual_eV_lt": 1.0e-12,
                "invariant_low": 1,
                "invariant_high": -1,
            },
            "pass": True,
        },
        "tier3_finite_wire_majorana": {
            "near_zero_pair_max_eV": 1.0e-8,
            "gap_isolation_ratio": 400.0,
            "localization_left_half": 0.96,
            "localization_right_half": 0.96,
            "left_right_overlap": 0.01,
            "electron_hole_balance_max": 0.0,
            "finite_wire_xi_residual": 0.0,
            "majorana_polarization_half": -0.95,
            "coherence_length_A": 1000.0,
            "decay_log_rmse": 0.0,
            "decay": {
                "log_rmse_max": 0.5,
                "pass": True,
            },
            "length_splitting": {
                "points": 7,
                "turning_points": 2,
                "length_start_A": 10000.0,
                "length_end_A": 30000.0,
                "splitting_min_eV": 1.0e-8,
                "splitting_max_eV": 1.0e-6,
                "lengths_A": [10000.0, 12000.0, 15000.0, 18000.0, 22000.0, 26000.0, 30000.0],
                "splittings_eV": [1.0e-6, 5.0e-7, 7.0e-7, 2.0e-7, 3.0e-7, 5.0e-8, 1.0e-8],
                "tolerances": {
                    "minimum_turning_points": 2,
                    "envelope": "decreasing",
                },
                "pass": True,
            },
            "ldos": {
                "broadening_eV": 1.0e-6,
                "bulk_gap_window_max_abs_eV": 1.0e-5,
                "left_zero_bias": 10.0,
                "center_zero_bias": 0.0,
                "right_zero_bias": 8.0,
                "center_to_end_ratio": 0.0,
                "center_max_in_gap": 0.0,
                "center_max_to_end_ratio": 0.0,
                "tolerances": {
                    "both_end_zero_bias_positive": True,
                    "center_to_end_ratio_lt": 1.0e-4,
                    "center_max_to_end_ratio_lt": 1.0e-4,
                },
                "pass": True,
            },
            "tolerances": {
                "near_zero_pair_max_eV_lt": 1.0e-6,
                "gap_isolation_ratio_gt": 100.0,
                "localization_each_gt": 0.95,
                "overlap_lt": 0.05,
                "electron_hole_balance_lt": 1.0e-12,
                "xi_residual_lt": 1.0e-12,
                "abs_polarization_gt": 0.90,
            },
            "pass": True,
        },
        "residuals": {
            "hermiticity_eV": 0.0,
            "kramers_eV": 0.0,
            "phs_eV": 0.0,
            "finite_wire_xi_eV": 0.0,
            "decay_log_rmse": 0.0,
        },
        "artifacts": list(EXPECTED_ARTIFACTS),
    }


def _write_comparison_artifacts(output: Path) -> None:
    dispersion_rows = [
        "0.0 " + " ".join("0.0" for _ in range(8))
        for _ in range(21)
    ]
    spectrum_rows = [
        "0.0 " + " ".join("1.0" for _ in range(10))
        for _ in range(5)
    ]
    spectral_rows = [
        f"0.0 0.0 {1.0 + index:.1f}" for index in range(21 * 101)
    ]
    minigap_rows = [
        f"{index * 0.1:.1f} 0.0 0.0 0.0 0.0 1 topological"
        for index in range(11)
    ]
    profile_rows = [
        f"{index * 100.0:.1f} 1.0 1.0 0.0" for index in range(200)
    ]
    ldos_rows = [
        f"{(index - 50) * 1.0e-5:.8e} 1.0 0.0 1.0" for index in range(101)
    ]
    rows = {
        "bulk_bdg_dispersion.dat": "# Bulk BdG Dispersion\n"
        "# Points: nkz=21 nbands=8\n"
        "# Columns: kz (1/Angstrom)  E_1  E_2  ...  E_N (eV)\n"
        + "\n".join(dispersion_rows)
        + "\n",
        "bulk_bdg_spectral.dat": "# Bulk BdG Spectral Function A(kz, E)\n"
        "# Columns: kz (1/Angstrom)    E (eV)    A(kz,E) (1/eV)\n"
        + "\n".join(spectral_rows)
        + "\n",
        "bulk_bdg_minigap_sweep.dat": "# Bulk BdG Minigap Sweep\n"
        "# Columns: B_T  mu_eV  E_gap_k0_eV  E_bulk_min_eV  kz_star_invA  M_inv  phase_label\n"
        + "\n".join(minigap_rows)
        + "\n",
        "finite_wire_spectrum.dat": "# Finite Wire Subband Spectrum vs Transverse Magnetic Field B_x\n"
        "# Points: n_B=5 n_levels=10\n"
        "# Columns: B_x (T)  E_1  E_2  ...  E_N (eV)\n"
        + "\n".join(spectrum_rows)
        + "\n",
        "finite_wire_majorana_profiles.dat": "# Finite Wire Majorana Spatial Profiles\n"
        "# Points: n_z=200\n"
        "# Columns: z (Angstrom)  |gamma_L(z)|^2  |gamma_R(z)|^2  P_M(z)\n"
        + "\n".join(profile_rows)
        + "\n",
        "finite_wire_ldos_ends.dat": "# Controlled Stage 1 finite-wire end-resolved LDOS\n"
        "# Columns: E (eV)  rho(z=0,E)  rho(z=L/2,E)  rho(z=L,E)\n"
        + "\n".join(ldos_rows)
        + "\n",
    }
    for artifact, contents in rows.items():
        (output / artifact).write_text(contents, encoding="utf-8")


class ExecutionProvenanceTests(unittest.TestCase):
    def test_minimal_operational_failure_certificate_has_exact_schema(self) -> None:
        failure = {
            "schema": CERTIFICATE_SCHEMA,
            "stage": 1,
            "status": "FAIL",
            "verdict": "FAIL",
            "overall_pass": False,
            "error": "preflight rejected",
            "tier1_normal_state": {"pass": False},
            "tier2_bulk_bdg": {"pass": False},
            "tier3_finite_wire_majorana": {"pass": False},
            "artifacts": [],
        }
        self.assertEqual(validate_operational_failure_certificate(failure), failure)
        self.assertEqual(validate_certificate_shape(failure), failure)
        with self.assertRaisesRegex(VerificationError, "no physical evidence"):
            validate_certificate(failure)

    def test_minimal_operational_failure_rejects_shape_drift(self) -> None:
        failure = {
            "schema": CERTIFICATE_SCHEMA,
            "stage": 1,
            "status": "FAIL",
            "verdict": "FAIL",
            "overall_pass": False,
            "error": "preflight rejected",
            "tier1_normal_state": {"pass": False},
            "tier2_bulk_bdg": {"pass": False},
            "tier3_finite_wire_majorana": {"pass": False},
            "artifacts": [],
        }
        for mutation in (
            {"error": ""},
            {"tier1_normal_state": {"pass": True}},
            {"artifacts": ["unexpected.dat"]},
            {"extra": 1},
        ):
            with self.subTest(mutation=mutation):
                bad = deepcopy(failure)
                bad.update(mutation)
                with self.assertRaises(VerificationError):
                    validate_certificate_shape(bad)

    def test_minimal_operational_failure_manifest_is_verifiable(self) -> None:
        with TemporaryDirectory(prefix="majorana-operational-fail-") as directory:
            output = Path(directory)
            certificate = {
                "schema": CERTIFICATE_SCHEMA,
                "stage": 1,
                "status": "FAIL",
                "verdict": "FAIL",
                "overall_pass": False,
                "error": "preflight rejected",
                "tier1_normal_state": {"pass": False},
                "tier2_bulk_bdg": {"pass": False},
                "tier3_finite_wire_majorana": {"pass": False},
                "artifacts": [],
            }
            (output / EXPECTED_ARTIFACTS[-1]).write_text(json.dumps(certificate), encoding="utf-8")
            self.assertEqual(_validate_artifacts(output), certificate)

    def test_valid_execution_provenance_is_accepted(self) -> None:
        self.assertEqual(validate_certificate(_certificate())["metadata"]["workers_used"], 12)

    def test_missing_execution_provenance_is_rejected(self) -> None:
        for key in (
            "reference_host",
            "physical_cores",
            "workers_used",
            "blas_threads",
            "wall_seconds",
            "peak_rss_kib",
        ):
            with self.subTest(key=key):
                bad = deepcopy(_certificate())
                del bad["metadata"][key]
                with self.assertRaisesRegex(VerificationError, key):
                    validate_certificate(bad)

    def test_invalid_execution_provenance_is_rejected(self) -> None:
        invalid_values = {
            "reference_host": "not-broly",
            "physical_cores": 0,
            "workers_used": True,
            "blas_threads": 1.5,
            "wall_seconds": float("nan"),
            "peak_rss_kib": -1,
        }
        for key, value in invalid_values.items():
            with self.subTest(key=key):
                bad = deepcopy(_certificate())
                bad["metadata"][key] = value
                with self.assertRaises(VerificationError):
                    validate_certificate(bad)

    def test_resource_excess_is_rejected(self) -> None:
        excess_values = {
            "workers_used": 13,
            "blas_threads": 2,
            "wall_seconds": 60.000001,
            "peak_rss_kib": 512001,
        }
        for key, value in excess_values.items():
            with self.subTest(key=key):
                bad = deepcopy(_certificate())
                bad["metadata"][key] = value
                with self.assertRaisesRegex(VerificationError, rf"{key}.*{value}"):
                    validate_certificate(bad)

    def test_sixty_second_wall_limit_is_inclusive(self) -> None:
        measured = deepcopy(_certificate())
        measured["metadata"]["wall_seconds"] = 60.0
        self.assertEqual(validate_execution_provenance(measured["metadata"])["wall_seconds"], 60.0)

    def test_normal_validation_still_rejects_a_physical_fail(self) -> None:
        bad = deepcopy(_certificate())
        bad["status"] = "FAIL"
        bad["verdict"] = "FAIL"
        bad["overall_pass"] = False
        with self.assertRaisesRegex(VerificationError, "verdict is FAIL"):
            validate_certificate(bad)

    def test_execution_validation_preserves_a_physical_fail(self) -> None:
        measured = deepcopy(_certificate())
        measured["status"] = "FAIL"
        measured["verdict"] = "FAIL"
        measured["overall_pass"] = False
        self.assertFalse(validate_certificate_shape(measured)["overall_pass"])

    def test_shape_validation_keeps_resource_measurement_separate(self) -> None:
        measured = deepcopy(_certificate())
        measured["metadata"]["wall_seconds"] = 60.000001
        self.assertEqual(validate_certificate_shape(measured)["metadata"]["wall_seconds"], 60.000001)
        with self.assertRaisesRegex(VerificationError, "wall_seconds"):
            validate_execution_provenance(measured["metadata"])


class SelectedLatticeTests(unittest.TestCase):
    def setUp(self):
        self.cert = _certificate()
        self.cert.update(status="FAIL", verdict="FAIL", overall_pass=False)
        self.cert["metadata"].update(finite_solver="DENSE",
                                     finite_ldos_method="full dense eigensystem spectral sum")
        self.cert["artifacts"].insert(-1, "selected_field_lattice_witness.dat")
        self.cert["selected_field_lattice"] = {
            "source": "same_original_finite_wire_blocks", "original_blocks_modified": False,
            "original_class_d_certified": False, "field_T": 0.631, "pitch_A": 100.0,
            "trim_candidate": -1, "trim_status": 0, "gap_status": 0, "evaluation_count": 51,
            "global_gap_certified": True, "global_gap_eV": [1e-6, 9e-6],
            "reference": {
                "scope": "canonical_reference", "physical_certificate": False, "status": 0,
                "endpoints_certified": True, "gap_certified": True, "resolved": True,
                "pf_zero": [-2e-7, -1e-7], "pf_pi": [0.1, 0.2], "sign_product": -1,
                "phs_defect_bound_eV": [0.0, 1e-8], "gap_eV": [9e-7, 1e-5],
            },
        }
        finite = self.cert["tier3_finite_wire_majorana"]
        finite["pass"] = False
        finite["gap_isolation_ratio"] = 39.136916
        finite["ldos"].update(window_source="same_block_global_gap_upper_bound",
                              window_valid=True, continuous_coverage_certified=False,
                              sample_enclosures_certified=False, bulk_gap_window_max_abs_eV=4.5e-6)

    def test_rejected_control_still_requires_consistent_witness(self):
        self.assertFalse(validate_certificate_shape(self.cert)["overall_pass"])
        with self.assertRaisesRegex(VerificationError, "verdict is FAIL"):
            validate_certificate(self.cert)
        for key, value in (("sign_product", 1), ("physical_certificate", True),
                           ("gap_eV", [1e-6, 9e-6]), ("pf_zero", [1e-6, -1e-6])):
            with self.subTest(key=key), self.assertRaises(VerificationError):
                bad = deepcopy(self.cert)
                bad["selected_field_lattice"]["reference"][key] = value
                validate_certificate_shape(bad)

    def test_certified_gap_requires_positive_pitch_and_three_evaluations(self):
        lattice = self.cert["selected_field_lattice"]
        for count in (0, 1, 2):
            lattice["evaluation_count"] = count
            with self.assertRaisesRegex(VerificationError, "invalid certified global gap"):
                validate_certificate_shape(self.cert)
        lattice["evaluation_count"] = 3
        validate_certificate_shape(self.cert)
        for pitch in (0, -1):
            lattice["pitch_A"] = self.cert["metadata"]["a_z_A"] = pitch
            with self.assertRaisesRegex(VerificationError, "pitch must be positive"):
                validate_certificate_shape(self.cert)

    def test_selected_window_excludes_plot_only_samples(self):
        from verify_majorana_observables import _lattice_fields

        self.cert.update(status="PASS", verdict="PASS", overall_pass=True)
        finite = self.cert["tier3_finite_wire_majorana"]
        finite["pass"] = True
        finite["gap_isolation_ratio"] = 400.0
        with TemporaryDirectory() as directory:
            output = Path(directory)
            _write_comparison_artifacts(output)
            (output / EXPECTED_ARTIFACTS[-1]).write_text(json.dumps(self.cert))
            witness = output / "selected_field_lattice_witness.dat"
            fields = _lattice_fields(self.cert)
            lines = []
            for key, value in fields.items():
                if type(value) is bool:
                    value = "T" if value else "F"
                lines.append(f"{key} = {value}")
            witness.write_text("\n".join(lines))

            ldos = output / "finite_wire_ldos_ends.dat"
            samples = ldos.read_text().splitlines()
            samples[51] = "-1e-5 1 1 1"
            samples.insert(53, "4.5e-6 1 0 1")
            samples.insert(52, "-4.5e-6 1 0 1")
            ldos.write_text("\n".join(samples))
            for override in (None, ldos):
                result = verify_outputs(output, ldos=override)
                self.assertEqual(0.0, result["ldos"]["center_gap_max_ldos"])
            samples[52] = "-4.5e-6 1 1 1"
            ldos.write_text("\n".join(samples))
            with self.assertRaisesRegex(VerificationError, "maximum center LDOS"):
                verify_outputs(output)
            witness.write_text("\n".join(lines + [lines[0]]))
            with self.assertRaisesRegex(VerificationError, "lattice witness differs"):
                verify_outputs(output)

    def test_feast_cannot_claim_tier_two(self):
        self.cert["metadata"].update(finite_solver="FEAST", solver="native FEAST ENERGY windows",
                                     finite_ldos_method="complete recursive block resolvent")
        with self.assertRaisesRegex(VerificationError, "FEAST"):
            validate_certificate_shape(self.cert)
        self.cert["tier2_bulk_bdg"]["pass"] = False
        self.assertFalse(validate_certificate_shape(self.cert)["overall_pass"])

    def test_selected_window_requires_both_extra_samples(self):
        with TemporaryDirectory() as directory:
            output = Path(directory)
            _write_comparison_artifacts(output)
            path = output / "finite_wire_ldos_ends.dat"
            with self.assertRaisesRegex(VerificationError, "103 data rows"):
                validate_stage1_artifact(path, path.name, self.cert)
            lines = path.read_text().splitlines()
            lines.insert(53, "4.5e-6 1 0 1")
            lines.insert(52, "-4.5e-6 1 0 1")
            path.write_text("\n".join(lines))
            self.assertEqual(103, len(validate_stage1_artifact(path, path.name, self.cert)))
            lines[52] = "-4.0e-6 1 0 1"
            path.write_text("\n".join(lines))
            with self.assertRaisesRegex(VerificationError, "LDOS samples"):
                validate_stage1_artifact(path, path.name, self.cert)

    def test_relaxed_self_reported_isolation_cannot_pass(self):
        bad = _certificate()
        finite = bad["tier3_finite_wire_majorana"]
        finite["gap_isolation_ratio"] = 100.0
        finite["tolerances"]["gap_isolation_ratio_gt"] = 1.0
        with self.assertRaisesRegex(VerificationError, "Majorana observable gate"):
            validate_certificate(bad)


class BenchmarkHarnessTests(unittest.TestCase):
    def test_measurement_summary_uses_recorded_host_and_core_count(self) -> None:
        summary = format_measurement({
            "reference_host": "measured-host",
            "physical_cores": 7,
            "workers_used": 1,
            "blas_threads": 1,
            "wall_seconds": 2.5,
            "peak_rss_kib": 1234,
        })
        self.assertIn("host=measured-host physical_cores=7", summary)

    def test_comparison_is_not_claimed_after_a_resource_failure(self) -> None:
        message = comparison_skip_message({"resource_error": "wall_seconds=61 exceeds 60"})
        self.assertRegex(message, r"^SKIP:.*not claimed.*resource gate failed")

    def test_physical_fail_is_separate_from_resource_acceptance(self) -> None:
        measured = {"resource_error": None, "physical_pass": False}
        self.assertIsNone(acceptance_failure(measured))
        self.assertRegex(
            comparison_skip_message(measured),
            r"^SKIP:.*not claimed.*scientific verdict is FAIL",
        )
        self.assertIsNone(comparison_skip_message({"resource_error": None, "physical_pass": True}))
        self.assertIsNone(acceptance_failure({"resource_error": None, "physical_pass": True}))

    def test_finalizer_atomically_adds_measurements_without_changing_verdict(self) -> None:
        with TemporaryDirectory(prefix="majorana-finalize-") as directory:
            path = Path(directory) / "certificate.json"
            certificate = _certificate()
            certificate["metadata"] = {
                key: value for key, value in certificate["metadata"].items()
                if key not in {
                    "reference_host", "physical_cores", "workers_used", "blas_threads",
                    "wall_seconds", "peak_rss_kib",
                }
            }
            certificate["status"] = "FAIL"
            certificate["verdict"] = "FAIL"
            certificate["overall_pass"] = False
            path.write_text(json.dumps(certificate), encoding="utf-8")

            finalized = finalize_certificate(
                path,
                reference_host="broly",
                physical_cores=12,
                workers_used=12,
                blas_threads=1,
                wall_seconds=2.5,
                peak_rss_kib=123456,
            )

            self.assertEqual(finalized["verdict"], "FAIL")
            self.assertEqual(json.loads(path.read_text(encoding="utf-8")), finalized)
            self.assertEqual(finalized["metadata"]["peak_rss_kib"], 123456)
            self.assertEqual([item.name for item in Path(directory).iterdir()], ["certificate.json"])

    def test_resource_failure_atomically_marks_certificate_fail(self) -> None:
        with TemporaryDirectory(prefix="majorana-resource-fail-") as directory:
            path = Path(directory) / "certificate.json"
            certificate = _certificate()
            certificate["metadata"] = {
                key: value for key, value in certificate["metadata"].items()
                if key not in {
                    "reference_host", "physical_cores", "workers_used", "blas_threads",
                    "wall_seconds", "peak_rss_kib",
                }
            }
            path.write_text(json.dumps(certificate), encoding="utf-8")

            finalized = finalize_certificate(
                path,
                reference_host="broly",
                physical_cores=12,
                workers_used=12,
                blas_threads=1,
                wall_seconds=61.0,
                peak_rss_kib=123456,
                resource_error="wall_seconds=61 exceeds 60",
            )

            self.assertEqual(
                (finalized["status"], finalized["verdict"], finalized["overall_pass"]),
                ("FAIL", "FAIL", False),
            )
            self.assertEqual(json.loads(path.read_text(encoding="utf-8")), finalized)

    def test_benchmark_environment_clamps_openmp_and_blas_threads(self) -> None:
        environment = _benchmark_environment(12, {
            "OMP_THREAD_LIMIT": "1",
            "MKL_NUM_THREADS": "8",
            "MKL_DOMAIN_NUM_THREADS": "8",
            "OPENBLAS_NUM_THREADS": "8",
            "BLAS_NUM_THREADS": "8",
            "GOTO_NUM_THREADS": "8",
        })
        self.assertEqual(environment["OMP_NUM_THREADS"], "12")
        self.assertEqual(environment["OMP_THREAD_LIMIT"], "12")
        self.assertEqual(environment["MKL_NUM_THREADS"], "1")
        self.assertNotIn("MKL_DOMAIN_NUM_THREADS", environment)
        self.assertEqual(environment["BLAS_NUM_THREADS"], "1")
        self.assertEqual(environment["OPENBLAS_NUM_THREADS"], "1")
        self.assertEqual(environment["GOTO_NUM_THREADS"], "1")

    def test_serial_parallel_comparison_requires_exact_artifact_bytes(self) -> None:
        with TemporaryDirectory(prefix="majorana-compare-") as directory:
            root = Path(directory)
            serial = root / "serial"
            parallel = root / "parallel"
            serial.mkdir()
            parallel.mkdir()
            for output, workers in ((serial, 1), (parallel, 12)):
                certificate = _certificate()
                certificate["metadata"]["workers_used"] = workers
                (output / EXPECTED_ARTIFACTS[-1]).write_text(
                    json.dumps(certificate), encoding="utf-8"
                )
                _write_comparison_artifacts(output)

            spectrum = parallel / "finite_wire_spectrum.dat"
            contents = spectrum.read_text(encoding="utf-8")
            spectrum.write_text(contents.replace("0.0 1.0", "0.0 1.000000000000005", 1), encoding="utf-8")
            with self.assertRaisesRegex(VerificationError, "finite_wire_spectrum.dat"):
                compare_runs(serial, parallel)

    def test_serial_parallel_comparison_rejects_harmless_whitespace_drift(self) -> None:
        with TemporaryDirectory(prefix="majorana-whitespace-compare-") as directory:
            root = Path(directory)
            serial = root / "serial"
            parallel = root / "parallel"
            serial.mkdir()
            parallel.mkdir()
            for output, workers in ((serial, 1), (parallel, 12)):
                certificate = _certificate()
                certificate["metadata"]["workers_used"] = workers
                (output / EXPECTED_ARTIFACTS[-1]).write_text(
                    json.dumps(certificate), encoding="utf-8"
                )
                _write_comparison_artifacts(output)

            spectrum = parallel / "finite_wire_spectrum.dat"
            spectrum.write_text(spectrum.read_text(encoding="utf-8").replace("\n0.0", "\n 0.0", 1), encoding="utf-8")
            with self.assertRaisesRegex(VerificationError, "finite_wire_spectrum.dat"):
                compare_runs(serial, parallel)

    def test_static_artifacts_require_locked_headers_and_row_counts(self) -> None:
        expected_rows = {
            "bulk_bdg_spectral.dat": 21 * 101,
            "bulk_bdg_minigap_sweep.dat": 11,
            "finite_wire_majorana_profiles.dat": 200,
            "finite_wire_ldos_ends.dat": 101,
        }
        with TemporaryDirectory(prefix="majorana-static-schema-") as directory:
            output = Path(directory)
            _write_comparison_artifacts(output)
            certificate = _certificate()
            for name, count in expected_rows.items():
                with self.subTest(name=name):
                    validate_stage1_artifact(output / name, name, certificate)
                    lines = (output / name).read_text(encoding="utf-8").splitlines()
                    data = [line for line in lines if line and not line.startswith("#")]
                    self.assertEqual(len(data), count)

            truncated = output / "bulk_bdg_spectral.dat"
            lines = truncated.read_text(encoding="utf-8").splitlines()
            truncated.write_text("\n".join(lines[:-1]) + "\n", encoding="utf-8")
            with self.assertRaisesRegex(VerificationError, "bulk_bdg_spectral.dat.*2121"):
                validate_stage1_artifact(truncated, "bulk_bdg_spectral.dat", certificate)

            missing_header = output / "finite_wire_ldos_ends.dat"
            lines = missing_header.read_text(encoding="utf-8").splitlines()
            missing_header.write_text("\n".join(lines[2:]) + "\n", encoding="utf-8")
            with self.assertRaisesRegex(VerificationError, "finite_wire_ldos_ends.dat.*header"):
                validate_stage1_artifact(missing_header, "finite_wire_ldos_ends.dat", certificate)

    def test_dynamic_artifacts_require_locked_headers(self) -> None:
        required_headers = {
            "bulk_bdg_dispersion.dat": (
                "# Bulk BdG Dispersion",
                "# Points: nkz=21 nbands=8",
                "# Columns: kz (1/Angstrom)  E_1  E_2  ...  E_N (eV)",
            ),
            "finite_wire_spectrum.dat": (
                "# Finite Wire Subband Spectrum vs Transverse Magnetic Field B_x",
                "# Points: n_B=5 n_levels=10",
                "# Columns: B_x (T)  E_1  E_2  ...  E_N (eV)",
            ),
        }
        with TemporaryDirectory(prefix="majorana-dynamic-headers-") as directory:
            output = Path(directory)
            _write_comparison_artifacts(output)
            certificate = _certificate()
            for name, headers in required_headers.items():
                original = (output / name).read_text(encoding="utf-8")
                for header in headers:
                    with self.subTest(name=name, header=header):
                        contents = original.replace(header + "\n", "", 1)
                        (output / name).write_text(contents, encoding="utf-8")
                        with self.assertRaisesRegex(VerificationError, f"{name}.*header"):
                            validate_stage1_artifact(output / name, name, certificate)
                (output / name).write_text(original, encoding="utf-8")

    def test_json_comparison_ignores_only_execution_measurements(self) -> None:
        with TemporaryDirectory(prefix="majorana-json-compare-") as directory:
            root = Path(directory)
            serial = root / "serial"
            parallel = root / "parallel"
            serial.mkdir()
            parallel.mkdir()
            for output, workers in ((serial, 1), (parallel, 12)):
                certificate = _certificate()
                certificate["metadata"]["workers_used"] = workers
                (output / EXPECTED_ARTIFACTS[-1]).write_text(
                    json.dumps(certificate), encoding="utf-8"
                )
                _write_comparison_artifacts(output)

            certificate = json.loads((parallel / EXPECTED_ARTIFACTS[-1]).read_text(encoding="utf-8"))
            certificate["tier3_finite_wire_majorana"]["gap_isolation_ratio"] = 400.000001
            (parallel / EXPECTED_ARTIFACTS[-1]).write_text(json.dumps(certificate), encoding="utf-8")
            with self.assertRaisesRegex(VerificationError, "gap_isolation_ratio"):
                compare_runs(serial, parallel)

    def test_serial_parallel_comparison_rejects_malformed_artifact_tokens(self) -> None:
        with TemporaryDirectory(prefix="majorana-malformed-compare-") as directory:
            root = Path(directory)
            serial = root / "serial"
            parallel = root / "parallel"
            serial.mkdir()
            parallel.mkdir()
            for output, workers in ((serial, 1), (parallel, 12)):
                certificate = _certificate()
                certificate["metadata"]["workers_used"] = workers
                (output / EXPECTED_ARTIFACTS[-1]).write_text(
                    json.dumps(certificate), encoding="utf-8"
                )
                _write_comparison_artifacts(output)
            (serial / "bulk_bdg_spectral.dat").write_text(
                "# fixture\n0.0 nope 1.0\n", encoding="utf-8"
            )
            with self.assertRaisesRegex(VerificationError, "malformed numeric token"):
                compare_runs(serial, parallel)

    def test_serial_parallel_comparison_rejects_two_column_dynamic_artifacts(self) -> None:
        with TemporaryDirectory(prefix="majorana-dynamic-columns-") as directory:
            root = Path(directory)
            serial = root / "serial"
            parallel = root / "parallel"
            serial.mkdir()
            parallel.mkdir()
            for output, workers in ((serial, 1), (parallel, 12)):
                certificate = _certificate()
                certificate["metadata"]["workers_used"] = workers
                (output / EXPECTED_ARTIFACTS[-1]).write_text(
                    json.dumps(certificate), encoding="utf-8"
                )
                _write_comparison_artifacts(output)
            malformed = "# Points: nkz=21 nbands=8\n" + "\n".join(
                "0.0 0.0" for _ in range(21)
            ) + "\n"
            (serial / "bulk_bdg_dispersion.dat").write_text(malformed, encoding="utf-8")
            (parallel / "bulk_bdg_dispersion.dat").write_text(malformed, encoding="utf-8")
            with self.assertRaisesRegex(VerificationError, "bulk_bdg_dispersion.dat"):
                compare_runs(serial, parallel)

    def test_serial_parallel_comparison_rejects_two_column_finite_spectrum(self) -> None:
        with TemporaryDirectory(prefix="majorana-finite-columns-") as directory:
            root = Path(directory)
            serial = root / "serial"
            parallel = root / "parallel"
            serial.mkdir()
            parallel.mkdir()
            for output, workers in ((serial, 1), (parallel, 12)):
                certificate = _certificate()
                certificate["metadata"]["workers_used"] = workers
                (output / EXPECTED_ARTIFACTS[-1]).write_text(
                    json.dumps(certificate), encoding="utf-8"
                )
                _write_comparison_artifacts(output)
            malformed = "# Points: n_B=5 n_levels=10\n" + "\n".join(
                "0.0 0.0" for _ in range(5)
            ) + "\n"
            (serial / "finite_wire_spectrum.dat").write_text(malformed, encoding="utf-8")
            (parallel / "finite_wire_spectrum.dat").write_text(malformed, encoding="utf-8")
            with self.assertRaisesRegex(VerificationError, "finite_wire_spectrum.dat"):
                compare_runs(serial, parallel)

    def test_serial_parallel_comparison_checks_certificate_observables(self) -> None:
        with TemporaryDirectory(prefix="majorana-cert-compare-") as directory:
            root = Path(directory)
            serial = root / "serial"
            parallel = root / "parallel"
            serial.mkdir()
            parallel.mkdir()
            for output, workers in ((serial, 1), (parallel, 12)):
                certificate = _certificate()
                certificate["metadata"]["workers_used"] = workers
                (output / EXPECTED_ARTIFACTS[-1]).write_text(
                    json.dumps(certificate), encoding="utf-8"
                )
                _write_comparison_artifacts(output)

            certificate = json.loads((parallel / EXPECTED_ARTIFACTS[-1]).read_text(encoding="utf-8"))
            certificate["tier3_finite_wire_majorana"]["gap_isolation_ratio"] = 401.0
            (parallel / EXPECTED_ARTIFACTS[-1]).write_text(json.dumps(certificate), encoding="utf-8")
            with self.assertRaisesRegex(VerificationError, "gap_isolation_ratio"):
                compare_runs(serial, parallel)


def test_certificate_schema_verdict_and_residual_metadata() -> None:
    assert validate_certificate(_certificate())["verdict"] == "PASS"

    bad = _certificate()
    bad["residuals"] = {
        "hermiticity_eV": 0.0,
        "kramers_eV": 0.0,
        "phs_eV": 1.0e-6,
        "finite_wire_xi_eV": 0.0,
        "decay_log_rmse": 0.0,
    }
    try:
        validate_certificate(bad)
    except VerificationError as exc:
        assert "PHS residual" in str(exc)
    else:
        raise AssertionError("large PHS residual must fail closed")

    bad = _certificate()
    bad["tier1_normal_state"]["minimum_cb_purity"] = float("nan")
    try:
        validate_certificate(bad)
    except VerificationError as exc:
        assert "non-finite" in str(exc)
    else:
        raise AssertionError("non-finite certificate metrics must fail closed")

    bad = _certificate()
    bad["overall_pass"] = False
    try:
        validate_certificate(bad)
    except VerificationError as exc:
        assert "overall_pass" in str(exc)
    else:
        raise AssertionError("inconsistent overall_pass must fail closed")

    bad = _certificate()
    bad["tier3_finite_wire_majorana"]["electron_hole_balance_max"] = 1.0e-6
    try:
        validate_certificate(bad)
    except VerificationError as exc:
        assert "Nambu/Xi" in str(exc)
    else:
        raise AssertionError("large finite-wire Nambu/Xi residual must fail closed")


def test_controlled_stage1_certificate_shape_is_accepted() -> None:
    assert validate_certificate(_certificate())["schema"] == CERTIFICATE_SCHEMA


def test_certificate_rejects_alias_schema_and_manifest_drift() -> None:
    bad = _certificate()
    bad["schema"] = "topology-stage1-numerical-certificate-v1"
    try:
        validate_certificate(bad)
    except VerificationError as exc:
        assert "schema" in str(exc)
    else:
        raise AssertionError("alternate certificate schema must fail closed")

    bad = _certificate()
    bad["artifacts"] = list(EXPECTED_ARTIFACTS) + ["unexpected.dat"]
    try:
        validate_certificate(bad)
    except VerificationError as exc:
        assert "artifacts" in str(exc)
    else:
        raise AssertionError("artifact manifest drift must fail closed")



def test_physical_fail_still_requires_full_nested_schema() -> None:
    bad = _certificate()
    bad["status"] = "FAIL"
    bad["verdict"] = "FAIL"
    bad["overall_pass"] = False
    del bad["tier3_finite_wire_majorana"]["ldos"]["pass"]
    try:
        validate_certificate_shape(bad)
    except VerificationError as exc:
        assert "certificate LDOS" in str(exc) or "keys are not exact" in str(exc)
    else:
        raise AssertionError("physical FAIL must still validate its nested schema")


def test_output_directory_verification_is_runnable_without_simulation() -> None:
    with TemporaryDirectory(prefix="majorana-output-") as directory:
        output = Path(directory)
        (output / "finite_wire_ldos_ends.dat").write_text(
            "# E left center right\n"
            "-1e-3 1e-4 2e-5 1e-4\n"
            "0.0 10.0 0.0 8.0\n"
            "1e-3 1e-4 2e-5 1e-4\n",
            encoding="utf-8",
        )
        (output / "topology_stage1_numerical_certificate.json").write_text(
            json.dumps(_certificate()), encoding="utf-8"
        )
        _write_comparison_artifacts(output)
        result = verify_outputs(output)
        assert result["ldos"]["center_to_end_ratio"] == 0.0
        (output / EXPECTED_ARTIFACTS[0]).unlink()
        try:
            verify_outputs(output)
        except VerificationError as exc:
            assert "artifact is missing" in str(exc)
        else:
            raise AssertionError("missing certificate artifact must fail closed")


def test_output_verification_rejects_two_column_dynamic_artifacts() -> None:
    with TemporaryDirectory(prefix="majorana-dynamic-verify-") as directory:
        output = Path(directory)
        (output / "finite_wire_ldos_ends.dat").write_text(
            "# E left center right\n"
            "-1e-3 1e-4 2e-5 1e-4\n"
            "0.0 10.0 0.0 8.0\n"
            "1e-3 1e-4 2e-5 1e-4\n",
            encoding="utf-8",
        )
        (output / "topology_stage1_numerical_certificate.json").write_text(
            json.dumps(_certificate()), encoding="utf-8"
        )
        _write_comparison_artifacts(output)
        malformed = "# Points: nkz=21 nbands=8\n" + "\n".join(
            "0.0 0.0" for _ in range(21)
        ) + "\n"
        (output / "bulk_bdg_dispersion.dat").write_text(malformed, encoding="utf-8")
        try:
            verify_outputs(output)
        except VerificationError as exc:
            assert "bulk_bdg_dispersion.dat" in str(exc)
        else:
            raise AssertionError("two-column bulk dispersion must fail closed")


_FUNCTION_TESTS = (
    test_three_column_ldos_preserves_the_ldos_value,
    test_three_column_ldos_rejects_extra_columns_and_nonfinite_values,
    test_zero_bias_end_peak_is_distinguished_from_hard_gapped_center,
    test_center_gap_is_checked_through_the_declared_energy_window,
    test_zero_bias_check_is_not_vacuous,
    test_nambu_phs_check_is_not_vacuous,
    test_certificate_schema_verdict_and_residual_metadata,
    test_controlled_stage1_certificate_shape_is_accepted,
    test_certificate_rejects_alias_schema_and_manifest_drift,
    test_physical_fail_still_requires_full_nested_schema,
    test_output_directory_verification_is_runnable_without_simulation,
    test_output_verification_rejects_two_column_dynamic_artifacts,
)


def load_tests(loader: unittest.TestLoader, tests: unittest.TestSuite, pattern: str | None) -> unittest.TestSuite:
    """Expose module-level verifier checks to unittest discovery as well."""

    suite = unittest.TestSuite(tests)
    suite.addTests(unittest.FunctionTestCase(function) for function in _FUNCTION_TESTS)
    return suite


if __name__ == "__main__":
    unittest.main()
