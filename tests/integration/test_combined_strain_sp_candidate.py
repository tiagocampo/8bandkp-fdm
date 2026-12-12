#!/usr/bin/env python3
"""Contract checks for the published nominal combined strain/SP candidate."""

from __future__ import annotations

from copy import deepcopy
import importlib
import inspect
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile

import numpy as np

import convergence_helpers


ROOT = Path(__file__).resolve().parents[2]
CANDIDATE = ROOT / "docs" / "lecture" / "evidence" / "combined-strain-sp-candidate.json"


def _require(condition, message=None):
    if not condition:
        raise AssertionError if message is None else AssertionError(message)


def _expect_rejection(payload, fragment):
    from verify_combined_strain_sp_candidate import validate_candidate_payload

    try:
        validate_candidate_payload(payload)
    except AssertionError as exc:
        _require(fragment in str(exc), str(exc))
    else:
        raise AssertionError(f"candidate accepted mutation requiring {fragment!r}")


def _with_contract_sp_evidence(payload):
    mutated = deepcopy(payload)
    z = [0.0, 1.0, 2.0]
    potential = [0.0, 0.0, 0.0]
    epsilon = [12.0, 12.0, 12.0]
    doping = [0.0, 0.0, 0.0]
    electrons = [0.0, 0.0, 0.0]
    holes = [0.0, 0.0, 0.0]
    profile = {
        "z_A": z,
        "potential_V": potential,
        "epsilon_r": epsilon,
        "doping_cm^-3": doping,
        "n_e_cm^-3": electrons,
        "n_h_cm^-3": holes,
    }
    mutated["cases"]["P"]["raw_evidence"].update({
        "convergence_summary": {"converged": True, "iterations": 1, "dphi": 0.0, "fermi_level": 0.0},
        "sc_phi": [[z[i], potential[i], epsilon[i], doping[i]] for i in range(3)],
        "sc_charge": [[z[i], electrons[i], holes[i]] for i in range(3)],
        "poisson_inputs": deepcopy(profile),
        "poisson_residual": {
            "z_A": [1.0],
            "lhs": [0.0],
            "rhs": [0.0],
            "residual": [0.0],
            "absolute_max": 0.0,
            "rhs_scale": 0.0,
            "relative": 0.0,
        },
        "final_profile": deepcopy(profile),
    })
    mutated["cases"]["P"]["gates"]["potential_change"]["value"] = 0.0
    mutated["cases"]["P"]["gates"]["charge_neutrality"]["value"] = 0.0
    mutated["cases"]["P"]["gates"]["poisson_residual"]["value"] = 0.0
    return mutated


def _publisher_smoke(payload):
    verifier = importlib.import_module("verify_combined_strain_sp_candidate")
    default_payload = verifier.make_candidate_payload(
        payload["cases"], payload["refinement"], controls=None
    )
    _require(set(default_payload["controls"]) >= {
        "k_parallel",
        "alternate_mixing",
        "fixed_fermi_repeatability",
        "zero_doping_diagnostic",
    })

    with tempfile.TemporaryDirectory(prefix="combined_candidate_publisher_") as work:
        root = Path(work)
        source_dir = root / "source"
        artifact_path = source_dir / "docs" / "lecture" / "evidence" / CANDIDATE.name
        artifact_path.parent.mkdir(parents=True)
        artifact_path.write_text(CANDIDATE.read_text(encoding="utf-8"), encoding="utf-8")
        executable = root / "build" / "src" / "bandStructure"
        executable.parent.mkdir(parents=True)
        executable.write_text("stub", encoding="utf-8")

        originals = {
            name: getattr(verifier, name)
            for name in ("run_case", "run_ticket_03_control_suite", "run_ticket_04_control_suite")
        }
        original_argv = sys.argv[:]
        try:
            verifier.run_case = lambda _build_dir, label: deepcopy(payload["cases"][label])
            verifier.run_ticket_03_control_suite = lambda _build_dir, _records: (
                deepcopy(payload["refinement"]),
                deepcopy(payload["controls"]),
            )
            verifier.run_ticket_04_control_suite = lambda _build_dir, _payload: {
                name: deepcopy(payload["controls"][name])
                for name in (
                    "k_parallel",
                    "alternate_mixing",
                    "fixed_fermi_repeatability",
                    "zero_doping_diagnostic",
                )
            }

            sys.argv = [verifier.__file__, str(root / "build"), str(source_dir)]
            _require(verifier.main() == 0)
            sys.argv = [
                verifier.__file__,
                str(root / "build"),
                str(source_dir),
                "--spatial-physical-controls",
            ]
            _require(verifier.main() == 0)
        finally:
            sys.argv = original_argv
            for name, original in originals.items():
                setattr(verifier, name, original)


def _optimized_validator_rejects_bogus_schema(payload):
    with tempfile.TemporaryDirectory(prefix="combined_candidate_optimized_") as work:
        source_dir = Path(work) / "source"
        artifact_path = source_dir / "docs" / "lecture" / "evidence" / CANDIDATE.name
        artifact_path.parent.mkdir(parents=True)
        mutated = deepcopy(payload)
        mutated["schema"] = "bogus"
        artifact_path.write_text(json.dumps(mutated), encoding="utf-8")
        result = subprocess.run(
            [
                sys.executable,
                "-O",
                str(ROOT / "tests" / "integration" / "verify_combined_strain_sp_candidate.py"),
                str(Path(work) / "build"),
                str(source_dir),
                "--validate-only",
            ],
            capture_output=True,
            text=True,
            check=False,
        )
        output = result.stdout + result.stderr
        _require(result.returncode != 0, "optimized validator accepted a bogus schema")
        _require("unsupported candidate schema" in output, output)


def main() -> int:
    if len(sys.argv) == 2 and sys.argv[1] == "--publisher-smoke":
        from verify_combined_strain_sp_candidate import validate_candidate_payload

        payload = json.loads(CANDIDATE.read_text(encoding="utf-8"))
        validate_candidate_payload(payload)
        _publisher_smoke(payload)
        print(f"PASS: publisher smoke validated {CANDIDATE}")
        return 0

    from verify_combined_strain_sp_candidate import (
        APPROVED_NOMINAL_BASELINE,
        ALTERNATE_DIIS_HISTORY,
        ALTERNATE_MIXING_ALPHA,
        CASE_LABELS,
        KPARALLEL_LADDER,
        KRAMERS_SPLIT_TOLERANCE_EV,
        SIMULATION_EXECUTABLE,
        SIMULATION_RECORD_SCHEMA,
        TICKET_04_CONTROL_TIMEOUT_SECONDS,
        TICKET_03_CONTROL_TIMEOUT_SECONDS,
        TARGET_LABELS,
        _validate_case_payload,
        _nominal_evidence_sha256,
        _refinement_evidence,
        main as verifier_main,
        run_ticket_03_controls,
        dirichlet_boundaries_pass,
        potential_change_passes,
        refresh_candidate_metadata,
        track_targets,
        _compare_identity,
        _write_json_atomically,
        _simulation_record,
    )

    _require(dirichlet_boundaries_pass(np.array([[0.0, 0.0], [1.0, 0.0]])))
    _require(not dirichlet_boundaries_pass(np.array([[0.0, 1.0e-11], [1.0, 0.0]])))
    _require(potential_change_passes(0.0))
    _require(not potential_change_passes(-1.0e-12))

    with tempfile.TemporaryDirectory(prefix="combined_candidate_metadata_") as work:
        copy = Path(work) / CANDIDATE.name
        copy.write_text(CANDIDATE.read_text(encoding="utf-8"), encoding="utf-8")
        original = json.loads(copy.read_text(encoding="utf-8"))
        refresh_candidate_metadata(copy)
        refreshed = json.loads(copy.read_text(encoding="utf-8"))
        _require(refreshed["cases"] == original["cases"])
        _require(refreshed["interaction_observables"] == original["interaction_observables"])
        _require(refreshed["verifier"]["source_dir"] == "repository_root")

        atomic_path = Path(work) / "atomic.json"
        _write_json_atomically(atomic_path, {"status": "written"})
        _require(json.loads(atomic_path.read_text(encoding="utf-8")) == {"status": "written"})
        _require(sorted(path.name for path in Path(work).iterdir()) == sorted([CANDIDATE.name, atomic_path.name]))

        convergence_path = Path(work) / "convergence.json"
        convergence_helpers.write_convergence_json({"status": "written"}, convergence_path)
        _require(json.loads(convergence_path.read_text(encoding="utf-8")) == {"status": "written"})

        try:
            convergence_helpers.write_convergence_json(
                {"non_finite": float("nan")}, convergence_path
            )
        except ValueError as exc:
            _require("Out of range float values are not JSON compliant" in str(exc))
        else:
            raise AssertionError("convergence writer accepted NaN")
        _require(json.loads(convergence_path.read_text(encoding="utf-8")) == {"status": "written"})

        original_dump = convergence_helpers.json.dump
        def fail_dump(*_args, **_kwargs):
            raise RuntimeError("dump failed")

        try:
            convergence_helpers.json.dump = fail_dump
            try:
                convergence_helpers.write_convergence_json({"status": "failed"}, convergence_path)
            except RuntimeError as exc:
                _require(str(exc) == "dump failed")
            else:
                raise AssertionError("convergence writer swallowed a JSON failure")
        finally:
            convergence_helpers.json.dump = original_dump
        _require(json.loads(convergence_path.read_text(encoding="utf-8")) == {"status": "written"})
        _require(not any(path.name.startswith(f".{convergence_path.name}.") for path in Path(work).iterdir()))

    _require(CANDIDATE.is_file(), f"missing candidate artifact: {CANDIDATE}")
    from verify_combined_strain_sp_candidate import validate_candidate_payload

    payload = json.loads(CANDIDATE.read_text(encoding="utf-8"))
    _optimized_validator_rejects_bogus_schema(payload)
    _require(payload["fixture"]["strain_solver"] == "pardiso")
    _require(payload["simulation_record"]["provenance"]["strain_solver"] == "pardiso")
    _require(payload["publication_row"]["provenance"]["strain_solver"] == "pardiso")
    identity_records = {label: payload["cases"][label] for label in ("U", "S")}
    _require(identity_records["U"]["state_identity"]["lh_so_mixed"]["pair_index"] != identity_records["S"]["state_identity"]["lh_so_mixed"]["pair_index"])
    _require(_compare_identity(identity_records, ("U", "S"))["passed"])
    for field in ("pair_index", "state_indices_1_based", "weights"):
        mutated_records = deepcopy(identity_records)
        mutated_identity = mutated_records["U"]["state_identity"]["cb_edge"]
        if field == "pair_index":
            mutated_identity[field] += 1
        elif field == "state_indices_1_based":
            mutated_identity[field] = [mutated_identity[field][0], mutated_identity[field][1] + 1]
        else:
            mutated_identity[field]["CB"] += 0.01
        compared = _compare_identity(mutated_records, ("U", "S"))
        _require(not compared["passed"], f"identity mutation {field} was accepted")
    eigenvector_evidence = payload["eigenvector_evidence"]
    _require(eigenvector_evidence["status"] == "unsupported")
    _require("complex eigenvector" in eigenvector_evidence["reason"])

    unsupported_available = deepcopy(payload)
    unsupported_available["eigenvector_evidence"]["status"] = "available"
    _expect_rejection(unsupported_available, "eigenvector")
    missing_eigenvector_evidence = deepcopy(payload)
    del missing_eigenvector_evidence["eigenvector_evidence"]
    _expect_rejection(missing_eigenvector_evidence, "eigenvector")

    for label in ("U", "S"):
        nominal_energies = np.asarray(
            payload["cases"][label]["raw_evidence"]["eigenpair_evidence"]["eigenvalues_eV"][0],
            dtype=float,
        )
        nominal_parts = np.asarray(payload["cases"][label]["raw_evidence"]["parts"], dtype=float)
        reordered = np.asarray([0, 2, 1, 3, *range(4, len(nominal_energies))])
        _, reordered_identity = track_targets(
            nominal_energies[reordered].tolist(), nominal_parts[reordered]
        )
        _require(reordered_identity["passed"], f"legitimate {label} row ordering must not define Kramers partners")

        wrong_subspace_energies = nominal_energies.copy()
        wrong_subspace_energies[2:4] = wrong_subspace_energies[0] + 0.5 * KRAMERS_SPLIT_TOLERANCE_EV
        _, wrong_subspace_identity = track_targets(
            wrong_subspace_energies.tolist(), nominal_parts
        )
        _require(not wrong_subspace_identity["passed"])
        _require(any("Kramers subspace" in failure for failure in wrong_subspace_identity["failures"]))

    simulation = payload["simulation_record"]
    _require(simulation["schema"] == SIMULATION_RECORD_SCHEMA)
    _require(simulation["producer"] == "tests/integration/verify_combined_strain_sp_candidate.py")
    _require(simulation["executable"] == SIMULATION_EXECUTABLE)
    runs = {run["id"]: run for run in simulation["runs"]}
    _require(runs["nominal_U"]["source"]["kind"] == "approved_nominal_baseline")
    _require(runs["nominal_C"]["outcome"] == "expected_rejection")
    _require(all(runs[f"k_parallel_{num}"]["return_code"] == -1 for num in KPARALLEL_LADDER))
    _require(runs["alternate_mixing"]["return_code"] == -1)
    _require(runs["fixed_fermi_repeatability"]["outcome"] == "not_run")
    _require(runs["zero_doping"]["physical_sanity"]["status"] == "expected_rejection")
    ticket_03_runs = [
        run for run in runs.values()
        if run["source"].get("kind") == "ticket_03_control_run"
    ]
    _require(ticket_03_runs)
    _require(all(
        run["execution_status"] in {"measured_run", "unavailable", "not_run"}
        for run in ticket_03_runs
    ))
    _require(all(
        not (run["execution_status"] == "approved_nominal_payload" and run["return_code"] is None)
        for run in ticket_03_runs
    ))
    for run in ticket_03_runs:
        if run["execution_status"] == "measured_run":
            _require(isinstance(run["return_code"], int))

    fabricated_ticket_03_metadata = deepcopy(payload)
    fabricated_run = next(
        run for run in fabricated_ticket_03_metadata["simulation_record"]["runs"]
        if run["source"].get("kind") == "ticket_03_control_run"
    )
    fabricated_run.update({"execution_status": "approved_nominal_payload", "return_code": None})
    _expect_rejection(fabricated_ticket_03_metadata, "measured execution metadata")

    fabricated_ticket_04_metadata = deepcopy(payload)
    ticket_04_case = fabricated_ticket_04_metadata["controls"]["k_parallel"]["cases"]["21"]
    ticket_04_case["return_code"] = "fabricated"
    fabricated_ticket_04_metadata["simulation_record"] = _simulation_record(
        fabricated_ticket_04_metadata["cases"],
        fabricated_ticket_04_metadata["refinement"],
        fabricated_ticket_04_metadata["controls"],
    )
    _expect_rejection(fabricated_ticket_04_metadata, "ticket-04")

    validate_candidate_payload(payload)

    _require(payload["nominal_baseline"] == APPROVED_NOMINAL_BASELINE)
    _require(_nominal_evidence_sha256(payload) == APPROVED_NOMINAL_BASELINE["sha256"])
    _require(TICKET_03_CONTROL_TIMEOUT_SECONDS == 60)
    _require(TICKET_04_CONTROL_TIMEOUT_SECONDS == 60)
    _require("run_ticket_03_control_suite(build_dir, records)" in inspect.getsource(verifier_main))
    _require("run_ticket_03_control_suite(build_dir, payload[\"cases\"])" in inspect.getsource(run_ticket_03_controls))

    refinement = payload["refinement"]
    _require(refinement["status"] in {"available", "rejected"})
    _require({"101", "201"} <= set(refinement["rungs"]))
    _require(set(refinement["last_refinement_change_meV"]) == {
        "hh_vb_edge",
        "cb_edge",
        "lh_so_mixed",
    })
    refinement_observables = {"C-P_meV", "C-S_meV", "C-S-P+U_meV"}
    _require(all(set(value) == refinement_observables for value in refinement["last_refinement_change_meV"].values()))
    _require(all(
        value is None or np.isfinite(float(value))
        for changes in refinement["last_refinement_change_meV"].values()
        for value in changes.values()
    ))
    _require("strain_reference" in payload["controls"])
    _require("zero_mismatch" in payload["controls"])
    _require(all(
        "ticket 03" not in blocker
        for blocker in payload["publication_row"]["promotion_blockers"]
    ))

    controls = payload["controls"]
    _require(set(controls) == {
        "strain_reference",
        "zero_mismatch",
        "k_parallel",
        "alternate_mixing",
        "fixed_fermi_repeatability",
        "zero_doping_diagnostic",
    })
    _require(controls["k_parallel"]["ladder"] == list(KPARALLEL_LADDER))
    _require(controls["k_parallel"]["control_timeout_seconds"] == TICKET_04_CONTROL_TIMEOUT_SECONDS)
    _require(set(controls["k_parallel"]["cases"]) == {"21", "41", "81"})
    _require(controls["alternate_mixing"]["mixing_alpha"] == ALTERNATE_MIXING_ALPHA)
    _require(controls["alternate_mixing"]["diis_history"] == ALTERNATE_DIIS_HISTORY)
    _require(controls["fixed_fermi_repeatability"]["repeat_count"] == 2)
    _require(controls["zero_doping_diagnostic"]["diagnostic_only"] is True)
    _require(controls["zero_doping_diagnostic"]["zero_potential_gate_required"] is False)
    _require(payload["verdict"]["status"] == "expected_rejection")
    _require(payload["status"] == payload["verdict"]["status"])
    _require(payload["publication_row"]["physical_status"] == "expected_rejection")
    _require(any("ticket 04" not in blocker for blocker in payload["publication_row"]["promotion_blockers"]))
    _require(any("control" in blocker.lower() for blocker in payload["publication_row"]["promotion_blockers"]))

    fabricated_k_parallel = deepcopy(payload)
    fabricated_k_parallel["controls"]["k_parallel"]["comparison"]["values"]["21"]["values"]["cb_edge"] = {"C-P_meV": 999.0}
    fabricated_k_parallel["controls"]["k_parallel"]["comparison"]["uncertainty_meV"]["cb_edge"]["C-P_meV"] = 999.0
    _expect_rejection(fabricated_k_parallel, "k_parallel comparison")

    fabricated_fixed_repeatability = deepcopy(payload)
    fabricated_fixed_repeatability["controls"]["fixed_fermi_repeatability"]["repeatability"] = {
        "status": "available",
        "passed": True,
        "failures": [],
    }
    _expect_rejection(fabricated_fixed_repeatability, "fixed-Fermi repeatability")

    def rung(closure_meV, fd_step=101, identities=None, cp_meV=None, cs_meV=None):
        identities = identities or {
            label: {
                target: {"pair_index": 1, "classification": "VB-leading"}
                for target in TARGET_LABELS
            }
            for label in CASE_LABELS
        }
        return {
            "fd_step": fd_step,
            "passed": True,
            "failures": [],
            "cases": {
                label: {"state_identity": identities[label]}
                for label in CASE_LABELS
            },
            "strain_reference": {"passed": True, "failures": []},
            "interaction_observables": {
                "values": {
                    target: {
                        "C-P_meV": closure_meV if cp_meV is None else cp_meV,
                        "C-S_meV": closure_meV if cs_meV is None else cs_meV,
                        "C-S-P+U_meV": closure_meV,
                    }
                    for target in TARGET_LABELS
                },
                "failures": [],
            },
        }

    within = _refinement_evidence({101: rung(1.0), 201: rung(2.0)})
    _require(within["status"] == "available")
    _require(within["additional_401"]["status"] == "not_required")
    _require(within["last_refinement_change_meV"] == {
        target: {observable: 1.0 for observable in refinement_observables}
        for target in TARGET_LABELS
    })

    unresolved = _refinement_evidence({101: rung(None), 201: rung(2.0)})
    _require(unresolved["status"] == "rejected")
    _require(unresolved["additional_401"]["status"] == "not_run")

    exceeded = _refinement_evidence({101: rung(0.0), 201: rung(3.0)})
    _require(exceeded["status"] == "rejected")
    _require(exceeded["additional_401"]["status"] == "required")

    cp_exceeded = _refinement_evidence({
        101: rung(0.0, cp_meV=0.0),
        201: rung(1.0, cp_meV=3.0),
    })
    _require(cp_exceeded["status"] == "rejected")
    _require(any("C-P_meV" in failure for failure in cp_exceeded["failures"]))

    cross_variant_pair_indices = {
        label: {
            target: {
                "pair_index": 1 if label == "U" else 2,
                "classification": "VB-leading",
            }
            for target in TARGET_LABELS
        }
        for label in CASE_LABELS
    }
    stable_variants = _refinement_evidence({
        101: rung(0.0, 101, cross_variant_pair_indices),
        201: rung(1.0, 201, cross_variant_pair_indices),
    })
    _require(stable_variants["status"] == "available")

    drifted_variants = deepcopy(cross_variant_pair_indices)
    drifted_variants["U"]["cb_edge"]["pair_index"] = 3
    drifted = _refinement_evidence({
        101: rung(0.0, 101, cross_variant_pair_indices),
        201: rung(1.0, 201, drifted_variants),
    })
    _require(drifted["status"] == "rejected")
    _require(any("U cb_edge pair_index drift" in failure for failure in drifted["failures"]))

    valid_401 = _refinement_evidence(
        {101: rung(0.0), 201: rung(3.0)},
        rung(3.5, 401),
    )
    _require(valid_401["status"] == "available")
    _require(valid_401["additional_401"]["status"] == "run")
    _require(valid_401["spatial_ladder"] == [101, 201, 401])

    malformed_401 = _refinement_evidence(
        {101: rung(0.0), 201: rung(3.0)},
        rung(3.5, 999),
    )
    _require(malformed_401["status"] == "rejected")
    _require(any("401-point spatial evidence" in failure for failure in malformed_401["failures"]))

    def passing_zero_mismatch_case(label, strain):
        case = deepcopy(payload["cases"]["U"])
        case["strain_enabled"] = strain
        case["sp_enabled"] = True
        case["passed"] = True
        case["gate_failures"] = []
        npoints = 201
        z = np.linspace(-200.0, 200.0, npoints).tolist()
        profile = {
            "z_A": z,
            "potential_V": [0.0] * npoints,
            "epsilon_r": [12.0] * npoints,
            "doping_cm^-3": [0.0] * npoints,
            "n_e_cm^-3": [0.0] * npoints,
            "n_h_cm^-3": [0.0] * npoints,
        }
        case["raw_evidence"].update({
            "convergence_summary": {"converged": True, "iterations": 1, "dphi": 0.0, "fermi_level": 0.0},
            "sc_phi": [[z[i], 0.0, 12.0, 0.0] for i in range(npoints)],
            "sc_charge": [[z[i], 0.0, 0.0] for i in range(npoints)],
            "poisson_inputs": deepcopy(profile),
            "poisson_residual": {
                "z_A": z[1:-1],
                "lhs": [0.0] * (npoints - 2),
                "rhs": [0.0] * (npoints - 2),
                "residual": [0.0] * (npoints - 2),
                "absolute_max": 0.0,
                "rhs_scale": 0.0,
                "relative": 0.0,
            },
            "final_profile": deepcopy(profile),
        })
        case["gates"].update({
            "sc_convergence": {"passed": True, "failures": []},
            "potential_change": {"passed": True, "failures": [], "value": 0.0, "tolerance": 1.0e-8},
            "charge_neutrality": {"passed": True, "failures": [], "value": 0.0, "tolerance": 0.01},
            "poisson_residual": {"passed": True, "failures": [], "value": 0.0, "tolerance": 1.0e-4},
            "dirichlet_boundaries": {"passed": True, "failures": []},
            "raw_electrostatic_evidence": {"passed": True, "failures": []},
        })
        _validate_case_payload(label, case, npoints, strain, True)

    passing_zero_mismatch_case("sp_only", False)
    passing_zero_mismatch_case("combined", True)

    missing_sc_gate = deepcopy(payload)
    del missing_sc_gate["cases"]["P"]["gates"]["sc_convergence"]
    _expect_rejection(missing_sc_gate, "sc_convergence")

    missing_sc_phi = deepcopy(payload)
    del missing_sc_phi["cases"]["P"]["raw_evidence"]["sc_phi"]
    _expect_rejection(missing_sc_phi, "sc_phi")

    missing_poisson_inputs = deepcopy(payload)
    del missing_poisson_inputs["cases"]["P"]["raw_evidence"]["poisson_inputs"]
    _expect_rejection(missing_poisson_inputs, "poisson_inputs")

    wrong_fixture = deepcopy(payload)
    wrong_fixture["fixture"]["fd_step"] = 101
    _expect_rejection(wrong_fixture, "fixture")

    wrong_switches = deepcopy(payload)
    wrong_switches["case_switches"]["P"]["sp"] = False
    _expect_rejection(wrong_switches, "switches")

    wrong_provenance = deepcopy(payload)
    wrong_provenance["fixture"]["solver"]["mode"] = "ENERGY"
    _expect_rejection(wrong_provenance, "fixture")

    wrong_row_provenance = deepcopy(payload)
    wrong_row_provenance["publication_row"]["provenance"]["tolerance"] = "looser"
    _expect_rejection(wrong_row_provenance, "provenance")

    missing_interaction = deepcopy(payload)
    del missing_interaction["interaction_observables"]
    _expect_rejection(missing_interaction, "interaction_observables")

    machine_specific_path = deepcopy(payload)
    machine_specific_path["verifier"]["source_dir"] = "/other-machine/repository"
    _expect_rejection(machine_specific_path, "source_dir")

    negative_dphi = deepcopy(payload)
    negative_dphi["cases"]["P"]["gates"]["potential_change"] = {
        "passed": True,
        "failures": [],
        "value": -1.0e-12,
        "tolerance": 1.0e-8,
    }
    _expect_rejection(negative_dphi, "potential_change")

    fabricated_sp_pass = deepcopy(payload)
    fabricated_sp_pass["cases"]["P"]["passed"] = True
    for name in (
        "sc_convergence",
        "potential_change",
        "charge_neutrality",
        "poisson_residual",
        "dirichlet_boundaries",
        "raw_electrostatic_evidence",
    ):
        fabricated_sp_pass["cases"]["P"]["gates"][name]["passed"] = True
        fabricated_sp_pass["cases"]["P"]["gates"][name]["failures"] = []
    fabricated_sp_pass["cases"]["P"]["gates"]["potential_change"]["value"] = 0.0
    _expect_rejection(fabricated_sp_pass, "raw")

    incomplete_passing = _with_contract_sp_evidence(payload)
    incomplete_case = incomplete_passing["cases"]["P"]
    incomplete_case["passed"] = True
    incomplete_case["gate_failures"] = []
    for name in (
        "complete_finite_18_state_window",
        "character_tracked_targets",
        "kramers_subspaces",
        "sc_convergence",
        "potential_change",
        "charge_neutrality",
        "poisson_residual",
        "dirichlet_boundaries",
        "raw_electrostatic_evidence",
    ):
        incomplete_case["gates"][name]["passed"] = True
        incomplete_case["gates"][name]["failures"] = []
    incomplete_case["raw_evidence"]["eigenpair_evidence"].update({
        "k_point_count": 1,
        "eigenpair_count": 18,
        "k_points": [0.0],
        "eigenvalues_eV": [list(map(float, range(18)))],
    })
    incomplete_case["state_identity"] = {target: None for target in ("hh_vb_edge", "cb_edge", "lh_so_mixed")}
    incomplete_case["raw_evidence"]["state_identity"] = deepcopy(incomplete_case["state_identity"])
    incomplete_case["identity_diagnostics"] = {
        "passed": True,
        "pair_count": 0,
        "pairs": [],
        "failures": [],
        "kramers_split_tolerance_eV": 1.0e-9,
    }
    incomplete_passing["publication_row"]["promotion_blockers"] = [
        blocker for blocker in incomplete_passing["publication_row"]["promotion_blockers"]
        if not blocker.startswith("case P:")
    ]
    _expect_rejection(incomplete_passing, "passing case")

    non_neutral = _with_contract_sp_evidence(payload)
    non_neutral["cases"]["P"]["raw_evidence"]["sc_charge"][1][1] = 1.0e12
    non_neutral["cases"]["P"]["raw_evidence"]["final_profile"]["n_e_cm^-3"][1] = 1.0e12
    non_neutral["cases"]["P"]["raw_evidence"]["poisson_inputs"]["n_e_cm^-3"][1] = 1.0e12
    _expect_rejection(non_neutral, "charge_neutrality")

    bad_residual = _with_contract_sp_evidence(payload)
    bad_residual["cases"]["P"]["raw_evidence"]["poisson_residual"]["relative"] = 999.0
    bad_residual["cases"]["P"]["gates"]["poisson_residual"]["value"] = 999.0
    _expect_rejection(bad_residual, "poisson_residual")

    wrong_dphi_source = _with_contract_sp_evidence(payload)
    wrong_dphi_source["cases"]["P"]["raw_evidence"]["convergence_summary"]["dphi"] = 1.0e-9
    _expect_rejection(wrong_dphi_source, "potential_change")

    wrong_poisson_equation = _with_contract_sp_evidence(payload)
    wrong_poisson_equation["cases"]["P"]["raw_evidence"]["poisson_residual"]["lhs"][0] = 1.0
    _expect_rejection(wrong_poisson_equation, "Poisson residual evidence")

    empty_available = deepcopy(payload)
    empty_available["interaction_observables"]["status"] = "available"
    empty_available["interaction_observables"]["failures"] = []
    empty_available["interaction_observables"]["selection_identity"] = {
        "passed": True,
        "failures": [],
        "classification_by_case": {},
    }
    zero_values = {
        "case_energies_eV": {label: 0.0 for label in ("U", "S", "P", "C")},
        "C-P_eV": 0.0,
        "C-S_eV": 0.0,
        "C-S-P+U_eV": 0.0,
        "C-P_meV": 0.0,
        "C-S_meV": 0.0,
        "C-S-P+U_meV": 0.0,
    }
    empty_available["interaction_observables"]["values"] = {
        target: deepcopy(zero_values) for target in ("hh_vb_edge", "cb_edge", "lh_so_mixed")
    }
    _expect_rejection(empty_available, "interaction")

    u_rejected = deepcopy(payload)
    u_rejected["cases"]["U"]["passed"] = False
    _expect_rejection(u_rejected, "case U passed")

    u_gate_rejected = deepcopy(payload)
    u_gate_rejected["cases"]["U"]["gates"]["complete_finite_18_state_window"]["passed"] = False
    _expect_rejection(u_gate_rejected, "case U passed")

    for field, value in (
        ("id", "WRONG-ID"),
        ("route", "wrong-route"),
        ("fixture", "wrong-fixture"),
    ):
        wrong_publication = deepcopy(payload)
        wrong_publication["publication_row"][field] = value
        _expect_rejection(wrong_publication, field)

    missing_nominal_status = deepcopy(payload)
    del missing_nominal_status["publication_row"]["nominal_cases_passed"]
    _expect_rejection(missing_nominal_status, "nominal_cases_passed")

    wrong_blockers = deepcopy(payload)
    wrong_blockers["publication_row"]["promotion_blockers"][0] = "unrelated"
    _expect_rejection(wrong_blockers, "promotion_blockers")

    missing_control = deepcopy(payload)
    del missing_control["controls"]["alternate_mixing"]
    _expect_rejection(missing_control, "controls")

    missing_spatial_rung = deepcopy(payload)
    del missing_spatial_rung["refinement"]["rungs"]["101"]
    _expect_rejection(missing_spatial_rung, "spatial rungs")

    altered_zero_mismatch = deepcopy(payload)
    altered_zero_mismatch["controls"]["zero_mismatch"]["shifts_meV"]["cb_edge"] = 1.0
    _expect_rejection(altered_zero_mismatch, "zero-mismatch control")

    altered_nominal_baseline = deepcopy(payload)
    altered_nominal_baseline["nominal_baseline"]["sha256"] = "0" * 64
    _expect_rejection(altered_nominal_baseline, "approved nominal baseline")

    wrong_contract = deepcopy(payload)
    wrong_contract["artifact_contract"]["sc_phi.dat"]["header"] = "# altered"
    _expect_rejection(wrong_contract, "artifact_contract")

    wrong_backend = deepcopy(payload)
    wrong_backend["publication_row"]["backend"] = "OTHER"
    _expect_rejection(wrong_backend, "backend")

    wrong_row_verifier = deepcopy(payload)
    wrong_row_verifier["publication_row"]["source_verifier"] = "other.py"
    _expect_rejection(wrong_row_verifier, "source_verifier")

    wrong_simulation_record = deepcopy(payload)
    wrong_simulation_record["simulation_record"]["executable"] = "other-executable"
    _expect_rejection(wrong_simulation_record, "simulation record")

    for name in (
        "k_parallel",
        "alternate_mixing",
        "fixed_fermi_repeatability",
        "zero_doping_diagnostic",
    ):
        inconsistent_control = deepcopy(payload)
        inconsistent_control["controls"][name]["status"] = "available"
        inconsistent_control["controls"][name]["passed"] = False
        _require(inconsistent_control["controls"][name]["failures"])
        _expect_rejection(inconsistent_control, "status/evidence")

        available_control = deepcopy(payload)
        available_control["controls"][name]["status"] = "available"
        available_control["controls"][name]["passed"] = True
        _expect_rejection(available_control, "status/evidence")

    for name in ("k_parallel", "alternate_mixing", "zero_doping_diagnostic"):
        relabeled_rejection = deepcopy(payload)
        relabeled_rejection["controls"][name]["status"] = "not_run"
        _expect_rejection(relabeled_rejection, "producer-derived status")

    relabeled_fixed_skip = deepcopy(payload)
    relabeled_fixed_skip["controls"]["fixed_fermi_repeatability"]["status"] = "rejected"
    _expect_rejection(relabeled_fixed_skip, "producer-derived status")

    missing_rejection_reason = deepcopy(payload)
    del missing_rejection_reason["expected_rejection_reason"]
    _expect_rejection(missing_rejection_reason, "expected_rejection_reason")

    altered_rejection_reason = deepcopy(payload)
    altered_rejection_reason["expected_rejection_reason"] = "control rejection"
    _expect_rejection(altered_rejection_reason, "expected_rejection_reason")

    missing_evidence = deepcopy(payload)
    del missing_evidence["cases"]["C"]["raw_evidence"]
    try:
        validate_candidate_payload(missing_evidence)
    except AssertionError as exc:
        _require("raw_evidence" in str(exc), str(exc))
    else:
        raise AssertionError("candidate accepted missing raw evidence")

    positional = deepcopy(payload)
    positional["cases"]["C"]["selection_mode"] = "sorted_position"
    try:
        validate_candidate_payload(positional)
    except AssertionError as exc:
        _require("positional" in str(exc), str(exc))
    else:
        raise AssertionError("candidate accepted positional-only matching")

    promoted = deepcopy(payload)
    promoted["publication_row"]["physical_status"] = "physically_validated"
    try:
        validate_candidate_payload(promoted)
    except AssertionError as exc:
        _require("diverges" in str(exc), str(exc))
    else:
        raise AssertionError("nominal candidate was prematurely promoted")

    status_without_readiness = deepcopy(payload)
    status_without_readiness["status"] = "physically_validated"
    status_without_readiness["verdict"]["status"] = "physically_validated"
    status_without_readiness["publication_row"].update({
        "evidence_tier": "physically_validated",
        "numerical_status": "numerically_certified",
        "physical_status": "physically_validated",
    })
    _expect_rejection(status_without_readiness, "iff promotion_ready")

    promotion_with_false_gate = deepcopy(payload)
    promotion_with_false_gate["status"] = "physically_validated"
    promotion_with_false_gate["verdict"].update({
        "status": "physically_validated",
        "promotion_ready": True,
    })
    promotion_with_false_gate["publication_row"].update({
        "evidence_tier": "physically_validated",
        "numerical_status": "numerically_certified",
        "physical_status": "physically_validated",
        "promotion_ready": True,
    })
    _expect_rejection(promotion_with_false_gate, "false required gate")

    cmake = (ROOT / "tests" / "CMakeLists.txt").read_text(encoding="utf-8")
    registration = re.search(
        r"add_test\(\s*NAME strain_validation_combined_candidate\s+COMMAND(?P<body>.*?)\n\s*\)",
        cmake,
        re.DOTALL,
    )
    _require(
        registration and "--validate-only" in registration.group("body"),
        "CTest candidate registration still runs the publishing path",
    )
    timeout = re.search(
        r"set_tests_properties\(\s*strain_validation_combined_candidate\s+PROPERTIES.*?TIMEOUT\s+(\d+)",
        cmake,
        re.DOTALL,
    )
    _require(timeout and timeout.group(1) == "60", "CTest candidate validation timeout is not bounded")
    publisher_registration = re.search(
        r"add_test\(\s*NAME strain_validation_combined_candidate_publisher_smoke\s+COMMAND(?P<body>.*?)\n\s*\)",
        cmake,
        re.DOTALL,
    )
    _require(
        publisher_registration and "--publisher-smoke" in publisher_registration.group("body"),
        "CTest publisher smoke registration is missing",
    )
    publisher_timeout = re.search(
        r"set_tests_properties\(\s*strain_validation_combined_candidate_publisher_smoke\s+PROPERTIES.*?TIMEOUT\s+(\d+)",
        cmake,
        re.DOTALL,
    )
    _require(
        publisher_timeout and publisher_timeout.group(1) == "60",
        "CTest publisher smoke timeout is not bounded",
    )

    for archive_path in (
        ROOT / ".scratch" / "archive" / "project-audit-2026-08-23" / "handoff-audit-options.md",
        ROOT / ".scratch" / "archive" / "project-audit-2026-08-23" / "physics-and-performance-audit-session.md",
    ):
        _require(
            "file:///data/8bandkp-fdm" not in archive_path.read_text(encoding="utf-8"),
            f"machine-specific archive link remains in {archive_path}",
        )

    print(f"PASS: validated {CANDIDATE}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
