#!/usr/bin/env python3
"""Validate the fail-closed strain/SP downstream handoff contract."""

from __future__ import annotations

from copy import deepcopy
import json
from pathlib import Path
import re
import subprocess
import sys

import numpy as np

from test_strain_evidence_matrix import (
    PROVENANCE_REQUIRED,
    _path_exists,
    _validate_payload,
    _validate_provenance,
)
from test_sc_convergence import RESOURCE_BUDGET, serialize_case_evidence


# COVERAGE: observable=strain_shift geometry=bulk material=InAs/GaAs ref=Bir-Pikus
# COVERAGE: observable=strain_shift geometry=QW material=InAs/GaAs ref=Bastard1981
# COVERAGE: observable=SC_convergence geometry=QW material=GaAs/AlGaAs ref=charge_neutrality


ROOT = Path(__file__).resolve().parents[2]
MATRIX = ROOT / "docs" / "lecture" / "evidence" / "strain-validation.json"
COMBINED_CANDIDATE = ROOT / "docs" / "lecture" / "evidence" / "combined-strain-sp-candidate.json"
LECTURE_HANDOFF = ROOT / "docs" / "lecture" / "evidence" / "strain-sp-handoff.md"
LECTURE_SP = ROOT / "docs" / "lecture" / "07-self-consistent-sp.md"
LECTURE_WIRE = ROOT / "docs" / "lecture" / "08-quantum-wire.md"
SP_PUBLICATION = ROOT / "docs" / "lecture" / "evidence" / "sc-convergence.json"

REQUIRED_ROW_FIELDS = {
    "fixture",
    "confinement",
    "material_system",
    "mismatch_sign",
    "target_identity",
    "backend",
    "representation",
    "reference",
    "tolerance",
    "convergence",
    "artifacts",
    "evidence_tier",
    "numerical_status",
    "physical_status",
    "source_verifier",
    "provenance",
}
REQUIRED_DOWNSTREAM_PAYLOAD = {
    "final_profile",
    "fermi_policy",
    "state_identity",
    "eigenpair_quality",
    "route_appropriate_rebuilt_velocity_operators",
}
EXPECTED_REJECTION_FAILURES = {
    "missing_provenance",
    "stale_profiles_or_operators",
    "incomplete_eigenpairs",
    "unsupported_geometry",
    "unproven_combined_route",
}
SP_PUBLICATION_SCHEMA = "strain-sp-evidence-v1"
SP_ROW_IDS = {
    "SP-QW-CHARGE-NEUTRAL",
    "SP-QW-FIXED-FERMI",
    "SP-QW-KPAR-GRID",
}
SP_ARTIFACT_KEYS = {"sc_summary.dat", "sc_phi.dat", "sc_charge.dat"}
SP_PRIMARY_EVIDENCE_KEYS = {
    "final_profile",
    "fermi_policy",
    "state_identity",
    "sc_phi",
    "sc_charge",
    "poisson_inputs",
    "poisson_residual",
}
SP_EXPECTED_STATUS = {
    "SP-QW-CHARGE-NEUTRAL": (
        "physically_validated",
        "numerically_certified",
        "physically_validated",
    ),
    "SP-QW-FIXED-FERMI": (
        "numerically_certified",
        "numerically_certified",
        "benchmark_only",
    ),
    "SP-QW-KPAR-GRID": (
        "numerically_certified",
        "numerically_certified",
        "benchmark_only",
    ),
}


def _require(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def _optimized_validator_rejects_open_handoff_policy() -> None:
    code = f"""
import json
import sys
sys.path.insert(0, {str(ROOT / 'tests' / 'integration')!r})
import test_strain_sp_handoff as handoff

payload = json.loads(handoff.MATRIX.read_text(encoding='utf-8'))
payload['handoff']['publication_policy'] = 'open'
try:
    handoff._validate_handoff(payload)
except AssertionError as exc:
    if 'fail_closed' not in str(exc):
        raise SystemExit(f'unexpected rejection: {{exc}}')
else:
    raise SystemExit('optimized handoff validator accepted an open publication policy')
"""
    result = subprocess.run(
        [sys.executable, "-O", "-c", code],
        cwd=ROOT,
        check=False,
        capture_output=True,
        text=True,
    )
    _require(
        result.returncode == 0,
        "optimized handoff validator did not reject policy drift: "
        + result.stdout
        + result.stderr,
    )


def _require_text(value: object, label: str) -> None:
    _require(isinstance(value, str) and value.strip(), f"{label} must be non-empty")


def _validate_sc_evidence_serializer() -> None:
    evidence = serialize_case_evidence({
        "phi": np.zeros((2, 4)),
        "charge": np.zeros((2, 3)),
    })
    _require(evidence["final_profile"] is not None, "serializer omitted final profile")
    _require(evidence["poisson_inputs"] is not None, "serializer omitted Poisson inputs")


def _validate_downstream_payload(payload: dict[str, object]) -> None:
    """Validate the minimum state intake before a physical downstream claim."""
    missing = REQUIRED_DOWNSTREAM_PAYLOAD - payload.keys()
    _require(not missing, f"missing downstream payload: {sorted(missing)}")

    route = payload["route"]
    _require(route in {"matched_strain_only_qw", "certified_sp_qw"}, (
        f"unsupported downstream route: {route}"
    ))
    _require(payload["provenance"] is True, "missing provenance")
    _require(payload["final_profile"] is True, "final profile is missing or stale")
    _require(payload["fermi_policy"] is True, "Fermi policy is missing")
    _require(payload["state_identity"] is True, "state identity is missing")
    _require(payload["eigenpair_quality"] == "complete_finite_normalized_identified", (
        "incomplete or unidentified eigenpairs"
    ))
    _require(payload["route_appropriate_rebuilt_velocity_operators"] is True, (
        "velocity operators are stale or were not rebuilt from the final profile"
    ))
    _require(payload.get("combined_route") is not True, (
        "combined strain+SP route is not proven"
    ))


def _expect_downstream_rejection(payload: dict[str, object], fragment: str) -> None:
    try:
        _validate_downstream_payload(payload)
    except AssertionError as exc:
        _require(fragment in str(exc), str(exc))
    else:
        raise AssertionError(f"expected downstream rejection containing {fragment!r}")


def _validate_sp_publication(payload: dict[str, object]) -> None:
    """Validate the payload shape without reading any runtime file."""
    _require(payload.get("schema") == SP_PUBLICATION_SCHEMA, (
        "stale or unsupported SP publication schema"
    ))
    source = payload.get("source_of_truth")
    _require(isinstance(source, list) and source and all(isinstance(item, str) for item in source), (
        "SP publication has no source of truth"
    ))
    artifact_contract = payload.get("artifact_contract")
    _require(isinstance(artifact_contract, dict), "SP publication lacks artifact contract")
    _require(set(artifact_contract) == SP_ARTIFACT_KEYS, "SP artifact contract is incomplete")
    budget = payload.get("resource_budget")
    _require(isinstance(budget, dict), "SP publication lacks a resource budget")
    _require(budget == RESOURCE_BUDGET, "SP publication resource budget is stale")

    rows = payload.get("rows")
    _require(isinstance(rows, list), "SP publication rows are missing")
    by_id = {row.get("id"): row for row in rows if isinstance(row, dict)}
    _require(set(by_id) == SP_ROW_IDS, "SP publication rows are incomplete")
    for row_id, row in by_id.items():
        _require((
            row.get("evidence_tier"),
            row.get("numerical_status"),
            row.get("physical_status"),
        ) == SP_EXPECTED_STATUS[row_id], f"{row_id} has an unsupported publication status")
        _require(isinstance(row.get("provenance"), dict) and row["provenance"], (
            f"{row_id} has stale or missing provenance"
        ))
        _require(row.get("artifact_contract") == artifact_contract, (
            f"{row_id} has stale artifact contract"
        ))
        evidence = row.get("evidence")
        _require(isinstance(evidence, dict), f"{row_id} lacks evidence payload")
        if row_id == "SP-QW-CHARGE-NEUTRAL":
            missing = [
                key for key in SP_PRIMARY_EVIDENCE_KEYS
                if key not in evidence or evidence[key] is None
            ]
            _require(not missing, f"{row_id} has incomplete raw evidence: {missing}")
            _require(evidence["state_identity"].get("eigenpair_count") == 12, (
                f"{row_id} has incomplete eigenpair evidence"
            ))
            phi = evidence["sc_phi"]
            charge = evidence["sc_charge"]
            _require(len(phi) == len(charge) == 101, (
                f"{row_id} has incomplete final profile evidence"
            ))
            _require(all(len(row) == 4 for row in phi), f"{row_id} has malformed potential rows")
            _require(all(len(row) == 3 for row in charge), f"{row_id} has malformed charge rows")
            _require(phi[0][1] == phi[-1][1] == 0.0, (
                f"{row_id} violates exact Dirichlet boundaries"
            ))
            _require(evidence["poisson_residual"]["relative"] < 1.0e-4, f"{row_id} Poisson residual is too large")
            _require(row["checks"]["flat_band"]["passed"] is True, f"{row_id} flat-band check failed")
            _require(row["checks"]["zero_doping"]["passed"] is True, f"{row_id} zero-doping check failed")
            _require(all(case["passed"] for case in row["checks"]["grid_cases"].values()), f"{row_id} grid check failed")
            _require(all(report["passed"] for report in row["checks"]["reports"].values()), f"{row_id} report check failed")
        elif row_id == "SP-QW-FIXED-FERMI":
            _require(row["checks"]["case"]["passed"] is True, f"{row_id} primary check failed")
            _require(row["checks"]["repeat_case"]["passed"] is True, f"{row_id} repeat check failed")
            _require(row["checks"]["repeatability"]["passed"] is True, f"{row_id} repeatability check failed")
        else:
            _require(all(
                case["passed"] for case in row["checks"]["k_parallel_cases"].values()
            ), f"{row_id} k-parallel case failed")
            _require(row["checks"]["k_parallel_comparison"]["case_gates_passed"] is True, f"{row_id} k-parallel comparison failed")
            _require(row["checks"]["alternate_mixing"]["passed"] is True, f"{row_id} alternate mixing failed")
            _require(row["checks"]["alternate_mixing_comparison"]["case_gates_passed"] is True, f"{row_id} alternate mixing comparison failed")


def _expect_sp_publication_rejection(payload: dict[str, object], fragment: str) -> None:
    try:
        _validate_sp_publication(payload)
    except AssertionError as exc:
        _require(fragment in str(exc), str(exc))
    else:
        raise AssertionError(f"expected SP publication rejection containing {fragment!r}")


def _validate_handoff(payload: dict[str, object]) -> None:
    handoff = payload.get("handoff")
    _require(isinstance(handoff, dict), "matrix is missing the downstream handoff")
    _require(handoff.get("schema") == "strain-sp-downstream-v1", "handoff schema is stale")
    _require(handoff.get("publication_policy") == "fail_closed", "handoff publication policy is not fail_closed")

    rows = payload["rows"]
    by_id = {row["id"]: row for row in rows}
    accepted = {
        row["id"] for row in rows
        if row["numerical_status"] == "numerically_certified"
        and row["physical_status"] == "physically_validated"
    }
    _require(set(handoff["accepted_rows"]) == accepted, "handoff accepted rows are stale")
    _require(set(handoff["lecture_rows"]) == accepted, "handoff lecture rows are stale")
    _require(accepted == {
        "STRAIN-BULK-INAS-GAAS",
        "STRAIN-BULK-GAAS-INP",
        "STRAIN-QW-INAS-GAAS",
        "STRAIN-WIRE-DE-CARO-PERIODIC",
        "SP-QW-CHARGE-NEUTRAL",
    }, "handoff accepted row set is incomplete")
    _require("STRAIN-WIRE-CURRENT" not in handoff["lecture_rows"], "handoff promotes current wire")

    for row in rows:
        _require(REQUIRED_ROW_FIELDS <= row.keys(), f"{row['id']} lacks handoff provenance")
        _require(set(row["provenance"]) >= PROVENANCE_REQUIRED, (
            f"{row['id']} lacks machine-readable provenance"
        ))
        _validate_provenance(row)
        for key in REQUIRED_ROW_FIELDS - {"artifacts", "provenance"}:
            _require_text(row[key], f"{row['id']}.{key}")
        _require(row["artifacts"], f"{row['id']} has no artifacts")
        _require(all(_path_exists(artifact) for artifact in row["artifacts"]), f"{row['id']} has missing artifacts")
        _require(_path_exists(row["source_verifier"].split(";", 1)[0]), f"{row['id']} has missing source verifier")

    _require(
        by_id["STRAIN-SP-COMBINED"]["provenance"].get("strain_solver") == "pardiso",
        "combined handoff strain solver provenance is stale",
    )

    candidate = handoff["first_optical_candidate"]
    _require(candidate["row_id"] == "STRAIN-QW-INAS-GAAS", "first optical candidate row is stale")
    _require(candidate["route"] == "matched_strain_only_qw", "first optical candidate route is stale")
    _require(candidate["status"] == "candidate_only", "first optical candidate status is stale")
    _require(set(candidate["required_provenance"]) >= {
        "fixture",
        "reference",
        "tolerance",
        "convergence",
        "source_verifier",
    }, "first optical candidate provenance contract is incomplete")
    _require(set(candidate["required_payload"]) == REQUIRED_DOWNSTREAM_PAYLOAD, "first optical candidate payload contract is stale")

    sp = handoff["sp_intake"]
    _require(sp["row_id"] == "SP-QW-CHARGE-NEUTRAL", "SP intake row is stale")
    _require(sp["publication_status"] == "physically_validated", "SP intake status is stale")
    _require(sp["complete_payload_required"] is True, "SP intake completeness policy is stale")
    _require(sp["available"] is True, "SP intake is unexpectedly unavailable")
    _require(sp["publication_reference"] == "docs/lecture/evidence/sc-convergence.json", "SP intake reference is stale")
    publication = json.loads(SP_PUBLICATION.read_text(encoding="utf-8"))
    _validate_sp_publication(publication)
    stale_budget = deepcopy(publication)
    stale_budget["resource_budget"]["maximum_solver_wall_seconds"] += 1
    _expect_sp_publication_rejection(stale_budget, "resource budget")
    _require(by_id[sp["row_id"]]["evidence_tier"] == "physically_validated", "SP intake evidence tier is stale")
    _require(by_id[sp["row_id"]]["numerical_status"] == "numerically_certified", "SP intake numerical status is stale")
    _require(by_id[sp["row_id"]]["physical_status"] == "physically_validated", "SP intake physical status is stale")
    _require(set(sp["required_payload"]) == {
        "final_profile",
        "fermi_policy",
        "state_identity",
        "eigenpair_quality",
        "raw_potential",
        "charge_profile",
        "poisson_residual",
        "route_appropriate_rebuilt_velocity_operators",
    }, "SP intake payload contract is stale")

    excluded = {entry["route"]: entry for entry in handoff["excluded_routes"]}
    _require(excluded["strain_plus_sp"]["status"] == "expected_rejection", "combined route exclusion is stale")
    combined_payload = json.loads(COMBINED_CANDIDATE.read_text(encoding="utf-8"))
    _require(combined_payload["status"] == "expected_rejection", "combined candidate status is stale")
    _require(combined_payload["verdict"]["status"] == combined_payload["status"], "combined verdict status diverges")
    _require(combined_payload["verdict"]["promotion_ready"] is False, "combined candidate is prematurely promotable")
    _require(combined_payload["resource_budget"]["ticket_04_control_timeout_seconds"] == 60, "ticket-04 timeout metadata is stale")
    _require("fixed 60-second control bound" in excluded["strain_plus_sp"]["reason"], "combined exclusion reason is stale")
    _require(excluded["strained_wire"]["status"] == "expected_rejection", "strained wire exclusion is stale")
    _require(excluded["bulk_sp"]["status"] == "expected_rejection", "bulk SP exclusion is stale")
    _require(by_id["STRAIN-SP-COMBINED"]["physical_status"] == "expected_rejection", "combined matrix status is stale")
    _require(by_id["STRAIN-WIRE-CURRENT"]["physical_status"] == "expected_rejection", "current wire matrix status is stale")

    gate = handoff["downstream_gate"]
    _require(set(gate["required"]) == REQUIRED_DOWNSTREAM_PAYLOAD, "downstream gate fields are stale")
    _require("final accepted profile" in gate["velocity_operator_rule"], "downstream velocity rule is stale")
    _require(gate["optical_observables_certified"] is False, "optical observables are prematurely certified")
    _require(set(gate["optical_observables"]) == {
        "absorption",
        "gain",
        "spontaneous_emission",
        "ISBT",
        "spin_resolved_accumulation",
    }, "downstream optical observable set is stale")

    rejection_cases = handoff["expected_rejections"]
    _require({case["failure"] for case in rejection_cases} == EXPECTED_REJECTION_FAILURES, "handoff rejection taxonomy is stale")
    _require(len({case["id"] for case in rejection_cases}) == len(rejection_cases), "handoff rejection identifiers are duplicated")
    for case in rejection_cases:
        _require_text(case["reason"], f"{case['id']}.reason")

    accepted_row = deepcopy(by_id["STRAIN-QW-INAS-GAAS"])
    accepted_row["reference"] = ""
    try:
        _validate_payload({"rows": [accepted_row]})
    except AssertionError as exc:
        _require("named reference" in str(exc), str(exc))
    else:
        raise AssertionError("missing provenance was not rejected")

    missing_row_provenance = deepcopy(by_id["STRAIN-BULK-INAS-GAAS"])
    del missing_row_provenance["provenance"]
    try:
        _validate_payload({"rows": [missing_row_provenance]})
    except AssertionError as exc:
        _require("missing" in str(exc) and "provenance" in str(exc), str(exc))
    else:
        raise AssertionError("missing machine-readable provenance was not rejected")

    valid_payload = {
        "route": "matched_strain_only_qw",
        "provenance": True,
        "final_profile": True,
        "fermi_policy": True,
        "state_identity": True,
        "eigenpair_quality": "complete_finite_normalized_identified",
        "route_appropriate_rebuilt_velocity_operators": True,
    }
    stale = deepcopy(valid_payload)
    stale["final_profile"] = False
    stale["route_appropriate_rebuilt_velocity_operators"] = False
    _expect_downstream_rejection(stale, "stale")

    incomplete = deepcopy(valid_payload)
    incomplete["eigenpair_quality"] = "incomplete"
    _expect_downstream_rejection(incomplete, "incomplete")

    unsupported = deepcopy(valid_payload)
    unsupported["route"] = "wire"
    _expect_downstream_rejection(unsupported, "unsupported")

    combined = deepcopy(valid_payload)
    combined["combined_route"] = True
    _expect_downstream_rejection(combined, "combined strain+SP")

    _validate_sp_publication(publication)
    stale_publication = deepcopy(publication)
    stale_primary = next(
        row for row in stale_publication["rows"]
        if row["id"] == "SP-QW-CHARGE-NEUTRAL"
    )
    stale_primary["evidence"]["sc_phi"] = None
    _expect_sp_publication_rejection(stale_publication, "incomplete raw evidence")

    incomplete_publication = deepcopy(publication)
    incomplete_primary = next(
        row for row in incomplete_publication["rows"]
        if row["id"] == "SP-QW-CHARGE-NEUTRAL"
    )
    del incomplete_primary["evidence"]["poisson_residual"]
    _expect_sp_publication_rejection(incomplete_publication, "incomplete raw evidence")


def _validate_lecture_handoff(payload: dict[str, object]) -> None:
    _require(LECTURE_HANDOFF.is_file(), f"missing lecture handoff: {LECTURE_HANDOFF}")
    text = LECTURE_HANDOFF.read_text(encoding="utf-8")
    for row_id in payload["handoff"]["lecture_rows"]:
        _require(f"`{row_id}`" in text, f"lecture handoff omits accepted row {row_id}")
    for excluded_id in (
        "SP-QW-FIXED-FERMI",
        "SP-QW-KPAR-GRID",
        "STRAIN-WIRE-CURRENT",
        "STRAIN-SP-COMBINED",
    ):
        _require(f"`{excluded_id}`" not in text, (
            f"lecture handoff promotes excluded row {excluded_id}"
        ))
    _require("not an" in text and "optical certificate" in text, "lecture handoff optical boundary is missing")
    _require("benchmark_only" in text, "lecture handoff benchmark status is missing")
    _require("does not certify" in text, "lecture handoff certification boundary is missing")
    _require("provenance.strain_solver = pardiso" in text, "lecture handoff strain solver provenance is missing")

    _require(LECTURE_SP.is_file(), f"missing SP lecture: {LECTURE_SP}")
    sp_text = LECTURE_SP.read_text(encoding="utf-8")
    accepted_ids = payload["handoff"]["lecture_rows"]
    for row_id in accepted_ids:
        _require(f"`{row_id}`" in sp_text, f"SP lecture omits accepted row {row_id}")
    examples = sp_text[sp_text.index("## 7.9 Computed Examples"):sp_text.index("## 7.10 Algorithm Summary")]
    _require(
        "SP_NUMERIC_EXAMPLES_STATUS: illustrative_benchmark_only_expected_rejection" in examples,
        "SP lecture examples lack an explicit evidence status",
    )
    for match in re.finditer(r"### 7\.9\.\d+", examples):
        next_heading = re.search(r"\n### 7\.9\.\d+", examples[match.end():])
        block = examples[match.start():match.end() + (next_heading.start() if next_heading else len(examples))]
        _require(any(term in block.lower() for term in ("illustrative", "benchmark-only", "expected-rejection")), (
            f"SP example {match.group()} lacks an explicit evidence status"
        ))
    evidence_status = sp_text[sp_text.index("### Evidence status"):]
    _require("no complete committed SP payload is available" not in evidence_status, "SP lecture says no payload is available")
    _require("No SP row is accepted" not in evidence_status, "SP lecture rejects all accepted rows")

    _require(LECTURE_WIRE.is_file(), f"missing wire lecture: {LECTURE_WIRE}")
    wire_text = LECTURE_WIRE.read_text(encoding="utf-8")
    wire_section = wire_text[wire_text.index("## 7. Computed Example: Strained"):]
    wire_section = " ".join(
        re.sub(r"^>\s?", "", wire_section, flags=re.MULTILINE).split()
    )
    _require("WIRE_STRAIN_EVIDENCE_STATUS: expected_rejection_not_a_physical_certificate" in wire_section, "wire lecture status is stale")
    _require(re.search(r"homogeneous\s+\[001\]\s+biaxial\s+strain\s+is not an oracle", wire_section) is not None, "wire lecture oracle exclusion is missing")
    _require(re.search(r"no physical[\s>]+HH/LH edge certificate", wire_section) is not None, "wire lecture edge boundary is missing")
    _require("no optical certificate" in wire_section, "wire lecture optical boundary is missing")
    _require("affects the optical selection rules" not in wire_section, "wire lecture contains stale promotion text")


def main() -> int:
    _validate_sc_evidence_serializer()
    _require(MATRIX.is_file(), f"missing matrix: {MATRIX}")
    payload = json.loads(MATRIX.read_text(encoding="utf-8"))
    _optimized_validator_rejects_open_handoff_policy()
    _validate_payload(payload)
    _validate_handoff(payload)
    _validate_lecture_handoff(payload)
    print("PASS: strain/SP downstream handoff is complete and fail-closed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
