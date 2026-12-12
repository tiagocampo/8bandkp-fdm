#!/usr/bin/env python3
"""Validate the published strain/SP evidence matrix."""

from __future__ import annotations

from copy import deepcopy
import json
from pathlib import Path
import subprocess
import sys
import tempfile


ROOT = Path(__file__).resolve().parents[2]
MATRIX = ROOT / "docs" / "lecture" / "evidence" / "strain-validation.json"
COMBINED_CANDIDATE = ROOT / "docs" / "lecture" / "evidence" / "combined-strain-sp-candidate.json"
STATUSES = {
    "physically_validated",
    "numerically_certified",
    "benchmark_only",
    "expected_rejection",
}
REQUIRED = {
    "id",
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
OPTIONAL = {"route", "notes"}
PROVENANCE_SCHEMA = "strain-sp-row-provenance-v1"
PROVENANCE_REQUIRED = {
    "schema",
    "fixture",
    "reference",
    "tolerance",
    "convergence",
    "artifacts",
    "source_verifier",
}
WIRE_GATE_KEYS = {
    "finite_complete_spectrum",
    "hermiticity",
    "explicit_target_identity",
    "edge_label_policy",
}
WIRE_EDGE_LABEL_POLICY = "reject_positional_only_or_ambiguous"
WIRE_ORACLE_EXCLUSION = (
    "homogeneous [001] biaxial strain is not an oracle for the current "
    "free-sidewall wire route"
)
WIRE_FUTURE_ARTIFACTS = {
    "complete_strain_tensor",
    "component_wise_comparison",
    "character_tracked_bir_pikus_shifts",
    "equilibrium_and_boundary_traction_residual",
}


def _require(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def _optimized_validator_rejects_provenance_drift() -> None:
    code = f"""
import json
import sys
sys.path.insert(0, {str(ROOT / 'tests' / 'integration')!r})
import test_strain_evidence_matrix as matrix

payload = json.loads(matrix.MATRIX.read_text(encoding='utf-8'))
payload['rows'][0]['provenance']['schema'] = 'bogus'
try:
    matrix._validate_payload(payload)
except AssertionError as exc:
    if 'provenance' not in str(exc):
        raise SystemExit(f'unexpected rejection: {{exc}}')
else:
    raise SystemExit('optimized validator accepted provenance drift')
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
        "optimized matrix validator did not reject provenance drift: "
        + result.stdout
        + result.stderr,
    )


def _path_exists(value: str) -> bool:
    token = value.strip()
    if not token:
        return False
    candidate = Path(token)
    if candidate.is_absolute() or ".." in candidate.parts:
        return False
    resolved = (ROOT / candidate).resolve(strict=False)
    try:
        resolved.relative_to(ROOT)
    except ValueError:
        return False
    if not resolved.is_file():
        return False

    # A publication artifact must be auditable from the committed tree, not
    # merely happen to exist in a developer's working directory.
    tracked = subprocess.run(
        ["git", "ls-tree", "-r", "--name-only", "HEAD", "--", token],
        cwd=ROOT,
        check=False,
        capture_output=True,
        text=True,
    )
    if tracked.returncode == 0 and token in tracked.stdout.splitlines():
        return True
    if "strain-ledger-untracked-" in token:
        return False
    return resolved.is_file()


def _all_paths_exist(value: str) -> bool:
    return all(_path_exists(token) for token in (part.strip() for part in value.split(";")))


def _validate_provenance(row: dict[str, object]) -> None:
    provenance = row["provenance"]
    _require(isinstance(provenance, dict), f"{row['id']} provenance must be an object")
    missing = PROVENANCE_REQUIRED - provenance.keys()
    _require(not missing, f"{row['id']} provenance missing {sorted(missing)}")
    _require(provenance["schema"] == PROVENANCE_SCHEMA, (
        f"{row['id']} has unsupported provenance schema"
    ))
    for key in ("fixture", "reference", "tolerance", "convergence"):
        value = provenance[key]
        _require(isinstance(value, str) and value.strip(), (
            f"{row['id']} provenance.{key} must be non-empty"
        ))

    artifacts = provenance["artifacts"]
    _require(artifacts == row["artifacts"], (
        f"{row['id']} provenance artifacts must match the row artifacts"
    ))
    _require(isinstance(artifacts, list) and artifacts, (
        f"{row['id']} provenance artifacts must be a non-empty list"
    ))
    _require(all(isinstance(path, str) and path for path in artifacts), (
        f"{row['id']} provenance artifacts must contain paths"
    ))

    source_verifier = provenance["source_verifier"]
    _require(isinstance(source_verifier, list) and source_verifier, (
        f"{row['id']} provenance source_verifier must be a non-empty list"
    ))
    _require(all(isinstance(path, str) and path for path in source_verifier), (
        f"{row['id']} provenance source_verifier must contain paths"
    ))
    _require(source_verifier == [
        part.strip() for part in str(row["source_verifier"]).split(";")
    ], f"{row['id']} provenance source_verifier must match the row source_verifier")
    if "strain_solver" in provenance:
        _require(
            isinstance(provenance["strain_solver"], str)
            and provenance["strain_solver"].strip(),
            f"{row['id']} provenance.strain_solver must be non-empty",
        )


def _validate_wire_row(row: dict[str, object]) -> None:
    """Keep unsupported wire physics behind an explicit publication boundary."""
    if row["id"] == "STRAIN-WIRE-DE-CARO-PERIODIC":
        _require(row["physical_status"] == "physically_validated", "periodic wire physical status is stale")
    else:
        _require(row["physical_status"] in {"benchmark_only", "expected_rejection"}, (
            f"unsupported wire physical promotion: {row['id']}"
        ))
    if row["id"] == "STRAIN-WIRE-CURRENT":
        _require(row["backend"] == "DENSE-LAPACK", (
            "current wire metadata must match the configured DENSE solver"
        ))
        _require(row["representation"] == "CSR wire Hamiltonian with DENSE-LAPACK solver", (
            "current wire metadata must describe the CSR input and DENSE solver"
        ))

    boundary = row.get("wire_boundary")
    _require(isinstance(boundary, dict), f"{row['id']} needs wire_boundary metadata")
    _require(boundary.get("oracle_exclusion") == WIRE_ORACLE_EXCLUSION, (
        f"{row['id']} must record the free-sidewall oracle exclusion"
    ))
    gates = boundary.get("required_operational_gates")
    _require(isinstance(gates, dict), f"{row['id']} needs operational wire gates")
    _require(set(gates) == WIRE_GATE_KEYS, f"{row['id']} has incomplete wire gates")
    _require(all(gates[key] == "required" for key in WIRE_GATE_KEYS - {"edge_label_policy"}), (
        f"{row['id']} must require finite, complete, Hermitian, identified output"
    ))
    _require(gates["edge_label_policy"] == WIRE_EDGE_LABEL_POLICY, (
        f"{row['id']} must reject positional-only or ambiguous edge labels"
    ))

    target = row["target_identity"]
    _require(isinstance(target, str) and target.strip(), (
        f"{row['id']} needs an explicit target identity"
    ))
    target = target.lower()
    if row["id"] == "STRAIN-WIRE-CURRENT":
        _require("complete" in target and "spectrum" in target, (
            f"{row['id']} needs a complete-spectrum target"
        ))
    else:
        _require("component-wise" in target and "character-tracked" in target, (
            f"{row['id']} needs component and character-tracked targets"
        ))
    _require("positional-only" in target and "ambiguous" in target, (
        f"{row['id']} must name its edge-label rejection policy"
    ))
    _require(not any(marker in target for marker in ("sorted", "highest", "lowest", "top", "bottom")), (
        f"{row['id']} cannot use a positional or ambiguous edge target"
    ))
    if row["id"] == "STRAIN-WIRE-CURRENT":
        _require("no physical band-edge identity is claimed" in target, (
            "current wire row must not imply a physical edge identity"
        ))
    if row["id"] == "STRAIN-WIRE-DE-CARO-PERIODIC":
        certified = boundary.get("certified_fixture")
        _require(isinstance(certified, dict), "certified wire fixture metadata is required")
        for key in (
            "geometry",
            "interfaces",
            "sidewalls",
            "axial_prescription",
            "axis_permutation",
            "minimum_artifacts",
        ):
            _require(key in certified, f"certified wire fixture missing {key}")
        _require(set(certified["minimum_artifacts"]) == WIRE_FUTURE_ARTIFACTS, (
            "certified wire fixture artifact contract is incomplete"
        ))


def _validate_combined_publication_row(row: dict[str, object]) -> None:
    _require(COMBINED_CANDIDATE.is_file(), "combined candidate artifact is missing")
    candidate = json.loads(COMBINED_CANDIDATE.read_text(encoding="utf-8"))
    candidate_row = candidate.get("publication_row")
    _require(isinstance(candidate_row, dict), "combined candidate publication row is missing")
    for key, value in row.items():
        _require(
            candidate_row.get(key) == value,
            f"combined ledger row drifted from artifact publication_row: {key}",
        )


def _validate_payload(payload: dict[str, object]) -> None:
    rows = payload.get("rows")
    _require(isinstance(rows, list) and rows, "matrix has no rows")

    ids: set[str] = set()
    for row in rows:
        _require(isinstance(row, dict), "matrix rows must be objects")
        missing = REQUIRED - row.keys()
        _require(not missing, f"{row.get('id', '<unknown>')} missing {sorted(missing)}")

        row_id = row["id"]
        _require(isinstance(row_id, str) and row_id, "row id must be a non-empty string")
        _require(row_id not in ids, f"duplicate evidence id: {row_id}")
        ids.add(row_id)

        for key in ("numerical_status", "physical_status", "evidence_tier"):
            value = row[key]
            _require(isinstance(value, str) and value in STATUSES, f"invalid {key}: {row_id}")

        numerical = row["numerical_status"]
        physical = row["physical_status"]
        tier = row["evidence_tier"]
        _require(not (
            numerical == "expected_rejection" and physical == "physically_validated"
        ), f"physical validation cannot coexist with numerical rejection: {row_id}")
        _require(not (
            numerical == "expected_rejection" and tier != "expected_rejection"
        ), f"numerical rejection requires expected_rejection evidence_tier: {row_id}")
        _require(not (
            physical == "physically_validated" and tier != "physically_validated"
        ), f"physical validation requires physically_validated evidence_tier: {row_id}")
        _require(not (
            physical != "physically_validated" and tier == "physically_validated"
        ), f"physically_validated evidence_tier requires physical validation: {row_id}")

        artifacts = row["artifacts"]
        _require(isinstance(artifacts, list) and artifacts, f"{row_id} needs at least one artifact")
        for artifact in artifacts:
            _require(isinstance(artifact, str) and artifact, f"{row_id} has an empty artifact entry")
            _require(_path_exists(artifact), f"missing artifact: {row_id}")

        source_verifier = row["source_verifier"]
        _require(isinstance(source_verifier, str) and source_verifier, (
            f"{row_id} source_verifier must be a non-empty string"
        ))
        _require(_all_paths_exist(source_verifier), f"missing source_verifier: {row_id}")

        _validate_provenance(row)
        if row_id == "STRAIN-SP-COMBINED":
            _validate_combined_publication_row(row)

        reference = row["reference"]
        _require(isinstance(reference, str), f"{row_id} reference must be a string")
        if row["physical_status"] == "physically_validated":
            _require(
                reference.strip()
                and reference.strip().lower() not in {"none", "pending"},
                f"{row_id} physical_validated rows require a named reference",
            )

        for key in OPTIONAL & row.keys():
            value = row[key]
            _require(isinstance(value, str), f"{row_id} field {key} must be a string")

        if row["confinement"] == "wire":
            _validate_wire_row(row)

    accepted = [
        row for row in rows
        if row["numerical_status"] == "numerically_certified"
        and row["physical_status"] == "physically_validated"
    ]
    rejected = [
        row for row in rows
        if row["numerical_status"] == "expected_rejection"
        or row["physical_status"] == "expected_rejection"
    ]
    _require(accepted, "publication gate has no accepted row")
    _require(rejected, "publication gate has no expected-rejection row")


def _expect_rejection(payload: dict[str, object], expected_fragment: str) -> None:
    try:
        _validate_payload(payload)
    except AssertionError as exc:
        _require(expected_fragment in str(exc), str(exc))
    else:
        raise AssertionError(f"expected rejection containing: {expected_fragment}")


def _require_fragments(value: str, fragments: tuple[str, ...], label: str) -> None:
    for fragment in fragments:
        _require(fragment in value, f"{label} missing fragment {fragment!r}: {value!r}")


def _validate_wire_rows(rows: list[dict[str, object]]) -> None:
    by_id = {row["id"]: row for row in rows}
    current = by_id["STRAIN-WIRE-CURRENT"]
    reference = by_id["STRAIN-WIRE-DE-CARO-PERIODIC"]

    _require(current["numerical_status"] == "numerically_certified", "current wire numerical status is stale")
    _require(current["physical_status"] == "expected_rejection", "current wire physical status is stale")
    _require(reference["numerical_status"] == "numerically_certified", "reference wire numerical status is stale")
    _require(reference["physical_status"] == "physically_validated", "reference wire physical status is stale")

    current_target = str(current["target_identity"])
    _require_fragments(
        current_target,
        ("complete finite spectrum", "no physical band-edge identity is claimed",
         "positional-only", "ambiguous"),
        "STRAIN-WIRE-CURRENT target_identity",
    )
    _require("CB-like" not in current_target, current_target)

    _require_fragments(
        str(current["reference"]),
        ("[001] biaxial", "not a physical oracle", "free-sidewall"),
        "STRAIN-WIRE-CURRENT reference",
    )
    _require_fragments(
        str(current["tolerance"]),
        ("finite complete spectra", "Hermiticity", "no physical edge tolerance"),
        "STRAIN-WIRE-CURRENT tolerance",
    )
    _require_fragments(
        str(current["notes"]),
        ("expected-rejection", "finite InAs/GaAs core-shell",
         "separate De Caro-Tapfer periodic strip", "does not validate"),
        "STRAIN-WIRE-CURRENT notes",
    )

    _require(
        str(reference["fixture"]) == "De Caro-Tapfer [001] periodic finite-width strip",
        "periodic wire fixture is stale",
    )
    _require_fragments(
        str(reference["material_system"]),
        ("GaAs/In0.2Ga0.8As", "[100]-grown", "finite along [001]"),
        "STRAIN-WIRE-DE-CARO-PERIODIC material_system",
    )
    _require_fragments(
        str(reference["target_identity"]),
        ("component-wise full strain tensor", "character-tracked", "HH/CB/LH/SO"),
        "STRAIN-WIRE-DE-CARO-PERIODIC target_identity",
    )
    _require_fragments(
        str(reference["convergence"]),
        ("a=9 nm", "b=2.3 nm", "T=11.3 nm", "t=10 nm",
         "113x51", "226x101", "orders 30 and 40"),
        "STRAIN-WIRE-DE-CARO-PERIODIC convergence",
    )
    _require_fragments(
        str(reference["notes"]),
        ("six total-strain components", "elastic stress/equilibrium/free traction",
         "Bir-Pikus Hermiticity", "complete finite eigenpairs",
         "does not promote the finite InAs/GaAs core-shell route"),
        "STRAIN-WIRE-DE-CARO-PERIODIC notes",
    )


def main() -> int:
    _require(MATRIX.is_file(), f"missing strain evidence matrix: {MATRIX}")
    payload = json.loads(MATRIX.read_text(encoding="utf-8"))
    _optimized_validator_rejects_provenance_drift()
    _validate_payload(payload)

    rows = payload["rows"]
    by_id = {row["id"]: row for row in rows}
    _require(by_id["STRAIN-BULK-INAS-GAAS"]["physical_status"] == "physically_validated", "bulk InAs/GaAs status is stale")
    _require(by_id["STRAIN-BULK-GAAS-INP"]["physical_status"] == "physically_validated", "bulk GaAs/InP status is stale")
    _require(by_id["STRAIN-WIRE-CURRENT"]["physical_status"] == "expected_rejection", "current wire status is stale")
    _require(by_id["STRAIN-WIRE-DE-CARO-PERIODIC"]["physical_status"] == "physically_validated", "periodic wire status is stale")
    _require(by_id["STRAIN-SP-COMBINED"]["physical_status"] == "expected_rejection", "combined route status is stale")
    _require([
        row["id"] for row in rows
        if row["confinement"] == "wire" and row["physical_status"] == "physically_validated"
    ] == ["STRAIN-WIRE-DE-CARO-PERIODIC"], "accepted wire rows are stale")

    current_wire = by_id["STRAIN-WIRE-CURRENT"]
    _require(current_wire["numerical_status"] in {"numerically_certified", "expected_rejection"}, "current wire numerical status is invalid")
    _require(by_id["STRAIN-WIRE-DE-CARO-PERIODIC"]["numerical_status"] == "numerically_certified", "periodic wire numerical status is stale")
    _require(
        by_id["STRAIN-SP-COMBINED"]["provenance"].get("strain_solver") == "pardiso",
        "combined row strain solver provenance is stale",
    )
    _validate_wire_rows(rows)

    accepted_row = deepcopy(by_id["STRAIN-BULK-INAS-GAAS"])
    accepted_row["reference"] = "none"
    _expect_rejection(
        {"rows": [accepted_row]},
        "named reference",
    )

    duplicate_row = deepcopy(by_id["STRAIN-BULK-INAS-GAAS"])
    _expect_rejection(
        {"rows": [by_id["STRAIN-BULK-INAS-GAAS"], duplicate_row]},
        "duplicate evidence id",
    )

    missing_field_row = deepcopy(by_id["STRAIN-BULK-INAS-GAAS"])
    del missing_field_row["artifacts"]
    _expect_rejection(
        {"rows": [missing_field_row]},
        "missing",
    )

    missing_provenance_row = deepcopy(by_id["STRAIN-BULK-INAS-GAAS"])
    del missing_provenance_row["provenance"]
    _expect_rejection(
        {"rows": [missing_provenance_row]},
        "missing",
    )

    invalid_status_row = deepcopy(by_id["STRAIN-BULK-INAS-GAAS"])
    invalid_status_row["numerical_status"] = "certified"
    _expect_rejection(
        {"rows": [invalid_status_row]},
        "invalid numerical_status",
    )

    missing_artifact_row = deepcopy(by_id["STRAIN-SP-COMBINED"])
    missing_artifact_row["artifacts"] = ["definitely/not/published.json"]
    _expect_rejection(
        {"rows": [missing_artifact_row]},
        "missing artifact",
    )

    drifted_combined_row = deepcopy(by_id["STRAIN-SP-COMBINED"])
    drifted_combined_row["backend"] = "OTHER"
    _expect_rejection(
        {"rows": [by_id["STRAIN-BULK-INAS-GAAS"], drifted_combined_row]},
        "artifact publication_row",
    )

    with tempfile.NamedTemporaryFile(
        dir=ROOT, prefix="strain-ledger-untracked-", suffix=".json", delete=False
    ) as handle:
        untracked_path = Path(handle.name)
    try:
        untracked_row = deepcopy(by_id["STRAIN-SP-COMBINED"])
        untracked_row["artifacts"] = [untracked_path.relative_to(ROOT).as_posix()]
        untracked_row["provenance"]["artifacts"] = untracked_row["artifacts"]
        _expect_rejection(
            {"rows": [untracked_row]},
            "missing artifact",
        )
    finally:
        untracked_path.unlink(missing_ok=True)

    escaped_artifact_row = deepcopy(by_id["STRAIN-SP-COMBINED"])
    escaped_artifact_row["artifacts"] = ["/tmp/definitely-not-published.json"]
    _expect_rejection(
        {"rows": [escaped_artifact_row]},
        "missing artifact",
    )

    inconsistent_status_row = deepcopy(by_id["STRAIN-BULK-INAS-GAAS"])
    inconsistent_status_row["numerical_status"] = "expected_rejection"
    _expect_rejection(
        {"rows": [inconsistent_status_row]},
        "physical validation cannot coexist",
    )

    inconsistent_tier_row = deepcopy(by_id["STRAIN-BULK-INAS-GAAS"])
    inconsistent_tier_row["evidence_tier"] = "numerically_certified"
    _expect_rejection(
        {"rows": [inconsistent_tier_row]},
        "requires physically_validated evidence_tier",
    )

    inconsistent_benchmark_tier_row = deepcopy(by_id["STRAIN-QW-ZERO"])
    inconsistent_benchmark_tier_row["evidence_tier"] = "physically_validated"
    _expect_rejection(
        {"rows": [inconsistent_benchmark_tier_row]},
        "requires physical validation",
    )

    ambiguous_wire_row = deepcopy(by_id["STRAIN-WIRE-CURRENT"])
    ambiguous_wire_row["target_identity"] = "CB-like positional fallback"
    try:
        _validate_wire_rows(
            [ambiguous_wire_row, by_id["STRAIN-WIRE-DE-CARO-PERIODIC"]]
        )
    except AssertionError as exc:
        _require("target_identity" in str(exc) or "CB-like" in str(exc), str(exc))
    else:
        raise AssertionError("expected wire target identity rejection")

    promoted_wire_row = deepcopy(by_id["STRAIN-WIRE-CURRENT"])
    promoted_wire_row["physical_status"] = "physically_validated"
    try:
        _validate_wire_rows(
            [promoted_wire_row, by_id["STRAIN-WIRE-DE-CARO-PERIODIC"]]
        )
    except AssertionError:
        pass
    else:
        raise AssertionError("expected current wire physical-status rejection")

    weakened_reference_row = deepcopy(by_id["STRAIN-WIRE-DE-CARO-PERIODIC"])
    weakened_reference_row["notes"] = "future work"
    try:
        _validate_wire_rows([by_id["STRAIN-WIRE-CURRENT"], weakened_reference_row])
    except AssertionError as exc:
        _require("STRAIN-WIRE-DE-CARO-PERIODIC notes" in str(exc), str(exc))
    else:
        raise AssertionError("expected future artifact requirement rejection")

    print(f"PASS: {len(rows)} strain/SP evidence rows satisfy the publication contract")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
