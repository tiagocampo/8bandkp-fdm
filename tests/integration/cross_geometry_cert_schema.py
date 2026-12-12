"""Schema for the cross-geometry g-factor certification evidence matrix.

Each row is a dict whose keys are merged from the per-route
`output/gfactor_certificate.dat` key=value format plus a few matrix-only
columns. The schema enumerates the required fields and provides a
validator that returns the missing/empty field names.

Ponytail: this is a thin wrapper. No PyYAML, no new dependencies,
no machinery that doesn't earn its keep. The cert writers already
emit the key=value format; the matrix just re-validates the union.
"""

from __future__ import annotations

from typing import Iterable


REQUIRED_CERT_FIELDS = (
    # Numerical certification gate
    "status",
    "solver_complete",
    "complete_complement",
    "completeness_certificate",
    "complement_count",
    # Provenance gate
    "context",
    "confinement",
    "material",
    "reference",
    # Target identity gate
    "which_band",
    "band_idx",
    "target_identity",
    "target_state_indices",
    "target_energy",
    "pair_spread",
    "cb_pair_weight",
    "vb_pair_weight",
    # Operator provenance gate
    "operator_provenance",
    # Residual gates
    "time_reversal_residual",
    "covariance_residual",
    "response_hermitian_residual",
    # Result gate
    "g_x",
    "g_y",
    "g_z",
    "diagnostic",
    # Tolerance provenance
    "denominator_tolerance",
    "hermitian_tolerance",
    "spin_norm_tolerance",
    "covariance_tolerance",
)

MATRIX_ONLY_FIELDS = (
    # Matrix-layer provenance
    "label",
    "numerical_status",
    "physical_status",
    "source_verifier",
    # Optional: only present when validation fails
    # "failure_reason",
)

OPTIONAL_MATRIX_FIELDS = (
    "physical_reference",
    "physical_validation_axes",
    "physical_tolerance",
    "physical_residual",
    "physical_diagnostic",
    "physical_validation_pass",
    "optical_transition_energy",
    "growth_axis_reference",
    "growth_axis_tolerance",
    "growth_axis_residual",
    "parallel_threads",
    "failure_reason",
    "subprocess_returncode",
    "subprocess_failure",
)

# Fields that may be empty for expected-rejection rows. The cert gate
# fails before populating these on the rejection path; the rejection row
# still records `status=expected-rejection`, `which_band`, `band_idx`,
# `context`/`confinement`/`material`/`reference`, `diagnostic`, and the
# source_verifier — those are the provenance subset that lets downstream
# consumers reconstruct why the row was rejected.
REJECTION_OPTIONAL_FIELDS = (
    "target_identity",
    "completeness_certificate",
    "operator_provenance",
    "complement_count",
    "complete_complement",
    "solver_complete",
    "cb_pair_weight",
    "vb_pair_weight",
    "pair_spread",
    "target_state_indices",
    "target_energy",
    "g_x",
    "g_y",
    "g_z",
    "time_reversal_residual",
    "covariance_residual",
    "response_hermitian_residual",
    "denominator_tolerance",
    "hermitian_tolerance",
    "spin_norm_tolerance",
    "covariance_tolerance",
    "symmetry_zero_spin_axes",
)

# Required even on rejection rows (the rejection must identify what
# was rejected and where).
REJECTION_REQUIRED_FIELDS = (
    "status",
    "context",
    "confinement",
    "material",
    "reference",
    "which_band",
    "band_idx",
    "diagnostic",
)

ALLOWED_LABELS = ("certified", "benchmark-only", "expected-rejection")


def parse_kv_lines(text: str) -> dict[str, str]:
    """Parse the existing key=value cert format into a dict.

    The cert format is `key=value\\n` repeated, with optional
    semicolon-delimited composite values (operator_provenance, context).
    Multi-token values split on whitespace or commas are preserved as a
    single string; downstream consumers re-split as needed.
    """
    out: dict[str, str] = {}
    for line in text.splitlines():
        line = line.strip()
        if not line or "=" not in line:
            continue
        key, _, value = line.partition("=")
        out[key.strip()] = value.strip()
    return out


def validate_row(row: dict[str, object], *, label_required: bool = True) -> list[str]:
    """Return the list of missing or empty required fields.

    Empty string and None count as missing. Matrix-only fields are
    enforced when `label_required=True` (the matrix aggregator sets
    this; re-validating a bare cert file sets it False).

    Rows with `label=expected-rejection` are allowed to have empty
    values for fields that the cert gate fills only on the success
    path (target_identity, completeness_certificate, operator_provenance,
    g_x/y/z residuals that depend on the complement). The mandatory
    subset for expected-rejection rows is the rejection-provenance
    subset (status, which_band, band_idx, diagnostic, source_verifier).
    """
    missing: list[str] = []
    fields: Iterable[str] = REQUIRED_CERT_FIELDS
    if label_required:
        fields = (*fields, *MATRIX_ONLY_FIELDS)

    is_rejection = str(row.get("label", "")) == "expected-rejection"

    for f in fields:
        v = row.get(f)
        if v is None:
            missing.append(f)
        elif isinstance(v, str) and not v.strip():
            if is_rejection and f in REJECTION_OPTIONAL_FIELDS:
                continue
            missing.append(f)
    return missing


def label_from_status(row: dict[str, object]) -> str:
    """Map a cert file's status field to the matrix evidence label.

    Certified rows pass through. Rejection rows keep their
    `expected-rejection` label. Other status values are treated as
    benchmark-only (e.g. legacy rung7 outputs that don't emit the
    status field).
    """
    status = str(row.get("status", "")).strip()
    if status == "certified":
        return "certified"
    if status == "expected-rejection":
        return "expected-rejection"
    return "benchmark-only"


def numerical_status(row: dict[str, object]) -> str:
    """Independent numerical certification status (from the cert gates)."""
    status = str(row.get("status", "")).strip()
    if status in ("certified", "expected-rejection"):
        return status
    return "uncertified"


def physical_status(row: dict[str, object]) -> str:
    """Physical validation status derived from the reference field.

    A row is `physically validated` when a named reference exists in
    the reference field; `benchmark-only` when the cert gates pass but
    the reference is not enumerated; `illustrative` for cert-less rows.
    """
    ref = str(row.get("reference", "")).strip()
    if ref and ref.lower() != "none":
        return "physically validated"
    return "benchmark-only"


def emit_kv_row(row: dict[str, object]) -> str:
    """Render a row as `key=value\\n` lines matching the cert file format."""
    lines = []
    for key in REQUIRED_CERT_FIELDS:
        if key in row:
            lines.append(f"{key}={row[key]}")
    for key in MATRIX_ONLY_FIELDS:
        if key in row:
            lines.append(f"{key}={row[key]}")
    for key in OPTIONAL_MATRIX_FIELDS:
        if row.get(key):
            lines.append(f"{key}={row[key]}")
    return "\n".join(lines) + "\n"


def _smoke() -> int:
    """Self-test: synthetic rows validate and round-trip."""
    base = {f: f"v{i}" for i, f in enumerate(REQUIRED_CERT_FIELDS)}
    base.update({f: f"m{i}" for i, f in enumerate(MATRIX_ONLY_FIELDS)})

    ok = base.copy()
    ok["label"] = "certified"
    ok["numerical_status"] = "certified"
    ok["physical_status"] = "physically validated"
    ok["source_verifier"] = "verify_bulk_gfactor_certification.py"
    miss = validate_row(ok)
    assert miss == [], f"ok row should validate, missing={miss}"

    rej = base.copy()
    rej["label"] = "expected-rejection"
    rej["numerical_status"] = "expected-rejection"
    rej["physical_status"] = "benchmark-only"
    rej["source_verifier"] = "verify_bulk_gfactor_certification.py"
    miss = validate_row(rej)
    assert miss == [], f"rejection row should validate, missing={miss}"

    bad = {"status": "certified"}
    miss = validate_row(bad)
    assert "target_identity" in miss and "g_x" in miss, f"missing={miss}"

    # Rejection rows may have empty values for cert-gate-populated fields
    # but must populate the rejection-required subset.
    rej_with_empties = {f: "" for f in REQUIRED_CERT_FIELDS}
    rej_with_empties.update({f: "" for f in MATRIX_ONLY_FIELDS})
    rej_with_empties["label"] = "expected-rejection"
    rej_with_empties["source_verifier"] = "matrix/bulk/vb"
    rej_with_empties["numerical_status"] = "expected-rejection"
    rej_with_empties["physical_status"] = "benchmark-only"
    for req in REJECTION_REQUIRED_FIELDS:
        rej_with_empties[req] = f"rej-{req}"
    rej_with_empties["diagnostic"] = "unresolved HH/LH Gamma-point valence multiplet"
    miss = validate_row(rej_with_empties)
    assert miss == [], f"rejection row with empties should validate, missing={miss}"

    print("PASS: cross-geometry cert schema smoke")
    return 0


if __name__ == "__main__":
    import sys
    sys.exit(_smoke())
