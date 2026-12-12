#!/usr/bin/env python3
"""Fail-closed checks for the controlled Stage 1 Majorana observables.

The historical U9 reader treated ``(r, E, LDOS)`` as a two-column table and
could therefore accept a zero-bias assertion without looking at LDOS at all.
This module keeps the data path small and dependency-free: every numeric row
is parsed exactly, finite/non-negative LDOS is required, and the zero-bias
end-versus-center assertion requires an actual sample near ``E=0``.

It can be used as a library (``parse_ldos``, ``verify_outputs``) or as a
command-line check on an output directory.  The finite-wire artifact has four
columns ``E, rho_left, rho_center, rho_right``; the legacy U9 artifact has
three columns ``r, E, LDOS`` and is accepted only when supplied explicitly or
when it is the only LDOS file in an output directory.
"""

from __future__ import annotations

import argparse
import json
import math
import re
import sys
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence


ZERO_ENERGY_TOLERANCE_EV = 1.0e-9
CENTER_TO_END_MAX_RATIO = 1.0e-4
# The Stage 1 emitter declares its finite-wire LDOS sweep as +/-0.5 meV.
DECLARED_BULK_GAP_WINDOW_EV = (-5.0e-4, 5.0e-4)
PHS_RESIDUAL_TOLERANCE = 1.0e-12
NAMBU_RESIDUAL_TOLERANCE = 1.0e-12
MAX_PHYSICAL_WORKERS = 12
MAX_WALL_SECONDS = 60.0
MAX_PEAK_RSS_KIB = 512000
# This is the only schema emitted by controlled_majorana_wire.f90.
CERTIFICATE_SCHEMA = "controlled-majorana-stage1-v1"
_LEGACY_ARTIFACTS = (
    "bulk_bdg_dispersion.dat",
    "bulk_bdg_spectral.dat",
    "bulk_bdg_minigap_sweep.dat",
    "finite_wire_spectrum.dat",
    "finite_wire_majorana_profiles.dat",
    "finite_wire_ldos_ends.dat",
    "topology_stage1_numerical_certificate.json",
)
_LATTICE_FILE = "selected_field_lattice_witness.dat"
EXPECTED_ARTIFACTS = (*_LEGACY_ARTIFACTS[:-1], _LATTICE_FILE, _LEGACY_ARTIFACTS[-1])
_ARTIFACT_STATIC_COLUMNS = {
    "bulk_bdg_spectral.dat": 3,
    "bulk_bdg_minigap_sweep.dat": 7,
    "finite_wire_majorana_profiles.dat": 4,
    "finite_wire_ldos_ends.dat": 4,
}
_ARTIFACT_DYNAMIC_COLUMNS = {"bulk_bdg_dispersion.dat", "finite_wire_spectrum.dat"}
_ARTIFACT_PHASE_LABELS = {"critical", "topological", "trivial"}
_ARTIFACT_DYNAMIC_HEADERS = {
    "bulk_bdg_dispersion.dat": (
        "# Bulk BdG Dispersion",
        "# Columns: kz (1/Angstrom)  E_1  E_2  ...  E_N (eV)",
    ),
    "finite_wire_spectrum.dat": (
        "# Finite Wire Subband Spectrum vs Transverse Magnetic Field B_x",
        "# Columns: B_x (T)  E_1  E_2  ...  E_N (eV)",
    ),
}
_ARTIFACT_STATIC_HEADERS = {
    "bulk_bdg_spectral.dat": (
        "# Bulk BdG Spectral Function A(kz, E)",
        "# Columns: kz (1/Angstrom)    E (eV)    A(kz,E) (1/eV)",
    ),
    "bulk_bdg_minigap_sweep.dat": (
        "# Bulk BdG Minigap Sweep",
        "# Columns: B_T  mu_eV  E_gap_k0_eV  E_bulk_min_eV  kz_star_invA  M_inv  phase_label",
    ),
    "finite_wire_majorana_profiles.dat": (
        "# Finite Wire Majorana Spatial Profiles",
        "# Columns: z (Angstrom)  |gamma_L(z)|^2  |gamma_R(z)|^2  P_M(z)",
    ),
    "finite_wire_ldos_ends.dat": (
        "# Controlled Stage 1 finite-wire end-resolved LDOS",
        "# Columns: E (eV)  rho(z=0,E)  rho(z=L/2,E)  rho(z=L,E)",
    ),
}
_PROVENANCE_KEYS = {
    "material", "confinement", "solver", "magnetic_field_axis",
    "orbital_coupling", "length_unit", "energy_unit", "length_z_A",
    "a_z_A", "num_modes", "B_cert_T", "B_c_T", "alpha_rashba_eV_A",
    "delta_zero_meV", "chemical_potential_offset_meV",
    "reference_host", "physical_cores", "workers_used", "blas_threads",
    "wall_seconds", "peak_rss_kib",
}
_RUNTIME_PROVENANCE_KEYS = {
    "reference_host", "physical_cores", "blas_threads", "wall_seconds", "peak_rss_kib",
}
_BASE_PROVENANCE_KEYS = _PROVENANCE_KEYS - _RUNTIME_PROVENANCE_KEYS
_TIER1_KEYS = {
    "hermiticity_residual_eV", "kramers_residual_eV", "minimum_cb_purity", "tolerances", "pass",
}
_TIER1_TOLERANCE_KEYS = {
    "hermiticity_residual_eV_lt", "kramers_residual_eV_lt", "minimum_cb_purity_ge",
}
_TIER2_KEYS = {
    "cross_momentum_phs_residual_eV", "pfaffian_low_zero", "pfaffian_low_pi",
    "pfaffian_high_zero", "pfaffian_high_pi", "invariant_low", "invariant_high", "tolerances", "pass",
}
_TIER2_TOLERANCE_KEYS = {
    "cross_momentum_phs_residual_eV_lt", "invariant_low", "invariant_high",
}
_DECAY_KEYS = {"log_rmse_max", "pass"}
_SPLITTING_KEYS = {
    "points", "turning_points", "length_start_A", "length_end_A", "splitting_min_eV",
    "splitting_max_eV", "lengths_A", "splittings_eV", "tolerances", "pass",
}
_SPLITTING_TOLERANCE_KEYS = {"minimum_turning_points", "envelope"}
_LDOS_KEYS = {
    "broadening_eV", "bulk_gap_window_max_abs_eV", "left_zero_bias", "center_zero_bias",
    "right_zero_bias", "center_to_end_ratio", "center_max_in_gap", "center_max_to_end_ratio",
    "tolerances", "pass",
}
_LDOS_TOLERANCE_KEYS = {
    "both_end_zero_bias_positive", "center_to_end_ratio_lt", "center_max_to_end_ratio_lt",
}
_TIER3_KEYS = {
    "near_zero_pair_max_eV", "gap_isolation_ratio", "localization_left_half",
    "localization_right_half", "left_right_overlap", "electron_hole_balance_max", "finite_wire_xi_residual",
    "majorana_polarization_half", "coherence_length_A", "decay_log_rmse", "decay",
    "length_splitting", "ldos", "tolerances", "pass",
}
_TIER3_TOLERANCE_KEYS = {
    "near_zero_pair_max_eV_lt", "gap_isolation_ratio_gt", "localization_each_gt", "overlap_lt",
    "electron_hole_balance_lt", "xi_residual_lt", "abs_polarization_gt",
}
_RESIDUAL_KEYS = {"hermiticity_eV", "kramers_eV", "phs_eV", "finite_wire_xi_eV", "decay_log_rmse"}
_OPERATIONAL_FAILURE_KEYS = {
    "schema", "stage", "status", "verdict", "overall_pass", "error",
    "tier1_normal_state", "tier2_bulk_bdg", "tier3_finite_wire_majorana", "artifacts",
}


class VerificationError(ValueError):
    """A malformed or physically failing certificate artifact."""


def _read_numeric_rows(path: Path, n_columns: int, label: str) -> list[tuple[float, ...]]:
    path = Path(path)
    if not path.is_file():
        raise VerificationError(f"missing {label}: {path}")
    try:
        lines = path.read_text(encoding="utf-8").splitlines()
    except (OSError, UnicodeError) as exc:
        raise VerificationError(f"cannot read {label} {path}: {exc}") from exc

    rows: list[tuple[float, ...]] = []
    for line_number, raw in enumerate(lines, start=1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        fields = line.split()
        if len(fields) != n_columns:
            raise VerificationError(
                f"{label} row {line_number} must have exactly {n_columns} columns"
            )
        try:
            row = tuple(float(field) for field in fields)
        except ValueError as exc:
            raise VerificationError(f"{label} row {line_number} is not numeric") from exc
        if not all(math.isfinite(value) for value in row):
            raise VerificationError(f"{label} row {line_number} is non-finite")
        rows.append(row)
    if not rows:
        raise VerificationError(f"{label} is empty")
    return rows


def parse_columns(path: Path, n_columns: int, label: str) -> list[tuple[float, ...]]:
    """Read an exact-width finite numeric table."""
    return _read_numeric_rows(Path(path), n_columns, label)


def _require_nonnegative(rows: Iterable[Sequence[float]], label: str, indices: Sequence[int]) -> None:
    for row_number, row in enumerate(rows, start=1):
        if any(row[index] < 0.0 for index in indices):
            raise VerificationError(f"{label} row {row_number} has negative LDOS")
    if not any(any(row[index] > 0.0 for index in indices) for row in rows):
        raise VerificationError(f"{label} has no positive integrated LDOS weight")


def parse_ldos(path: Path) -> list[tuple[float, float, float]]:
    """Parse exactly the legacy U9 ``(r, E, LDOS)`` format.

    A row with four or more columns is rejected instead of being truncated.
    This is the important distinction from the historical ``read_2col`` /
    ``read_3col`` helpers.
    """

    rows = _read_numeric_rows(Path(path), 3, "three-column LDOS")
    _require_nonnegative(rows, "three-column LDOS", (2,))
    return [(row[0], row[1], row[2]) for row in rows]


def parse_nambu_ldos(path: Path) -> list[tuple[float, float, float]]:
    """Parse ``(r, LDOS_electron, LDOS_hole)`` at zero energy."""

    rows = _read_numeric_rows(Path(path), 3, "Nambu LDOS")
    _require_nonnegative(rows, "Nambu LDOS", (1, 2))
    return [(row[0], row[1], row[2]) for row in rows]


def check_nambu_phs_residual(rows: Sequence[Sequence[float]]) -> float:
    """Require a finite, non-vacuous electron/hole symmetry residual.

    The production Nambu writer stores the electron sector in the first half
    of the rows and the hole sector in the second half.  Small fixtures may
    instead provide both sectors on every row, so those use the integrated
    electron/hole weights.  In either layout both sectors must carry positive
    weight; an all-zero side cannot make the assertion pass vacuously.
    """

    if not rows or any(len(row) != 3 for row in rows):
        raise VerificationError("Nambu LDOS must contain nonempty three-column rows")
    if not all(math.isfinite(float(value)) for row in rows for value in row):
        raise VerificationError("Nambu LDOS contains a non-finite value")
    _require_nonnegative(rows, "Nambu LDOS", (1, 2))
    electron = [float(row[1]) for row in rows]
    hole = [float(row[2]) for row in rows]
    electron_total = sum(electron)
    hole_total = sum(hole)
    if electron_total <= 0.0 or hole_total <= 0.0:
        raise VerificationError("Nambu LDOS has no positive weight in both sectors")

    half = len(rows) // 2
    split_layout = (
        len(rows) % 2 == 0
        and sum(electron[:half]) > 0.0
        and sum(hole[half:]) > 0.0
        and sum(hole[:half]) == 0.0
        and sum(electron[half:]) == 0.0
    )
    if split_layout:
        left = electron[:half]
        right = hole[half:]
        denominator = math.sqrt(sum(value * value for value in left))
        residual = math.sqrt(sum((a - b) ** 2 for a, b in zip(left, right))) / max(
            denominator, 1.0e-30
        )
    else:
        residual = abs(electron_total - hole_total) / max(
            electron_total, hole_total, 1.0e-30
        )
    if residual > NAMBU_RESIDUAL_TOLERANCE:
        raise VerificationError(
            f"Nambu/PHS residual {residual:.6e} exceeds "
            f"{NAMBU_RESIDUAL_TOLERANCE:.1e}"
        )
    return residual


def parse_end_ldos(path: Path) -> list[tuple[float, float, float, float]]:
    """Parse the Stage 1 ``(E, left, center, right)`` LDOS artifact."""

    rows = _read_numeric_rows(Path(path), 4, "end-resolved LDOS")
    _require_nonnegative(rows, "end-resolved LDOS", (1, 2, 3))
    return [(row[0], row[1], row[2], row[3]) for row in rows]


def parse_ldos_artifact(path: Path) -> list[tuple[float, ...]]:
    """Strictly parse either the three-column U9 or four-column Stage 1 file."""

    path = Path(path)
    try:
        lines = path.read_text(encoding="utf-8").splitlines()
    except (OSError, UnicodeError) as exc:
        raise VerificationError(f"cannot read LDOS artifact {path}: {exc}") from exc
    first_data = next((line.split() for line in lines if line.strip() and not line.lstrip().startswith("#")), None)
    if first_data is None:
        raise VerificationError(f"LDOS artifact is empty: {path}")
    if len(first_data) == 3:
        return parse_ldos(path)
    if len(first_data) == 4:
        return parse_end_ldos(path)
    raise VerificationError("LDOS artifact must have exactly three or four columns")


def _zero_value(rows: Iterable[Sequence[float]], energy_index: int, value_index: int, label: str) -> float:
    near_zero = [
        row[value_index]
        for row in rows
        if abs(row[energy_index]) <= ZERO_ENERGY_TOLERANCE_EV
    ]
    if not near_zero:
        raise VerificationError(
            f"{label} has no sampled energy within {ZERO_ENERGY_TOLERANCE_EV:.1e} eV of zero"
        )
    return max(near_zero)


def check_end_resolved_ldos(
    rows: Sequence[Sequence[float]],
    *,
    bulk_gap_window: tuple[float, float] | None = None,
) -> dict[str, float]:
    """Require a non-vacuous zero-bias peak at both ends and a hard center gap."""

    if not rows:
        raise VerificationError("end-resolved LDOS is empty")
    width = len(rows[0])
    if width not in (3, 4) or any(len(row) != width for row in rows):
        raise VerificationError("end-resolved LDOS must have exactly three or four columns")
    if width == 4:
        left = _zero_value(rows, 0, 1, "left end LDOS")
        center = _zero_value(rows, 0, 2, "center LDOS")
        right = _zero_value(rows, 0, 3, "right end LDOS")
        center_rows = rows
    elif width == 3:
        positions = sorted({row[0] for row in rows})
        if len(positions) < 3:
            raise VerificationError("three-column LDOS needs distinct left, center, and right positions")
        grouped = {position: [row for row in rows if row[0] == position] for position in positions}
        left = _zero_value(grouped[positions[0]], 1, 2, "left end LDOS")
        right = _zero_value(grouped[positions[-1]], 1, 2, "right end LDOS")
        center_position = positions[len(positions) // 2]
        center_rows = grouped[center_position]
        center = _zero_value(center_rows, 1, 2, "center LDOS")

    energies = [float(row[0] if width == 4 else row[1]) for row in center_rows]
    if bulk_gap_window is None:
        gap_min, gap_max = min(energies), max(energies)
    else:
        gap_min, gap_max = map(float, bulk_gap_window)
        if not (math.isfinite(gap_min) and math.isfinite(gap_max) and gap_min < gap_max):
            raise VerificationError("bulk-gap window must be finite and increasing")
    center_gap_values = [
        float(row[2] if width == 4 else row[2])
        for row in center_rows
        if gap_min <= float(row[0] if width == 4 else row[1]) <= gap_max
    ]
    if not center_gap_values:
        raise VerificationError("LDOS has no samples in the declared bulk-gap window")
    center_gap_max = max(center_gap_values)

    if left <= 0.0 or right <= 0.0:
        raise VerificationError("zero-bias end LDOS must have positive weight")
    end_min = min(left, right)
    if center > CENTER_TO_END_MAX_RATIO * end_min:
        raise VerificationError(
            f"center zero-bias LDOS {center:.6e} is not hard-gapped relative to "
            f"the weaker end peak {end_min:.6e}"
        )
    if center_gap_max > CENTER_TO_END_MAX_RATIO * end_min:
        raise VerificationError(
            f"maximum center LDOS in bulk gap {center_gap_max:.6e} is not hard-gapped "
            f"relative to the weaker zero-bias end peak {end_min:.6e}"
        )
    return {
        "left_zero_bias_ldos": left,
        "center_zero_bias_ldos": center,
        "right_zero_bias_ldos": right,
        "center_to_end_ratio": center / end_min,
        "center_gap_max_ldos": center_gap_max,
    }


def _mapping(value: Any, label: str) -> Mapping[str, Any]:
    if not isinstance(value, Mapping):
        raise VerificationError(f"{label} must be a JSON object")
    return value


def _exact_keys(mapping: Mapping[str, Any], expected: set[str], label: str) -> None:
    actual = set(mapping)
    if actual != expected:
        missing = sorted(expected - actual)
        extra = sorted(actual - expected)
        detail = []
        if missing:
            detail.append(f"missing {missing}")
        if extra:
            detail.append(f"unexpected {extra}")
        raise VerificationError(f"{label} keys are not exact: {'; '.join(detail)}")


def _require_pass(value: Any, label: str) -> None:
    if value is not True:
        raise VerificationError(f"{label} is not PASS")


def _require_finite_nonnegative(value: Any, label: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise VerificationError(f"{label} must be a finite nonnegative number")
    number = float(value)
    if not math.isfinite(number) or number < 0.0:
        raise VerificationError(f"{label} must be a finite nonnegative number")
    return number


def _require_finite_number(value: Any, label: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise VerificationError(f"{label} must be a finite number")
    number = float(value)
    if not math.isfinite(number):
        raise VerificationError(f"{label} must be a finite number")
    return number


def validate_execution_provenance(metadata: Mapping[str, Any]) -> dict[str, Any]:
    """Validate the fixed ``broly`` execution and resource contract."""

    required = {
        "reference_host", "physical_cores", "workers_used", "blas_threads",
        "wall_seconds", "peak_rss_kib",
    }
    missing = sorted(required - set(metadata))
    if missing:
        raise VerificationError(f"certificate metadata missing {missing}")
    if metadata["reference_host"] != "broly":
        raise VerificationError("reference_host must be 'broly'")

    physical_cores = metadata["physical_cores"]
    workers_used = metadata["workers_used"]
    blas_threads = metadata["blas_threads"]
    peak_rss_kib = metadata["peak_rss_kib"]
    if type(physical_cores) is not int or physical_cores < 1:
        raise VerificationError("physical_cores must be a positive integer")
    if type(workers_used) is not int or not 1 <= workers_used <= min(
        MAX_PHYSICAL_WORKERS, physical_cores
    ):
        raise VerificationError(
            f"workers_used={workers_used!r} must be between 1 and {MAX_PHYSICAL_WORKERS}"
        )
    if type(blas_threads) is not int or blas_threads != 1:
        raise VerificationError(f"blas_threads={blas_threads!r} must be 1")
    wall_seconds = _require_finite_nonnegative(metadata["wall_seconds"], "wall_seconds")
    if wall_seconds > MAX_WALL_SECONDS:
        raise VerificationError(
            f"wall_seconds={wall_seconds!r} exceeds {MAX_WALL_SECONDS:g}"
        )
    if type(peak_rss_kib) is not int or not 0 <= peak_rss_kib <= MAX_PEAK_RSS_KIB:
        raise VerificationError(
            f"peak_rss_kib={peak_rss_kib!r} exceeds {MAX_PEAK_RSS_KIB}"
        )
    return dict(metadata)


def _require_schema_number(value: Any, label: str) -> None:
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(float(value)):
        raise VerificationError(f"{label} must be a finite number")


def _require_schema_bool(value: Any, label: str) -> None:
    if type(value) is not bool:
        raise VerificationError(f"{label} must be a boolean")


def _lattice_fields(certificate: Mapping[str, Any]) -> dict[str, Any]:
    """Validate the current diagnostic schema and derive its exact text witness."""
    lattice = _mapping(certificate["selected_field_lattice"], "selected lattice")
    _exact_keys(lattice, {
        "source", "original_blocks_modified", "original_class_d_certified", "field_T",
        "pitch_A", "trim_candidate", "trim_status", "gap_status", "evaluation_count",
        "global_gap_certified", "global_gap_eV", "reference",
    }, "selected lattice")
    ref = _mapping(lattice["reference"], "canonical reference")
    _exact_keys(ref, {
        "scope", "physical_certificate", "status", "endpoints_certified", "gap_certified",
        "resolved", "pf_zero", "pf_pi", "phs_defect_bound_eV", "gap_eV", "sign_product",
    }, "canonical reference")
    if (lattice["source"] != "same_original_finite_wire_blocks"
            or lattice["original_blocks_modified"] is not False
            or lattice["original_class_d_certified"] is not False
            or ref["scope"] != "canonical_reference" or ref["physical_certificate"] is not False):
        raise VerificationError("invalid lattice provenance or diagnostic promoted to physical proof")
    metadata = certificate["metadata"]
    for key, target in (("field_T", "B_cert_T"), ("pitch_A", "a_z_A")):
        value = _require_finite_number(lattice[key], key)
        if not math.isclose(value, metadata[target], rel_tol=1e-14):
            raise VerificationError(f"lattice {key} differs from metadata")
    if lattice["pitch_A"] <= 0:
        raise VerificationError("lattice pitch must be positive")
    for key in ("trim_candidate", "trim_status", "gap_status", "evaluation_count"):
        if type(lattice[key]) is not int:
            raise VerificationError(f"lattice {key} must be an integer")
    if (type(ref["status"]) is not int or type(ref["sign_product"]) is not int
            or lattice["trim_candidate"] not in (-1, 0, 1) or lattice["evaluation_count"] < 0):
        raise VerificationError("invalid lattice candidate, count, status or sign")

    def interval(bounds: Any, key: str, present: bool) -> list[float] | None:
        if bounds is None and not present:
            return None
        if not present or not isinstance(bounds, list) or len(bounds) != 2:
            raise VerificationError(f"invalid {key} interval")
        lo, hi = (_require_finite_number(x, key) for x in bounds)
        if lo > hi:
            raise VerificationError(f"reversed {key} interval")
        return [lo, hi]

    valid = lattice["global_gap_certified"]
    _require_schema_bool(valid, "global gap flag")
    gap = interval(lattice["global_gap_eV"], "global gap", valid)
    if valid and (lattice["gap_status"] != 0 or lattice["evaluation_count"] < 3 or gap[0] <= 0):
        raise VerificationError("invalid certified global gap")
    bounds = ref["status"] == 0
    fields = {
        "selected_field_T": lattice["field_T"], "pitch_A": lattice["pitch_A"],
        "trim_candidate": lattice["trim_candidate"], "trim_status": lattice["trim_status"],
        "gap_valid": valid, "gap_status": lattice["gap_status"],
        "gap_lower_eV": gap[0] if gap else "inconclusive",
        "gap_upper_eV": gap[1] if gap else "inconclusive",
        "evaluation_count": lattice["evaluation_count"], "reference_scope": ref["scope"],
        "reference_physical_certificate": False, "reference_status": ref["status"],
        "reference_enclosures_valid": bounds, "reference_gap_valid": ref["gap_certified"],
        "reference_resolved": ref["resolved"], "reference_sign_product": ref["sign_product"],
    }
    sign = 1
    for key in ("pf_zero", "pf_pi"):
        pair = interval(ref[key], key, bounds)
        if pair:
            fields[f"reference_{key}_lower"], fields[f"reference_{key}_upper"] = pair
            sign *= 1 if pair[0] > 0 else -1 if pair[1] < 0 else 0
        else:
            fields["reference_pf_bounds"] = "inconclusive"
            sign = 0
    defect = interval(ref["phs_defect_bound_eV"], "PHS defect", bounds)
    if defect and defect[0] != 0:
        raise VerificationError("invalid PHS defect enclosure")
    fields["reference_phs_defect_upper_eV"] = defect[1] if defect else "inconclusive"
    _require_schema_bool(ref["gap_certified"], "reference gap flag")
    ref_gap = interval(ref["gap_eV"], "reference gap", ref["gap_certified"])
    if ref_gap and (not gap or not defect or ref_gap[0] <= 0
                    or ref_gap[0] > gap[0] - defect[1] or ref_gap[1] < gap[1] + defect[1]):
        raise VerificationError("canonical gap does not enclose perturbation")
    fields["reference_gap_lower_eV"] = ref_gap[0] if ref_gap else "inconclusive"
    fields["reference_gap_upper_eV"] = ref_gap[1] if ref_gap else "inconclusive"
    if (ref["endpoints_certified"] is not bool(sign)
            or ref["resolved"] is not bool(sign and ref_gap)
            or ref["sign_product"] != (sign if ref_gap else 0)):
        raise VerificationError("inconsistent reference signs or resolution")
    return fields


def _check_lattice_text(path: Path, certificate: Mapping[str, Any]) -> None:
    expected = _lattice_fields(certificate)
    try:
        for line in path.read_text(encoding="utf-8").splitlines():
            key, token = (part.strip() for part in line.split("=", 1))
            value = expected.pop(key)
            if type(value) is bool:
                value = "T" if value else "F"
            if isinstance(value, float):
                token = float(token)
            else:
                value = str(value)
            if token != value:
                raise ValueError(key)
    except (KeyError, ValueError, OSError) as exc:
        raise VerificationError(f"lattice witness differs from certificate: {exc}") from exc
    if expected:
        raise VerificationError(f"missing lattice witness keys: {sorted(expected)}")


def _validate_nested_schema(certificate: Mapping[str, Any]) -> None:
    """Check the complete certificate tree without evaluating scientific gates."""

    metadata = _mapping(certificate["metadata"], "certificate metadata")
    modern = "selected_field_lattice" in certificate
    metadata_keys = set(metadata)
    if modern:
        routes = {
            "DENSE": ("dense LAPACK zheev", "full dense eigensystem spectral sum"),
            "FEAST": ("native FEAST ENERGY windows", "complete recursive block resolvent"),
        }
        solver = metadata.get("finite_solver")
        if not isinstance(solver, str) or routes.get(solver) != (
            metadata.get("solver"), metadata.get("finite_ldos_method")
        ):
            raise VerificationError("inconsistent finite solver or LDOS method")
        metadata_keys -= {"finite_solver", "finite_ldos_method"}
    if metadata_keys != _BASE_PROVENANCE_KEYS and metadata_keys != _PROVENANCE_KEYS:
        extra_keys = {"finite_solver", "finite_ldos_method"} if modern else set()
        _exact_keys(metadata, _PROVENANCE_KEYS | extra_keys, "certificate metadata")
    for key in (
        "material", "confinement", "solver", "magnetic_field_axis", "orbital_coupling",
        "length_unit", "energy_unit",
    ):
        if not isinstance(metadata[key], str) or not metadata[key]:
            raise VerificationError(f"certificate metadata {key} must be a non-empty string")
    for key in (
        "length_z_A", "a_z_A", "B_cert_T", "B_c_T", "alpha_rashba_eV_A",
        "delta_zero_meV", "chemical_potential_offset_meV",
    ):
        _require_schema_number(metadata[key], f"certificate metadata {key}")
    if type(metadata["num_modes"]) is not int or metadata["num_modes"] < 1:
        raise VerificationError("certificate metadata num_modes must be a positive integer")
    if type(metadata["workers_used"]) is not int or metadata["workers_used"] < 1:
        raise VerificationError("certificate metadata workers_used must be a positive integer")
    if metadata_keys == _PROVENANCE_KEYS:
        if not isinstance(metadata["reference_host"], str) or not metadata["reference_host"]:
            raise VerificationError("certificate metadata reference_host must be a non-empty string")
        if type(metadata["physical_cores"]) is not int or metadata["physical_cores"] < 1:
            raise VerificationError("certificate metadata physical_cores must be a positive integer")
        if type(metadata["blas_threads"]) is not int or metadata["blas_threads"] < 1:
            raise VerificationError("certificate metadata blas_threads must be a positive integer")
        _require_schema_number(metadata["wall_seconds"], "certificate metadata wall_seconds")
        if type(metadata["peak_rss_kib"]) is not int or metadata["peak_rss_kib"] < 0:
            raise VerificationError("certificate metadata peak_rss_kib must be a nonnegative integer")

    tier1 = _mapping(certificate["tier1_normal_state"], "tier 1")
    _exact_keys(tier1, _TIER1_KEYS, "tier 1")
    for key in ("hermiticity_residual_eV", "kramers_residual_eV", "minimum_cb_purity"):
        _require_schema_number(tier1[key], f"tier 1 {key}")
    tier1_tolerances = _mapping(tier1["tolerances"], "tier 1 tolerances")
    _exact_keys(tier1_tolerances, _TIER1_TOLERANCE_KEYS, "tier 1 tolerances")
    for key in _TIER1_TOLERANCE_KEYS:
        _require_schema_number(tier1_tolerances[key], f"tier 1 tolerance {key}")
    _require_schema_bool(tier1["pass"], "tier 1 pass")

    tier2 = _mapping(certificate["tier2_bulk_bdg"], "tier 2")
    _exact_keys(tier2, _TIER2_KEYS, "tier 2")
    for key in (
        "cross_momentum_phs_residual_eV", "pfaffian_low_zero", "pfaffian_low_pi",
        "pfaffian_high_zero", "pfaffian_high_pi",
    ):
        _require_schema_number(tier2[key], f"tier 2 {key}")
    for key in ("invariant_low", "invariant_high"):
        if type(tier2[key]) is not int:
            raise VerificationError(f"tier 2 {key} must be an integer")
    tier2_tolerances = _mapping(tier2["tolerances"], "tier 2 tolerances")
    _exact_keys(tier2_tolerances, _TIER2_TOLERANCE_KEYS, "tier 2 tolerances")
    _require_schema_number(tier2_tolerances["cross_momentum_phs_residual_eV_lt"], "tier 2 PHS tolerance")
    for key in ("invariant_low", "invariant_high"):
        if type(tier2_tolerances[key]) is not int:
            raise VerificationError(f"tier 2 tolerance {key} must be an integer")
    _require_schema_bool(tier2["pass"], "tier 2 pass")
    if modern and metadata["finite_solver"] == "FEAST" and tier2["pass"]:
        raise VerificationError("FEAST cannot certify physical tier 2 for the original lattice")

    tier3 = _mapping(certificate["tier3_finite_wire_majorana"], "tier 3")
    _exact_keys(tier3, _TIER3_KEYS, "tier 3")
    for key in (
        "near_zero_pair_max_eV", "gap_isolation_ratio", "localization_left_half",
        "localization_right_half", "left_right_overlap", "electron_hole_balance_max",
        "finite_wire_xi_residual", "majorana_polarization_half", "coherence_length_A",
        "decay_log_rmse",
    ):
        _require_schema_number(tier3[key], f"tier 3 {key}")
    decay = _mapping(tier3["decay"], "decay metadata")
    _exact_keys(decay, _DECAY_KEYS, "decay metadata")
    _require_schema_number(decay["log_rmse_max"], "decay RMSE tolerance")
    _require_schema_bool(decay["pass"], "decay pass")

    splitting = _mapping(tier3["length_splitting"], "length splitting")
    _exact_keys(splitting, _SPLITTING_KEYS, "length splitting")
    if type(splitting["points"]) is not int or splitting["points"] < 1:
        raise VerificationError("length splitting points must be a positive integer")
    if type(splitting["turning_points"]) is not int or splitting["turning_points"] < 0:
        raise VerificationError("length splitting turning_points must be a nonnegative integer")
    for key in ("length_start_A", "length_end_A", "splitting_min_eV", "splitting_max_eV"):
        _require_schema_number(splitting[key], f"length splitting {key}")
    for key in ("lengths_A", "splittings_eV"):
        if not isinstance(splitting[key], list) or len(splitting[key]) != splitting["points"]:
            raise VerificationError(f"length splitting {key} must match points")
        for index, value in enumerate(splitting[key]):
            _require_schema_number(value, f"length splitting {key}[{index}]")
    splitting_tolerances = _mapping(splitting["tolerances"], "splitting tolerances")
    _exact_keys(splitting_tolerances, _SPLITTING_TOLERANCE_KEYS, "splitting tolerances")
    if type(splitting_tolerances["minimum_turning_points"]) is not int or not isinstance(
        splitting_tolerances["envelope"], str
    ):
        raise VerificationError("splitting tolerances have invalid types")
    _require_schema_bool(splitting["pass"], "length splitting pass")

    ldos = _mapping(tier3["ldos"], "certificate LDOS")
    if modern:
        _lattice_fields(certificate)
        _exact_keys(ldos, _LDOS_KEYS | {"window_valid", "window_source",
                    "continuous_coverage_certified", "sample_enclosures_certified"}, "certificate LDOS")
        gap = certificate["selected_field_lattice"]["global_gap_eV"]
        window = _require_finite_nonnegative(ldos["bulk_gap_window_max_abs_eV"], "LDOS window")
        if (ldos["window_source"] != "same_block_global_gap_upper_bound"
                or ldos["window_valid"] is not bool(gap)
                or ldos["continuous_coverage_certified"] is not False
                or ldos["sample_enclosures_certified"] is not False
                or not math.isclose(window, min(5e-4, gap[1] / 2) if gap else 0, rel_tol=1e-14)
                or (not gap and ldos["pass"] is not False)):
            raise VerificationError("invalid LDOS window or scope")
    else:
        _exact_keys(ldos, _LDOS_KEYS, "certificate LDOS")
    for key in (
        "broadening_eV", "bulk_gap_window_max_abs_eV", "left_zero_bias", "center_zero_bias",
        "right_zero_bias", "center_to_end_ratio", "center_max_in_gap", "center_max_to_end_ratio",
    ):
        _require_schema_number(ldos[key], f"certificate LDOS {key}")
    ldos_tolerances = _mapping(ldos["tolerances"], "LDOS tolerances")
    _exact_keys(ldos_tolerances, _LDOS_TOLERANCE_KEYS, "LDOS tolerances")
    _require_schema_bool(ldos_tolerances["both_end_zero_bias_positive"], "LDOS positivity tolerance")
    for key in ("center_to_end_ratio_lt", "center_max_to_end_ratio_lt"):
        _require_schema_number(ldos_tolerances[key], f"LDOS tolerance {key}")
    _require_schema_bool(ldos["pass"], "certificate LDOS pass")

    tier3_tolerances = _mapping(tier3["tolerances"], "tier 3 tolerances")
    _exact_keys(tier3_tolerances, _TIER3_TOLERANCE_KEYS, "tier 3 tolerances")
    for key in _TIER3_TOLERANCE_KEYS:
        _require_schema_number(tier3_tolerances[key], f"tier 3 tolerance {key}")
    _require_schema_bool(tier3["pass"], "tier 3 pass")

    residuals = _mapping(certificate["residuals"], "numerical residuals")
    _exact_keys(residuals, _RESIDUAL_KEYS, "numerical residuals")
    for key in _RESIDUAL_KEYS:
        _require_schema_number(residuals[key], f"residual {key}")


def _require_finite_json_numbers(value: Any, path: tuple[str, ...] = ()) -> None:
    if isinstance(value, Mapping):
        for key, child in value.items():
            _require_finite_json_numbers(child, path + (str(key),))
    elif isinstance(value, (list, tuple)):
        for index, child in enumerate(value):
            _require_finite_json_numbers(child, path + (str(index),))
    elif isinstance(value, (int, float)) and not isinstance(value, bool):
        if not math.isfinite(float(value)):
            raise VerificationError(f"certificate value {'.'.join(path)} is non-finite")


def _load_certificate(source: Path | Mapping[str, Any]) -> Mapping[str, Any]:
    if isinstance(source, Mapping):
        return source
    path = Path(source)
    if not path.is_file():
        raise VerificationError(f"missing Stage 1 certificate: {path}")
    try:
        return _mapping(json.loads(path.read_text(encoding="utf-8")), "certificate")
    except (OSError, UnicodeError, json.JSONDecodeError) as exc:
        raise VerificationError(f"malformed Stage 1 certificate: {exc}") from exc


def validate_operational_failure_certificate(
    source: Path | Mapping[str, Any],
) -> dict[str, Any]:
    """Validate the exact skeletal certificate emitted before physical work starts."""

    certificate = _load_certificate(source)
    _require_finite_json_numbers(certificate)
    _exact_keys(certificate, _OPERATIONAL_FAILURE_KEYS, "operational failure certificate")
    if certificate["schema"] != CERTIFICATE_SCHEMA:
        raise VerificationError(f"unsupported Stage 1 certificate schema: {certificate['schema']!r}")
    if type(certificate["stage"]) is not int or certificate["stage"] != 1:
        raise VerificationError("operational failure certificate stage is not 1")
    if certificate["status"] != "FAIL" or certificate["verdict"] != "FAIL":
        raise VerificationError("operational failure certificate must have FAIL status and verdict")
    if certificate["overall_pass"] is not False:
        raise VerificationError("operational failure certificate overall_pass must be false")
    if not isinstance(certificate["error"], str) or not certificate["error"].strip():
        raise VerificationError("operational failure certificate error must be non-empty")
    for key in ("tier1_normal_state", "tier2_bulk_bdg", "tier3_finite_wire_majorana"):
        tier = _mapping(certificate[key], f"operational failure {key}")
        _exact_keys(tier, {"pass"}, f"operational failure {key}")
        if tier["pass"] is not False:
            raise VerificationError(f"operational failure {key} pass must be false")
    if certificate["artifacts"] != []:
        raise VerificationError("operational failure certificate artifacts must be empty")
    return dict(certificate)


def validate_certificate_shape(source: Path | Mapping[str, Any]) -> dict[str, Any]:
    """Validate certificate structure and execution gates without changing its verdict."""

    certificate = _load_certificate(source)
    _require_finite_json_numbers(certificate)

    if set(certificate) == _OPERATIONAL_FAILURE_KEYS:
        return validate_operational_failure_certificate(certificate)

    _exact_keys(
        certificate,
        {
            "schema", "stage", "status", "verdict", "overall_pass", "metadata",
            "tier1_normal_state", "tier2_bulk_bdg", "tier3_finite_wire_majorana",
            "residuals", "artifacts",
        } | ({"selected_field_lattice"} if "selected_field_lattice" in certificate else set()),
        "certificate",
    )
    if certificate["schema"] != CERTIFICATE_SCHEMA:
        raise VerificationError(f"unsupported Stage 1 certificate schema: {certificate['schema']!r}")
    if type(certificate["stage"]) is not int or certificate["stage"] != 1:
        raise VerificationError("certificate stage is not 1")
    if not isinstance(certificate["status"], str) or not isinstance(certificate["verdict"], str):
        raise VerificationError("certificate status and verdict must be strings")
    verdict = certificate["verdict"]
    if certificate["status"] != verdict or verdict not in {"PASS", "FAIL"}:
        raise VerificationError("certificate status and verdict are inconsistent")
    if type(certificate["overall_pass"]) is not bool or certificate["overall_pass"] != (verdict == "PASS"):
        raise VerificationError("certificate overall_pass is inconsistent with its verdict")

    _validate_nested_schema(certificate)
    expected = EXPECTED_ARTIFACTS if "selected_field_lattice" in certificate else _LEGACY_ARTIFACTS
    if certificate["artifacts"] != list(expected):
        raise VerificationError("certificate artifacts manifest is not the exact Stage 1 list")
    return dict(certificate)


def validate_certificate(
    source: Path | Mapping[str, Any],
) -> dict[str, Any]:
    """Validate the Stage 1 JSON shape, PASS verdict, tiers, and residuals."""

    certificate = validate_certificate_shape(source)
    if "error" in certificate and certificate.get("artifacts") == []:
        raise VerificationError("operational FAIL certificate has no physical evidence")
    validate_execution_provenance(_mapping(certificate["metadata"], "certificate metadata"))
    if certificate["status"] != "PASS" or certificate["verdict"] != "PASS":
        raise VerificationError("Stage 1 certificate verdict is FAIL")
    _require_pass(certificate["overall_pass"], "certificate overall_pass")

    metadata = _mapping(certificate["metadata"], "certificate metadata")
    tier1 = _mapping(certificate["tier1_normal_state"], "tier 1")
    tier2 = _mapping(certificate["tier2_bulk_bdg"], "tier 2")
    tier3 = _mapping(certificate["tier3_finite_wire_majorana"], "tier 3")
    _require_pass(tier1["pass"], "tier 1")
    _require_pass(tier2["pass"], "tier 2")
    _require_pass(tier3["pass"], "tier 3")
    tier1_tolerances = _mapping(tier1["tolerances"], "tier 1 tolerances")
    _exact_keys(tier1_tolerances, _TIER1_TOLERANCE_KEYS, "tier 1 tolerances")
    hermiticity = _require_finite_nonnegative(
        tier1["hermiticity_residual_eV"], "tier 1 hermiticity residual"
    )
    kramers = _require_finite_nonnegative(tier1["kramers_residual_eV"], "tier 1 Kramers residual")
    hermiticity_limit = _require_finite_nonnegative(
        tier1_tolerances["hermiticity_residual_eV_lt"], "tier 1 Hermiticity tolerance"
    )
    kramers_limit = _require_finite_nonnegative(
        tier1_tolerances["kramers_residual_eV_lt"], "tier 1 Kramers tolerance"
    )
    purity = _require_finite_nonnegative(tier1["minimum_cb_purity"], "tier 1 CB purity")
    purity_limit = _require_finite_nonnegative(
        tier1_tolerances["minimum_cb_purity_ge"], "tier 1 CB purity tolerance"
    )
    if not 0.0 <= purity <= 1.0 or not (hermiticity < hermiticity_limit and kramers < kramers_limit):
        raise VerificationError("tier 1 numerical gate failed")
    if purity < purity_limit:
        raise VerificationError("tier 1 CB purity gate failed")

    tier2_tolerances = _mapping(tier2["tolerances"], "tier 2 tolerances")
    _exact_keys(tier2_tolerances, _TIER2_TOLERANCE_KEYS, "tier 2 tolerances")
    bulk_phs = _require_finite_nonnegative(
        tier2["cross_momentum_phs_residual_eV"], "tier 2 PHS residual"
    )
    bulk_phs_limit = _require_finite_nonnegative(
        tier2_tolerances["cross_momentum_phs_residual_eV_lt"], "tier 2 PHS tolerance"
    )
    if bulk_phs > bulk_phs_limit or bulk_phs > PHS_RESIDUAL_TOLERANCE:
        raise VerificationError(f"PHS residual {bulk_phs:.6e} exceeds tolerance")

    for key in ("pfaffian_low_zero", "pfaffian_low_pi", "pfaffian_high_zero", "pfaffian_high_pi"):
        _require_finite_number(tier2[key], f"tier 2 {key}")
    invariant_low = tier2["invariant_low"]
    invariant_high = tier2["invariant_high"]
    if type(invariant_low) is not int or type(invariant_high) is not int:
        raise VerificationError("tier 2 invariants must be integers")
    if invariant_low != tier2_tolerances["invariant_low"] or invariant_high != tier2_tolerances["invariant_high"]:
        raise VerificationError("tier 2 topological invariant gate failed")

    tier3_tolerances = _mapping(tier3["tolerances"], "tier 3 tolerances")
    _exact_keys(tier3_tolerances, _TIER3_TOLERANCE_KEYS, "tier 3 tolerances")
    near_zero = _require_finite_nonnegative(tier3["near_zero_pair_max_eV"], "tier 3 near-zero pair")
    isolation = _require_finite_nonnegative(tier3["gap_isolation_ratio"], "tier 3 gap isolation")
    localization_left = _require_finite_nonnegative(
        tier3["localization_left_half"], "tier 3 left localization"
    )
    localization_right = _require_finite_nonnegative(
        tier3["localization_right_half"], "tier 3 right localization"
    )
    overlap = _require_finite_nonnegative(tier3["left_right_overlap"], "tier 3 overlap")
    electron_hole = _require_finite_nonnegative(
        tier3["electron_hole_balance_max"], "finite-wire electron-hole residual"
    )
    xi_residual = _require_finite_nonnegative(
        tier3["finite_wire_xi_residual"], "finite-wire Xi residual"
    )
    polarization = _require_finite_number(
        tier3["majorana_polarization_half"], "tier 3 signed Majorana polarization"
    )
    coherence_length = _require_finite_nonnegative(
        tier3["coherence_length_A"], "tier 3 coherence length"
    )
    decay_residual = _require_finite_nonnegative(tier3["decay_log_rmse"], "tier 3 decay residual")
    near_zero_limit = _require_finite_nonnegative(
        tier3_tolerances["near_zero_pair_max_eV_lt"], "tier 3 near-zero tolerance"
    )
    isolation_limit = _require_finite_nonnegative(
        tier3_tolerances["gap_isolation_ratio_gt"], "tier 3 isolation tolerance"
    )
    localization_limit = _require_finite_nonnegative(
        tier3_tolerances["localization_each_gt"], "tier 3 localization tolerance"
    )
    overlap_limit = _require_finite_nonnegative(tier3_tolerances["overlap_lt"], "tier 3 overlap tolerance")
    electron_hole_limit = _require_finite_nonnegative(
        tier3_tolerances["electron_hole_balance_lt"], "tier 3 electron-hole tolerance"
    )
    xi_limit = _require_finite_nonnegative(tier3_tolerances["xi_residual_lt"], "tier 3 Xi tolerance")
    polarization_limit = _require_finite_nonnegative(
        tier3_tolerances["abs_polarization_gt"], "tier 3 polarization tolerance"
    )
    if electron_hole >= electron_hole_limit:
        raise VerificationError("finite-wire Nambu/Xi state residual exceeds tolerance")
    if xi_residual >= xi_limit:
        raise VerificationError("finite-wire Xi residual exceeds tolerance")
    # An artifact may record a stricter gate, but cannot relax the reference gates.
    if not (
        near_zero < min(near_zero_limit, 1e-6)
        and isolation > max(isolation_limit, 100.0)
        and localization_left > max(localization_limit, 0.95)
        and localization_right > max(localization_limit, 0.95)
        and overlap < min(overlap_limit, 0.05)
        and abs(polarization) > polarization_limit
        and coherence_length > 0.0
    ):
        raise VerificationError("tier 3 Majorana observable gate failed")

    decay = _mapping(tier3["decay"], "decay metadata")
    _exact_keys(decay, _DECAY_KEYS, "decay metadata")
    decay_limit = _require_finite_nonnegative(decay["log_rmse_max"], "decay RMSE tolerance")
    _require_pass(decay["pass"], "decay fit")
    if decay_residual > decay_limit:
        raise VerificationError("decay fit gate failed")

    splitting = _mapping(tier3["length_splitting"], "length splitting")
    ldos = _mapping(tier3["ldos"], "certificate LDOS")
    _exact_keys(splitting, _SPLITTING_KEYS, "length splitting")

    splitting_tolerances = _mapping(splitting["tolerances"], "splitting tolerances")
    _exact_keys(splitting_tolerances, _SPLITTING_TOLERANCE_KEYS, "splitting tolerances")
    points = splitting["points"]
    turning_points = splitting["turning_points"]
    lengths = splitting["lengths_A"]
    splittings = splitting["splittings_eV"]
    if type(points) is not int or type(turning_points) is not int or points < 5:
        raise VerificationError("length splitting witness has invalid point/turn counts")
    if len(lengths) != points or len(splittings) != points:
        raise VerificationError("length splitting witness arrays do not match points")
    lengths = [_require_finite_number(value, "splitting length") for value in lengths]
    splittings = [_require_finite_nonnegative(value, "splitting value") for value in splittings]
    if any(b <= a for a, b in zip(lengths, lengths[1:])) or lengths[0] <= 0.0:
        raise VerificationError("length splitting lengths are not strictly increasing")
    length_start = _require_finite_nonnegative(splitting["length_start_A"], "splitting start length")
    length_end = _require_finite_nonnegative(splitting["length_end_A"], "splitting end length")
    splitting_min = _require_finite_nonnegative(splitting["splitting_min_eV"], "splitting minimum")
    splitting_max = _require_finite_nonnegative(splitting["splitting_max_eV"], "splitting maximum")
    if not math.isclose(lengths[0], length_start) or not math.isclose(lengths[-1], length_end):
        raise VerificationError("length splitting endpoints disagree with witness arrays")
    if not math.isclose(splitting_min, min(splittings)) or not math.isclose(splitting_max, max(splittings)):
        raise VerificationError("length splitting extrema disagree with witness arrays")
    minimum_turns = splitting_tolerances["minimum_turning_points"]
    if type(minimum_turns) is not int or turning_points < minimum_turns or splittings[-1] >= splittings[0]:
        raise VerificationError("length splitting oscillation gate failed")
    if splitting_tolerances["envelope"] != "decreasing":
        raise VerificationError("length splitting envelope is not decreasing")
    _require_pass(splitting["pass"], "length splitting")

    ldos_tolerances = _mapping(ldos["tolerances"], "LDOS tolerances")
    _exact_keys(ldos_tolerances, _LDOS_TOLERANCE_KEYS, "LDOS tolerances")
    _require_pass(ldos["pass"], "certificate LDOS")
    if ldos_tolerances["both_end_zero_bias_positive"] is not True:
        raise VerificationError("LDOS end positivity gate is not PASS")
    broadening = _require_finite_nonnegative(ldos["broadening_eV"], "LDOS broadening")
    gap_window = _require_finite_nonnegative(ldos["bulk_gap_window_max_abs_eV"], "LDOS bulk-gap window")
    left_ldos = _require_finite_nonnegative(ldos["left_zero_bias"], "LDOS left zero bias")
    center_ldos = _require_finite_nonnegative(ldos["center_zero_bias"], "LDOS center zero bias")
    right_ldos = _require_finite_nonnegative(ldos["right_zero_bias"], "LDOS right zero bias")
    center_ratio = _require_finite_nonnegative(ldos["center_to_end_ratio"], "LDOS center/end ratio")
    center_max = _require_finite_nonnegative(ldos["center_max_in_gap"], "LDOS center gap maximum")
    center_max_ratio = _require_finite_nonnegative(
        ldos["center_max_to_end_ratio"], "LDOS center gap/end ratio"
    )
    ratio_limit = _require_finite_nonnegative(
        ldos_tolerances["center_to_end_ratio_lt"], "LDOS center/end tolerance"
    )
    center_max_ratio_limit = _require_finite_nonnegative(
        ldos_tolerances["center_max_to_end_ratio_lt"], "LDOS center gap/end tolerance"
    )
    weaker_end = min(left_ldos, right_ldos)
    if not (broadening > 0.0 and 0.0 < gap_window <= DECLARED_BULK_GAP_WINDOW_EV[1]):
        raise VerificationError("LDOS window metadata is invalid")
    if weaker_end <= 0.0 or center_ratio >= ratio_limit or center_max_ratio >= center_max_ratio_limit:
        raise VerificationError("LDOS end-versus-center gate failed")
    if not math.isclose(center_ratio, center_ldos / weaker_end) or not math.isclose(
        center_max_ratio, center_max / weaker_end
    ):
        raise VerificationError("LDOS weaker-end ratios disagree with certificate values")

    residuals = _mapping(certificate["residuals"], "numerical residuals")
    _exact_keys(residuals, _RESIDUAL_KEYS, "numerical residuals")
    for key in _RESIDUAL_KEYS:
        value = _require_finite_nonnegative(residuals[key], f"residual {key}")
        if key == "phs_eV" and value > PHS_RESIDUAL_TOLERANCE:
            raise VerificationError(f"PHS residual {value:.6e} exceeds tolerance")
        if key == "finite_wire_xi_eV" and value > NAMBU_RESIDUAL_TOLERANCE:
            raise VerificationError(f"finite-wire Xi residual {value:.6e} exceeds tolerance")
    if residuals["hermiticity_eV"] >= hermiticity_limit or residuals["kramers_eV"] >= kramers_limit:
        raise VerificationError("certificate residual gate failed")
    if residuals["decay_log_rmse"] > decay_limit:
        raise VerificationError("certificate decay residual gate failed")
    if not math.isclose(residuals["phs_eV"], bulk_phs) or not math.isclose(
        residuals["finite_wire_xi_eV"], xi_residual
    ) or not math.isclose(residuals["decay_log_rmse"], decay_residual):
        raise VerificationError("certificate residuals disagree with tier metrics")

    return dict(certificate)


def _require_artifacts(output_dir: Path, certificate: Mapping[str, Any]) -> None:
    for name in certificate["artifacts"]:
        path = output_dir / name
        if not path.is_file():
            raise VerificationError(f"certificate artifact is missing: {path}")
        if name == EXPECTED_ARTIFACTS[-1]:
            continue
        validate_stage1_artifact(path, name, certificate)


def validate_stage1_artifact(
    path: Path, name: str, certificate: Mapping[str, Any]
) -> list[tuple[float | str, ...]]:
    """Validate every Stage 1 token, column count, header, and row count."""

    if name == _LATTICE_FILE and "selected_field_lattice" in certificate:
        _check_lattice_text(path, certificate)
        return []
    if name not in _ARTIFACT_STATIC_COLUMNS and name not in _ARTIFACT_DYNAMIC_COLUMNS:
        raise VerificationError(f"unknown Stage 1 artifact {name}")
    expected = _ARTIFACT_STATIC_COLUMNS.get(name)
    metadata = _mapping(certificate["metadata"], "certificate metadata")
    num_modes = metadata["num_modes"]
    if type(num_modes) is not int or num_modes < 1:
        raise VerificationError("certificate metadata num_modes must be a positive integer")
    expected_rows: int | None = None
    expected_columns: int | None = expected
    points: tuple[int, int] | None = None
    rows: list[tuple[float | str, ...]] = []
    width: int | None = None
    seen_headers: set[str] = set()
    if name == "finite_wire_majorana_profiles.dat":
        try:
            length_z = float(metadata["length_z_A"])
            a_z = float(metadata["a_z_A"])
        except (KeyError, TypeError, ValueError) as exc:
            raise VerificationError("profile row count requires finite length_z_A and a_z_A metadata") from exc
        ratio = length_z / a_z if math.isfinite(length_z) and math.isfinite(a_z) and a_z > 0.0 else math.nan
        profile_rows = int(round(ratio)) if math.isfinite(ratio) else 0
        if profile_rows < 1 or not math.isclose(ratio, profile_rows, rel_tol=0.0, abs_tol=1.0e-9):
            raise VerificationError("profile row count requires length_z_A/a_z_A to be a positive integer")
        expected_rows = profile_rows
    elif name == "bulk_bdg_spectral.dat":
        expected_rows = 21 * 101
    elif name == "bulk_bdg_minigap_sweep.dat":
        expected_rows = 11
    elif name == "finite_wire_ldos_ends.dat":
        expected_rows = 101
        if "selected_field_lattice" in certificate:
            ldos = certificate["tier3_finite_wire_majorana"]["ldos"]
            grid = [-5e-4 + 1e-3 * i / 100 for i in range(101)]
            if ldos["window_valid"]:
                window = ldos["bulk_gap_window_max_abs_eV"]
                for endpoint in (-window, window):
                    if not any(math.isclose(endpoint, value, rel_tol=1e-14) for value in grid):
                        grid.append(endpoint)
            grid.sort()
            expected_rows = len(grid)
    try:
        lines = Path(path).read_text(encoding="utf-8").splitlines()
    except (OSError, UnicodeError) as exc:
        raise VerificationError(f"cannot read artifact {path}: {exc}") from exc
    for line_number, raw in enumerate(lines, start=1):
        line = raw.strip()
        if not line:
            continue
        if line.startswith("#"):
            dispersion_header = re.fullmatch(r"# Points: nkz=(\d+) nbands=(\d+)", line)
            finite_header = re.fullmatch(r"# Points: n_B=(\d+) n_levels=(\d+)", line)
            if name in _ARTIFACT_DYNAMIC_HEADERS and line in _ARTIFACT_DYNAMIC_HEADERS[name]:
                seen_headers.add(line)
            if name in _ARTIFACT_STATIC_HEADERS and line in _ARTIFACT_STATIC_HEADERS[name]:
                seen_headers.add(line)
            if name == "finite_wire_majorana_profiles.dat":
                profile_header = re.fullmatch(r"# Points: n_z=(\d+)", line)
                if profile_header:
                    declared_rows = int(profile_header.group(1))
                    if declared_rows != expected_rows:
                        raise VerificationError(
                            f"{name} header must declare n_z={expected_rows}"
                        )
                    seen_headers.add("points")
            if name == "bulk_bdg_dispersion.dat" and dispersion_header:
                points = tuple(int(value) for value in dispersion_header.groups())
                expected_rows, header_columns = points
                expected_columns = 1 + 4 * num_modes
                if expected_rows != 21:
                    raise VerificationError(f"{name} header must declare nkz=21")
                if header_columns != expected_columns - 1:
                    raise VerificationError(
                        f"{name} header nbands={header_columns} disagrees with certificate"
                    )
                seen_headers.add("points")
            elif name == "finite_wire_spectrum.dat" and finite_header:
                points = tuple(int(value) for value in finite_header.groups())
                expected_rows, n_levels = points
                if expected_rows != 5 or n_levels != 10:
                    raise VerificationError(
                        f"{name} header must declare n_B=5 and n_levels=10"
                    )
                expected_columns = 1 + n_levels
                seen_headers.add("points")
            continue
        fields = line.split()
        if expected_columns is not None and len(fields) != expected_columns:
            raise VerificationError(
                f"{name} row {line_number} must have exactly {expected_columns} columns"
            )
        if expected_columns is None:
            if len(fields) < 2:
                raise VerificationError(f"{name} row {line_number} must have at least two columns")
            if width is None:
                width = len(fields)
            elif len(fields) != width:
                raise VerificationError(f"{name} row {line_number} has inconsistent column count")
        values: list[float | str] = []
        for index, token in enumerate(fields):
            if name == "bulk_bdg_minigap_sweep.dat" and index == 6:
                if token not in _ARTIFACT_PHASE_LABELS:
                    raise VerificationError(f"{name} row {line_number} has invalid phase label")
                values.append(token)
                continue
            try:
                value = float(token)
            except ValueError as exc:
                raise VerificationError(f"{name} row {line_number} has a malformed numeric token") from exc
            if not math.isfinite(value):
                raise VerificationError(f"{name} row {line_number} is non-finite")
            values.append(value)
        rows.append(tuple(values))
    if name in _ARTIFACT_DYNAMIC_COLUMNS:
        if points is None:
            raise VerificationError(f"{name} is missing its required Points header")
        expected_rows, _ = points
        if len(rows) != expected_rows:
            raise VerificationError(
                f"{name} must contain exactly {expected_rows} data rows, found {len(rows)}"
            )
        required_headers = set(_ARTIFACT_DYNAMIC_HEADERS[name])
        required_headers.add("points")
        if not required_headers.issubset(seen_headers):
            raise VerificationError(f"{name} is missing a required header")
    else:
        required_headers = set(_ARTIFACT_STATIC_HEADERS[name])
        if name == "finite_wire_majorana_profiles.dat":
            required_headers.add("points")
        if not required_headers.issubset(seen_headers):
            raise VerificationError(f"{name} is missing a required header")
        if len(rows) != expected_rows:
            raise VerificationError(
                f"{name} must contain exactly {expected_rows} data rows, found {len(rows)}"
            )
    if name == "finite_wire_ldos_ends.dat" and "selected_field_lattice" in certificate:
        if any(not math.isclose(row[0], value, rel_tol=1e-13, abs_tol=1e-18)
               for row, value in zip(rows, grid, strict=True)):
            raise VerificationError("LDOS samples do not match the declared lattice window")
    if not rows:
        raise VerificationError(f"{name} contains no numeric data")
    return rows


def verify_outputs(
    output: Path,
    *,
    ldos: Path | None = None,
    nambu: Path | None = None,
    certificate: Path | None = None,
    require_certificate: bool = True,
) -> dict[str, Any]:
    """Verify an output directory, or explicit LDOS/certificate paths."""

    output = Path(output)
    if output.is_file():
        output_dir = output.parent
    else:
        output_dir = output
    certificate_path = Path(certificate) if certificate is not None else output_dir / "topology_stage1_numerical_certificate.json"
    cert_summary: dict[str, Any] | None = None
    if require_certificate or certificate_path.is_file():
        cert_summary = validate_certificate(certificate_path)
        _require_artifacts(output_dir, cert_summary)
    gap_window = DECLARED_BULK_GAP_WINDOW_EV
    if cert_summary is not None and "selected_field_lattice" in cert_summary:
        half_width = cert_summary["tier3_finite_wire_majorana"]["ldos"]["bulk_gap_window_max_abs_eV"]
        gap_window = (-half_width, half_width)

    if ldos is not None:
        ldos_source = Path(ldos)
        rows = parse_ldos_artifact(ldos_source)
    else:
        ldos_source = output_dir / "finite_wire_ldos_ends.dat"
        if ldos_source.is_file():
            rows = parse_end_ldos(ldos_source)
        else:
            ldos_source = output_dir / "bdg_ldos.dat"
            rows = parse_ldos(ldos_source)
    ldos_summary = check_end_resolved_ldos(rows, bulk_gap_window=gap_window)

    nambu_summary: dict[str, Any] | None = None
    nambu_path = Path(nambu) if nambu is not None else output_dir / "bdg_ldos_nambu.dat"
    if nambu is not None or nambu_path.is_file():
        nambu_rows = parse_nambu_ldos(nambu_path)
        nambu_summary = {
            "rows": len(nambu_rows),
            "phs_residual": check_nambu_phs_residual(nambu_rows),
        }

    return {
        "ldos_path": str(ldos_source),
        "ldos": ldos_summary,
        "nambu": nambu_summary,
        "certificate_path": str(certificate_path) if cert_summary is not None else None,
        "certificate": cert_summary,
    }


def _main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="Stage 1 output directory")
    parser.add_argument("--ldos", type=Path, help="explicit three- or four-column LDOS file")
    parser.add_argument("--nambu", type=Path, help="explicit three-column Nambu LDOS file")
    parser.add_argument("--certificate", type=Path, help="explicit Stage 1 JSON certificate")
    parser.add_argument("--allow-missing-certificate", action="store_true")
    args = parser.parse_args(argv)
    try:
        summary = verify_outputs(
            args.output,
            ldos=args.ldos,
            nambu=args.nambu,
            certificate=args.certificate,
            require_certificate=not args.allow_missing_certificate,
        )
    except (OSError, VerificationError) as exc:
        print(f"FAIL: {exc}")
        return 1
    ldos_summary = summary["ldos"]
    print(
        "PASS: Majorana observables; "
        f"end E=0=({ldos_summary['left_zero_bias_ldos']:.6e}, "
        f"{ldos_summary['right_zero_bias_ldos']:.6e}), "
        f"center/end={ldos_summary['center_to_end_ratio']:.3e}"
    )
    if summary["nambu"] is not None:
        print(
            "PASS: Nambu/PHS residual="
            f"{summary['nambu']['phs_residual']:.3e}"
        )
    if summary["certificate"] is not None:
        print(f"PASS: {summary['certificate_path']}")
    return 0


if __name__ == "__main__":
    sys.exit(_main())
