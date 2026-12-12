#!/usr/bin/env python3
"""Run and publish the nominal combined strain/SP U/S/P/C candidate."""

from __future__ import annotations

from copy import deepcopy
import hashlib
import json
import os
from pathlib import Path
import sys
import tempfile
from typing import Any

import numpy as np

# COVERAGE: observable=strain_shift geometry=QW material=InAs/GaAs ref=Bastard1981

REPOSITORY_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPOSITORY_ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from validation.shared.param_mapper import FORTRAN_MATERIALS
from star_helpers import parse_eigenvalues, parse_parts, run_exe
from star_helpers import bir_pikus_biaxial_001
from test_sc_convergence import (
    ARTIFACT_FORMATS as SC_ARTIFACT_FORMATS,
    assess,
    load_table,
    parse_summary,
    serialize_case_evidence,
)


SCHEMA = "strain-sp-evidence-v1"
SOURCE_VERIFIER = "tests/integration/verify_combined_strain_sp_candidate.py"
ARTIFACT = "docs/lecture/evidence/combined-strain-sp-candidate.json"
SIMULATION_RECORD_SCHEMA = "strain-sp-real-simulation-v1"
SIMULATION_EXECUTABLE = "build/src/bandStructure"
SIMULATION_FIXTURE_SOURCE = "verifier-owned render_config"
SIMULATION_OUTPUTS = (
    "eigenvalues.dat",
    "parts.dat",
    "sc_summary.dat",
    "sc_phi.dat",
    "sc_charge.dat",
)
FD_STEP = 201
DOMAIN_MIN_A = -200.0
DOMAIN_MAX_A = 200.0
WELL_MIN_A = -50.0
WELL_MAX_A = 50.0
NUM_VB = 12
NUM_CB = 6
EXPECTED_STATES = NUM_VB + NUM_CB
NUM_KPAR = 41
KPAR_MAX = 0.2
SP_TOLERANCE = 1.0e-8
CHARGE_NEUTRALITY_TOLERANCE = 0.01
POISSON_TOLERANCE = 1.0e-4
KRAMERS_SPLIT_TOLERANCE_EV = 1.0e-9  # 1e-6 meV
CHARACTER_TIE_TOLERANCE = 1.0e-8
MIXED_CHARACTER_MIN = 1.0e-3
CASE_TIMEOUT_SECONDS = 1200
TICKET_03_CONTROL_TIMEOUT_SECONDS = 60
TICKET_04_CONTROL_TIMEOUT_SECONDS = 60
CASE_LABELS = ("U", "S", "P", "C")
SPATIAL_LADDER = (101, 201)
KPARALLEL_LADDER = (21, 41, 81)
CONTROL_FD_STEP = 101
ALTERNATE_MIXING_ALPHA = 0.2
ALTERNATE_DIIS_HISTORY = 5
FIXED_FERMI_REPEAT_COUNT = 2
ZERO_MISMATCH_FD_STEP = 101
LAST_REFINEMENT_TOLERANCE_MEV = 2.0
CB_SHIFT_TOLERANCE_PERCENT = 10.0
HH_SHIFT_TOLERANCE_MEV = 5.0
ZERO_MISMATCH_TOLERANCE_MEV = 1.0e-6
TARGET_LABELS = ("hh_vb_edge", "cb_edge", "lh_so_mixed")
REFINEMENT_OBSERVABLES = ("C-P_meV", "C-S_meV", "C-S-P+U_meV")
APPROVED_NOMINAL_BASELINE = {
    "source_commit": "a9ba45f6a63c778de2372901342874eb28c94fd1",
    "fields": ["cases", "interaction_observables"],
    "sha256": "c1ae364574fd5e9d1896f538047f44f833626e847a333895539511097aae313c",
}
SP_GATE_NAMES = (
    "sc_convergence",
    "potential_change",
    "charge_neutrality",
    "poisson_residual",
    "dirichlet_boundaries",
    "raw_electrostatic_evidence",
)
SP_EVIDENCE_NAMES = (
    "convergence_summary",
    "sc_phi",
    "sc_charge",
    "poisson_inputs",
    "poisson_residual",
    "final_profile",
)
REPOSITORY_ROOT_TOKEN = "repository_root"
COMBINED_BACKEND = "DENSE-LAPACK"
PUBLICATION_ROW_ID = "STRAIN-SP-COMBINED"
PUBLICATION_ROW_ROUTE = "handoff"
PUBLICATION_ROW_FIXTURE = "10 nm compressive InAs/GaAs QW with nominal self-consistent SP"
ARTIFACT_CONTRACT = deepcopy(SC_ARTIFACT_FORMATS)
ARTIFACT_CONTRACT.update({
    "eigenvalues.dat": {"record": "one finite k=0 row with exactly 18 eigenvalues"},
    "parts.dat": {
        "columns": ["HH1", "LH1", "LH2", "HH2", "SO1", "SO2", "CB1", "CB2"],
        "record": "18 finite basis-character rows",
    },
})
RESOURCE_BUDGET = {
    "per_case_timeout_seconds": CASE_TIMEOUT_SECONDS,
    "ticket_03_control_timeout_seconds": TICKET_03_CONTROL_TIMEOUT_SECONDS,
    "direct_simulation_cases": len(CASE_LABELS) * len(SPATIAL_LADDER) + 2,
    "conditional_401_cases": len(CASE_LABELS),
    "ticket_04_control_timeout_seconds": TICKET_04_CONTROL_TIMEOUT_SECONDS,
    "ticket_04_control_cases": len(KPARALLEL_LADDER) + 1 + FIXED_FERMI_REPEAT_COUNT + 1,
    "maximum_solver_wall_seconds": CASE_TIMEOUT_SECONDS * (len(CASE_LABELS) * 3 + 2),
}
CASE_SWITCHES = {
    "U": {"strain": False, "sp": False},
    "S": {"strain": True, "sp": False},
    "P": {"strain": False, "sp": True},
    "C": {"strain": True, "sp": True},
}
CASE_PROVENANCE = {
    "confinement": "QW",
    "domain_A": [DOMAIN_MIN_A, DOMAIN_MAX_A],
    "well_A": [WELL_MIN_A, WELL_MAX_A],
    "fd_step": FD_STEP,
    "fd_order": 2,
    "materials": [
        {"name": "GaAs", "z_min_A": DOMAIN_MIN_A, "z_max_A": DOMAIN_MAX_A},
        {"name": "InAs", "z_min_A": WELL_MIN_A, "z_max_A": WELL_MAX_A},
    ],
    "reference_material": "GaAs",
    "doping_cm^-3": {"well_ND": 5.0e18, "well_NA": 0.0, "barrier_ND": 0.0, "barrier_NA": 0.0},
    "solver": {"backend": "DENSE-LAPACK", "method": "DENSE", "mode": "INDEX"},
    "strain_solver": "pardiso",
    "wave_vector": {"mode": "k0", "nsteps": 1, "k_max_A^-1": 0.0},
    "bands": {"num_vb": NUM_VB, "num_cb": NUM_CB, "requested_states": EXPECTED_STATES},
    "sp": {
        "tolerance": SP_TOLERANCE,
        "mixing_alpha": 0.3,
        "diis_history": 7,
        "temperature_K": 300.0,
        "fermi_mode": "charge_neutrality",
        "num_kpar": NUM_KPAR,
        "kpar_max_A^-1": KPAR_MAX,
        "boundary_condition": {"type": "DD", "left_V": 0.0, "right_V": 0.0},
    },
}
PUBLICATION_PROVENANCE = {
    "schema": "strain-sp-row-provenance-v1",
    "fixture": "10 nm compressive InAs/GaAs QW with nominal self-consistent SP",
    "reference": "matched U/S/P/C controls; independent charge and Poisson evidence; bounded numerical controls",
    "strain_solver": CASE_PROVENANCE["strain_solver"],
    "tolerance": "18 finite states; Kramers split <= 1e-6 meV; |dPhi| < 1e-8; neutrality < 1%; Poisson residual < 1e-4",
    "convergence": "spatial fd_step=101/201 with conditional 401; reduced num_kpar=21/41/81; alternate mixing and fixed-Fermi repeats",
    "artifacts": [ARTIFACT],
    "source_verifier": [SOURCE_VERIFIER],
}
EIGENVECTOR_EVIDENCE = {
    "status": "unsupported",
    "source": "src/io/outputFunctions.f90:writeEigenfunctions",
    "output_pattern": "output/eigenfunctions_k_00001_ev_*.dat",
    "representation": "z plus absolute component magnitudes, not complex eigenvector coefficients",
    "reason": (
        "The canonical bandStructure writer does not persist complex eigenvector coefficients; "
        "the payload retains eigenvalues.dat and parts.dat only, so finite complex-eigenvector "
        "validation is unsupported without a producer-output change."
    ),
}


def _require(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def _nominal_evidence_sha256(payload: dict[str, Any]) -> str:
    selected = {
        field: payload[field]
        for field in APPROVED_NOMINAL_BASELINE["fields"]
    }
    canonical = json.dumps(
        selected,
        sort_keys=True,
        separators=(",", ":"),
        allow_nan=False,
    ).encode("utf-8")
    return hashlib.sha256(canonical).hexdigest()


def _validate_approved_nominal(payload: dict[str, Any]) -> None:
    _require(
        payload.get("nominal_baseline") == APPROVED_NOMINAL_BASELINE,
        "approved nominal baseline contract is missing or stale",
    )
    try:
        actual = _nominal_evidence_sha256(payload)
    except (KeyError, TypeError, ValueError):
        raise AssertionError("approved nominal baseline evidence is incomplete")
    _require(
        actual == APPROVED_NOMINAL_BASELINE["sha256"],
        "approved nominal baseline evidence hash does not match",
    )


def render_config(
    strain: bool,
    sp: bool,
    fd_step: int = FD_STEP,
    barrier_material: str = "GaAs",
    well_material: str = "InAs",
    well_doping_cm3: float = 5.0e18,
    num_kpar: int = NUM_KPAR,
    mixing_alpha: float = 0.3,
    diis_history: int = 7,
    fermi_mode: str = "charge_neutrality",
    fermi_level: float = 0.0,
) -> str:
    """Render the verifier-owned fixture without adding a public TOML config."""
    strain_section = """[strain]
reference = "GaAs"
solver = "pardiso"
piezoelectric = false
""" if strain else ""
    sp_section = f"""[sc]
max_iterations = 100
tolerance = 1.0e-8
mixing_alpha = {mixing_alpha:.17g}
diis_history = {diis_history}
temperature = 300.0
fermi_mode = "{fermi_mode}"
fermi_level = {fermi_level:.17g}
num_kpar = {num_kpar}
kpar_max = 0.2
bc_type = "DD"
bc_left = 0.0
bc_right = 0.0
""" if sp else ""
    return f"""confinement = "qw"
FDorder = 2
fd_step = {fd_step}
which_band = 0
band_idx = 1

[wave_vector]
mode = "k0"
max = 0.0
nsteps = 1

[bands]
num_cb = {NUM_CB}
num_vb = {NUM_VB}

[solver]
method = "DENSE"
mode = "INDEX"

[[material]]
name = "{barrier_material}"
z_min = {DOMAIN_MIN_A:g}
z_max = {DOMAIN_MAX_A:g}

[[material]]
name = "{well_material}"
z_min = {WELL_MIN_A:g}
z_max = {WELL_MAX_A:g}

[[doping]]
ND = 0.0
NA = 0.0

[[doping]]
ND = {well_doping_cm3:.17g}
NA = 0.0

{strain_section}
{sp_section}
"""


def _float(value: str) -> float:
    return float(value.replace("D", "E").replace("d", "e"))


def parse_eigenvalues_strict(path: Path) -> tuple[list[tuple[float, list[float]]] | None, list[str]]:
    failures: list[str] = []
    if not path.is_file():
        return None, ["missing eigenvalues.dat"]
    rows: list[tuple[float, list[float]]] = []
    try:
        for line_number, line in enumerate(path.read_text().splitlines(), start=1):
            stripped = line.strip()
            if not stripped or stripped.startswith("#"):
                continue
            parts = stripped.split()
            if len(parts) != EXPECTED_STATES + 1:
                failures.append(
                    f"eigenvalues.dat row {line_number} expected {EXPECTED_STATES} states, got {max(len(parts) - 1, 0)}"
                )
                continue
            try:
                values = [_float(part) for part in parts]
            except ValueError as exc:
                failures.append(f"malformed eigenvalues.dat row {line_number}: {exc}")
                continue
            rows.append((values[0], values[1:]))
    except OSError as exc:
        return None, [f"malformed eigenvalues.dat: {exc}"]
    if len(rows) != 1:
        failures.append(f"eigenvalues.dat expected exactly one k=0 row, got {len(rows)}")
    if rows and abs(rows[0][0]) > 1.0e-12:
        failures.append(f"eigenvalues.dat expected k=0, got {rows[0][0]!r}")
    if rows and not np.all(np.isfinite(rows[0][1])):
        failures.append("non-finite eigenvalues.dat")
    if failures:
        return None, failures
    try:
        shared_rows = parse_eigenvalues(str(path))
    except (OSError, ValueError) as exc:
        return None, [f"shared eigenvalue parser rejected output: {exc}"]
    if len(shared_rows) != 1 or len(shared_rows[0][1]) != EXPECTED_STATES:
        return None, ["shared eigenvalue parser returned an incomplete spectrum"]
    return rows, []


def parse_parts_strict(path: Path) -> tuple[np.ndarray | None, list[str]]:
    if not path.is_file():
        return None, ["missing parts.dat"]
    try:
        blocks = parse_parts(str(path))
    except (OSError, ValueError) as exc:
        return None, [f"malformed parts.dat: {exc}"]
    if len(blocks) != 1:
        return None, [f"parts.dat expected one k=0 block, got {len(blocks)}"]
    parts = np.asarray(blocks[0], dtype=float)
    failures: list[str] = []
    if parts.shape != (EXPECTED_STATES, 8):
        failures.append(f"parts.dat expected {EXPECTED_STATES}x8 rows, got {parts.shape}")
    if not np.all(np.isfinite(parts)):
        failures.append("non-finite parts.dat")
    if np.any(parts < -1.0e-10):
        failures.append("parts.dat contains negative basis weights")
    return (None, failures) if failures else (parts, [])


def _target(pair: dict[str, Any], label: str, reason: str) -> dict[str, Any]:
    return {
        "label": label,
        "selection_mode": "normalized_basis_character_and_kramers_subspace",
        "selection_reason": reason,
        "pair_index": pair["pair_index"],
        "state_indices_1_based": pair["state_indices_1_based"],
        "energy_eV": pair["energy_eV"],
        "weights": pair["weights"],
        "classification": pair["classification"],
    }


def track_targets(eigenvalues: list[float], parts: np.ndarray) -> tuple[dict[str, Any], dict[str, Any]]:
    """Identify targets from energy-defined Kramers subspaces, not row positions."""
    normalized = []
    failures: list[str] = []
    for row in parts:
        total = float(np.sum(row))
        if total <= 0.0 or not np.isfinite(total):
            failures.append("basis-character row has no positive finite norm")
            normalized.append(np.full(8, np.nan))
        else:
            normalized.append((row / total).tolist())

    if len(eigenvalues) != EXPECTED_STATES or len(parts) != EXPECTED_STATES:
        failures.append(
            f"Kramers subspaces require exactly {EXPECTED_STATES} eigenvalue/character rows"
        )
    if len(eigenvalues) != len(parts) or not np.all(np.isfinite(np.asarray(eigenvalues, dtype=float))):
        failures.append("Kramers subspaces require finite, paired eigenvalues")

    ordered_indices = sorted(
        range(min(len(eigenvalues), len(normalized))),
        key=lambda index: (float(eigenvalues[index]), index),
    )
    subspaces: list[list[int]] = []
    for index in ordered_indices:
        if not subspaces:
            subspaces.append([index])
            continue
        previous = subspaces[-1][-1]
        if abs(float(eigenvalues[index]) - float(eigenvalues[previous])) <= KRAMERS_SPLIT_TOLERANCE_EV:
            subspaces[-1].append(index)
        else:
            subspaces.append([index])
    for subspace_index, indices in enumerate(subspaces, start=1):
        if len(indices) != 2:
            failures.append(
                f"Kramers subspace {subspace_index} has {len(indices)} states; expected exactly 2"
            )

    pairs: list[dict[str, Any]] = []
    for pair_index, indices in enumerate(subspaces, start=1):
        if len(indices) != 2:
            continue
        left_index, right_index = indices
        left = np.asarray(normalized[left_index], dtype=float)
        right = np.asarray(normalized[right_index], dtype=float)
        split = abs(float(eigenvalues[right_index]) - float(eigenvalues[left_index]))
        weights_array = 0.5 * (left + right)
        weights = {
            "HH": float(weights_array[0] + weights_array[3]),
            "LH": float(weights_array[1] + weights_array[2]),
            "SO": float(weights_array[4] + weights_array[5]),
            "CB": float(weights_array[6] + weights_array[7]),
        }
        vb_weight = weights["HH"] + weights["LH"] + weights["SO"]
        if weights["CB"] > vb_weight:
            classification = "CB-leading"
        elif weights["CB"] < vb_weight:
            classification = "VB-leading"
        else:
            classification = "ambiguous"
            failures.append(f"Kramers subspace {pair_index} has ambiguous CB/VB character")
        if split > KRAMERS_SPLIT_TOLERANCE_EV:
            failures.append(
                f"Kramers subspace {pair_index} split {split:.3e} eV exceeds "
                f"{KRAMERS_SPLIT_TOLERANCE_EV:.3e} eV"
            )
        pairs.append({
            "pair_index": pair_index,
            "state_indices_1_based": [left_index + 1, right_index + 1],
            "energy_eV": float(0.5 * (eigenvalues[left_index] + eigenvalues[right_index])),
            "splitting_eV": split,
            "weights": weights,
            "classification": classification,
        })

    vb_pairs = [pair for pair in pairs if pair["classification"] == "VB-leading"]
    cb_pairs = [pair for pair in pairs if pair["classification"] == "CB-leading"]
    hh_candidates = [
        pair for pair in vb_pairs
        if pair["weights"]["HH"] > pair["weights"]["LH"]
        and pair["weights"]["HH"] > pair["weights"]["SO"]
    ]
    mixed_candidates = [
        pair for pair in vb_pairs
        if pair["weights"]["LH"] >= MIXED_CHARACTER_MIN
        and pair["weights"]["SO"] >= MIXED_CHARACTER_MIN
        and pair["weights"]["LH"] + pair["weights"]["SO"] > pair["weights"]["HH"]
    ]

    def select_edge(candidates: list[dict[str, Any]], label: str, highest: bool, reason: str) -> dict[str, Any] | None:
        if not candidates:
            failures.append(f"no character-tracked {label} candidate")
            return None
        energies = [pair["energy_eV"] for pair in candidates]
        edge = max(energies) if highest else min(energies)
        tied = [pair for pair in candidates if abs(pair["energy_eV"] - edge) <= CHARACTER_TIE_TOLERANCE]
        if len(tied) != 1:
            failures.append(f"ambiguous character-tracked {label} identity")
            return None
        return _target(tied[0], label, reason)

    def select_mixed(candidates: list[dict[str, Any]]) -> dict[str, Any] | None:
        if not candidates:
            failures.append("no character-tracked LH/SO-mixed target candidate")
            return None
        score = max(min(pair["weights"]["LH"], pair["weights"]["SO"]) for pair in candidates)
        tied = [
            pair for pair in candidates
            if abs(min(pair["weights"]["LH"], pair["weights"]["SO"]) - score) <= CHARACTER_TIE_TOLERANCE
        ]
        if len(tied) != 1:
            failures.append("ambiguous character-tracked LH/SO-mixed target identity")
            return None
        return _target(tied[0], "LH/SO-mixed target", "strongest normalized LH/SO subspace mixing")

    targets = {
        "hh_vb_edge": select_edge(hh_candidates, "HH-leading VB edge", True, "highest-energy HH-leading VB Kramers subspace"),
        "cb_edge": select_edge(cb_pairs, "CB-leading CB edge", False, "lowest-energy CB-leading Kramers subspace"),
        "lh_so_mixed": select_mixed(mixed_candidates),
    }
    return targets, {
        "passed": not failures and all(target is not None for target in targets.values()),
        "pair_count": len(pairs),
        "pairs": pairs,
        "failures": failures,
        "kramers_split_tolerance_eV": KRAMERS_SPLIT_TOLERANCE_EV,
    }


def _gate(passed: bool, failures: list[str], **values: Any) -> dict[str, Any]:
    result = {"passed": bool(passed), "failures": list(failures)}
    result.update(values)
    return result


def dirichlet_boundaries_pass(phi: np.ndarray | None) -> bool:
    return bool(
        phi is not None
        and len(phi) >= 2
        and float(phi[0, 1]) == 0.0
        and float(phi[-1, 1]) == 0.0
    )


def potential_change_passes(dphi: float | None) -> bool:
    return bool(
        dphi is not None
        and np.isfinite(float(dphi))
        and 0.0 <= float(dphi) < SP_TOLERANCE
    )


def _sp_raw_evidence_passes(raw: dict[str, Any]) -> bool:
    try:
        summary = raw["convergence_summary"]
        if not isinstance(summary, dict) or not isinstance(summary["converged"], bool):
            return False
        if int(summary["iterations"]) < 0 or not all(
            np.isfinite(float(summary[name])) for name in ("dphi", "fermi_level")
        ):
            return False

        phi = np.asarray(raw["sc_phi"], dtype=float)
        charge = np.asarray(raw["sc_charge"], dtype=float)
        if phi.ndim != 2 or phi.shape[1] != 4 or charge.ndim != 2 or charge.shape[1] != 3:
            return False
        if phi.shape[0] < 2 or charge.shape[0] != phi.shape[0] or not np.all(np.isfinite(phi)) or not np.all(np.isfinite(charge)):
            return False
        if not np.allclose(phi[:, 0], charge[:, 0], rtol=0.0, atol=1.0e-10):
            return False
        if not dirichlet_boundaries_pass(phi):
            return False

        profile = raw["final_profile"]
        profile_names = ("z_A", "potential_V", "epsilon_r", "doping_cm^-3", "n_e_cm^-3", "n_h_cm^-3")
        if not isinstance(profile, dict) or any(
            not _finite_vector(profile.get(name), phi.shape[0]) for name in profile_names
        ):
            return False

        inputs = raw["poisson_inputs"]
        input_names = ("z_A", "potential_V", "epsilon_r", "doping_cm^-3", "n_e_cm^-3", "n_h_cm^-3")
        if not isinstance(inputs, dict) or any(
            not _finite_vector(inputs.get(name), phi.shape[0]) for name in input_names
        ):
            return False
        expected_profile = {
            "z_A": phi[:, 0],
            "potential_V": phi[:, 1],
            "epsilon_r": phi[:, 2],
            "doping_cm^-3": phi[:, 3],
            "n_e_cm^-3": charge[:, 1],
            "n_h_cm^-3": charge[:, 2],
        }
        for name, expected in expected_profile.items():
            if not np.allclose(profile[name], expected, rtol=0.0, atol=1.0e-12):
                return False
            if not np.allclose(inputs[name], expected, rtol=0.0, atol=1.0e-12):
                return False

        residual = raw["poisson_residual"]
        residual_names = ("z_A", "lhs", "rhs", "residual")
        if not isinstance(residual, dict) or any(
            not _finite_vector(residual.get(name), phi.shape[0] - 2) for name in residual_names
        ):
            return False
        if not np.allclose(residual["z_A"], phi[1:-1, 0], rtol=0.0, atol=1.0e-12):
            return False
        return all(
            np.isfinite(float(residual[name]))
            for name in ("absolute_max", "rhs_scale", "relative")
        )
    except (KeyError, TypeError, ValueError, OverflowError):
        return False


def _recompute_sp_gates(
    raw: dict[str, Any], neutrality_mode: str = "charged"
) -> dict[str, Any]:
    phi = np.asarray(raw["sc_phi"], dtype=float)
    charge = np.asarray(raw["sc_charge"], dtype=float)
    return assess(
        {
            "summary": raw["convergence_summary"],
            "phi": phi,
            "charge": charge,
            "artifact_errors": [],
        },
        neutrality_mode=neutrality_mode,
        expected_points=len(phi),
        tolerance=SP_TOLERANCE,
    )


def _finite_vector(value: Any, length: int) -> bool:
    try:
        array = np.asarray(value, dtype=float)
    except (TypeError, ValueError):
        return False
    return array.ndim == 1 and len(array) == length and bool(np.all(np.isfinite(array)))


def _finite_equal(left: Any, right: Any) -> bool:
    try:
        return bool(np.isfinite(float(left)) and np.isfinite(float(right)) and np.isclose(float(left), float(right), rtol=0.0, atol=1.0e-12))
    except (TypeError, ValueError, OverflowError):
        return False


def _validate_passing_case_completeness(
    label: str,
    case: dict[str, Any],
    expected_fd_step: int = FD_STEP,
    expected_sp: bool | None = None,
) -> None:
    if expected_sp is None:
        expected_sp = CASE_SWITCHES[label]["sp"]
    raw = case["raw_evidence"]
    eigen = raw["eigenpair_evidence"]
    try:
        eigenvalues = np.asarray(eigen["eigenvalues_eV"], dtype=float)
        parts = np.asarray(raw["parts"], dtype=float)
        normalized = np.asarray(eigen["basis_parts_normalized"], dtype=float)
    except (TypeError, ValueError):
        raise AssertionError(f"passing case {label} character evidence is not finite")
    _require(eigen.get("k_point_count") == 1, f"passing case {label} must have one k-point")
    _require(eigen.get("eigenpair_count") == EXPECTED_STATES, f"passing case {label} must have 18 eigenvalues")
    _require(
        eigenvalues.shape == (1, EXPECTED_STATES) and np.all(np.isfinite(eigenvalues)),
        f"passing case {label} eigenvalues are incomplete",
    )
    _require(
        _finite_vector(eigen.get("k_points"), 1)
        and np.allclose(eigen["k_points"], [0.0], rtol=0.0, atol=1.0e-12),
        f"passing case {label} k-point evidence is invalid",
    )
    _require(
        parts.shape == (EXPECTED_STATES, 8) and np.all(np.isfinite(parts)),
        f"passing case {label} parts evidence is incomplete",
    )
    _require(
        normalized.shape == parts.shape and np.all(np.isfinite(normalized)),
        f"passing case {label} normalized character evidence is incomplete",
    )
    _require(np.all(np.sum(parts, axis=1) > 0.0), f"passing case {label} character rows are empty")
    _require(
        np.allclose(
            normalized,
            parts / np.sum(parts, axis=1, keepdims=True),
            rtol=0.0,
            atol=1.0e-12,
        ),
        f"passing case {label} normalized character evidence is stale",
    )

    expected_targets, expected_identity = track_targets(eigenvalues[0].tolist(), parts)
    _require(
        expected_identity["passed"] is True
        and all(expected_targets[target] is not None for target in TARGET_LABELS),
        f"passing case {label} character targets are not complete",
    )
    _require(case.get("state_identity") == expected_targets, f"passing case {label} character targets are incomplete")
    _require(raw.get("state_identity") == expected_targets, f"passing case {label} raw character targets are stale")
    _require(case.get("identity_diagnostics") == expected_identity, f"passing case {label} Kramers evidence is not producer-derived")
    _require(
        case["gates"]["character_tracked_targets"].get("targets") == expected_targets,
        f"passing case {label} character gate is stale",
    )
    kramers_gate = case["gates"]["kramers_subspaces"]
    _require(
        kramers_gate.get("passed") is True and kramers_gate.get("failures") == [],
        f"passing case {label} Kramers gate is incomplete",
    )
    _require(
        kramers_gate.get("pair_count") == EXPECTED_STATES // 2,
        f"passing case {label} must have complete Kramers pairs",
    )

    if expected_sp:
        _require(_sp_raw_evidence_passes(raw), f"passing case {label} SP evidence is incomplete")
        phi = np.asarray(raw["sc_phi"], dtype=float)
        charge = np.asarray(raw["sc_charge"], dtype=float)
        expected_z = np.linspace(DOMAIN_MIN_A, DOMAIN_MAX_A, expected_fd_step)
        _require(
            phi.shape == (expected_fd_step, 4) and charge.shape == (expected_fd_step, 3),
            f"passing case {label} must have the {expected_fd_step}-point SP grid",
        )
        _require(
            np.allclose(phi[:, 0], expected_z, rtol=0.0, atol=1.0e-12),
            f"passing case {label} SP grid is not nominal",
        )
        profile_names = ("z_A", "potential_V", "epsilon_r", "doping_cm^-3", "n_e_cm^-3", "n_h_cm^-3")
        for evidence_name in ("final_profile", "poisson_inputs"):
            _require(
                all(_finite_vector(raw[evidence_name].get(name), expected_fd_step) for name in profile_names),
                f"passing case {label} {evidence_name} is not {expected_fd_step}-point complete",
            )
        _require(
            all(
                _finite_vector(raw["poisson_residual"].get(name), expected_fd_step - 2)
                for name in ("z_A", "lhs", "rhs", "residual")
            ),
            f"passing case {label} Poisson evidence is incomplete",
        )


def inspect_case(
    label: str,
    strain: bool,
    sp: bool,
    return_code: int,
    output_dir: Path,
    fd_step: int = FD_STEP,
    fermi_policy: dict[str, Any] | None = None,
    neutrality_mode: str = "charged",
) -> dict[str, Any]:
    failures: list[str] = []
    if return_code != 0:
        failures.append(f"bandStructure returned {return_code}")

    eigenpairs, eigen_failures = parse_eigenvalues_strict(output_dir / "eigenvalues.dat")
    parts, parts_failures = parse_parts_strict(output_dir / "parts.dat")
    failures.extend(eigen_failures)
    failures.extend(parts_failures)
    eigenvalues = None if eigenpairs is None else eigenpairs[0][1]
    targets: dict[str, Any] = {target: None for target in TARGET_LABELS}
    identity = {"passed": False, "pair_count": 0, "pairs": [], "failures": []}
    if eigenvalues is not None and parts is not None:
        targets, identity = track_targets(eigenvalues, parts)
        failures.extend(identity["failures"])

    case: dict[str, Any] = {
        "label": label,
        "strain_enabled": strain,
        "sp_enabled": sp,
        "return_code": return_code,
        "eigenpairs": eigenpairs,
        "parts": parts,
        "eigen_finite": eigenpairs is not None,
        "eigen_count": 0 if eigenvalues is None else len(eigenvalues),
        "artifact_errors": failures,
        "fermi_policy": deepcopy(fermi_policy) if fermi_policy is not None else (
            deepcopy(CASE_PROVENANCE["sp"]) if sp else {"mode": "not_applicable"}
        ),
        "summary": None,
        "phi": None,
        "charge": None,
    }
    sc_checks: dict[str, Any] | None = None
    if sp:
        summary, summary_error = parse_summary(output_dir / "sc_summary.dat")
        phi, phi_error = load_table(output_dir / "sc_phi.dat", 4, "sc_phi.dat")
        charge, charge_error = load_table(output_dir / "sc_charge.dat", 3, "sc_charge.dat")
        case["summary"] = summary
        case["phi"] = phi
        case["charge"] = charge
        for error in (summary_error, phi_error, charge_error):
            if error is not None:
                failures.append(error)
        case["artifact_errors"] = failures
        sc_checks = assess(
            case,
            neutrality_mode=neutrality_mode,
            expected_points=fd_step,
            tolerance=SP_TOLERANCE,
        )
        failures.extend(error for error in sc_checks["failures"] if error not in failures)

    complete = eigenpairs is not None and len(eigenvalues or []) == EXPECTED_STATES and parts is not None
    targets_passed = identity["passed"]
    kramers_failures = [
        failure for failure in identity["failures"]
        if failure.startswith("Kramers ")
    ]
    gates: dict[str, Any] = {
        "complete_finite_18_state_window": _gate(
            complete,
            [] if complete else ["complete finite 18-state window is unavailable"],
            state_count=0 if eigenvalues is None else len(eigenvalues),
        ),
        "character_tracked_targets": _gate(targets_passed, identity["failures"], targets=targets),
        "kramers_subspaces": _gate(
            complete and not kramers_failures,
            kramers_failures,
            pair_count=identity["pair_count"],
            split_tolerance_eV=KRAMERS_SPLIT_TOLERANCE_EV,
        ),
    }
    if sp:
        summary = case["summary"]
        phi = case["phi"]
        neutrality = None if sc_checks is None else sc_checks.get("neutrality_metric")
        poisson = None if sc_checks is None else sc_checks.get("poisson_residual_relative")
        dphi = None if summary is None else float(summary["dphi"])
        boundary_ok = dirichlet_boundaries_pass(phi)
        neutrality_passed = (
            neutrality is not None
            if neutrality_mode != "charged"
            else neutrality is not None and neutrality < CHARGE_NEUTRALITY_TOLERANCE
        )
        neutrality_failures = (
            []
            if neutrality_passed
            else [
                "integrated charge neutrality is missing or above 1%"
            ]
        )
        gates.update({
            "sc_convergence": _gate(summary is not None and bool(summary["converged"]), [] if summary and summary["converged"] else ["authoritative SC converged flag is false or missing"]),
            "potential_change": _gate(potential_change_passes(dphi), [] if potential_change_passes(dphi) else ["final potential change is missing, negative, or above tolerance"], value=dphi, tolerance=SP_TOLERANCE),
            "charge_neutrality": _gate(
                neutrality_passed,
                neutrality_failures,
                value=neutrality,
                tolerance=CHARGE_NEUTRALITY_TOLERANCE,
                status="diagnostic_only" if neutrality_mode != "charged" else "required",
            ),
            "poisson_residual": _gate(poisson is not None and poisson < POISSON_TOLERANCE, [] if poisson is not None and poisson < POISSON_TOLERANCE else ["independent Poisson residual is missing or above tolerance"], value=poisson, tolerance=POISSON_TOLERANCE),
            "dirichlet_boundaries": _gate(boundary_ok, [] if boundary_ok else ["raw potential does not have exact zero Dirichlet boundaries"]),
            "raw_electrostatic_evidence": _gate(phi is not None and case["charge"] is not None and summary is not None, [] if phi is not None and case["charge"] is not None and summary is not None else ["raw SP summary/profile/charge evidence is incomplete"]),
        })
    else:
        for name in ("sc_convergence", "potential_change", "charge_neutrality", "poisson_residual", "dirichlet_boundaries", "raw_electrostatic_evidence"):
            gates[name] = {"status": "not_applicable", "passed": True}

    all_gates_passed = not failures and all(gate.get("passed", False) for gate in gates.values())
    checks = sc_checks or {"passed": all_gates_passed, "failures": list(failures)}
    raw_evidence = serialize_case_evidence(case, checks)
    raw_evidence["eigenpair_evidence"] = {
        "k_point_count": 0 if eigenpairs is None else len(eigenpairs),
        "eigenpair_count": 0 if eigenvalues is None else len(eigenvalues),
        "k_points": [] if eigenpairs is None else [float(row[0]) for row in eigenpairs],
        "eigenvalues_eV": [] if eigenpairs is None else [list(map(float, row[1])) for row in eigenpairs],
        "basis_parts_normalized": [] if parts is None else (parts / np.sum(parts, axis=1, keepdims=True)).tolist(),
        "selection_mode": "normalized_basis_character_and_kramers_subspace",
    }
    raw_evidence["state_identity"] = targets
    raw_evidence["parts"] = None if parts is None else parts.tolist()
    return {
        "label": label,
        "strain_enabled": strain,
        "sp_enabled": sp,
        "return_code": return_code,
        "selection_mode": "normalized_basis_character_and_kramers_subspace",
        "gates": gates,
        "gate_failures": failures,
        "passed": all_gates_passed,
        "state_identity": targets,
        "identity_diagnostics": identity,
        "raw_evidence": raw_evidence,
        "fermi_policy": deepcopy(case["fermi_policy"]),
        "observables": {target: None if targets[target] is None else targets[target]["energy_eV"] for target in TARGET_LABELS},
    }


def _compare_identity(
    records: dict[str, dict[str, Any]], labels: tuple[str, ...] = CASE_LABELS
) -> dict[str, Any]:
    failures: list[str] = []
    signatures: dict[str, list[str]] = {}
    def semantic_failures(label: str, record: dict[str, Any], target: str, value: dict[str, Any]) -> list[str]:
        result: list[str] = []
        has_producer_evidence = "identity_diagnostics" in record or "raw_evidence" in record
        if not has_producer_evidence:
            return result
        for field in (
            "label",
            "selection_mode",
            "selection_reason",
            "pair_index",
            "state_indices_1_based",
            "energy_eV",
            "weights",
            "classification",
        ):
            if field not in value:
                result.append(f"{label} {target} identity is missing {field}")

        pair_index = value.get("pair_index")
        state_indices = value.get("state_indices_1_based")
        if (
            not isinstance(pair_index, int)
            or isinstance(pair_index, bool)
            or pair_index < 1
        ):
            result.append(f"{label} {target} pair_index is invalid")
        if (
            not isinstance(state_indices, list)
            or len(state_indices) != 2
            or any(
                not isinstance(index, int)
                or isinstance(index, bool)
                or index < 1
                for index in state_indices
            )
            or len(set(state_indices)) != 2
        ):
            result.append(f"{label} {target} state_indices_1_based does not identify two partner states")

        diagnostics = record.get("identity_diagnostics")
        pairs = diagnostics.get("pairs") if isinstance(diagnostics, dict) else None
        if isinstance(pairs, list) and isinstance(pair_index, int):
            matches = [pair for pair in pairs if isinstance(pair, dict) and pair.get("pair_index") == pair_index]
            if len(matches) != 1:
                result.append(f"{label} {target} pair_index is not a unique producer Kramers subspace")
            else:
                pair = matches[0]
                for field in ("pair_index", "state_indices_1_based", "energy_eV", "weights", "classification"):
                    if value.get(field) != pair.get(field):
                        result.append(f"{label} {target} {field} is not mapped to its producer Kramers subspace")

        raw = record.get("raw_evidence")
        eigen = raw.get("eigenpair_evidence") if isinstance(raw, dict) else None
        raw_values = eigen.get("eigenvalues_eV") if isinstance(eigen, dict) else None
        raw_parts = raw.get("parts") if isinstance(raw, dict) else None
        if isinstance(raw_values, list) and len(raw_values) == 1 and raw_parts is not None:
            try:
                expected_targets, expected_identity = track_targets(
                    np.asarray(raw_values[0], dtype=float).tolist(),
                    np.asarray(raw_parts, dtype=float),
                )
            except (AttributeError, IndexError, TypeError, ValueError):
                result.append(f"{label} {target} raw Kramers identity evidence is malformed")
            else:
                if not expected_identity["passed"]:
                    result.extend(f"{label} {target}: {failure}" for failure in expected_identity["failures"])
                elif value != expected_targets.get(target):
                    result.append(f"{label} {target} identity is not producer-derived from the energy-defined Kramers subspace")
        return result

    for label in labels:
        record = records.get(label, {})
        state_identity = record.get("state_identity")
        if not isinstance(state_identity, dict):
            failures.append(f"{label} state identity evidence is missing")
            continue
        for target in TARGET_LABELS:
            value = state_identity.get(target)
            if isinstance(value, dict):
                failures.extend(semantic_failures(label, record, target, value))
    for target in TARGET_LABELS:
        values = [records[label].get("state_identity", {}).get(target) for label in labels]
        if any(value is None for value in values):
            failures.append(f"{target} is missing in at least one matched case")
            continue
        if any(not isinstance(value, dict) or "classification" not in value for value in values):
            failures.append(f"{target} classification identity is malformed")
            continue
        classes = [value["classification"] for value in values]
        signatures[target] = classes
        if len(set(classes)) != 1:
            failures.append(f"{target} character identity drifted across matched cases")
    return {"passed": not failures, "failures": failures, "classification_by_case": signatures}


def _interaction_observables(
    records: dict[str, dict[str, Any]], labels: tuple[str, ...] = CASE_LABELS
) -> dict[str, Any]:
    identity = _compare_identity(records, labels)
    values: dict[str, Any] = {}
    failures = list(identity["failures"])
    cases_passed = all(records[label].get("passed") is True for label in labels)
    for target in TARGET_LABELS:
        energies = {
            label: None if records[label]["state_identity"].get(target) is None else records[label]["state_identity"][target].get("energy_eV")
            for label in labels
        }
        if any(value is None or not np.isfinite(value) for value in energies.values()):
            failures.append(f"{target} interaction closure has incomplete finite energies")
            values[target] = None
            continue
        if not cases_passed:
            failures.append(f"{target} interaction closure requires all matched U/S/P/C cases to pass")
            values[target] = None
            continue
        if tuple(labels) != CASE_LABELS:
            failures.append(f"{target} interaction closure requires the matched U/S/P/C cases")
            values[target] = None
            continue
        cp = energies["C"] - energies["P"]
        cs = energies["C"] - energies["S"]
        closure = energies["C"] - energies["S"] - energies["P"] + energies["U"]
        values[target] = {
            "case_energies_eV": energies,
            "C-P_eV": float(cp),
            "C-S_eV": float(cs),
            "C-S-P+U_eV": float(closure),
            "C-P_meV": float(1000.0 * cp),
            "C-S_meV": float(1000.0 * cs),
            "C-S-P+U_meV": float(1000.0 * closure),
        }
    return {
        "status": "available" if not failures else "rejected",
        "selection_identity": identity,
        "values": values,
        "failures": failures,
    }


def _strain_reference_control(records: dict[str, dict[str, Any]]) -> dict[str, Any]:
    failures: list[str] = []
    identity = _compare_identity(records, ("U", "S"))
    failures.extend(identity["failures"])
    for label in ("U", "S"):
        if records[label].get("passed") is not True:
            failures.append(f"case {label} did not pass its matched strain-reference gates")

    material = FORTRAN_MATERIALS["InAs"]
    substrate = FORTRAN_MATERIALS["GaAs"]
    reference = bir_pikus_biaxial_001(
        material["a0"], substrate["a0"], material["C11"], material["C12"],
        material["ac"], material["av"], material["b_dp"],
        delta_so=material["deltaSO"], Eg=material["Eg"],
    )
    cb_shift = None
    hh_shift = None
    cb_deviation = None
    hh_error = None
    try:
        cb_shift = 1000.0 * (
            records["S"]["state_identity"]["cb_edge"]["energy_eV"]
            - records["U"]["state_identity"]["cb_edge"]["energy_eV"]
        )
        hh_shift = 1000.0 * (
            records["S"]["state_identity"]["hh_vb_edge"]["energy_eV"]
            - records["U"]["state_identity"]["hh_vb_edge"]["energy_eV"]
        )
        cb_reference = 1000.0 * reference["delta_Ec"]
        hh_reference = 1000.0 * reference["delta_EHH"]
        cb_deviation = abs(cb_shift - cb_reference) / abs(cb_reference) * 100.0
        hh_error = abs(hh_shift - hh_reference)
        if cb_deviation > CB_SHIFT_TOLERANCE_PERCENT:
            failures.append("matched CB strain shift exceeds the accepted 10% Bir-Pikus limit")
        if hh_error > HH_SHIFT_TOLERANCE_MEV:
            failures.append("matched HH strain shift exceeds the accepted 5 meV Bir-Pikus limit")
    except (KeyError, TypeError, ValueError, OverflowError):
        failures.append("matched CB/HH strain shifts are incomplete or non-finite")

    values = {
        "mismatch": float((substrate["a0"] - material["a0"]) / material["a0"]),
        "cb_shift_meV": cb_shift,
        "analytical_cb_shift_meV": float(1000.0 * reference["delta_Ec"]),
        "cb_deviation_percent": cb_deviation,
        "hh_shift_meV": hh_shift,
        "analytical_hh_shift_meV": float(1000.0 * reference["delta_EHH"]),
        "hh_error_meV": hh_error,
    }
    if any(value is not None and not np.isfinite(float(value)) for value in values.values()):
        failures.append("strain-reference measurements are non-finite")
    return {
        "status": "available" if not failures else "rejected",
        "passed": not failures,
        "reference": "Bir-Pikus [001] homogeneous-layer limit",
        "comparison_basis": "matched strained-minus-unstrained QW edge shifts",
        "limits": {
            "cb_deviation_percent": CB_SHIFT_TOLERANCE_PERCENT,
            "hh_error_meV": HH_SHIFT_TOLERANCE_MEV,
        },
        "state_identity": identity,
        "values": values,
        "failures": failures,
    }


def _zero_mismatch_control(records: dict[str, dict[str, Any]]) -> dict[str, Any]:
    labels = ("sp_only", "combined")
    failures: list[str] = []
    identity = _compare_identity(records, labels)
    failures.extend(identity["failures"])
    for label in labels:
        if records[label].get("passed") is not True:
            failures.append(f"zero-mismatch case {label} did not pass its physical gates")

    shifts: dict[str, float | None] = {}
    for target in TARGET_LABELS:
        try:
            shift = 1000.0 * (
                records["combined"]["state_identity"][target]["energy_eV"]
                - records["sp_only"]["state_identity"][target]["energy_eV"]
            )
            shifts[target] = float(shift)
            if abs(shift) > ZERO_MISMATCH_TOLERANCE_MEV:
                failures.append(
                    f"zero-mismatch {target} shift {shift:.6g} meV exceeds "
                    f"{ZERO_MISMATCH_TOLERANCE_MEV:.6g} meV"
                )
        except (KeyError, TypeError, ValueError, OverflowError):
            shifts[target] = None
            failures.append(f"zero-mismatch {target} shift is incomplete or non-finite")

    return {
        "status": "available" if not failures else "rejected",
        "passed": not failures,
        "reference": "GaAs/GaAs zero-mismatch reduction",
        "fd_step": ZERO_MISMATCH_FD_STEP,
        "materials": {"barrier": "GaAs", "well": "GaAs", "strain_reference": "GaAs"},
        "case_labels": list(labels),
        "tolerance_meV": ZERO_MISMATCH_TOLERANCE_MEV,
        "state_identity": identity,
        "shifts_meV": shifts,
        "cases": records,
        "failures": failures,
    }


def _spatial_rung(fd_step: int, records: dict[str, dict[str, Any]]) -> dict[str, Any]:
    interaction = _interaction_observables(records)
    strain_reference = _strain_reference_control(records)
    failures = [
        f"case {label}: {failure}"
        for label in CASE_LABELS
        for failure in records[label]["gate_failures"]
    ]
    failures.extend(interaction["failures"])
    failures.extend(f"strain reference: {failure}" for failure in strain_reference["failures"])
    return {
        "fd_step": fd_step,
        "passed": not failures,
        "failures": failures,
        "cases": records,
        "interaction_observables": interaction,
        "strain_reference": strain_reference,
    }


def _refinement_identity_failures(rungs: dict[int, dict[str, Any]]) -> list[str]:
    failures: list[str] = []
    ordered_steps = sorted(rungs)
    for coarse, fine in zip(ordered_steps, ordered_steps[1:]):
        for label in CASE_LABELS:
            coarse_targets = rungs[coarse].get("cases", {}).get(label, {}).get("state_identity", {})
            fine_targets = rungs[fine].get("cases", {}).get(label, {}).get("state_identity", {})
            for target in TARGET_LABELS:
                coarse_identity = coarse_targets.get(target)
                fine_identity = fine_targets.get(target)
                if not isinstance(coarse_identity, dict) or not isinstance(fine_identity, dict):
                    continue
                if coarse_identity.get("pair_index") != fine_identity.get("pair_index"):
                    failures.append(
                        f"fd_step={coarse}->{fine}: {label} {target} pair_index drifted "
                        f"from {coarse_identity.get('pair_index')} to {fine_identity.get('pair_index')}"
                    )
                if coarse_identity.get("classification") != fine_identity.get("classification"):
                    failures.append(
                        f"fd_step={coarse}->{fine}: {label} {target} classification drifted "
                        f"from {coarse_identity.get('classification')} to {fine_identity.get('classification')}"
                    )
    return failures


def _refinement_evidence(
    rungs: dict[int, dict[str, Any]],
    extra_401: dict[str, Any] | None = None,
) -> dict[str, Any]:
    failures: list[str] = []
    required_steps = list(SPATIAL_LADDER)
    if any(step not in rungs for step in required_steps):
        failures.append("spatial refinement is missing the required 101- and 201-point rungs")

    for step, rung in rungs.items():
        failures.extend(f"fd_step={step}: {failure}" for failure in rung["failures"])

    def changes(coarse: int, fine: int) -> dict[str, dict[str, float | None]]:
        result: dict[str, dict[str, float | None]] = {}
        for target in TARGET_LABELS:
            result[target] = {}
            for observable in REFINEMENT_OBSERVABLES:
                try:
                    coarse_value = rungs[coarse]["interaction_observables"]["values"][target][observable]
                    fine_value = rungs[fine]["interaction_observables"]["values"][target][observable]
                    delta = abs(float(fine_value) - float(coarse_value))
                    result[target][observable] = delta if np.isfinite(delta) else None
                except (KeyError, TypeError, ValueError, OverflowError):
                    result[target][observable] = None
        return result

    empty_changes = {
        target: {observable: None for observable in REFINEMENT_OBSERVABLES}
        for target in TARGET_LABELS
    }
    initial_changes = changes(101, 201) if all(step in rungs for step in SPATIAL_LADDER) else deepcopy(empty_changes)
    missing_initial = [
        f"{target}:{observable}"
        for target, changes_by_observable in initial_changes.items()
        for observable, value in changes_by_observable.items()
        if value is None
    ]
    needs_401 = not missing_initial and any(
        value > LAST_REFINEMENT_TOLERANCE_MEV
        for changes_by_observable in initial_changes.values()
        for value in changes_by_observable.values()
    )
    additional_401: dict[str, Any]
    final_pair = (101, 201)
    if extra_401 is not None:
        rungs = {**rungs, 401: extra_401}
        if extra_401.get("fd_step") != 401:
            failures.append("401-point spatial evidence has a mismatched fd_step")
        failures.extend(f"fd_step=401: {failure}" for failure in extra_401["failures"])
        additional_401 = {
            "status": "run",
            "reason": "101-to-201 interaction change exceeded the accepted uncertainty",
            "requested_fd_step": 401,
        }
        if not needs_401:
            failures.append("401-point spatial evidence was supplied without an unresolved 101-to-201 interaction")
        final_pair = (201, 401)
    elif missing_initial:
        additional_401 = {
            "status": "not_run",
            "reason": "cannot determine the 101-to-201 interaction change from complete finite matched cases",
            "requested_fd_step": 401,
        }
        failures.append("spatial interaction uncertainty is unresolved because the 101-to-201 values are incomplete")
    elif needs_401:
        additional_401 = {
            "status": "required",
            "reason": "101-to-201 interaction change exceeded the accepted uncertainty",
            "requested_fd_step": 401,
        }
        failures.append("conditional 401-point combined spatial run is required")
    else:
        additional_401 = {
            "status": "not_required",
            "reason": "all 101-to-201 interaction changes are within the accepted uncertainty",
            "requested_fd_step": 401,
        }

    failures.extend(_refinement_identity_failures(rungs))
    final_changes = changes(*final_pair) if all(step in rungs for step in final_pair) else deepcopy(empty_changes)
    if any(value is None for changes_by_observable in final_changes.values() for value in changes_by_observable.values()):
        failures.append("last spatial interaction uncertainty is incomplete or non-finite")
    for target, value in final_changes.items():
        for observable, change in value.items():
            if change is not None and change > LAST_REFINEMENT_TOLERANCE_MEV:
                failures.append(
                    f"{target} {observable} last spatial interaction change {change:.6g} meV exceeds "
                    f"{LAST_REFINEMENT_TOLERANCE_MEV:g} meV"
                )

    passed = not failures and all(rung["passed"] for rung in rungs.values())
    return {
        "status": "available" if passed else "rejected",
        "spatial_ladder": [step for step in (101, 201, 401) if step in rungs],
        "rungs": {str(step): rung for step, rung in sorted(rungs.items())},
        "last_refinement": {"from_fd_step": final_pair[0], "to_fd_step": final_pair[1]},
        "last_refinement_change_meV": final_changes,
        "uncertainty_meV": dict(final_changes),
        "last_refinement_change_tolerance_meV": LAST_REFINEMENT_TOLERANCE_MEV,
        "additional_401": additional_401,
        "failures": failures,
    }


def _control_interaction(
    baseline_cases: dict[str, dict[str, Any]],
    combined_case: dict[str, Any],
) -> dict[str, Any]:
    records = {label: baseline_cases[label] for label in ("U", "S", "P")}
    records["C"] = combined_case
    return _interaction_observables(records)


def _interaction_delta(
    baseline: dict[str, Any],
    variant: dict[str, Any],
    tolerance_meV: float | None = None,
) -> dict[str, Any]:
    failures: list[str] = []
    deltas: dict[str, dict[str, float | None]] = {}
    for target in TARGET_LABELS:
        deltas[target] = {}
        base_value = baseline.get("values", {}).get(target)
        variant_value = variant.get("values", {}).get(target)
        for observable in REFINEMENT_OBSERVABLES:
            try:
                delta = abs(
                    float(variant_value[observable]) - float(base_value[observable])
                )
                if not np.isfinite(delta):
                    raise ValueError
                deltas[target][observable] = delta
                if tolerance_meV is not None and delta > tolerance_meV:
                    failures.append(
                        f"{target} {observable} control change {delta:.6g} meV exceeds "
                        f"{tolerance_meV:g} meV"
                    )
            except (AttributeError, KeyError, TypeError, ValueError, OverflowError):
                deltas[target][observable] = None
                failures.append(
                    f"{target} {observable} control comparison is incomplete or non-finite"
                )
    failures.extend(f"baseline interaction: {failure}" for failure in baseline.get("failures", []))
    failures.extend(f"control interaction: {failure}" for failure in variant.get("failures", []))
    return {
        "status": "available" if not failures else "rejected",
        "passed": not failures,
        "tolerance_meV": tolerance_meV,
        "delta_meV": deltas,
        "baseline": baseline,
        "variant": variant,
        "failures": failures,
    }


def _control_case_failures(name: str, case: dict[str, Any]) -> list[str]:
    return [f"{name}: {failure}" for failure in case.get("gate_failures", [])]


def _ticket_04_k_parallel_comparison(
    baseline_cases: dict[str, dict[str, Any]],
    kpar_cases: dict[str, dict[str, Any]],
) -> tuple[dict[str, Any], list[str]]:
    interactions: dict[str, dict[str, Any]] = {}
    failures: list[str] = []
    for num_kpar in KPARALLEL_LADDER:
        key = str(num_kpar)
        case = kpar_cases[key]
        interaction = _control_interaction(baseline_cases, case)
        interactions[key] = interaction
        failures.extend(_control_case_failures(f"num_kpar={num_kpar}", case))
        failures.extend(
            f"num_kpar={num_kpar}: {failure}"
            for failure in interaction["failures"]
        )

    uncertainty: dict[str, dict[str, float | None]] = {
        target: {observable: None for observable in REFINEMENT_OBSERVABLES}
        for target in TARGET_LABELS
    }
    for target in TARGET_LABELS:
        for observable in REFINEMENT_OBSERVABLES:
            values = []
            for interaction in interactions.values():
                try:
                    value = float(interaction["values"][target][observable])
                    if not np.isfinite(value):
                        raise ValueError
                    values.append(value)
                except (KeyError, TypeError, ValueError, OverflowError):
                    values = []
                    break
            if values:
                uncertainty[target][observable] = float(max(values) - min(values))
            else:
                failures.append(
                    f"num_kpar={KPARALLEL_LADDER}: {target} {observable} uncertainty is incomplete"
                )

    return {
        "status": "diagnostic",
        "passed": not failures,
        "values": interactions,
        "uncertainty_meV": uncertainty,
        "monotonicity_is_diagnostic": True,
        "failures": failures,
    }, failures


def _control_case_template(
    label: str,
    *,
    strain: bool = True,
    sp: bool = True,
    fd_step: int = CONTROL_FD_STEP,
    neutrality_mode: str = "charged",
) -> dict[str, Any]:
    targets = {target: None for target in TARGET_LABELS}
    gates = {
        "complete_finite_18_state_window": _gate(False, ["control was not run"]),
        "character_tracked_targets": _gate(False, ["control was not run"], targets=targets),
        "kramers_subspaces": _gate(False, ["control was not run"], pair_count=0),
    }
    gates.update({name: _gate(False, ["control was not run"]) for name in SP_GATE_NAMES})
    if neutrality_mode != "charged":
        gates["charge_neutrality"]["status"] = "diagnostic_only"
    return {
        "label": label,
        "strain_enabled": strain,
        "sp_enabled": sp,
        "selection_mode": "normalized_basis_character_and_kramers_subspace",
        "gates": gates,
        "gate_failures": ["control was not run"],
        "passed": False,
        "state_identity": targets,
        "identity_diagnostics": {"passed": False, "pair_count": 0, "pairs": [], "failures": ["control was not run"]},
        "raw_evidence": {
            "fermi_policy": {"mode": "not_run"},
            "convergence_summary": None,
            "eigenpair_evidence": {
                "k_point_count": 0,
                "eigenpair_count": 0,
                "k_points": [],
                "eigenvalues_eV": [],
                "basis_parts_normalized": [],
                "selection_mode": "normalized_basis_character_and_kramers_subspace",
            },
            "sc_phi": None,
            "sc_charge": None,
            "final_profile": None,
            "poisson_inputs": None,
            "poisson_residual": None,
            "state_identity": targets,
            "parts": None,
        },
        "fermi_policy": {"mode": "not_run"},
        "observables": targets,
        "control_parameters": {"fd_step": fd_step, "neutrality_mode": neutrality_mode},
    }


def _ticket_04_not_run_controls() -> dict[str, Any]:
    not_run = "ticket 04 controls were not run"
    k_cases = {
        str(num_kpar): _control_case_template(f"kpar_{num_kpar}")
        for num_kpar in KPARALLEL_LADDER
    }
    return {
        "k_parallel": {
            "status": "not_run",
            "passed": False,
            "control_timeout_seconds": TICKET_04_CONTROL_TIMEOUT_SECONDS,
            "fd_step": CONTROL_FD_STEP,
            "ladder": list(KPARALLEL_LADDER),
            "cases": k_cases,
            "comparison": {"status": "not_run", "passed": False, "failures": [not_run]},
            "failures": [not_run],
        },
        "alternate_mixing": {
            "status": "not_run",
            "passed": False,
            "fd_step": CONTROL_FD_STEP,
            "num_kpar": NUM_KPAR,
            "mixing_alpha": ALTERNATE_MIXING_ALPHA,
            "diis_history": ALTERNATE_DIIS_HISTORY,
            "case": _control_case_template("alternate_mixing"),
            "comparison": {"status": "not_run", "passed": False, "failures": [not_run]},
            "failures": [not_run],
        },
        "fixed_fermi_repeatability": {
            "status": "not_run",
            "passed": False,
            "fd_step": CONTROL_FD_STEP,
            "num_kpar": NUM_KPAR,
            "repeat_count": FIXED_FERMI_REPEAT_COUNT,
            "configured_fermi_level_eV": None,
            "runs": [],
            "repeatability": {"status": "not_run", "passed": False, "failures": [not_run]},
            "failures": [not_run],
        },
        "zero_doping_diagnostic": {
            "status": "not_run",
            "passed": False,
            "diagnostic_only": True,
            "zero_potential_gate_required": False,
            "fd_step": CONTROL_FD_STEP,
            "num_kpar": NUM_KPAR,
            "well_doping_cm^-3": 0.0,
            "case": _control_case_template("zero_doping", neutrality_mode="none"),
            "failures": [not_run],
        },
    }


def _simulation_parameters(case: dict[str, Any], fd_step: int) -> dict[str, Any]:
    parameters = deepcopy(case.get("control_parameters", {}))
    sp = bool(case.get("sp_enabled"))
    parameters.setdefault("fd_step", fd_step)
    parameters.setdefault("num_kpar", NUM_KPAR if sp else None)
    parameters.setdefault("mixing_alpha", CASE_PROVENANCE["sp"]["mixing_alpha"] if sp else None)
    parameters.setdefault("diis_history", CASE_PROVENANCE["sp"]["diis_history"] if sp else None)
    parameters.setdefault("fermi_mode", CASE_PROVENANCE["sp"]["fermi_mode"] if sp else None)
    parameters.setdefault("fermi_level_configured_eV", 0.0 if sp else None)
    parameters.setdefault("well_doping_cm^-3", CASE_PROVENANCE["doping_cm^-3"]["well_ND"])
    parameters.setdefault("neutrality_mode", "charged" if sp else "not_applicable")
    return parameters


def _simulation_output_files(
    case: dict[str, Any] | None,
    *,
    sp: bool,
) -> dict[str, str]:
    if case is None:
        return {name: "not_run" for name in SIMULATION_OUTPUTS}
    raw = case.get("raw_evidence", {})
    eigen = raw.get("eigenpair_evidence", {})
    output_files = {
        "eigenvalues.dat": "present" if eigen.get("eigenpair_count") == EXPECTED_STATES else "missing",
        "parts.dat": "present" if raw.get("parts") is not None else "missing",
    }
    for name, evidence_name in (
        ("sc_summary.dat", "convergence_summary"),
        ("sc_phi.dat", "sc_phi"),
        ("sc_charge.dat", "sc_charge"),
    ):
        output_files[name] = (
            "present" if raw.get(evidence_name) is not None else "missing"
        ) if sp else "not_applicable"
    return output_files


def _simulation_run(
    run_id: str,
    category: str,
    case: dict[str, Any],
    *,
    fd_step: int,
    source: dict[str, Any],
) -> dict[str, Any]:
    sp = bool(case.get("sp_enabled"))
    summary = case.get("raw_evidence", {}).get("convergence_summary")
    passed = case.get("passed") is True
    source_kind = source.get("kind")
    if "return_code" in case:
        execution_status = "measured_run"
        outcome = "passed" if passed else "expected_rejection"
        physical_status = "passed" if passed else "expected_rejection"
        metadata_warnings: list[str] = []
    elif source_kind == "approved_nominal_baseline":
        execution_status = "approved_nominal_payload"
        outcome = "passed" if passed else "expected_rejection"
        physical_status = "passed" if passed else "expected_rejection"
        metadata_warnings = []
    elif source_kind == "ticket_03_control_run":
        execution_status = "unavailable"
        outcome = "unavailable"
        physical_status = "unavailable"
        metadata_warnings = ["measured execution metadata unavailable in canonical artifact"]
    else:
        execution_status = "not_run"
        outcome = "not_run"
        physical_status = "not_applicable"
        metadata_warnings = ["execution was not run"]
    return {
        "id": run_id,
        "category": category,
        "case_label": case.get("label"),
        "executable": SIMULATION_EXECUTABLE,
        "configuration": {
            "source": SIMULATION_FIXTURE_SOURCE,
            "confinement": CASE_PROVENANCE["confinement"],
            "backend": COMBINED_BACKEND,
            "solver": deepcopy(CASE_PROVENANCE["solver"]),
            "strain_solver": CASE_PROVENANCE["strain_solver"],
            "selection_mode": "normalized_basis_character_and_kramers_subspace",
            "grid": {"fd_step": fd_step, "fd_order": CASE_PROVENANCE["fd_order"]},
            "wave_vector": deepcopy(CASE_PROVENANCE["wave_vector"]),
            "parameters": _simulation_parameters(case, fd_step),
        },
        "source": deepcopy(source),
        "execution_status": execution_status,
        "return_code": case.get("return_code"),
        "outcome": outcome,
        "converged": None if not sp or not isinstance(summary, dict) else summary.get("converged"),
        "output_files": _simulation_output_files(case, sp=sp),
        "physical_sanity": {
            "status": physical_status,
            "failures": list(case.get("gate_failures", [])),
        },
        "warnings_or_rejections": list(case.get("gate_failures", [])) + metadata_warnings,
    }


def _not_run_simulation(
    run_id: str,
    category: str,
    *,
    source: dict[str, Any],
    reason: str,
) -> dict[str, Any]:
    return {
        "id": run_id,
        "category": category,
        "case_label": None,
        "executable": SIMULATION_EXECUTABLE,
        "configuration": {
            "source": SIMULATION_FIXTURE_SOURCE,
            "confinement": CASE_PROVENANCE["confinement"],
            "backend": COMBINED_BACKEND,
            "solver": deepcopy(CASE_PROVENANCE["solver"]),
            "strain_solver": CASE_PROVENANCE["strain_solver"],
            "selection_mode": "normalized_basis_character_and_kramers_subspace",
            "grid": {"fd_step": CONTROL_FD_STEP, "fd_order": CASE_PROVENANCE["fd_order"]},
            "wave_vector": deepcopy(CASE_PROVENANCE["wave_vector"]),
            "parameters": {"neutrality_mode": "none"},
        },
        "source": deepcopy(source),
        "execution_status": "not_run",
        "return_code": None,
        "outcome": "not_run",
        "converged": None,
        "output_files": _simulation_output_files(None, sp=True),
        "physical_sanity": {"status": "not_applicable", "failures": [reason]},
        "warnings_or_rejections": [reason],
    }


def _simulation_record(
    records: dict[str, dict[str, Any]],
    refinement: dict[str, Any],
    controls: dict[str, Any],
) -> dict[str, Any]:
    nominal_source = {
        "kind": "approved_nominal_baseline",
        "source_commit": APPROVED_NOMINAL_BASELINE["source_commit"],
        "evidence_sha256": APPROVED_NOMINAL_BASELINE["sha256"],
    }
    ticket_03_source = {
        "kind": "ticket_03_control_run",
        "timeout_seconds": TICKET_03_CONTROL_TIMEOUT_SECONDS,
    }
    ticket_04_source = {
        "kind": "ticket_04_control_run",
        "timeout_seconds": TICKET_04_CONTROL_TIMEOUT_SECONDS,
    }
    runs = [
        _simulation_run(
            f"nominal_{label}", "nominal", records[label], fd_step=FD_STEP, source=nominal_source
        )
        for label in CASE_LABELS
    ]
    for step_text, rung in sorted(refinement["rungs"].items(), key=lambda item: int(item[0])):
        source = nominal_source if int(step_text) == FD_STEP else ticket_03_source
        runs.extend(
            _simulation_run(
                f"spatial_{step_text}_{label}",
                "spatial_refinement",
                rung["cases"][label],
                fd_step=int(step_text),
                source=source,
            )
            for label in CASE_LABELS
        )
    for label, case in controls["zero_mismatch"]["cases"].items():
        runs.append(
            _simulation_run(
                f"zero_mismatch_{label}",
                "zero_mismatch",
                case,
                fd_step=ZERO_MISMATCH_FD_STEP,
                source=ticket_03_source,
            )
        )
    for num_kpar in KPARALLEL_LADDER:
        runs.append(
            _simulation_run(
                f"k_parallel_{num_kpar}",
                "k_parallel",
                controls["k_parallel"]["cases"][str(num_kpar)],
                fd_step=CONTROL_FD_STEP,
                source=ticket_04_source,
            )
        )
    runs.append(
        _simulation_run(
            "alternate_mixing",
            "alternate_mixing",
            controls["alternate_mixing"]["case"],
            fd_step=CONTROL_FD_STEP,
            source=ticket_04_source,
        )
    )
    fixed = controls["fixed_fermi_repeatability"]
    if fixed["runs"]:
        runs.extend(
            _simulation_run(
                f"fixed_fermi_{index}",
                "fixed_fermi_repeatability",
                case,
                fd_step=CONTROL_FD_STEP,
                source=ticket_04_source,
            )
            for index, case in enumerate(fixed["runs"], start=1)
        )
    else:
        runs.append(
            _not_run_simulation(
                "fixed_fermi_repeatability",
                "fixed_fermi_repeatability",
                source={"kind": "ticket_04_control_policy", "repeat_count": FIXED_FERMI_REPEAT_COUNT},
                reason=fixed["failures"][0],
            )
        )
    runs.append(
        _simulation_run(
            "zero_doping",
            "zero_doping_diagnostic",
            controls["zero_doping_diagnostic"]["case"],
            fd_step=CONTROL_FD_STEP,
            source=ticket_04_source,
        )
    )
    return {
        "schema": SIMULATION_RECORD_SCHEMA,
        "producer": SOURCE_VERIFIER,
        "executable": SIMULATION_EXECUTABLE,
        "fixture_source": SIMULATION_FIXTURE_SOURCE,
        "provenance": {
            "confinement": CASE_PROVENANCE["confinement"],
            "backend": COMBINED_BACKEND,
            "solver": deepcopy(CASE_PROVENANCE["solver"]),
            "strain_solver": CASE_PROVENANCE["strain_solver"],
            "selection_mode": "normalized_basis_character_and_kramers_subspace",
            "wave_vector": deepcopy(CASE_PROVENANCE["wave_vector"]),
        },
        "runs": runs,
    }


def make_candidate_payload(
    records: dict[str, dict[str, Any]],
    refinement: dict[str, Any] | None = None,
    controls: dict[str, Any] | None = None,
) -> dict[str, Any]:
    interaction = _interaction_observables(records)
    eigenvector_evidence = deepcopy(EIGENVECTOR_EVIDENCE)
    if refinement is None:
        refinement = _refinement_evidence({201: _spatial_rung(FD_STEP, records)})
    if controls is None:
        controls = {
            "strain_reference": _strain_reference_control(records),
            "zero_mismatch": {
                "status": "not_run",
                "passed": False,
                "reference": "GaAs/GaAs zero-mismatch reduction",
                "fd_step": ZERO_MISMATCH_FD_STEP,
                "materials": {"barrier": "GaAs", "well": "GaAs", "strain_reference": "GaAs"},
                "case_labels": ["sp_only", "combined"],
                "tolerance_meV": ZERO_MISMATCH_TOLERANCE_MEV,
                "state_identity": {"passed": False, "failures": ["zero-mismatch control was not run"], "classification_by_case": {}},
                "shifts_meV": {target: None for target in TARGET_LABELS},
                "cases": {},
                "failures": ["zero-mismatch control was not run"],
            },
            **_ticket_04_not_run_controls(),
        }
    nominal_failures = [
        f"case {label}: {failure}"
        for label in CASE_LABELS
        for failure in records[label]["gate_failures"]
    ]
    nominal_failures.extend(interaction["failures"])
    blockers: list[str] = []
    blockers.extend(nominal_failures)
    blockers.append(f"eigenvector_finiteness: {eigenvector_evidence['reason']}")
    blockers.extend(f"spatial refinement: {failure}" for failure in refinement["failures"])
    blockers.extend(f"strain reference: {failure}" for failure in controls["strain_reference"]["failures"])
    blockers.extend(f"zero mismatch: {failure}" for failure in controls["zero_mismatch"]["failures"])
    for name in (
        "k_parallel",
        "alternate_mixing",
        "fixed_fermi_repeatability",
        "zero_doping_diagnostic",
    ):
        blockers.extend(f"{name}: {failure}" for failure in controls[name]["failures"])
    required_gate_results = {
        "nominal": not nominal_failures,
        "eigenvector_finiteness": eigenvector_evidence["status"] == "available",
        "spatial_refinement": not refinement["failures"] and refinement["status"] == "available",
        "strain_reference": controls["strain_reference"]["passed"],
        "zero_mismatch": controls["zero_mismatch"]["passed"],
        "k_parallel": controls["k_parallel"]["passed"],
        "alternate_mixing": controls["alternate_mixing"]["passed"],
        "fixed_fermi_repeatability": controls["fixed_fermi_repeatability"]["passed"],
        "zero_doping_diagnostic": controls["zero_doping_diagnostic"]["passed"],
    }
    promotion_ready = all(required_gate_results.values())
    final_status = "physically_validated" if promotion_ready else "expected_rejection"
    if not blockers and not promotion_ready:
        blockers.append("combined route did not satisfy every required publication gate")
    artifact_contract = deepcopy(ARTIFACT_CONTRACT)
    publication_row = {
        "id": PUBLICATION_ROW_ID,
        "route": PUBLICATION_ROW_ROUTE,
        "fixture": PUBLICATION_ROW_FIXTURE,
        "confinement": "QW",
        "material_system": "InAs/GaAs",
        "mismatch_sign": "compressive",
        "target_identity": "character-tracked HH-leading VB edge, CB-leading CB edge, and LH/SO-mixed Kramers subspaces",
        "backend": COMBINED_BACKEND,
        "strain_solver": CASE_PROVENANCE["strain_solver"],
        "representation": "8N x 8N dense plus complete eigenpair and raw SP evidence",
        "reference": "matched U/S/P/C controls; independent charge and Poisson evidence; bounded numerical controls",
        "tolerance": "18 finite states; Kramers split <= 1e-6 meV; |dPhi| < 1e-8; neutrality < 1%; Poisson residual < 1e-4",
        "convergence": "spatial fd_step=101/201 with conditional 401; reduced num_kpar=21/41/81; alternate mixing and fixed-Fermi repeats",
        "artifacts": [ARTIFACT],
        "evidence_tier": final_status,
        "numerical_status": "numerically_certified" if promotion_ready else "expected_rejection",
        "physical_status": final_status,
        "source_verifier": SOURCE_VERIFIER,
        "notes": "Final canonical verdict; separate strain-only and SP-only certificates cannot promote this row.",
        "provenance": deepcopy(PUBLICATION_PROVENANCE),
        "nominal_cases_passed": all(records[label]["passed"] for label in CASE_LABELS) and not interaction["failures"],
        "promotion_ready": promotion_ready,
        "promotion_blockers": blockers,
    }
    verdict = {
        "status": final_status,
        "promotion_ready": promotion_ready,
        "required_gates": required_gate_results,
        "failures": blockers,
        "policy": "promote only when every nominal, physical, spatial, and numerical gate passes",
    }
    return {
        "schema": SCHEMA,
        "source_of_truth": [SOURCE_VERIFIER, "tests/integration/test_sc_convergence.py", "tests/integration/star_helpers.py"],
        "resource_budget": RESOURCE_BUDGET,
        "nominal_baseline": deepcopy(APPROVED_NOMINAL_BASELINE),
        "fixture": CASE_PROVENANCE,
        "case_switches": CASE_SWITCHES,
        "artifact_contract": artifact_contract,
        "cases": records,
        "interaction_observables": interaction,
        "refinement": refinement,
        "controls": controls,
        "eigenvector_evidence": eigenvector_evidence,
        "simulation_record": _simulation_record(records, refinement, controls),
        "publication_row": publication_row,
        "verdict": verdict,
        "status": final_status,
        "expected_rejection_reason": None if promotion_ready else "; ".join(blockers),
        "verifier": {
            "path": SOURCE_VERIFIER,
            "source_dir": REPOSITORY_ROOT_TOKEN,
            "selection_mode": "normalized_basis_character_and_kramers_subspace",
            "nominal_case_count": len(CASE_LABELS),
        },
    }


def _validate_case_payload(
    label: str,
    case: dict[str, Any],
    expected_fd_step: int,
    expected_strain: bool,
    expected_sp: bool,
    neutrality_mode: str = "charged",
) -> None:
    _require(isinstance(case, dict), f"case {label} must be an object")
    _require(isinstance(case.get("passed"), bool), f"case {label} passed status is missing")
    _require(case.get("strain_enabled") is expected_strain, f"case {label} strain switch is stale")
    _require(case.get("sp_enabled") is expected_sp, f"case {label} SP switch is stale")
    _require(
        case.get("selection_mode") == "normalized_basis_character_and_kramers_subspace",
        f"case {label} permits positional-only matching",
    )
    _require(isinstance(case.get("raw_evidence"), dict), f"case {label} raw_evidence is missing")
    gates = case.get("gates")
    _require(isinstance(gates, dict), f"case {label} gates are missing")
    required_gate_names = ("complete_finite_18_state_window", "character_tracked_targets", "kramers_subspaces")
    for gate_name in required_gate_names:
        _require(isinstance(gates.get(gate_name), dict), f"case {label} gate {gate_name} is missing")
    if expected_sp:
        for gate_name in SP_GATE_NAMES:
            _require(isinstance(gates.get(gate_name), dict), f"case {label} gate {gate_name} is missing")
        for evidence_name in SP_EVIDENCE_NAMES:
            _require(evidence_name in case["raw_evidence"], f"case {label} raw evidence {evidence_name} is missing")
        potential_gate = gates["potential_change"]
        if potential_gate.get("passed"):
            _require(
                potential_change_passes(potential_gate.get("value")),
                f"case {label} potential_change gate accepts an invalid value",
            )
        raw_passed = _sp_raw_evidence_passes(case["raw_evidence"])
        if any(gates[name].get("passed") for name in SP_GATE_NAMES):
            _require(raw_passed, f"case {label} passing SP gates require finite internally consistent raw evidence")
        if raw_passed:
            checks = _recompute_sp_gates(case["raw_evidence"], neutrality_mode)
            _require(
                _finite_equal(
                    gates["potential_change"].get("value"),
                    case["raw_evidence"]["convergence_summary"].get("dphi"),
                ),
                f"case {label} potential_change is not producer-derived",
            )
            _require(
                _finite_equal(gates["charge_neutrality"].get("value"), checks.get("neutrality_metric")),
                f"case {label} charge_neutrality is not producer-derived",
            )
            _require(
                _finite_equal(gates["poisson_residual"].get("value"), checks.get("poisson_residual_relative")),
                f"case {label} poisson_residual is not producer-derived",
            )
        elif case.get("passed"):
            raise AssertionError(f"case {label} passed without finite SP evidence")
    required_gate_names += SP_GATE_NAMES if expected_sp else ()
    expected_passed = not case.get("gate_failures") and all(gates[name].get("passed") is True for name in required_gate_names)
    _require(
        case["passed"] is expected_passed,
        f"case {label} passed status is inconsistent with required gates",
    )
    if case["passed"]:
        _validate_passing_case_completeness(label, case, expected_fd_step, expected_sp)
    eigen = case["raw_evidence"].get("eigenpair_evidence", {})
    _require(isinstance(eigen, dict), f"case {label} eigenpair evidence is missing")
    _require(
        eigen.get("selection_mode") == "normalized_basis_character_and_kramers_subspace",
        f"case {label} eigenpair evidence permits positional-only matching",
    )


def _validate_control_status(name: str, control: dict[str, Any]) -> None:
    status = control.get("status")
    failures = control.get("failures")
    _require(status in {"available", "rejected", "not_run"}, f"{name} status is invalid")
    _require(isinstance(control.get("passed"), bool), f"{name} passed status is missing")
    _require(isinstance(failures, list), f"{name} failure evidence is missing")
    _require(not (status == "available" and failures), f"{name} status/evidence is inconsistent")
    _require(
        control["passed"] is (status == "available" and not failures),
        f"{name} status/evidence is inconsistent",
    )


def _ticket_04_case_status(case: dict[str, Any]) -> str:
    if "return_code" not in case:
        return "not_run"
    output_files = _simulation_output_files(case, sp=bool(case.get("sp_enabled")))
    return "available" if (
        case.get("return_code") == 0
        and case.get("passed") is True
        and all(value in {"present", "not_applicable"} for value in output_files.values())
    ) else "rejected"


def _ticket_04_case_group_status(
    cases: list[dict[str, Any]],
    failures: list[str],
) -> str:
    statuses = [_ticket_04_case_status(case) for case in cases]
    if all(status == "not_run" for status in statuses):
        return "not_run"
    return "available" if all(status == "available" for status in statuses) and not failures else "rejected"


def _has_converged_finite_fermi(case: dict[str, Any]) -> bool:
    summary = case.get("raw_evidence", {}).get("convergence_summary")
    try:
        return (
            case.get("passed") is True
            and isinstance(summary, dict)
            and summary.get("converged") is True
            and np.isfinite(float(summary.get("fermi_level")))
        )
    except (TypeError, ValueError, OverflowError):
        return False


def _ticket_04_expected_statuses(
    cases: dict[str, dict[str, Any]],
    controls: dict[str, dict[str, Any]],
) -> dict[str, str]:
    fixed = controls["fixed_fermi_repeatability"]
    fixed_runs = fixed.get("runs", [])
    if not _has_converged_finite_fermi(cases["C"]):
        fixed_status = "not_run" if not fixed_runs else "rejected"
    else:
        fixed_status = _ticket_04_case_group_status(fixed_runs, fixed.get("failures", []))
    return {
        "k_parallel": _ticket_04_case_group_status(
            list(controls["k_parallel"]["cases"].values()),
            controls["k_parallel"].get("failures", []),
        ),
        "alternate_mixing": _ticket_04_case_group_status(
            [controls["alternate_mixing"]["case"]],
            controls["alternate_mixing"].get("failures", []),
        ),
        "fixed_fermi_repeatability": fixed_status,
        "zero_doping_diagnostic": _ticket_04_case_group_status(
            [controls["zero_doping_diagnostic"]["case"]],
            controls["zero_doping_diagnostic"].get("failures", []),
        ),
    }


def _validate_simulation_execution_metadata(record: dict[str, Any]) -> None:
    _require(isinstance(record, dict), "candidate simulation record is missing")
    runs = record.get("runs")
    _require(isinstance(runs, list), "candidate simulation runs are missing")
    for run in runs:
        _require(isinstance(run, dict), "candidate simulation run is not an object")
        source = run.get("source")
        _require(isinstance(source, dict), "candidate simulation run provenance is missing")
        source_kind = source.get("kind")
        if source_kind not in {"ticket_03_control_run", "ticket_04_control_run"}:
            continue
        ticket = "ticket-03" if source_kind == "ticket_03_control_run" else "ticket-04"
        status = run.get("execution_status")
        return_code = run.get("return_code")
        _require(
            status in {"measured_run", "unavailable", "not_run"},
            f"{ticket} control run has invalid measured execution metadata status",
        )
        if status == "measured_run":
            _require(
                isinstance(return_code, int) and not isinstance(return_code, bool),
                f"{ticket} control run measured execution metadata has no integer return code",
            )
        else:
            _require(
                return_code is None,
                f"{ticket} control run unavailable/not-run state has a return code",
            )


def validate_candidate_payload(payload: dict[str, Any]) -> None:
    """Validate the fail-closed candidate contract and its non-promotion boundary."""
    _require(payload.get("schema") == SCHEMA, "unsupported candidate schema")
    _require(
        payload.get("source_of_truth") == [SOURCE_VERIFIER, "tests/integration/test_sc_convergence.py", "tests/integration/star_helpers.py"],
        "candidate source_of_truth is stale",
    )
    _require(payload.get("resource_budget") == RESOURCE_BUDGET, "candidate resource budget is stale")
    _require(payload.get("fixture") == CASE_PROVENANCE, "candidate fixture provenance is stale")
    _require(payload.get("case_switches") == CASE_SWITCHES, "candidate case switches are stale")
    _require(payload.get("artifact_contract") == ARTIFACT_CONTRACT, "candidate artifact_contract is stale")
    _require(
        payload.get("eigenvector_evidence") == EIGENVECTOR_EVIDENCE,
        "candidate eigenvector evidence is missing or unsupported",
    )
    verdict = payload.get("verdict")
    _require(isinstance(verdict, dict), "candidate final verdict is missing")
    _require(
        verdict.get("status") in {"expected_rejection", "physically_validated"},
        "candidate final verdict status is invalid",
    )
    _require(payload.get("status") == verdict.get("status"), "candidate status diverges from final verdict")
    _require(isinstance(verdict.get("promotion_ready"), bool), "candidate final verdict readiness is missing")
    _require(
        verdict["status"] == (
            "physically_validated" if verdict["promotion_ready"] else "expected_rejection"
        ),
        "candidate final status must be physically_validated iff promotion_ready",
    )
    _require(isinstance(verdict.get("required_gates"), dict), "candidate final verdict gates are missing")
    _require(isinstance(verdict.get("failures"), list), "candidate final verdict failures are missing")
    _require(
        verdict["promotion_ready"] is all(verdict["required_gates"].values()),
        "candidate promotion cannot override a false required gate",
    )
    verifier = payload.get("verifier")
    _require(isinstance(verifier, dict), "candidate verifier provenance is missing")
    _require(verifier.get("path") == SOURCE_VERIFIER, "candidate verifier path is stale")
    _require(verifier.get("source_dir") == REPOSITORY_ROOT_TOKEN, "candidate source_dir must be repository-relative")
    _require(
        verifier.get("selection_mode") == "normalized_basis_character_and_kramers_subspace",
        "candidate verifier selection mode is stale",
    )
    _require(verifier.get("nominal_case_count") == len(CASE_LABELS), "candidate verifier case count is stale")
    interaction = payload.get("interaction_observables")
    _require(isinstance(interaction, dict), "candidate interaction_observables are missing")
    _require(
        set(interaction) == {"status", "selection_identity", "values", "failures"},
        "candidate interaction_observables are incomplete",
    )
    _require(interaction.get("status") in {"available", "rejected"}, "candidate interaction status is invalid")
    _require(isinstance(interaction.get("selection_identity"), dict), "candidate interaction identity is missing")
    _require(
        isinstance(interaction.get("values"), dict) and set(interaction["values"]) == set(TARGET_LABELS),
        "candidate interaction values are incomplete",
    )
    _require(isinstance(interaction.get("failures"), list), "candidate interaction failures are missing")
    identity = interaction["selection_identity"]
    _require(
        set(identity) == {"passed", "failures", "classification_by_case"},
        "candidate interaction identity is incomplete",
    )
    _require(
        isinstance(identity["passed"], bool) and isinstance(identity["failures"], list),
        "candidate interaction identity status is invalid",
    )
    _require(identity["passed"] is (not identity["failures"]), "candidate interaction identity status is inconsistent")
    _require(isinstance(identity["classification_by_case"], dict), "candidate interaction classifications are missing")
    _require(
        interaction["status"] == ("available" if not interaction["failures"] else "rejected"),
        "candidate interaction status is inconsistent",
    )
    interaction_keys = {
        "case_energies_eV",
        "C-P_eV",
        "C-S_eV",
        "C-S-P+U_eV",
        "C-P_meV",
        "C-S_meV",
        "C-S-P+U_meV",
    }
    for target, value in interaction["values"].items():
        if value is None:
            continue
        _require(set(value) == interaction_keys, f"candidate interaction {target} values are incomplete")
        _require(
            set(value["case_energies_eV"]) == set(CASE_LABELS),
            f"candidate interaction {target} cases are incomplete",
        )
        _require(
            all(np.isfinite(float(number)) for number in value["case_energies_eV"].values()),
            f"candidate interaction {target} has non-finite energies",
        )
        _require(
            all(np.isfinite(float(value[key])) for key in interaction_keys - {"case_energies_eV"}),
            f"candidate interaction {target} has non-finite observables",
        )
    if interaction["status"] == "available":
        _require(identity["passed"], "available interaction identity is not complete")
        _require(
            all(value is not None for value in interaction["values"].values()),
            "available interaction requires finite target values",
        )
    row = payload.get("publication_row")
    _require(isinstance(row, dict), "candidate publication row is missing")
    _require(row.get("id") == PUBLICATION_ROW_ID, "candidate publication id is stale")
    _require(row.get("route") == PUBLICATION_ROW_ROUTE, "candidate publication route is stale")
    _require(row.get("fixture") == PUBLICATION_ROW_FIXTURE, "candidate publication fixture is stale")
    _require(row.get("backend") == COMBINED_BACKEND, "candidate publication backend is stale")
    _require(row.get("strain_solver") == CASE_PROVENANCE["strain_solver"], "candidate publication strain solver is stale")
    _require(row.get("source_verifier") == SOURCE_VERIFIER, "candidate publication source_verifier is stale")
    expected_status = verdict["status"]
    expected_numerical = "numerically_certified" if expected_status == "physically_validated" else "expected_rejection"
    _require(row.get("evidence_tier") == expected_status, "candidate evidence tier diverges from final verdict")
    _require(row.get("numerical_status") == expected_numerical, "candidate numerical status diverges from final verdict")
    _require(row.get("physical_status") == expected_status, "candidate physical status diverges from final verdict")
    _require(row.get("provenance") == PUBLICATION_PROVENANCE, "candidate publication provenance is stale")
    _require(row.get("promotion_ready") is verdict["promotion_ready"], "candidate readiness diverges from final verdict")
    _require(row.get("artifacts") == [ARTIFACT], "candidate artifact pointer is not canonical")
    _require(row.get("provenance", {}).get("artifacts") == [ARTIFACT], "candidate provenance artifact pointer is stale")
    _require(row.get("provenance", {}).get("source_verifier") == [SOURCE_VERIFIER], "candidate provenance verifier pointer is stale")
    refinement = payload.get("refinement")
    _require(isinstance(refinement, dict), "candidate refinement evidence is missing")
    _require(refinement.get("status") in {"available", "rejected"}, "candidate refinement status is stale")
    _require(refinement.get("spatial_ladder", [])[:2] == [101, 201], "candidate spatial ladder is incomplete")
    _require(set(refinement.get("rungs", {})) >= {"101", "201"}, "candidate spatial rungs are incomplete")
    _require(
        set(refinement.get("last_refinement_change_meV", {})) == set(TARGET_LABELS),
        "candidate refinement uncertainty is incomplete",
    )
    _require(
        refinement.get("last_refinement_change_tolerance_meV") == LAST_REFINEMENT_TOLERANCE_MEV,
        "candidate refinement tolerance is stale",
    )

    cases = payload.get("cases")
    _require(isinstance(cases, dict) and set(cases) == set(CASE_LABELS), "candidate U/S/P/C cases are incomplete")
    for label in CASE_LABELS:
        case = cases[label]
        _require(isinstance(case.get("passed"), bool), f"case {label} passed status is missing")
        _require(case.get("strain_enabled") is CASE_SWITCHES[label]["strain"], f"case {label} strain switch is stale")
        _require(case.get("sp_enabled") is CASE_SWITCHES[label]["sp"], f"case {label} SP switch is stale")
        _require(
            case.get("selection_mode") == "normalized_basis_character_and_kramers_subspace",
            f"case {label} permits positional-only matching",
        )
        _require(isinstance(case.get("raw_evidence"), dict), f"case {label} raw_evidence is missing")
        gates = case.get("gates")
        _require(isinstance(gates, dict), f"case {label} gates are missing")
        for gate_name in ("complete_finite_18_state_window", "character_tracked_targets", "kramers_subspaces"):
            _require(isinstance(gates.get(gate_name), dict), f"case {label} gate {gate_name} is missing")
        if CASE_SWITCHES[label]["sp"]:
            for gate_name in SP_GATE_NAMES:
                _require(isinstance(gates.get(gate_name), dict), f"case {label} gate {gate_name} is missing")
            for evidence_name in SP_EVIDENCE_NAMES:
                _require(evidence_name in case["raw_evidence"], f"case {label} raw evidence {evidence_name} is missing")
            potential_gate = gates["potential_change"]
            if potential_gate.get("passed"):
                _require(
                    potential_change_passes(potential_gate.get("value")),
                    f"case {label} potential_change gate accepts an invalid value",
                )
            sp_gate_passed = any(gates[name].get("passed") for name in SP_GATE_NAMES)
            raw_passed = _sp_raw_evidence_passes(case["raw_evidence"])
            if sp_gate_passed:
                _require(raw_passed, f"case {label} passing SP gates require finite internally consistent raw evidence")
                summary = case["raw_evidence"]["convergence_summary"]
                _require(summary["converged"] is True, f"case {label} passing SP gates require converged raw evidence")
            if raw_passed:
                checks = _recompute_sp_gates(case["raw_evidence"])
                _require(
                    _finite_equal(
                        gates["potential_change"].get("value"),
                        case["raw_evidence"]["convergence_summary"].get("dphi"),
                    ),
                    f"case {label} potential_change is not derived from convergence_summary",
                )
                _require(
                    _finite_equal(gates["charge_neutrality"].get("value"), checks.get("neutrality_metric")),
                    f"case {label} charge_neutrality is not derived from raw evidence",
                )
                _require(
                    _finite_equal(gates["poisson_residual"].get("value"), checks.get("poisson_residual_relative")),
                    f"case {label} poisson_residual is not derived from raw evidence",
                )
                expected_poisson = checks.get("poisson_residual")
                actual_poisson = case["raw_evidence"]["poisson_residual"]
                _require(isinstance(expected_poisson, dict), f"case {label} Poisson residual evidence is incomplete")
                for name in ("z_A", "lhs", "rhs", "residual"):
                    _require(
                        np.allclose(actual_poisson[name], expected_poisson[name], rtol=0.0, atol=1.0e-12),
                        f"case {label} Poisson residual evidence equation is inconsistent: {name}",
                    )
                for name in ("absolute_max", "rhs_scale", "relative"):
                    _require(
                        _finite_equal(actual_poisson.get(name), expected_poisson.get(name)),
                        f"case {label} Poisson residual evidence scalar is inconsistent: {name}",
                    )
            elif case.get("passed"):
                raise AssertionError(f"case {label} passed without passing SP gates")
            elif raw_passed and not all(gates[name].get("passed") is False for name in SP_GATE_NAMES):
                raise AssertionError(f"case {label} rejected status is not fail-closed")
            all_sp_gates_passed = all(gates[name].get("passed") is True for name in SP_GATE_NAMES)
            if case["passed"]:
                _require(
                    all(gate.get("passed") is True for gate in gates.values()),
                    f"case {label} passed status is inconsistent with its gates",
                )
            elif all_sp_gates_passed:
                raise AssertionError(f"case {label} rejected status is inconsistent with its SP gates")
        required_gate_names = (
            "complete_finite_18_state_window",
            "character_tracked_targets",
            "kramers_subspaces",
        ) + (SP_GATE_NAMES if CASE_SWITCHES[label]["sp"] else ())
        expected_case_passed = not case.get("gate_failures") and all(
            gates[name].get("passed") is True for name in required_gate_names
        )
        _require(
            case["passed"] is expected_case_passed,
            f"case {label} passed status is inconsistent with required gates",
        )
        if case["passed"]:
            _validate_passing_case_completeness(label, case)
        eigen = case["raw_evidence"].get("eigenpair_evidence", {})
        _require(isinstance(eigen, dict), f"case {label} eigenpair evidence is missing")
        _require(
            eigen.get("selection_mode") == "normalized_basis_character_and_kramers_subspace",
            f"case {label} eigenpair evidence permits positional-only matching",
        )
        if gates["complete_finite_18_state_window"].get("passed"):
            _require(eigen.get("eigenpair_count") == EXPECTED_STATES, f"case {label} accepted a partial spectrum")
            _require(
                np.all(np.isfinite(np.asarray(eigen.get("eigenvalues_eV"), dtype=float))),
                f"case {label} accepted non-finite eigenvalues",
            )
        if gates["character_tracked_targets"].get("passed"):
            _require(
                set(case["state_identity"]) == set(TARGET_LABELS),
                f"case {label} accepted incomplete target identity",
            )

    refinement_rungs = refinement["rungs"]
    base_rungs: dict[int, dict[str, Any]] = {}
    for step_text, rung in refinement_rungs.items():
        step = int(step_text)
        _require(rung.get("fd_step") == step, f"candidate refinement rung {step} fd_step is stale")
        _require(
            set(rung.get("cases", {})) == set(CASE_LABELS),
            f"candidate refinement rung {step} cases are incomplete",
        )
        for label in CASE_LABELS:
            _validate_case_payload(label, rung["cases"][label], step, CASE_SWITCHES[label]["strain"], CASE_SWITCHES[label]["sp"])
        _require(
            rung == _spatial_rung(step, rung["cases"]),
            f"candidate refinement rung {step} is not producer-derived",
        )
        if step in SPATIAL_LADDER:
            base_rungs[step] = rung
    expected_refinement = _refinement_evidence(
        base_rungs,
        refinement_rungs.get("401"),
    )
    _require(refinement == expected_refinement, "candidate refinement evidence is not producer-derived")

    controls = payload.get("controls")
    _require(isinstance(controls, dict), "candidate physical controls are missing")
    _require(
        set(controls) == {
            "strain_reference",
            "zero_mismatch",
            "k_parallel",
            "alternate_mixing",
            "fixed_fermi_repeatability",
            "zero_doping_diagnostic",
        },
        "candidate physical controls are incomplete",
    )
    for name in (
        "k_parallel",
        "alternate_mixing",
        "fixed_fermi_repeatability",
        "zero_doping_diagnostic",
    ):
        _validate_control_status(name, controls[name])
    _require(
        {
            name: controls[name]["status"]
            for name in (
                "k_parallel",
                "alternate_mixing",
                "fixed_fermi_repeatability",
                "zero_doping_diagnostic",
            )
        } == _ticket_04_expected_statuses(cases, controls),
        "ticket-04 producer-derived status is stale",
    )
    _require(
        controls["strain_reference"] == _strain_reference_control(cases),
        "candidate strain reference is not producer-derived",
    )
    zero = controls["zero_mismatch"]
    _require(isinstance(zero, dict), "candidate zero-mismatch control is missing")
    zero_cases = zero.get("cases")
    _require(
        isinstance(zero_cases, dict) and set(zero_cases) == {"sp_only", "combined"},
        "candidate zero-mismatch cases are incomplete",
    )
    _validate_case_payload("zero_mismatch_sp_only", zero_cases["sp_only"], ZERO_MISMATCH_FD_STEP, False, True)
    _validate_case_payload("zero_mismatch_combined", zero_cases["combined"], ZERO_MISMATCH_FD_STEP, True, True)
    _require(zero == _zero_mismatch_control(zero_cases), "candidate zero-mismatch control is not producer-derived")

    k_parallel = controls["k_parallel"]
    _require(k_parallel.get("control_timeout_seconds") == TICKET_04_CONTROL_TIMEOUT_SECONDS, "ticket-04 control timeout is stale")
    _require(k_parallel.get("fd_step") == CONTROL_FD_STEP, "ticket-04 control fd_step is stale")
    _require(k_parallel.get("ladder") == list(KPARALLEL_LADDER), "ticket-04 k_parallel ladder is stale")
    k_cases = k_parallel.get("cases")
    _require(
        isinstance(k_cases, dict) and set(k_cases) == {str(value) for value in KPARALLEL_LADDER},
        "ticket-04 k_parallel cases are incomplete",
    )
    for num_kpar in KPARALLEL_LADDER:
        case = k_cases[str(num_kpar)]
        _validate_case_payload(
            f"kpar_{num_kpar}",
            case,
            CONTROL_FD_STEP,
            True,
            True,
        )
        _require(case.get("control_parameters", {}).get("num_kpar") == num_kpar, f"kpar={num_kpar} control parameter is stale")
        _require(case["raw_evidence"]["fermi_policy"].get("num_kpar") == num_kpar, f"kpar={num_kpar} Fermi policy is stale")
        _require(
            case.get("interaction_observables") == _control_interaction(
                refinement_rungs[str(CONTROL_FD_STEP)]["cases"], case
            ),
            f"kpar={num_kpar} interaction evidence is stale",
        )
    expected_k_parallel_comparison, expected_k_parallel_failures = _ticket_04_k_parallel_comparison(
        refinement_rungs[str(CONTROL_FD_STEP)]["cases"], k_cases
    )
    _require(
        k_parallel.get("comparison") == expected_k_parallel_comparison,
        "candidate k_parallel comparison is not producer-derived",
    )
    _require(
        k_parallel.get("failures") == expected_k_parallel_failures,
        "candidate k_parallel failure evidence is not producer-derived",
    )
    _require(k_parallel.get("comparison", {}).get("monotonicity_is_diagnostic") is True, "k_parallel monotonicity policy is stale")
    _require(k_parallel.get("failures") == k_parallel["comparison"].get("failures"), "k_parallel failure evidence is stale")

    alternate = controls["alternate_mixing"]
    _require(alternate.get("fd_step") == CONTROL_FD_STEP, "alternate-mixing fd_step is stale")
    _require(alternate.get("num_kpar") == NUM_KPAR, "alternate-mixing num_kpar is stale")
    _require(alternate.get("mixing_alpha") == ALTERNATE_MIXING_ALPHA, "alternate-mixing alpha is stale")
    _require(alternate.get("diis_history") == ALTERNATE_DIIS_HISTORY, "alternate-mixing history is stale")
    alternate_case = alternate.get("case")
    _require(isinstance(alternate_case, dict), "alternate-mixing case is missing")
    _validate_case_payload("alternate_mixing", alternate_case, CONTROL_FD_STEP, True, True)
    _require(
        alternate_case.get("control_parameters", {}).get("mixing_alpha") == ALTERNATE_MIXING_ALPHA,
        "alternate-mixing case alpha is stale",
    )
    _require(
        alternate_case.get("control_parameters", {}).get("diis_history") == ALTERNATE_DIIS_HISTORY,
        "alternate-mixing case history is stale",
    )
    _require(
        alternate.get("interaction_observables") == _control_interaction(
            refinement_rungs[str(CONTROL_FD_STEP)]["cases"], alternate_case
        ),
        "alternate-mixing interaction evidence is stale",
    )
    _require(
        alternate.get("comparison") == _interaction_delta(
            _control_interaction(
                refinement_rungs[str(CONTROL_FD_STEP)]["cases"],
                refinement_rungs[str(CONTROL_FD_STEP)]["cases"]["C"],
            ),
            alternate["interaction_observables"],
            LAST_REFINEMENT_TOLERANCE_MEV,
        ),
        "alternate-mixing comparison is stale",
    )
    _require(
        alternate.get("failures") == (
            _control_case_failures("alternate mixing", alternate_case)
            + alternate["comparison"]["failures"]
        ),
        "alternate-mixing failure evidence is stale",
    )

    fixed = controls["fixed_fermi_repeatability"]
    _require(fixed.get("repeat_count") == FIXED_FERMI_REPEAT_COUNT, "fixed-Fermi repeat count is stale")
    _require(isinstance(fixed.get("runs"), list), "fixed-Fermi repeatability runs are not a list")
    _require(len(fixed["runs"]) in {0, FIXED_FERMI_REPEAT_COUNT}, "fixed-Fermi repeatability has an incomplete run set")
    for index, case in enumerate(fixed.get("runs", []), start=1):
        _validate_case_payload(
            f"fixed_fermi_{index}", case, CONTROL_FD_STEP, True, True, "none"
        )
        _require(
            case.get("control_parameters", {}).get("fermi_mode") == "fixed",
            f"fixed-Fermi run {index} is not fixed-mode",
        )
    _validate_fixed_fermi_control(fixed, cases)

    zero_doping = controls["zero_doping_diagnostic"]
    _require(zero_doping.get("diagnostic_only") is True, "zero-doping diagnostic policy is stale")
    _require(zero_doping.get("zero_potential_gate_required") is False, "zero-doping potential gate policy is stale")
    _require(zero_doping.get("fd_step") == CONTROL_FD_STEP, "zero-doping fd_step is stale")
    _require(zero_doping.get("well_doping_cm^-3") == 0.0, "zero-doping level is stale")
    _validate_case_payload(
        "zero_doping",
        zero_doping["case"],
        CONTROL_FD_STEP,
        True,
        True,
        "none",
    )
    _require(
        zero_doping["case"].get("control_parameters", {}).get("well_doping_cm^-3") == 0.0,
        "zero-doping case level is stale",
    )

    _require(
        interaction == _interaction_observables(cases),
        "candidate interaction observables are not producer-derived",
    )
    simulation_record = payload.get("simulation_record")
    _validate_simulation_execution_metadata(simulation_record)
    _require(
        simulation_record == _simulation_record(cases, refinement, controls),
        "candidate simulation record is not producer-derived",
    )
    _validate_approved_nominal(payload)
    expected_nominal = all(cases[label].get("passed") for label in CASE_LABELS) and not interaction["failures"]
    _require(row.get("nominal_cases_passed") is expected_nominal, "candidate nominal_cases_passed is stale")
    nominal_failures = [
        f"case {label}: {failure}"
        for label in CASE_LABELS
        for failure in cases[label].get("gate_failures", [])
    ]
    nominal_failures.extend(interaction["failures"])
    expected_blockers: list[str] = []
    expected_blockers.extend(
        f"case {label}: {failure}"
        for label in CASE_LABELS
        for failure in cases[label].get("gate_failures", [])
    )
    expected_blockers.extend(interaction["failures"])
    expected_blockers.append(f"eigenvector_finiteness: {EIGENVECTOR_EVIDENCE['reason']}")
    expected_blockers.extend(f"spatial refinement: {failure}" for failure in refinement["failures"])
    expected_blockers.extend(f"strain reference: {failure}" for failure in controls["strain_reference"]["failures"])
    expected_blockers.extend(f"zero mismatch: {failure}" for failure in controls["zero_mismatch"]["failures"])
    expected_blockers.extend(
        f"{name}: {failure}"
        for name in ("k_parallel", "alternate_mixing", "fixed_fermi_repeatability", "zero_doping_diagnostic")
        for failure in controls[name]["failures"]
    )
    _require(row.get("promotion_blockers") == expected_blockers, "candidate promotion_blockers are stale")
    expected_gates = {
        "nominal": not nominal_failures,
        "eigenvector_finiteness": EIGENVECTOR_EVIDENCE["status"] == "available",
        "spatial_refinement": not refinement["failures"] and refinement["status"] == "available",
        "strain_reference": controls["strain_reference"]["passed"],
        "zero_mismatch": controls["zero_mismatch"]["passed"],
        "k_parallel": controls["k_parallel"]["passed"],
        "alternate_mixing": controls["alternate_mixing"]["passed"],
        "fixed_fermi_repeatability": controls["fixed_fermi_repeatability"]["passed"],
        "zero_doping_diagnostic": controls["zero_doping_diagnostic"]["passed"],
    }
    _require(verdict.get("required_gates") == expected_gates, "candidate final gate summary is stale")
    _require(verdict.get("promotion_ready") is all(expected_gates.values()), "candidate final readiness is stale")
    _require(verdict.get("failures") == expected_blockers, "candidate final verdict failures are stale")
    expected_rejection_reason = None if verdict["promotion_ready"] else "; ".join(expected_blockers)
    _require(
        payload.get("expected_rejection_reason") == expected_rejection_reason,
        "candidate expected_rejection_reason is not producer-derived from failed controls",
    )


def run_contract_rejection_checks(payload: dict[str, Any]) -> None:
    validate_candidate_payload(payload)
    missing = deepcopy(payload)
    del missing["cases"]["C"]["raw_evidence"]
    try:
        validate_candidate_payload(missing)
    except AssertionError:
        pass
    else:
        raise AssertionError("candidate contract accepted missing raw evidence")

    positional = deepcopy(payload)
    positional["cases"]["C"]["selection_mode"] = "sorted_position"
    try:
        validate_candidate_payload(positional)
    except AssertionError:
        pass
    else:
        raise AssertionError("candidate contract accepted positional-only matching")

    promoted = deepcopy(payload)
    promoted["publication_row"]["physical_status"] = "physically_validated"
    try:
        validate_candidate_payload(promoted)
    except AssertionError:
        pass
    else:
        raise AssertionError("candidate contract accepted premature promotion")


def run_case(
    build_dir: Path,
    label: str,
    *,
    strain: bool | None = None,
    sp: bool | None = None,
    fd_step: int = FD_STEP,
    barrier_material: str = "GaAs",
    well_material: str = "InAs",
    timeout_seconds: int = CASE_TIMEOUT_SECONDS,
    well_doping_cm3: float = 5.0e18,
    num_kpar: int = NUM_KPAR,
    mixing_alpha: float = 0.3,
    diis_history: int = 7,
    fermi_mode: str = "charge_neutrality",
    fermi_level: float = 0.0,
    neutrality_mode: str = "charged",
) -> dict[str, Any]:
    if strain is None or sp is None:
        switches = CASE_SWITCHES[label]
        strain = switches["strain"]
        sp = switches["sp"]
    with tempfile.TemporaryDirectory(prefix=f"combined_strain_sp_{label}_{fd_step}_") as work:
        work_path = Path(work)
        config_path = work_path / "input.toml"
        config_path.write_text(
            render_config(
                strain,
                sp,
                fd_step=fd_step,
                barrier_material=barrier_material,
                well_material=well_material,
                well_doping_cm3=well_doping_cm3,
                num_kpar=num_kpar,
                mixing_alpha=mixing_alpha,
                diis_history=diis_history,
                fermi_mode=fermi_mode,
                fermi_level=fermi_level,
            ),
            encoding="utf-8",
        )
        return_code, output_dir = run_exe(
            str(build_dir), "bandStructure", str(config_path), str(work_path), timeout=timeout_seconds
        )
        policy = deepcopy(CASE_PROVENANCE["sp"]) if sp else {"mode": "not_applicable"}
        if sp:
            policy.update({
                "mixing_alpha": mixing_alpha,
                "diis_history": diis_history,
                "fermi_mode": fermi_mode,
                "fermi_level_configured_eV": fermi_level,
                "num_kpar": num_kpar,
                "well_doping_cm^-3": well_doping_cm3,
            })
        result = inspect_case(
            label,
            strain,
            sp,
            return_code,
            Path(output_dir),
            fd_step=fd_step,
            fermi_policy=policy,
            neutrality_mode=neutrality_mode,
        )
        result["control_parameters"] = {
            "fd_step": fd_step,
            "num_kpar": num_kpar,
            "mixing_alpha": mixing_alpha,
            "diis_history": diis_history,
            "fermi_mode": fermi_mode,
            "fermi_level_configured_eV": fermi_level,
            "well_doping_cm^-3": well_doping_cm3,
            "neutrality_mode": neutrality_mode,
        }
        return result


def _artifact_path(source_dir: Path) -> Path:
    return source_dir / ARTIFACT


def _write_json_atomically(path: Path, payload: dict[str, Any]) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary_path: Path | None = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="w",
            encoding="utf-8",
            dir=path.parent,
            prefix=f".{path.name}.",
            suffix=".tmp",
            delete=False,
        ) as handle:
            temporary_path = Path(handle.name)
            json.dump(payload, handle, indent=2, allow_nan=False)
            handle.write("\n")
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary_path, path)
    finally:
        if temporary_path is not None and temporary_path.exists():
            temporary_path.unlink()


def refresh_candidate_metadata(artifact_path: Path) -> None:
    original = json.loads(artifact_path.read_text(encoding="utf-8"))
    refinement_rungs = original["refinement"]["rungs"]
    base_rungs = {
        int(step): rung
        for step, rung in refinement_rungs.items()
        if int(step) in SPATIAL_LADDER
    }
    refinement = _refinement_evidence(
        base_rungs,
        refinement_rungs.get("401"),
    )
    payload = make_candidate_payload(
        original["cases"], refinement, original["controls"]
    )
    payload["verifier"]["source_dir"] = REPOSITORY_ROOT_TOKEN
    _require(payload["cases"] == original["cases"], "metadata refresh changed physical candidate evidence")
    _require(payload["controls"] == original["controls"], "metadata refresh changed control evidence")
    validate_candidate_payload(payload)
    _write_json_atomically(artifact_path, payload)


def run_ticket_03_control_suite(
    build_dir: Path,
    records: dict[str, dict[str, Any]],
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run the ticket-03 controls with the declared bounded timeout."""
    spatial_records_101: dict[str, dict[str, Any]] = {}
    for label in CASE_LABELS:
        spatial_records_101[label] = run_case(
            build_dir, label, fd_step=101, timeout_seconds=TICKET_03_CONTROL_TIMEOUT_SECONDS
        )
    rungs = {
        101: _spatial_rung(101, spatial_records_101),
        201: _spatial_rung(201, records),
    }
    refinement = _refinement_evidence(rungs)
    if refinement["additional_401"]["status"] == "required":
        spatial_records_401: dict[str, dict[str, Any]] = {}
        for label in CASE_LABELS:
            spatial_records_401[label] = run_case(
                build_dir, label, fd_step=401, timeout_seconds=TICKET_03_CONTROL_TIMEOUT_SECONDS
            )
        refinement = _refinement_evidence(rungs, _spatial_rung(401, spatial_records_401))

    zero_cases = {
        "sp_only": run_case(
            build_dir,
            "zero_mismatch_sp_only",
            strain=False,
            sp=True,
            fd_step=ZERO_MISMATCH_FD_STEP,
            barrier_material="GaAs",
            well_material="GaAs",
            timeout_seconds=TICKET_03_CONTROL_TIMEOUT_SECONDS,
        ),
        "combined": run_case(
            build_dir,
            "zero_mismatch_combined",
            strain=True,
            sp=True,
            fd_step=ZERO_MISMATCH_FD_STEP,
            barrier_material="GaAs",
            well_material="GaAs",
            timeout_seconds=TICKET_03_CONTROL_TIMEOUT_SECONDS,
        ),
    }
    controls = {
        "strain_reference": _strain_reference_control(records),
        "zero_mismatch": _zero_mismatch_control(zero_cases),
        **_ticket_04_not_run_controls(),
    }
    return refinement, controls


def run_ticket_03_controls(build_dir: Path, payload: dict[str, Any]) -> dict[str, Any]:
    """Reuse the approved nominal cases while running only ticket-03 controls."""
    _require(payload.get("schema") == SCHEMA, "nominal candidate schema is stale")
    _require(payload.get("fixture") == CASE_PROVENANCE, "nominal candidate fixture is stale")
    _require(payload.get("case_switches") == CASE_SWITCHES, "nominal candidate switches are stale")
    _validate_approved_nominal(payload)
    refinement, controls = run_ticket_03_control_suite(build_dir, payload["cases"])
    return make_candidate_payload(payload["cases"], refinement, controls)


def _repeatability_check(
    first: dict[str, Any],
    second: dict[str, Any],
    configured_fermi_level: float,
    primary_case: dict[str, Any],
) -> dict[str, Any]:
    failures = _control_case_failures("fixed-Fermi run 1", first)
    failures.extend(_control_case_failures("fixed-Fermi run 2", second))
    first_summary = first["raw_evidence"].get("convergence_summary")
    second_summary = second["raw_evidence"].get("convergence_summary")
    fermi_values = {
        "configured_eV": configured_fermi_level,
        "run_1_eV": None,
        "run_2_eV": None,
    }
    if isinstance(first_summary, dict):
        fermi_values["run_1_eV"] = first_summary.get("fermi_level")
    if isinstance(second_summary, dict):
        fermi_values["run_2_eV"] = second_summary.get("fermi_level")
    for name in ("run_1_eV", "run_2_eV"):
        value = fermi_values[name]
        if value is None or not np.isfinite(float(value)):
            failures.append(f"{name} did not recover a finite configured Fermi level")
        elif float(value) != configured_fermi_level:
            failures.append(
                f"{name} {float(value):.17g} differs from configured Fermi level "
                f"{configured_fermi_level:.17g}"
            )

    profile_delta = None
    charge_delta_relative = None
    target_delta_meV = {target: None for target in TARGET_LABELS}
    first_profile = first["raw_evidence"].get("final_profile")
    second_profile = second["raw_evidence"].get("final_profile")
    first_charge = first["raw_evidence"].get("sc_charge")
    second_charge = second["raw_evidence"].get("sc_charge")
    try:
        profile_delta = float(
            np.max(
                np.abs(
                    np.asarray(first_profile["potential_V"], dtype=float)
                    - np.asarray(second_profile["potential_V"], dtype=float)
                )
            )
        )
        charge_delta_relative = float(
            np.max(
                np.abs(
                    np.asarray(first_charge, dtype=float)[:, 1:]
                    - np.asarray(second_charge, dtype=float)[:, 1:]
                )
            )
            / max(1.0, float(np.max(np.abs(np.asarray(first_charge, dtype=float)[:, 1:]))) )
        )
    except (AttributeError, KeyError, TypeError, ValueError, IndexError, OverflowError):
        failures.append("fixed-Fermi runs have incomplete profile or charge evidence")

    for target in TARGET_LABELS:
        try:
            delta = abs(
                float(first["state_identity"][target]["energy_eV"])
                - float(second["state_identity"][target]["energy_eV"])
            ) * 1000.0
            if not np.isfinite(delta):
                raise ValueError
            target_delta_meV[target] = delta
            if delta > 1.0e-12:
                failures.append(f"fixed-Fermi {target} repeat differs by {delta:.6g} meV")
        except (KeyError, TypeError, ValueError, OverflowError):
            failures.append(f"fixed-Fermi {target} identity is incomplete")

    if profile_delta is not None and profile_delta > 1.0e-12:
        failures.append(f"fixed-Fermi potential repeat differs by {profile_delta:.6g} V")
    if charge_delta_relative is not None and charge_delta_relative > 1.0e-10:
        failures.append(
            f"fixed-Fermi charge repeat differs by {charge_delta_relative:.6g} relative"
        )
    if primary_case.get("passed") is not True:
        failures.append("primary combined case has no passing state identity for repeatability")
    return {
        "status": "available" if not failures else "rejected",
        "passed": not failures,
        "fermi_levels_eV": fermi_values,
        "potential_delta_V": profile_delta,
        "charge_delta_relative": charge_delta_relative,
        "target_delta_meV": target_delta_meV,
        "failures": failures,
    }


def _validate_fixed_fermi_control(
    fixed: dict[str, Any],
    cases: dict[str, dict[str, Any]],
) -> None:
    runs = fixed.get("runs")
    _require(isinstance(runs, list), "fixed-Fermi repeatability runs are not a list")
    _require(len(runs) in {0, FIXED_FERMI_REPEAT_COUNT}, "fixed-Fermi repeatability has an incomplete run set")
    _require(fixed.get("fd_step") == CONTROL_FD_STEP, "fixed-Fermi fd_step is stale")
    _require(fixed.get("num_kpar") == NUM_KPAR, "fixed-Fermi num_kpar is stale")
    repeatability = fixed.get("repeatability")
    _require(isinstance(repeatability, dict), "fixed-Fermi repeatability evidence is missing")

    primary_summary = cases["C"].get("raw_evidence", {}).get("convergence_summary")
    primary_fermi = None
    if _has_converged_finite_fermi(cases["C"]):
        primary_fermi = float(primary_summary["fermi_level"])

    if not runs:
        _require(
            primary_fermi is None,
            "fixed-Fermi repeatability was not run despite a converged primary Fermi level",
        )
        _require(
            fixed.get("configured_fermi_level_eV") is None,
            "not-run fixed-Fermi control reports a configured Fermi level",
        )
        _require(fixed.get("failures"), "not-run fixed-Fermi control is missing its rejection evidence")
        _require(
            repeatability == {
                "status": "not_run",
                "passed": False,
                "failures": fixed.get("failures"),
            },
            "not-run fixed-Fermi repeatability is not fail-closed",
        )
        return

    _require(primary_fermi is not None, "fixed-Fermi runs exist without a converged primary Fermi level")
    configured = fixed.get("configured_fermi_level_eV")
    _require(_finite_equal(configured, primary_fermi), "fixed-Fermi configured level is not producer-derived")
    for index, case in enumerate(runs, start=1):
        parameters = case.get("control_parameters", {})
        _require(parameters.get("fd_step") == CONTROL_FD_STEP, f"fixed-Fermi run {index} fd_step is stale")
        _require(parameters.get("num_kpar") == NUM_KPAR, f"fixed-Fermi run {index} num_kpar is stale")
        _require(parameters.get("fermi_mode") == "fixed", f"fixed-Fermi run {index} is not fixed-mode")
        _require(
            _finite_equal(parameters.get("fermi_level_configured_eV"), configured),
            f"fixed-Fermi run {index} configured level is stale",
        )
        policy = case["raw_evidence"].get("fermi_policy", {})
        _require(policy.get("fermi_mode") == "fixed", f"fixed-Fermi run {index} policy is not fixed-mode")
        _require(
            _finite_equal(policy.get("fermi_level_configured_eV"), configured),
            f"fixed-Fermi run {index} policy level is stale",
        )

    expected = _repeatability_check(runs[0], runs[1], float(configured), cases["C"])
    _require(repeatability == expected, "fixed-Fermi repeatability is not producer-derived")
    _require(fixed.get("failures") == expected["failures"], "fixed-Fermi failure evidence is not producer-derived")


def run_ticket_04_control_suite(
    build_dir: Path,
    payload: dict[str, Any],
) -> dict[str, Any]:
    """Run ticket-04 controls only, each under the fixed 60-second ceiling."""
    _validate_approved_nominal(payload)
    baseline_cases = payload["refinement"]["rungs"][str(CONTROL_FD_STEP)]["cases"]
    baseline_interaction = _control_interaction(baseline_cases, baseline_cases["C"])

    kpar_cases: dict[str, dict[str, Any]] = {}
    for num_kpar in KPARALLEL_LADDER:
        case = run_case(
            build_dir,
            f"kpar_{num_kpar}",
            strain=True,
            sp=True,
            fd_step=CONTROL_FD_STEP,
            num_kpar=num_kpar,
            timeout_seconds=TICKET_04_CONTROL_TIMEOUT_SECONDS,
        )
        interaction = _control_interaction(baseline_cases, case)
        case["interaction_observables"] = interaction
        kpar_cases[str(num_kpar)] = case

    comparison, kpar_failures = _ticket_04_k_parallel_comparison(baseline_cases, kpar_cases)
    k_parallel = {
        "status": "available" if not kpar_failures else "rejected",
        "passed": not kpar_failures,
        "control_timeout_seconds": TICKET_04_CONTROL_TIMEOUT_SECONDS,
        "fd_step": CONTROL_FD_STEP,
        "ladder": list(KPARALLEL_LADDER),
        "cases": kpar_cases,
        "comparison": comparison,
        "failures": kpar_failures,
    }

    alternate_case = run_case(
        build_dir,
        "alternate_mixing",
        strain=True,
        sp=True,
        fd_step=CONTROL_FD_STEP,
        mixing_alpha=ALTERNATE_MIXING_ALPHA,
        diis_history=ALTERNATE_DIIS_HISTORY,
        timeout_seconds=TICKET_04_CONTROL_TIMEOUT_SECONDS,
    )
    alternate_interaction = _control_interaction(baseline_cases, alternate_case)
    alternate_comparison = _interaction_delta(
        baseline_interaction,
        alternate_interaction,
        LAST_REFINEMENT_TOLERANCE_MEV,
    )
    alternate_failures = _control_case_failures("alternate mixing", alternate_case)
    alternate_failures.extend(alternate_comparison["failures"])
    alternate_mixing = {
        "status": "available" if not alternate_failures else "rejected",
        "passed": not alternate_failures,
        "fd_step": CONTROL_FD_STEP,
        "num_kpar": NUM_KPAR,
        "mixing_alpha": ALTERNATE_MIXING_ALPHA,
        "diis_history": ALTERNATE_DIIS_HISTORY,
        "case": alternate_case,
        "interaction_observables": alternate_interaction,
        "comparison": alternate_comparison,
        "failures": alternate_failures,
    }

    primary_summary = payload["cases"]["C"]["raw_evidence"].get("convergence_summary")
    primary_fermi = None
    if (
        payload["cases"]["C"].get("passed") is True
        and isinstance(primary_summary, dict)
        and primary_summary.get("converged") is True
        and np.isfinite(float(primary_summary.get("fermi_level")))
    ):
        primary_fermi = float(primary_summary["fermi_level"])

    fixed_failures: list[str] = []
    fixed_runs: list[dict[str, Any]] = []
    if primary_fermi is None:
        fixed_failures.append(
            "primary combined case has no converged finite Fermi level; fixed-Fermi repeats were not run"
        )
    else:
        for repeat in range(1, FIXED_FERMI_REPEAT_COUNT + 1):
            fixed_runs.append(
                run_case(
                    build_dir,
                    f"fixed_fermi_{repeat}",
                    strain=True,
                    sp=True,
                    fd_step=CONTROL_FD_STEP,
                    fermi_mode="fixed",
                    fermi_level=primary_fermi,
                    neutrality_mode="none",
                    timeout_seconds=TICKET_04_CONTROL_TIMEOUT_SECONDS,
                )
            )
        fixed_repeatability = _repeatability_check(
            fixed_runs[0], fixed_runs[1], primary_fermi, payload["cases"]["C"]
        )
        fixed_failures.extend(fixed_repeatability["failures"])
    if primary_fermi is None:
        fixed_repeatability = {
            "status": "not_run",
            "passed": False,
            "failures": list(fixed_failures),
        }
    fixed_fermi = {
        "status": "available" if not fixed_failures else "rejected" if fixed_runs else "not_run",
        "passed": not fixed_failures,
        "fd_step": CONTROL_FD_STEP,
        "num_kpar": NUM_KPAR,
        "repeat_count": FIXED_FERMI_REPEAT_COUNT,
        "configured_fermi_level_eV": primary_fermi,
        "runs": fixed_runs,
        "repeatability": fixed_repeatability,
        "failures": fixed_failures,
    }

    zero_case = run_case(
        build_dir,
        "zero_doping",
        strain=True,
        sp=True,
        fd_step=CONTROL_FD_STEP,
        well_doping_cm3=0.0,
        neutrality_mode="none",
        timeout_seconds=TICKET_04_CONTROL_TIMEOUT_SECONDS,
    )
    zero_failures = _control_case_failures("zero-doping diagnostic", zero_case)
    zero_raw = zero_case["raw_evidence"]
    zero_potential = None
    try:
        zero_potential = float(
            np.max(np.abs(np.asarray(zero_raw["final_profile"]["potential_V"], dtype=float)))
        )
    except (AttributeError, KeyError, TypeError, ValueError, OverflowError):
        if zero_case.get("passed") is True:
            zero_failures.append("zero-doping diagnostic potential profile is incomplete")
    zero_doping = {
        "status": "available" if not zero_failures else "rejected",
        "passed": not zero_failures,
        "diagnostic_only": True,
        "zero_potential_gate_required": False,
        "fd_step": CONTROL_FD_STEP,
        "num_kpar": NUM_KPAR,
        "well_doping_cm^-3": 0.0,
        "case": zero_case,
        "max_abs_potential_V": zero_potential,
        "failures": zero_failures,
    }
    return {
        "k_parallel": k_parallel,
        "alternate_mixing": alternate_mixing,
        "fixed_fermi_repeatability": fixed_fermi,
        "zero_doping_diagnostic": zero_doping,
    }


def main() -> int:
    if len(sys.argv) not in (3, 4):
        print(f"Usage: {sys.argv[0]} <build_dir> <source_dir> [--validate-only|--refresh-metadata|--spatial-physical-controls|--ticket-04-controls]")
        return 2
    build_dir = Path(sys.argv[1]).resolve()
    source_dir = Path(sys.argv[2]).resolve()
    artifact_path = _artifact_path(source_dir)
    if len(sys.argv) == 4:
        if sys.argv[3] not in {"--validate-only", "--refresh-metadata", "--spatial-physical-controls", "--ticket-04-controls"}:
            print(f"unknown option: {sys.argv[3]}")
            return 2
        if sys.argv[3] == "--refresh-metadata":
            refresh_candidate_metadata(artifact_path)
            print(f"PASS: refreshed metadata in {artifact_path}")
            return 0
        if sys.argv[3] == "--spatial-physical-controls":
            if not (build_dir / "src" / "bandStructure").is_file():
                print(f"FAIL: missing bandStructure executable under {build_dir / 'src'}")
                return 1
            payload = json.loads(artifact_path.read_text(encoding="utf-8"))
            updated = run_ticket_03_controls(build_dir, payload)
            run_contract_rejection_checks(updated)
            _write_json_atomically(artifact_path, updated)
            print(f"PASS: wrote ticket-03 spatial/physical controls to {artifact_path}")
            return 0
        if sys.argv[3] == "--ticket-04-controls":
            if not (build_dir / "src" / "bandStructure").is_file():
                print(f"FAIL: missing bandStructure executable under {build_dir / 'src'}")
                return 1
            payload = json.loads(artifact_path.read_text(encoding="utf-8"))
            ticket04 = run_ticket_04_control_suite(build_dir, payload)
            controls = {
                **payload["controls"],
                **ticket04,
            }
            updated = make_candidate_payload(payload["cases"], payload["refinement"], controls)
            run_contract_rejection_checks(updated)
            _write_json_atomically(artifact_path, updated)
            print(f"PASS: wrote ticket-04 numerical controls to {artifact_path}")
            print(f"  final verdict: {updated['status']}")
            return 0
        payload = json.loads(artifact_path.read_text(encoding="utf-8"))
        run_contract_rejection_checks(payload)
        print(f"PASS: validated {artifact_path}")
        return 0

    if not (build_dir / "src" / "bandStructure").is_file():
        print(f"FAIL: missing bandStructure executable under {build_dir / 'src'}")
        return 1

    records: dict[str, dict[str, Any]] = {}
    print("Combined strain/SP nominal candidate: InAs/GaAs QW, U/S/P/C, fd_step=201")
    for label in CASE_LABELS:
        print(f"  running case {label} (strain={CASE_SWITCHES[label]['strain']}, sp={CASE_SWITCHES[label]['sp']})")
        records[label] = run_case(build_dir, label)
        result = "PASS" if records[label]["passed"] else "EXPECTED_REJECTION"
        print(f"    {result}: {records[label]['gate_failures'] or 'nominal gates passed'}")

    refinement, controls = run_ticket_03_control_suite(build_dir, records)
    provisional = make_candidate_payload(records, refinement, controls)
    controls = {**controls, **run_ticket_04_control_suite(build_dir, provisional)}
    payload = make_candidate_payload(records, refinement, controls)
    run_contract_rejection_checks(payload)
    _write_json_atomically(artifact_path, payload)
    print(f"  candidate artifact: {artifact_path}")
    print(f"  publication status: {payload['status']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
