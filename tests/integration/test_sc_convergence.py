#!/usr/bin/env python3
"""Evidence gates for the certified GaAs/AlAs QW SP baseline (U7)."""

import argparse
import os
import re
import sys
import tempfile
import tomllib
from pathlib import Path

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from convergence_helpers import make_convergence_report, write_convergence_json
from star_helpers import run_executable_capture, trapz_fn


# COVERAGE: observable=charge_neutrality geometry=QW material=GaAs/AlAs tier=convergence_sc
# COVERAGE: observable=poisson_residual geometry=QW material=GaAs/AlAs tier=convergence_sc
# COVERAGE: observable=fermi_level geometry=QW material=GaAs/AlAs tier=convergence_sc
# COVERAGE: observable=subband_shift geometry=QW material=GaAs/AlAs tier=convergence_sc

DOMAIN_WIDTH = 300.0
NUM_VB = 8
NUM_CB = 4
EXPECTED_EIGEN_COUNT = NUM_VB + NUM_CB
E_CHARGE = 1.602176634e-19
E0_NM = 8.854187817e-21
CM3_TO_NM3 = 1.0e-21
POISSON_RESIDUAL_TOL = 1.0e-4
SUMMARY_COLUMNS = 4
PHI_COLUMNS = 4
CHARGE_COLUMNS = 3
RUNTIME_OUTPUT = Path("tests/integration/convergence_results/sc_convergence.json")
PUBLISHED_OUTPUT = Path("docs/lecture/evidence/sc-convergence.json")
PUBLISHED_SCHEMA = "strain-sp-evidence-v1"
CASE_TIMEOUT_SECONDS = 1200
DIRECT_SIMULATION_CASES = 10
RESOURCE_BUDGET = {
    "per_case_timeout_seconds": CASE_TIMEOUT_SECONDS,
    "direct_simulation_cases": DIRECT_SIMULATION_CASES,
    "maximum_solver_wall_seconds": CASE_TIMEOUT_SECONDS * DIRECT_SIMULATION_CASES,
}
ARTIFACT_FORMATS = {
    "sc_summary.dat": {
        "columns": ["converged_flag", "iterations", "delta_phi", "fermi_level_eV"],
        "header": "# converged  iterations  |dPhi|  fermi_level(eV)",
    },
    "sc_phi.dat": {
        "columns": ["z_A", "phi_V", "epsilon_r", "doping_cm^-3"],
        "header": "# z(A) phi(V) epsilon_r doping(cm^-3)",
    },
    "sc_charge.dat": {
        "columns": ["z_A", "n_e_cm^-3", "n_h_cm^-3"],
        "header": "# z(A) n_e(cm^-3) n_h(cm^-3)",
    },
}
ROW_METADATA = {
    "SP-QW-CHARGE-NEUTRAL": {
        "route": "sp",
        "fixture": "GaAs/AlAs doped QW charge-neutrality baseline",
        "confinement": "QW",
        "material_system": "GaAs/AlAs",
        "mismatch_sign": "not_applicable",
        "target_identity": "CB1, Fermi level, integrated charge, and potential profile",
        "backend": "DENSE-LAPACK",
        "representation": "8N x 8N dense plus raw profiles",
        "reference": "charge conservation and independently recomputed Poisson residual",
        "tolerance": "|dPhi| < 1e-8; neutrality < 1%; relative Poisson residual < 1e-4",
        "convergence": "fd steps 51/81/101 and zero-doping flat-band control must pass; non-monotonic diagnostics retained",
        "artifacts": [PUBLISHED_OUTPUT.as_posix()],
        "evidence_tier": "physically_validated",
        "numerical_status": "numerically_certified",
        "physical_status": "physically_validated",
        "source_verifier": "tests/integration/test_sc_convergence.py",
        "notes": "This is the only physically validated SP row; raw sc_phi.dat and sc_charge.dat are mandatory evidence.",
        "provenance": {
            "temperature_K": 300.0,
            "fd_steps": [51, 81, 101],
            "num_kpar": 41,
            "kpar_max_nm^-1": 0.2,
            "boundary_condition": {"type": "DD", "left_V": 0.0, "right_V": 0.0},
            "materials": [
                {"name": "AlAs", "z_min_A": -150.0, "z_max_A": 150.0},
                {"name": "GaAs", "z_min_A": -50.0, "z_max_A": 50.0},
            ],
            "doping_cm^-3": [
                {"region": "background", "ND": 0.0, "NA": 0.0},
                {"region": "well", "ND": 5.0e18, "NA": 0.0},
            ],
        },
        "gates": [
            "explicit converged flag",
            "potential-update tolerance",
            "finite complete eigenpairs",
            "finite sc_phi.dat and sc_charge.dat",
            "exact zero Dirichlet boundaries",
            "integrated charge neutrality",
            "independent Poisson residual",
            "zero-doping flat-band control",
            "grid refinement diagnostics",
        ],
    },
    "SP-QW-FIXED-FERMI": {
        "route": "sp",
        "fixture": "GaAs/AlAs fixed-Fermi repeatability control",
        "confinement": "QW",
        "material_system": "GaAs/AlAs",
        "mismatch_sign": "not_applicable",
        "target_identity": "configured Fermi level and reproduced CB1/potential/charge",
        "backend": "DENSE-LAPACK",
        "representation": "8N x 8N dense plus raw profiles",
        "reference": "fixed-Fermi policy and independent rerun repeatability",
        "tolerance": "configured Fermi level exact; CB1/potential/charge repeatability within recorded precision",
        "convergence": "two independent fixed-Fermi runs must converge and reproduce the configured control",
        "artifacts": [PUBLISHED_OUTPUT.as_posix()],
        "evidence_tier": "numerically_certified",
        "numerical_status": "numerically_certified",
        "physical_status": "benchmark_only",
        "source_verifier": "tests/integration/test_sc_convergence.py",
        "notes": "Control row only; it does not upgrade the physical validation tier above the charge-neutrality baseline.",
        "provenance": {
            "temperature_K": 300.0,
            "fd_step": 101,
            "num_kpar": 41,
            "fermi_mode": "fixed",
            "configured_fermi_level_eV": 0.75,
            "boundary_condition": {"type": "DD", "left_V": 0.0, "right_V": 0.0},
        },
        "gates": [
            "explicit converged flag",
            "configured Fermi level reproduced exactly",
            "finite complete eigenpairs",
            "finite sc_phi.dat and sc_charge.dat",
            "independent rerun repeatability",
        ],
    },
    "SP-QW-KPAR-GRID": {
        "route": "sp",
        "fixture": "GaAs/AlAs k_parallel and alternate-mixing controls",
        "confinement": "QW",
        "material_system": "GaAs/AlAs",
        "mismatch_sign": "not_applicable",
        "target_identity": "Fermi level, CB1, charge integral, Poisson residual, and alternate-mixing control",
        "backend": "DENSE-LAPACK",
        "representation": "8N x 8N dense plus raw profiles",
        "reference": "k_parallel refinement and conservation contract",
        "tolerance": "per-case gates pass; variation is retained as diagnostic uncertainty only",
        "convergence": "num_kpar=21/41/81 and alternate mixing must pass without requiring monotonic refinement",
        "artifacts": [PUBLISHED_OUTPUT.as_posix()],
        "evidence_tier": "numerically_certified",
        "numerical_status": "numerically_certified",
        "physical_status": "benchmark_only",
        "source_verifier": "tests/integration/test_sc_convergence.py",
        "notes": "Control row only; non-monotonicity is uncertainty metadata, never an acceptance gate.",
        "provenance": {
            "temperature_K": 300.0,
            "fd_step": 81,
            "num_kpar_sweep": [21, 41, 81],
            "alternate_mixing": {"mixing_alpha": 0.2, "diis_history": 5},
            "boundary_condition": {"type": "DD", "left_V": 0.0, "right_V": 0.0},
        },
        "gates": [
            "per-case convergence and conservation",
            "finite complete eigenpairs",
            "finite sc_phi.dat and sc_charge.dat",
            "k_parallel refinement uncertainty recorded",
            "alternate mixing control passes",
            "non-monotonicity is diagnostic only",
        ],
    },
}

SC_TEMPLATE = """confinement = "qw"
FDorder = 2
fd_step = {fdstep}

[wave_vector]
mode = "k0"
max = 0.0
nsteps = 1

[bands]
num_cb = 4
num_vb = 8

[[material]]
name = "AlAs"
z_min = -150
z_max = 150

[[material]]
name = "GaAs"
z_min = -50
z_max = 50

which_band = 0
band_idx = 1

{sc_section}

{doping_section}
"""

DOPING = """[[doping]]
ND = 0.0
NA = 0.0

[[doping]]
ND = 5.0e18
NA = 0.0
"""

ZERO_DOPING = """[[doping]]
ND = 0.0
NA = 0.0

[[doping]]
ND = 0.0
NA = 0.0
"""


def sc_section(num_kpar=41, alpha=0.3, diis=7, mode="charge_neutrality", fermi=0.0):
    return f"""[sc]
max_iterations = 100
tolerance = 1.0e-8
mixing_alpha = {alpha}
diis_history = {diis}
temperature = 300.0
fermi_mode = "{mode}"
fermi_level = {fermi}
num_kpar = {num_kpar}
kpar_max = 0.2
bc_type = "DD"
bc_left = 0.0
bc_right = 0.0
"""


def render_config(fdstep=101, sc=None, doping=DOPING):
    return SC_TEMPLATE.format(
        fdstep=fdstep,
        sc_section="" if sc is None else sc,
        doping_section=doping,
    )


def read_artifact(path, label):
    if not os.path.isfile(path):
        return None, None, f"missing {label}"
    try:
        with open(path) as stream:
            lines = [line.rstrip("\n") for line in stream]
    except OSError as exc:
        return None, None, f"malformed {label}: {exc}"
    if not lines:
        return None, None, f"empty {label}"
    expected_header = ARTIFACT_FORMATS[label]["header"]
    header = lines[0].strip()
    if header != expected_header:
        return None, None, (
            f"{label} header mismatch: expected {expected_header!r}, got {header!r}"
        )
    data_lines = [line for line in lines[1:] if line.strip() and not line.lstrip().startswith("#")]
    return header, data_lines, None


def load_table(path, columns, label):
    _, data_lines, artifact_error = read_artifact(path, label)
    if artifact_error is not None:
        return None, artifact_error
    rows = []
    for line in data_lines:
        parts = line.split()
        if len(parts) != columns:
            return None, f"{label} expected {columns} columns, got {len(parts)}"
        try:
            rows.append([float(value) for value in parts])
        except ValueError as exc:
            return None, f"malformed {label}: {exc}"
    if not rows:
        return None, f"missing {label} data rows"
    data = np.asarray(rows, dtype=float)
    if data.ndim == 1:
        data = data.reshape(1, -1)
    if not np.all(np.isfinite(data)):
        return None, f"non-finite {label}"
    return data, None


def parse_summary(path):
    _, data_lines, artifact_error = read_artifact(path, "sc_summary.dat")
    if artifact_error is not None:
        return None, artifact_error
    if len(data_lines) != 1:
        return None, f"sc_summary.dat expected 1 data row, got {len(data_lines)}"
    parts = data_lines[0].split()
    if len(parts) != SUMMARY_COLUMNS:
        return None, f"sc_summary.dat expected {SUMMARY_COLUMNS} columns, got {len(parts)}"
    if parts[0] not in {"T", "F"}:
        return None, f"sc_summary.dat invalid converged flag {parts[0]!r}"
    try:
        iterations = int(parts[1])
        values = np.array([float(parts[2]), float(parts[3])])
    except ValueError as exc:
        return None, f"malformed sc_summary.dat: {exc}"
    if iterations < 0:
        return None, "sc_summary.dat has negative iteration count"
    if not np.all(np.isfinite(values)):
        return None, "non-finite sc_summary.dat"
    return {
        "converged": parts[0] == "T",
        "iterations": iterations,
        "dphi": values[0],
        "fermi_level": values[1],
    }, None


def parse_eigen_case(path, expected_count=EXPECTED_EIGEN_COUNT):
    if not os.path.isfile(path):
        return None, "missing eigenvalues.dat"
    try:
        eigen = []
        with open(path) as stream:
            for line_number, line in enumerate(stream, start=1):
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                parts = line.split()
                if len(parts) < 2:
                    return None, f"eigenvalues.dat row {line_number} has no eigenvalues"
                try:
                    values = [float(value) for value in parts]
                except ValueError as exc:
                    return None, f"malformed eigenvalues.dat row {line_number}: {exc}"
                eigen.append((values[0], values[1:]))
    except OSError as exc:
        return None, f"malformed eigenvalues.dat: {exc}"
    if not eigen:
        return None, "missing eigenvalues.dat data rows"
    if len(eigen) != 1:
        return None, f"eigenvalues.dat expected exactly one k=0 row, got {len(eigen)}"
    first_row = eigen[0]
    if len(first_row) != 2 or len(first_row[1]) != expected_count:
        count = len(first_row[1]) if len(first_row) == 2 else 0
        return None, f"eigenvalues.dat expected {expected_count} eigenpairs, got {count}"
    if not np.isfinite(first_row[0]) or abs(first_row[0]) > 1.0e-12:
        return None, f"eigenvalues.dat expected k=0, got {first_row[0]!r}"
    if not np.all(np.isfinite(first_row[1])):
        return None, "non-finite eigenvalues.dat"
    return eigen, None


def run_parser_rejection_checks():
    """Keep malformed extra SP rows from silently becoming accepted evidence."""
    row = "0.0 " + " ".join(str(index) for index in range(EXPECTED_EIGEN_COUNT))
    with tempfile.TemporaryDirectory(prefix="sc_parser_checks_") as work:
        eigen_path = os.path.join(work, "eigenvalues.dat")
        with open(eigen_path, "w") as stream:
            stream.write(row + "\n")
            stream.write(row + "\n")
        parsed, error = parse_eigen_case(eigen_path)
        if parsed is not None or error is None or "exactly one k=0 row" not in error:
            raise AssertionError("SP parser accepted a trailing eigenvalue row")

        with open(eigen_path, "w") as stream:
            stream.write(row + "\n0.1\n")
        parsed, error = parse_eigen_case(eigen_path)
        if parsed is not None or error is None or "has no eigenvalues" not in error:
            raise AssertionError("SP parser accepted a malformed trailing row")


def parse_fermi_policy(config_text):
    mode_match = re.search(r'^\s*fermi_mode\s*=\s*"([^"]+)"', config_text, re.MULTILINE)
    level_match = re.search(r'^\s*fermi_level\s*=\s*([^\s#]+)', config_text, re.MULTILINE)
    configured_level = None if level_match is None else float(level_match.group(1))
    return {
        "mode": "not_applicable" if mode_match is None else mode_match.group(1),
        "configured_fermi_level_eV": configured_level,
    }


def parse_case(output_dir, fermi_policy=None):
    output_path = Path(output_dir)
    artifact_errors = []
    summary, summary_error = parse_summary(output_path / "sc_summary.dat")
    if summary_error is not None:
        artifact_errors.append(summary_error)
    charge, charge_error = load_table(output_path / "sc_charge.dat", CHARGE_COLUMNS, "sc_charge.dat")
    if charge_error is not None:
        artifact_errors.append(charge_error)
    phi, phi_error = load_table(output_path / "sc_phi.dat", PHI_COLUMNS, "sc_phi.dat")
    if phi_error is not None:
        artifact_errors.append(phi_error)
    eigen, eigen_error = parse_eigen_case(output_path / "eigenvalues.dat")
    if eigen_error is not None:
        artifact_errors.append(eigen_error)
    cb1 = None if eigen is None else float(eigen[0][1][NUM_VB])
    return {
        "summary": summary,
        "charge": charge,
        "phi": phi,
        "eigenpairs": eigen,
        "cb1": cb1,
        "eigen_finite": eigen is not None,
        "eigen_count": 0 if eigen is None else len(eigen[0][1]),
        "artifact_errors": artifact_errors,
        "artifact_contract": ARTIFACT_FORMATS,
        "fermi_policy": fermi_policy or {"mode": "unknown", "configured_fermi_level_eV": None},
    }


def print_sc_trace(config_text, result):
    """Keep only solver iteration records and numeric settings before cleanup."""
    cfg = tomllib.loads(config_text)
    settings = {"fd_step": cfg["fd_step"]}
    for key in ("max_iterations", "tolerance", "mixing_alpha", "diis_history", "temperature",
                "fermi_level", "num_kpar", "kpar_max", "bc_left", "bc_right"):
        settings[key] = cfg["sc"][key]
    for i, region in enumerate(cfg.get("doping", [])):
        settings[f"ND{i}"] = region["ND"]
        settings[f"NA{i}"] = region["NA"]
    for key in ("OMP_NUM_THREADS", "OMP_THREAD_LIMIT", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
        value = os.getenv(key, "")
        if value.isdecimal():
            settings[key] = value
    print(f"BEGIN SC trace rc={result.returncode}", *(
        f"{key}={value}" for key, value in settings.items()
    ))
    number = r"[-+0-9.Ee*]+"
    record = re.compile(
        rf"\s*iter:\s*\d+\s+\|dPhi\|:\s*{number}\s+mu:\s*{number}\s+max\|rho\|:\s*{number}\s*"
    )
    for line in result.stdout.splitlines():
        if record.fullmatch(line):
            print(line)
    print("END SC trace", flush=True)


def run_case(build_dir, config_text):
    with tempfile.TemporaryDirectory(prefix="sc_contract_") as work:
        config_path = os.path.join(work, "input.toml")
        with open(config_path, "w") as stream:
            stream.write(config_text)
        result, output_dir = run_executable_capture(
            os.path.abspath(os.path.join(build_dir, "src", "bandStructure")),
            config_path, work, timeout=CASE_TIMEOUT_SECONDS
        )
        if result.returncode != 0:
            case = {"error": f"bandStructure returned {result.returncode}"}
        else:
            case = parse_case(output_dir, parse_fermi_policy(config_text))
        if "[sc]" in config_text:
            summary = case.get("summary")
            if not summary or not summary["converged"] or summary["dphi"] >= 1.0e-8:
                print_sc_trace(config_text, result)
        return case


def assess(case, neutrality_mode="charged", expected_points=None, tolerance=1.0e-8):
    failures = list(case.get("artifact_errors", ()))
    summary = case.get("summary")
    charge = case.get("charge")
    phi = case.get("phi")
    if case.get("error"):
        failures.append(case["error"])
    if summary is not None and not summary["converged"]:
        failures.append("SC loop did not converge")
    elif summary is not None and summary["dphi"] >= tolerance:
        failures.append(f"potential update {summary['dphi']:.3e} >= tolerance {tolerance:.1e}")
    if charge is None or phi is None:
        return {"passed": False, "failures": failures, "poisson_residual": None}
    if charge.shape[0] != phi.shape[0]:
        failures.append("non-finite or mismatched SC artifacts")
        return {"passed": False, "failures": failures, "poisson_residual": None}
    if expected_points is not None and charge.shape[0] != expected_points:
        failures.append(f"expected {expected_points} profile points, got {charge.shape[0]}")

    z = phi[:, 0]
    potential = phi[:, 1]
    epsilon = phi[:, 2]
    doping = phi[:, 3]
    ne = charge[:, 1]
    nh = charge[:, 2]
    if not np.allclose(z, charge[:, 0], rtol=0.0, atol=1.0e-10):
        failures.append("charge and potential grids differ")

    net_carrier = trapz_fn(ne - nh, z * 1.0e-8)
    doping_integral = trapz_fn(doping, z * 1.0e-8)
    neutrality_error = abs(net_carrier - doping_integral)
    if neutrality_mode == "charged":
        neutrality_metric = neutrality_error / max(abs(doping_integral), 1.0)
        if neutrality_metric >= 0.01:
            failures.append(f"charge neutrality error {neutrality_metric:.3e} >= 1%")
    elif neutrality_mode == "zero":
        neutrality_metric = neutrality_error
        if neutrality_error >= 1.0e6:
            failures.append(f"zero-doping charge residual {neutrality_error:.3e} cm^-2")
    else:
        neutrality_metric = neutrality_error

    poisson_evidence = None
    if len(z) < 3 or not np.all(np.diff(z) > 0.0):
        failures.append("invalid spatial grid")
        poisson_metric = float("inf")
    else:
        dz_nm = (z[1] - z[0]) * 0.1
        eps_plus = 0.5 * (epsilon[1:-1] + epsilon[2:])
        eps_minus = 0.5 * (epsilon[1:-1] + epsilon[:-2])
        lhs = (eps_plus * (potential[2:] - potential[1:-1]) -
               eps_minus * (potential[1:-1] - potential[:-2])) / dz_nm**2
        rho = E_CHARGE * (nh - ne + doping) * CM3_TO_NM3
        rhs = -rho[1:-1] / E0_NM
        poisson_abs = float(np.max(np.abs(lhs - rhs)))
        rhs_scale = float(np.max(np.abs(rhs)))
        poisson_metric = poisson_abs if rhs_scale < 1.0e-10 else poisson_abs / rhs_scale
        poisson_evidence = {
            "z_A": z[1:-1].tolist(),
            "lhs": lhs.tolist(),
            "rhs": rhs.tolist(),
            "residual": (lhs - rhs).tolist(),
            "absolute_max": poisson_abs,
            "rhs_scale": rhs_scale,
            "relative": poisson_metric,
        }
        poisson_tol = 1.0e-10 if rhs_scale < 1.0e-10 else POISSON_RESIDUAL_TOL
        if poisson_metric >= poisson_tol:
            failures.append(f"Poisson residual {poisson_metric:.3e} >= {POISSON_RESIDUAL_TOL:.1e}")
        if abs(potential[0]) >= 1.0e-10 or abs(potential[-1]) >= 1.0e-10:
            failures.append("DD boundary values are not zero")

    return {
        "passed": not failures,
        "failures": failures,
        "charge_integral_cm2": float(net_carrier),
        "doping_integral_cm2": float(doping_integral),
        "neutrality_metric": float(neutrality_metric),
        "poisson_residual_relative": poisson_metric,
        "poisson_residual": poisson_evidence,
        "fermi_level_eV": None if summary is None or summary.get("invalid") else summary["fermi_level"],
        "dphi": None if summary is None or summary.get("invalid") else summary["dphi"],
        "iterations": None if summary is None or summary.get("invalid") else summary["iterations"],
    }


def serialize_case_evidence(case, checks=None):
    """Convert all final SP evidence to JSON-native values before cleanup."""
    phi = case.get("phi")
    charge = case.get("charge")
    eigenpairs = case.get("eigenpairs") or []
    evidence = {
        "fermi_policy": case.get("fermi_policy"),
        "convergence_summary": case.get("summary"),
        "eigenpair_evidence": {
            "k_point_count": len(eigenpairs),
            "eigenpair_count": 0 if not eigenpairs else len(eigenpairs[0][1]),
            "target": "CB1",
            "target_index_zero_based": NUM_VB,
            "k_points": [float(row[0]) for row in eigenpairs],
            "eigenvalues_eV": [list(map(float, row[1])) for row in eigenpairs],
        },
        "sc_phi": None if phi is None else phi.tolist(),
        "sc_charge": None if charge is None else charge.tolist(),
    }
    if phi is not None and charge is not None and phi.shape[0] == charge.shape[0]:
        evidence["final_profile"] = {
            "z_A": phi[:, 0].tolist(),
            "potential_V": phi[:, 1].tolist(),
            "epsilon_r": phi[:, 2].tolist(),
            "doping_cm^-3": phi[:, 3].tolist(),
            "n_e_cm^-3": charge[:, 1].tolist(),
            "n_h_cm^-3": charge[:, 2].tolist(),
        }
        evidence["poisson_inputs"] = {
            "z_A": phi[:, 0].tolist(),
            "potential_V": phi[:, 1].tolist(),
            "epsilon_r": phi[:, 2].tolist(),
            "doping_cm^-3": phi[:, 3].tolist(),
            "n_e_cm^-3": charge[:, 1].tolist(),
            "n_h_cm^-3": charge[:, 2].tolist(),
            "equation": "div(epsilon grad(phi)) = -rho / epsilon_0",
        }
    else:
        evidence["final_profile"] = None
        evidence["poisson_inputs"] = None
    evidence["poisson_residual"] = None if checks is None else checks.get("poisson_residual")
    return evidence


def case_record(case, gate, expected_points=None):
    neutrality_mode = "zero" if gate == "zero_doping" else "charged"
    checks = assess(case, neutrality_mode=neutrality_mode, expected_points=expected_points)
    if case.get("cb1") is None or not np.isfinite(case["cb1"]):
        checks["passed"] = False
        checks.setdefault("failures", []).append("missing or non-finite CB1")
    if not case.get("eigen_finite") or case.get("eigen_count", 0) != EXPECTED_EIGEN_COUNT:
        checks["passed"] = False
        checks.setdefault("failures", []).append("incomplete or non-finite eigenvalue record")
    return {
        "gate": gate,
        "cb1_eV": case.get("cb1"),
        "summary": case.get("summary"),
        "checks": checks,
        "artifacts": case.get("artifact_contract", ARTIFACT_FORMATS),
        "raw_evidence": serialize_case_evidence(case, checks),
    }


def published_row(row_id, payload, checks, evidence, publishable):
    if publishable:
        evidence_tier = payload["evidence_tier"]
        numerical_status = payload["numerical_status"]
        physical_status = payload["physical_status"]
    else:
        evidence_tier = "expected_rejection"
        numerical_status = "expected_rejection"
        physical_status = "expected_rejection"
    return {
        "id": row_id,
        "route": payload["route"],
        "fixture": payload["fixture"],
        "confinement": payload["confinement"],
        "material_system": payload["material_system"],
        "mismatch_sign": payload["mismatch_sign"],
        "target_identity": payload["target_identity"],
        "backend": payload["backend"],
        "representation": payload["representation"],
        "reference": payload["reference"],
        "tolerance": payload["tolerance"],
        "convergence": payload["convergence"],
        "artifacts": payload["artifacts"],
        "evidence_tier": evidence_tier,
        "numerical_status": numerical_status,
        "physical_status": physical_status,
        "source_verifier": payload["source_verifier"],
        "notes": payload["notes"],
        "artifact_contract": ARTIFACT_FORMATS,
        "provenance": payload["provenance"],
        "gates": payload["gates"],
        "checks": checks,
        "evidence": evidence,
        "publishable": publishable,
    }


def compare_refinement(records, baseline_key):
    values = {}
    for name, record in records.items():
        checks = record["checks"]
        values[name] = {
            "fermi_level_eV": checks.get("fermi_level_eV"),
            "charge_integral_cm2": checks.get("charge_integral_cm2"),
            "cb1_eV": record.get("cb1_eV"),
        }
    if any(value[key] is None or not np.isfinite(value[key])
           for value in values.values()
           for key in ("fermi_level_eV", "charge_integral_cm2", "cb1_eV")):
        return {"status": "invalid", "case_gates_passed": False,
                "failures": ["non-finite refinement observable"]}
    failures = [
        name for name, record in records.items()
        if not record["checks"].get("passed")
    ]
    if failures:
        return {"status": "invalid", "case_gates_passed": False,
                "failures": [f"failed case: {name}" for name in failures], "values": values}

    uncertainty = {}
    deltas = {}
    baseline = values[baseline_key]
    for key in ("fermi_level_eV", "charge_integral_cm2", "cb1_eV"):
        series = [value[key] for value in values.values()]
        uncertainty[key] = float(max(series) - min(series))
        deltas[key] = {name: float(value[key] - baseline[key]) for name, value in values.items()}
    return {
        "status": "diagnostic",
        "case_gates_passed": True,
        "baseline": baseline_key,
        "values": values,
        "delta_from_baseline": deltas,
        "uncertainty_range": uncertainty,
        "monotonicity_is_diagnostic": True,
    }


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("build_dir", type=os.path.abspath)
    parser.add_argument("source_dir", type=os.path.abspath)
    parser.add_argument("--publish", action="store_true",
                        help="write evidence to the source tree instead of the build tree")
    args = parser.parse_args(argv)
    root = Path(args.source_dir if args.publish else args.build_dir)
    if not args.publish and root.resolve() == Path(args.source_dir).resolve():
        parser.error("use a separate build directory or explicitly request --publish")
    args.runtime_output = root / RUNTIME_OUTPUT
    args.certificate_output = root / PUBLISHED_OUTPUT
    return args


def main():
    args = parse_args()
    build_dir, source_dir = args.build_dir, args.source_dir
    print("SC QW certification: GaAs/AlAs, DD boundaries, 300 K")
    run_parser_rejection_checks()

    flat = run_case(build_dir, render_config(sc=None))
    flat_cb1 = flat.get("cb1")
    if (flat_cb1 is None or not np.isfinite(flat_cb1) or
            not flat.get("eigen_finite") or flat.get("eigen_count", 0) != EXPECTED_EIGEN_COUNT):
        print("FAIL: flat-band reference did not produce a complete finite spectrum")
        return 1

    grid_cases = {}
    for fdstep in (51, 81, 101):
        grid_cases[fdstep] = run_case(build_dir, render_config(fdstep, sc_section()))
        print(f"  grid {fdstep}: {case_record(grid_cases[fdstep], 'charge_neutrality', fdstep)['checks']}")

    zero_case = run_case(build_dir, render_config(101, sc_section(), ZERO_DOPING))
    fixed_case = run_case(build_dir, render_config(101, sc_section(mode="fixed", fermi=0.75), ZERO_DOPING))
    fixed_repeat_case = run_case(build_dir, render_config(101, sc_section(mode="fixed", fermi=0.75), ZERO_DOPING))
    mix_case = run_case(build_dir, render_config(81, sc_section(alpha=0.2, diis=5)))
    kpar_cases = {
        21: run_case(build_dir, render_config(81, sc_section(num_kpar=21))),
        41: grid_cases[81],
        81: run_case(build_dir, render_config(81, sc_section(num_kpar=81))),
    }

    reports = {}
    h = [DOMAIN_WIDTH / (n - 1) for n in grid_cases]
    grid_gates = {n: case_record(grid_cases[n], "charge_neutrality", n) for n in grid_cases}
    if all(grid_gates[n]["checks"]["passed"] and grid_cases[n].get("summary") is not None
           and grid_cases[n].get("cb1") is not None for n in grid_cases):
        values_by_name = {
            "Fermi_level": [grid_cases[n]["summary"]["fermi_level"] for n in grid_cases],
            "CB1_shift": [grid_cases[n]["cb1"] - flat_cb1 for n in grid_cases],
            "charge_integral": [grid_gates[n]["checks"]["charge_integral_cm2"] for n in grid_cases],
        }
        for name, values in values_by_name.items():
            reports[name] = make_convergence_report("SC_GaAs_AlAs", name, h, values, order=2)
            reports[name]["monotonicity_is_diagnostic"] = True
            if not reports[name]["monotonic"]:
                reports[name]["failures"] = [
                    failure for failure in reports[name]["failures"]
                    if "monotonic" not in failure and "GCI" not in failure
                ]
                reports[name]["passed"] = not reports[name]["failures"]
    else:
        for name in ("Fermi_level", "CB1_shift", "charge_integral"):
            reports[name] = {"passed": False, "failures": ["incomplete grid evidence"]}

    grid_records = {
        n: case_record(grid_cases[n], "charge_neutrality", n) for n in grid_cases
    }
    zero_record = case_record(zero_case, "zero_doping", 101)
    fixed_gate = assess(fixed_case, neutrality_mode="none", expected_points=101)
    fixed_repeat_gate = assess(fixed_repeat_case, neutrality_mode="none", expected_points=101)
    fixed_gate["configured_fermi_level_eV"] = 0.75
    fixed_mu = fixed_gate.get("fermi_level_eV")
    if fixed_mu is None or not np.isfinite(fixed_mu) or abs(fixed_mu - 0.75) >= 1.0e-10:
        fixed_gate["passed"] = False
        fixed_gate.setdefault("failures", []).append("fixed-Fermi output differs from configured value")
    if fixed_case.get("cb1") is None or not np.isfinite(fixed_case["cb1"]):
        fixed_gate["passed"] = False
        fixed_gate.setdefault("failures", []).append("missing or non-finite fixed-Fermi CB1")
    if not fixed_case.get("eigen_finite") or fixed_case.get("eigen_count", 0) != EXPECTED_EIGEN_COUNT:
        fixed_gate["passed"] = False
        fixed_gate.setdefault("failures", []).append("incomplete fixed-Fermi eigenvalue record")
    if fixed_repeat_case.get("cb1") is None or not np.isfinite(fixed_repeat_case["cb1"]):
        fixed_repeat_gate["passed"] = False
        fixed_repeat_gate.setdefault("failures", []).append("missing or non-finite fixed-Fermi rerun CB1")
    if not fixed_repeat_case.get("eigen_finite") or fixed_repeat_case.get("eigen_count", 0) != EXPECTED_EIGEN_COUNT:
        fixed_repeat_gate["passed"] = False
        fixed_repeat_gate.setdefault("failures", []).append("incomplete fixed-Fermi rerun eigenvalue record")
    fixed_repeatability = {
        "status": "acceptance",
        "passed": fixed_gate["passed"] and fixed_repeat_gate["passed"],
        "fermi_delta_eV": None,
        "cb1_delta_eV": None,
        "phi_delta_V": None,
        "charge_delta_relative": None,
        "dphi_delta": None,
        "iterations_equal": None,
    }
    if fixed_gate["passed"] and fixed_repeat_gate["passed"]:
        fixed_repeatability["fermi_delta_eV"] = abs(
            fixed_gate["fermi_level_eV"] - fixed_repeat_gate["fermi_level_eV"]
        )
        fixed_repeatability["cb1_delta_eV"] = abs(
            fixed_case["cb1"] - fixed_repeat_case["cb1"]
        )
        if fixed_case.get("phi") is None or fixed_repeat_case.get("phi") is None or \
                fixed_case.get("charge") is None or fixed_repeat_case.get("charge") is None:
            fixed_repeatability["passed"] = False
            fixed_repeatability["failure"] = "fixed-Fermi rerun is missing electrostatic artifacts"
        elif fixed_case["phi"].shape != fixed_repeat_case["phi"].shape or \
                fixed_case["charge"].shape != fixed_repeat_case["charge"].shape:
            fixed_repeatability["passed"] = False
            fixed_repeatability["failure"] = "fixed-Fermi rerun artifact shapes differ"
        else:
            fixed_repeatability["phi_delta_V"] = float(np.max(np.abs(
                fixed_case["phi"][:, 1] - fixed_repeat_case["phi"][:, 1]
            )))
            charge_scale = max(1.0, float(np.max(np.abs(fixed_case["charge"][:, 1:3]))))
            fixed_repeatability["charge_delta_relative"] = float(np.max(np.abs(
                fixed_case["charge"][:, 1:3] - fixed_repeat_case["charge"][:, 1:3]
            )) / charge_scale)
            fixed_repeatability["dphi_delta"] = abs(
                fixed_gate["dphi"] - fixed_repeat_gate["dphi"]
            )
            fixed_repeatability["iterations_equal"] = (
                fixed_gate["iterations"] == fixed_repeat_gate["iterations"]
            )
        if (fixed_repeatability["fermi_delta_eV"] >= 1.0e-12 or
                fixed_repeatability["cb1_delta_eV"] >= 1.0e-12 or
                fixed_repeatability["phi_delta_V"] is None or
                fixed_repeatability["phi_delta_V"] >= 1.0e-12 or
                fixed_repeatability["charge_delta_relative"] is None or
                fixed_repeatability["charge_delta_relative"] >= 1.0e-10 or
                fixed_repeatability["dphi_delta"] is None or
                fixed_repeatability["dphi_delta"] >= 1.0e-12 or
                fixed_repeatability["iterations_equal"] is not True):
            fixed_repeatability["passed"] = False
            fixed_repeatability["failure"] = "fixed-Fermi rerun is not reproducible"

    if zero_case.get("cb1") is None or not np.isfinite(zero_case["cb1"]):
        zero_record["checks"]["passed"] = False
        zero_record["checks"].setdefault("failures", []).append("missing or non-finite zero-doping CB1")
    elif zero_case.get("phi") is None:
        zero_record["checks"]["passed"] = False
        zero_record["checks"].setdefault("failures", []).append("missing zero-doping potential artifact")
    else:
        zero_record["checks"]["flat_band_cb1_delta_eV"] = float(abs(zero_case["cb1"] - flat_cb1))
        zero_record["checks"]["flat_band_max_abs_phi_V"] = float(np.max(np.abs(zero_case["phi"][:, 1])))
        if zero_record["checks"]["flat_band_cb1_delta_eV"] >= 1.0e-7:
            zero_record["checks"]["passed"] = False
            zero_record["checks"].setdefault("failures", []).append("zero-doping CB1 differs from flat band")
        if zero_record["checks"]["flat_band_max_abs_phi_V"] >= 1.0e-10:
            zero_record["checks"]["passed"] = False
            zero_record["checks"].setdefault("failures", []).append("zero-doping potential is not flat")

    kpar_records = {
        n: case_record(kpar_cases[n], "k_parallel_refinement", 81) for n in kpar_cases
    }
    mix_record = case_record(mix_case, "mixing_refinement", 81)
    kpar_comparison = compare_refinement(kpar_records, 41)
    mixing_comparison = compare_refinement({"baseline": grid_records[81], "alternate": mix_record}, "baseline")

    contract = {
        "schema": "sp-qw-fixed-point-certificate-v1",
        "source_verifier": os.path.relpath(__file__, source_dir),
        "published_schema": PUBLISHED_SCHEMA,
        "artifact_contract": ARTIFACT_FORMATS,
        "flat_band": {"passed": bool(np.isfinite(flat_cb1)), "cb1_eV": flat_cb1},
        "grid": {str(n): grid_records[n] for n in grid_cases},
        "zero_doping": zero_record,
        "fixed_fermi": {
            "gate": "fixed_fermi",
            "checks": fixed_gate,
            "repeat_checks": fixed_repeat_gate,
            "repeatability": fixed_repeatability,
        },
        "k_parallel": {
            "cases": {str(n): kpar_records[n] for n in kpar_cases},
            "comparison": kpar_comparison,
        },
        "mixing": {"case": mix_record, "comparison": mixing_comparison},
    }
    grid_report_passed = all(reports[name]["passed"] for name in ("Fermi_level", "CB1_shift", "charge_integral"))
    charge_neutral_publishable = (
        bool(contract["flat_band"]["passed"]) and
        all(contract["grid"][str(n)]["checks"]["passed"] for n in grid_cases) and
        zero_record["checks"]["passed"] and
        grid_report_passed
    )
    fixed_publishable = (
        fixed_gate["passed"] and
        fixed_repeat_gate["passed"] and
        fixed_repeatability["passed"]
    )
    kpar_publishable = (
        all(contract["k_parallel"]["cases"][str(n)]["checks"]["passed"] for n in kpar_cases) and
        bool(contract["k_parallel"]["comparison"].get("case_gates_passed")) and
        mix_record["checks"]["passed"] and
        bool(contract["mixing"]["comparison"].get("case_gates_passed"))
    )
    row_results = [
        published_row(
            "SP-QW-CHARGE-NEUTRAL",
            ROW_METADATA["SP-QW-CHARGE-NEUTRAL"],
            {
                "flat_band": contract["flat_band"],
                "grid_cases": {str(n): contract["grid"][str(n)]["checks"] for n in grid_cases},
                "zero_doping": zero_record["checks"],
                "reports": {name: reports[name] for name in ("Fermi_level", "CB1_shift", "charge_integral")},
            },
            {
                "flat_band_cb1_eV": flat_cb1,
                "baseline_num_kpar": 41,
                "fermi_policy": grid_cases[101]["fermi_policy"],
                "state_identity": grid_records[101]["raw_evidence"]["eigenpair_evidence"],
                "final_profile": grid_records[101]["raw_evidence"]["final_profile"],
                "sc_phi": grid_records[101]["raw_evidence"]["sc_phi"],
                "sc_charge": grid_records[101]["raw_evidence"]["sc_charge"],
                "poisson_inputs": grid_records[101]["raw_evidence"]["poisson_inputs"],
                "poisson_residual": grid_records[101]["raw_evidence"]["poisson_residual"],
                "flat_band_evidence": serialize_case_evidence(flat),
                "convergence_summary": {name: reports[name] for name in ("Fermi_level", "CB1_shift", "charge_integral") if name in reports},
            },
            charge_neutral_publishable,
        ),
        published_row(
            "SP-QW-FIXED-FERMI",
            ROW_METADATA["SP-QW-FIXED-FERMI"],
            {
                "case": fixed_gate,
                "repeat_case": fixed_repeat_gate,
                "repeatability": fixed_repeatability,
            },
            {
                "configured_fermi_level_eV": 0.75,
                "fixed_cb1_eV": fixed_case.get("cb1"),
                "repeat_cb1_eV": fixed_repeat_case.get("cb1"),
                "fixed_fermi_policy": fixed_case["fermi_policy"],
                "fixed_state_identity": serialize_case_evidence(fixed_case, fixed_gate)["eigenpair_evidence"],
                "fixed_final_profile": serialize_case_evidence(fixed_case, fixed_gate)["final_profile"],
                "fixed_sc_phi": serialize_case_evidence(fixed_case, fixed_gate)["sc_phi"],
                "fixed_sc_charge": serialize_case_evidence(fixed_case, fixed_gate)["sc_charge"],
                "fixed_poisson_inputs": serialize_case_evidence(fixed_case, fixed_gate)["poisson_inputs"],
                "repeat_final_profile": serialize_case_evidence(fixed_repeat_case, fixed_repeat_gate)["final_profile"],
            },
            fixed_publishable,
        ),
        published_row(
            "SP-QW-KPAR-GRID",
            ROW_METADATA["SP-QW-KPAR-GRID"],
            {
                "k_parallel_cases": {str(n): contract["k_parallel"]["cases"][str(n)]["checks"] for n in kpar_cases},
                "k_parallel_comparison": kpar_comparison,
                "alternate_mixing": mix_record["checks"],
                "alternate_mixing_comparison": mixing_comparison,
            },
            {
                "baseline_grid_fd_step": 81,
                "k_parallel_cases": {
                    str(n): serialize_case_evidence(kpar_cases[n], kpar_records[n]["checks"])
                    for n in kpar_cases
                },
                "alternate_mixing": serialize_case_evidence(mix_case, mix_record["checks"]),
            },
            kpar_publishable,
        ),
    ]
    published_rows = [row for row in row_results if row["publishable"]]
    contract["rows"] = row_results
    contract["published_rows"] = published_rows
    reports["contract"] = contract

    required = [
        grid_report_passed,
        all(contract["grid"][str(n)]["checks"]["passed"] for n in grid_cases),
        contract["zero_doping"]["checks"]["passed"],
        contract["fixed_fermi"]["repeatability"]["passed"],
        all(contract["k_parallel"]["cases"][str(n)]["checks"]["passed"] for n in kpar_cases),
        contract["mixing"]["case"]["checks"]["passed"],
        len(published_rows) == len(ROW_METADATA),
    ]
    passed = all(required)
    runtime_output = args.runtime_output
    write_convergence_json(reports, runtime_output)
    published_output = args.certificate_output
    if passed and len(published_rows) == len(ROW_METADATA):
        write_convergence_json(
            {
                "schema": PUBLISHED_SCHEMA,
                "source_of_truth": [contract["source_verifier"]],
                "resource_budget": RESOURCE_BUDGET,
                "artifact_contract": contract["artifact_contract"],
                "rows": [
                    {key: value for key, value in row.items() if key != "publishable"}
                    for row in published_rows
                ],
            },
            published_output,
        )
    print(f"  result: {'PASS' if passed else 'FAIL'} ({runtime_output})")
    if passed and len(published_rows) == len(ROW_METADATA):
        print(f"  certificate: {published_output}")
    else:
        print("  published certificate not updated: incomplete finite converged rows are required")
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
