#!/usr/bin/env python3
"""Verify the canonical finite-kx QW optical certificate.

The production executable supplies the transition table and derived spectra;
the ticket-01 NumPy implementation supplies the independent transition oracle.
This verifier keeps every run in a persistent artifact directory and fails
closed on every missing, malformed, or non-finite payload.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

# The oracle uses independent k-point workers; cap each worker's BLAS before
# importing NumPy, while retaining the caller's requested sweep width for the
# production subprocesses below.
_REQUESTED_SWEEP_THREADS = os.environ.get("QW_OPTICS_THREADS", os.environ.get("OMP_NUM_THREADS", "1"))
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np

# COVERAGE: observable=optical_selection geometry=QW material=GaAs/AlGaAs backend=DENSE-vs-FEAST

sys.path.insert(0, str(Path(__file__).parent))
import qw_optics_oracle as oracle


KX_101 = np.linspace(0.0, 0.1, 101)
KX_51 = KX_101[::2]
TABLE_NAME = "optical_transition_sweep.dat"
CERTIFICATE_NAME = "optical_certificate.dat"
ENABLED_SPECTRA = ("absorption_TE.dat", "absorption_TM.dat")
MAX_SWEEP_THREADS = 4
TABLE_HEADER = oracle.TABLE_HEADER
ARTIFACT_CHILDREN = ("run_dense", "run_feast", "oracle", "reject")
ARTIFACT_MARKER = ".qw_optical_certificate_verifier"
ARTIFACT_MARKER_CONTENT = "qw-optical-certificate-verifier-v1\n"
FEAST_CANDIDATE_PROVENANCE = "ENERGY-near-gap"
# optical_spectra writes ES16.8 energies; validate the exact serialized grid
# rather than comparing rounded output against unrounded construction values.
CANONICAL_SPECTRUM_ENERGY = np.array(
    [float(f"{energy:.8E}") for energy in np.linspace(1.3, 2.0, 300)]
)


def read_feast_candidate_contract(stdout: str) -> dict[str, object]:
    """Read the optics-local FEAST candidate contract from executable evidence."""

    number = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][+-]?\d+)?"
    pattern = re.compile(
        rf"^\s*QW optics FEAST candidate contract: window=\[\s*({number})\s*,\s*({number})\s*\]"
        rf"\s+capacity=(\d+)\s+provenance=(\S+)\s*$"
    )
    matches = [match for line in stdout.splitlines() if (match := pattern.fullmatch(line))]
    if len(matches) != 1:
        raise ValueError("FEAST candidate contract evidence is missing or duplicated")
    match = matches[0]
    emin, emax = float(match.group(1)), float(match.group(2))
    capacity = int(match.group(3))
    provenance = match.group(4)
    if not np.isfinite([emin, emax]).all() or emin >= emax or capacity < 4:
        raise ValueError("FEAST candidate contract evidence is malformed")
    return {
        "window_emin_eV": emin,
        "window_emax_eV": emax,
        "capacity": capacity,
        "provenance": provenance,
    }


def read_transition_table(path: Path, expected_kx_grid: np.ndarray = KX_101) -> np.ndarray:
    """Read and strictly validate the six-column production table."""

    path = Path(path)
    if not path.is_file():
        raise ValueError(f"missing transition table: {path}")
    try:
        header_lines = path.read_text(encoding="utf-8").splitlines()
    except (OSError, UnicodeError) as exc:
        raise ValueError(f"malformed transition table: {exc}") from exc
    if TABLE_HEADER not in header_lines:
        raise ValueError("transition table is missing the exact columns/units header")
    try:
        data = np.loadtxt(path, comments="#", ndmin=2)
    except (OSError, ValueError) as exc:
        raise ValueError(f"malformed transition table: {exc}") from exc
    if data.ndim != 2 or data.shape[1] != 6:
        raise ValueError("transition table must have exactly six columns")
    expected = np.asarray(expected_kx_grid, dtype=float)
    if expected.ndim != 1 or expected.size < 3 or expected.size % 2 == 0:
        raise ValueError("expected kx grid must be odd and contain at least three points")
    if data.shape[0] != 4 * expected.size:
        raise ValueError("transition table must contain exactly four rows per kx")
    if not np.all(np.isfinite(data)):
        raise ValueError("transition table contains non-finite values")
    if not np.all(data[:, 3] > 0.0):
        raise ValueError("transition table contains non-positive DeltaE")
    if not np.all(data[:, 4:] >= 0.0):
        raise ValueError("transition table contains negative oscillator strength")
    expected_ordinals = np.array([[1, 1], [1, 2], [2, 1], [2, 2]])
    for index, kx in enumerate(expected):
        block = data[4 * index : 4 * index + 4]
        if not np.allclose(block[:, 0], kx, rtol=0.0, atol=1.0e-12):
            raise ValueError("transition table kx grid is not canonical")
        if not np.array_equal(block[:, 1:3].astype(int), expected_ordinals):
            raise ValueError("transition table state ordinals are not deterministic")
        if not np.allclose(block[:, 1:3], block[:, 1:3].astype(int), rtol=0.0, atol=0.0):
            raise ValueError("transition table state ordinals are not integral")
    return data


def read_certificate(path: Path) -> dict[str, str]:
    """Read the production key/value certificate and require its exact schema."""

    path = Path(path)
    if not path.is_file():
        raise ValueError(f"missing optical certificate: {path}")
    values: dict[str, str] = {}
    try:
        lines = path.read_text(encoding="utf-8").splitlines()
    except (OSError, UnicodeError) as exc:
        raise ValueError(f"malformed optical certificate: {exc}") from exc
    for line in lines:
        if not line.strip():
            continue
        if "=" not in line:
            raise ValueError("malformed optical certificate key/value line")
        key, value = line.split("=", 1)
        key, value = key.strip(), value.strip()
        if not key or key in values:
            raise ValueError("optical certificate has missing or duplicate key")
        values[key] = value
    required = {
        "schema", "status", "confinement", "operator_provenance",
        "formula_f_TE", "formula_f_TM", "quadrature",
        "derived_absorption_measure", "kx_points", "transition_rows", "I_TE",
        "gamma_TM_TE_ratio", "gamma_selection", "gamma_kramers",
        "finite_k_state_label", "selected_four_channel_trk_complete",
        "complete_gamma_trk_residual",
    }
    if set(values) != required:
        raise ValueError("optical certificate keys do not match the exact contract")
    return values


def _float(certificate: dict[str, str], key: str) -> float:
    try:
        value = float(certificate[key])
    except (KeyError, TypeError, ValueError) as exc:
        raise ValueError(f"optical certificate value {key} is not numeric") from exc
    if not np.isfinite(value):
        raise ValueError(f"optical certificate value {key} is non-finite")
    return value


def read_spectrum(path: Path, expected_energy_grid: np.ndarray | None = None) -> np.ndarray:
    if not Path(path).is_file():
        raise ValueError(f"missing enabled optical observable: {path}")
    try:
        data = np.loadtxt(path, comments="#", ndmin=2)
    except (OSError, ValueError) as exc:
        raise ValueError(f"malformed optical observable: {exc}") from exc
    if data.ndim != 2 or data.shape[1] != 2 or data.shape[0] == 0 or not np.all(np.isfinite(data)):
        raise ValueError(f"optical observable is empty, malformed, or non-finite: {path}")
    if expected_energy_grid is not None:
        expected = np.asarray(expected_energy_grid, dtype=float)
        if expected.ndim != 1 or expected.size == 0 or not np.all(np.isfinite(expected)):
            raise ValueError("expected optical energy grid is invalid")
        if data.shape[0] != expected.size or not np.allclose(
            data[:, 0], expected, rtol=0.0, atol=1.0e-12
        ):
            raise ValueError(f"optical observable energy grid is not canonical: {path}")
        if expected.size > 1 and not np.all(np.diff(data[:, 0]) > 0.0):
            raise ValueError(f"optical observable energy grid is not strictly increasing: {path}")
    return data


def _warning_lines(stdout: str) -> list[str]:
    return [line.strip() for line in stdout.splitlines() if "WARNING" in line.upper()]


def _validate_stdout_checks(dense_stdout: str, feast_stdout: str) -> dict[str, bool]:
    checks = {
        "dense_backend": "QW optics eigensolver: DENSE backend" in dense_stdout,
        "feast_backend": "QW optics eigensolver: FEAST backend" in feast_stdout,
    }
    if not all(checks.values()):
        missing = [name for name, present in checks.items() if not present]
        raise AssertionError(f"stdout backend evidence is missing: {missing}")
    return checks


def _stream_text(value: object) -> str:
    if isinstance(value, bytes):
        return value.decode(encoding="utf-8", errors="replace")
    return str(value or "")


def _prepare_artifacts(path: Path) -> Path:
    """Create the persistent output root and clear only verifier-owned runs."""

    raw_path = Path(path)
    if raw_path.is_symlink():
        raise AssertionError(f"unsafe optical certificate artifact root: {raw_path}")
    path = raw_path.resolve()
    if path == Path(path.anchor):
        raise AssertionError(f"unsafe optical certificate artifact root: {path}")
    marker = path / ARTIFACT_MARKER
    if path.exists():
        if not path.is_dir():
            raise AssertionError(f"optical certificate artifact root is not a directory: {path}")
        if marker.is_symlink() or not marker.is_file():
            if any(path.iterdir()):
                raise AssertionError(
                    f"refusing to clean non-verifier-owned artifact directory: {path}"
                )
        else:
            try:
                marker_content = marker.read_text(encoding="utf-8")
            except (OSError, UnicodeError) as exc:
                raise AssertionError(f"optical certificate artifact marker is unreadable: {marker}") from exc
            if marker_content != ARTIFACT_MARKER_CONTENT:
                raise AssertionError(f"optical certificate artifact marker is invalid: {marker}")
    path.mkdir(parents=True, exist_ok=True)
    marker.write_text(ARTIFACT_MARKER_CONTENT, encoding="utf-8")
    for name in ARTIFACT_CHILDREN:
        child = path / name
        if child.exists():
            shutil.rmtree(child)
    return path


def _run_optics(executable: Path, config: str, root: Path, label: str) -> tuple[Path, str]:
    run_dir = root / f"run_{label}"
    (run_dir / "output").mkdir(parents=True, exist_ok=True)
    (run_dir / "input.toml").write_text(config, encoding="utf-8")
    env = os.environ.copy()
    requested_threads = int(os.environ.get("QW_OPTICS_THREADS", _REQUESTED_SWEEP_THREADS))
    if requested_threads < 1:
        raise AssertionError("QW_OPTICS_THREADS must be positive")
    requested_threads = min(requested_threads, MAX_SWEEP_THREADS)
    env.update({
        "OMP_NUM_THREADS": str(requested_threads),
        "MKL_NUM_THREADS": "1",
        "OPENBLAS_NUM_THREADS": "1",
    })
    try:
        result = subprocess.run(
            [str(executable)], cwd=run_dir, env=env, capture_output=True, text=True, timeout=2400
        )
    except subprocess.TimeoutExpired as exc:
        (run_dir / "stdout.log").write_text(_stream_text(exc.stdout), encoding="utf-8")
        (run_dir / "stderr.log").write_text(_stream_text(exc.stderr), encoding="utf-8")
        raise AssertionError(f"{label}: opticalProperties timed out after 2400 s") from exc
    (run_dir / "stdout.log").write_text(result.stdout, encoding="utf-8")
    (run_dir / "stderr.log").write_text(result.stderr, encoding="utf-8")
    text = result.stdout + result.stderr
    if result.returncode != 0:
        raise AssertionError(f"{label}: opticalProperties exited {result.returncode}\n{text}")
    return run_dir / "output", text


def _run_rejection(executable: Path, config_path: Path, root: Path) -> str:
    run_dir = root / "reject"
    (run_dir / "output").mkdir(parents=True, exist_ok=True)
    config = config_path.read_text(encoding="utf-8")
    (run_dir / "input.toml").write_text(config, encoding="utf-8")
    result = subprocess.run(
        [str(executable)], cwd=run_dir, capture_output=True, text=True, timeout=120
    )
    (run_dir / "stdout.log").write_text(result.stdout, encoding="utf-8")
    (run_dir / "stderr.log").write_text(result.stderr, encoding="utf-8")
    if result.returncode == 0:
        raise AssertionError("unsupported Landau optical route unexpectedly succeeded")
    produced = sorted(
        path.relative_to(run_dir / "output")
        for path in (run_dir / "output").rglob("*")
        if path.is_file()
    )
    if produced:
        raise AssertionError(f"unsupported Landau optical route produced output: {produced}")
    return result.stdout + result.stderr


def _compare_arrays(name: str, left: np.ndarray, right: np.ndarray, tolerance: float, floor: float) -> float:
    if left.shape != right.shape:
        raise AssertionError(f"{name}: shape mismatch {left.shape} != {right.shape}")
    if not np.all(np.isfinite(left)) or not np.all(np.isfinite(right)):
        raise AssertionError(f"{name}: non-finite values")
    error = np.abs(left - right) / np.maximum(np.abs(left), floor)
    worst = float(np.max(error))
    if worst > tolerance:
        raise AssertionError(f"{name}: worst relative error {worst:.3e} > {tolerance:.3e}")
    return worst


def _validate_production_certificate(output: Path, expected_points: np.ndarray) -> tuple[np.ndarray, dict[str, str]]:
    table = read_transition_table(output / TABLE_NAME, expected_points)
    certificate = read_certificate(output / CERTIFICATE_NAME)
    if certificate["schema"] != "qw-optical-certificate-v1":
        raise AssertionError("production optical certificate schema is not recognized")
    if certificate["status"] != "produced" or certificate["confinement"] != "QW":
        raise AssertionError("production optical certificate is not a QW produced artifact")
    if certificate["operator_provenance"] != "current-k_raw-M":
        raise AssertionError("production table does not record the current-k raw-M route")
    if certificate["formula_f_TE"] != "(abs(M_x)^2+abs(M_y)^2)/(hbar2O2m0*DeltaE)" or \
            certificate["formula_f_TM"] != "abs(M_z)^2/(hbar2O2m0*DeltaE)":
        raise AssertionError("production table does not record the exact raw-M formulas")
    if certificate["quadrature"] != "ordinary-dkx-Simpson":
        raise AssertionError("transition-table aggregate is not ordinary-dkx Simpson")
    if certificate["derived_absorption_measure"] != "2*pi*kx-retained":
        raise AssertionError("derived absorption measure was changed")
    if certificate["gamma_selection"] != "HH-leading" or certificate["gamma_kramers"] != "true":
        raise AssertionError("Gamma-point selection/Kramers metadata is missing")
    if certificate["finite_k_state_label"] != "mixed":
        raise AssertionError("finite-k states were given a Gamma-only label")
    if certificate["selected_four_channel_trk_complete"] != "false":
        raise AssertionError("selected four-channel table was promoted as complete TRK")
    if int(certificate["kx_points"]) != expected_points.size or int(certificate["transition_rows"]) != table.shape[0]:
        raise AssertionError("certificate cardinality does not match transition table")
    if _float(certificate, "I_TE") < 0.0 or _float(certificate, "gamma_TM_TE_ratio") < 0.0 or \
            _float(certificate, "complete_gamma_trk_residual") < 0.0:
        raise AssertionError("certificate contains a negative derived observable")
    return table, certificate


def verify(
    build_dir: Path,
    source_dir: Path,
    evidence: Path | None = None,
    artifact_dir: Path | None = None,
) -> dict[str, object]:
    source_dir = Path(source_dir).resolve()
    executable = Path(build_dir).resolve() / "src" / "opticalProperties"
    if not executable.is_file():
        raise AssertionError(f"missing opticalProperties executable: {executable}")
    config_path = source_dir / "tests" / "regression" / "configs" / "optical_transition_certificate.toml"
    if not config_path.is_file():
        raise AssertionError(f"missing checked-in certificate config: {config_path}")
    config = config_path.read_text(encoding="utf-8")
    required_config = (
        'confinement = "qw"',
        "FDorder = 4",
        "fd_step = 201",
        'mode = "kx"',
        "max = 0.1",
        "nsteps = 101",
        'name = "Al30Ga70As"',
        "z_min = -200",
        "z_max = 200",
        'name = "GaAs"',
        "z_min = -50",
        "z_max = 50",
        "num_cb = 2",
        "num_vb = 2",
        'method = "DENSE"',
        "zero-wavefunction outer boundaries",
    )
    missing_config = [token for token in required_config if token not in config]
    if missing_config:
        raise AssertionError(f"canonical certificate config is missing: {missing_config}")
    if any(token in config for token in ("gain_enabled = true", "ISBT = true", "spontaneous = true")):
        raise AssertionError("canonical certificate config enables an out-of-scope optical observable")

    root = _prepare_artifacts(
        artifact_dir if artifact_dir is not None else Path(build_dir).resolve() / "qw_optical_certificate_artifacts"
    )
    dense_output, dense_stdout = _run_optics(executable, config, root, "dense")
    dense_table, dense_cert = _validate_production_certificate(dense_output, KX_101)

    # Ticket-01 is executed independently and its provenance is retained in a
    # sibling artifact directory, so a successful certificate remains useful
    # after the verifier process exits.
    oracle_jobs = int(os.environ.get("QW_OPTICS_ORACLE_JOBS", "1"))
    oracle_result = oracle.run_oracle(KX_101, jobs=oracle_jobs)
    oracle_paths = oracle.write_result(oracle_result, root / "oracle")
    oracle_table = oracle.read_transition_table(oracle_paths["transition_table"], expected_kx_grid=KX_101)
    oracle.read_provenance(oracle_paths["provenance"], expected_kx_grid=KX_101)

    energy_error = float(np.max(np.abs(dense_table[:, 3] - oracle_table[:, 3])))
    if energy_error > 5.0e-3:
        raise AssertionError(f"DENSE/oracle transition energy error {energy_error:.3e} exceeds 5 meV")
    te_prod = float(np.sum(dense_table[:, 4]))
    te_oracle = float(np.sum(oracle_table[:, 4]))
    te_relative = abs(te_prod - te_oracle) / max(abs(te_oracle), 1.0e-8)
    if te_relative > 0.05:
        raise AssertionError(f"DENSE/oracle aggregate TE error {te_relative:.3e} exceeds 5%")

    gamma_ratio = _float(dense_cert, "gamma_TM_TE_ratio")
    trk_residual = _float(dense_cert, "complete_gamma_trk_residual")
    if gamma_ratio > 1.0e-8:
        raise AssertionError(f"Gamma TM/TE ratio {gamma_ratio:.3e} exceeds 1e-8")
    if trk_residual > 1.0e-6:
        raise AssertionError(f"complete Gamma TRK residual {trk_residual:.3e} exceeds 1e-6")
    off_gamma = dense_table[dense_table[:, 0] > 0.0, 5]
    if off_gamma.size == 0 or not np.all(np.isfinite(off_gamma)) or np.min(off_gamma) < -1.0e-12:
        raise AssertionError("off-Gamma TM strengths are not finite and non-negative")

    feast_config = config.replace('method = "DENSE"', 'method = "FEAST"')
    feast_output, feast_stdout = _run_optics(executable, feast_config, root, "feast")
    feast_candidate_contract = read_feast_candidate_contract(feast_stdout)
    if (
        not np.isclose(feast_candidate_contract["window_emin_eV"], -0.95, rtol=0.0, atol=1.0e-12)
        or not np.isclose(feast_candidate_contract["window_emax_eV"], 1.85, rtol=0.0, atol=1.0e-12)
        or feast_candidate_contract["capacity"] != 64
        or feast_candidate_contract["provenance"] != FEAST_CANDIDATE_PROVENANCE
    ):
        raise AssertionError("FEAST candidate contract does not match the canonical bounded route")
    feast_table, feast_cert = _validate_production_certificate(feast_output, KX_101)
    table_error = _compare_arrays("transition table DENSE/FEAST", dense_table, feast_table, 1.0e-6, 1.0e-12)
    spectrum_errors: dict[str, float] = {}
    for filename in ENABLED_SPECTRA:
        spectrum_errors[filename] = _compare_arrays(
            filename,
            read_spectrum(dense_output / filename, CANONICAL_SPECTRUM_ENERGY),
            read_spectrum(feast_output / filename, CANONICAL_SPECTRUM_ENERGY),
            1.0e-6,
            1.0e-12,
        )
    feast_trk = _float(feast_cert, "complete_gamma_trk_residual")
    if abs(feast_trk - trk_residual) / max(abs(trk_residual), 1.0e-12) > 1.0e-6:
        raise AssertionError("complete Gamma TRK differs between DENSE and FEAST")

    # The 51-point grid is exactly every other point of the canonical 101-point
    # table.  Reuse those rows instead of launching a third expensive run.
    te_by_k = dense_table[:, 4].reshape(KX_101.size, 4).sum(axis=1)
    i_te_101 = float(np.dot(oracle._simpson_weights(KX_101), te_by_k))
    i_te_51 = float(np.dot(oracle._simpson_weights(KX_51), te_by_k[::2]))
    certificate_i_te = _float(dense_cert, "I_TE")
    if abs(certificate_i_te - i_te_101) > 1.0e-10 * max(abs(i_te_101), 1.0e-12):
        raise AssertionError("certificate I_TE does not match its 101-point transition table")
    quadrature_relative = abs(i_te_101 - i_te_51) / max(abs(i_te_101), abs(i_te_51), 1.0e-12)
    if quadrature_relative > 0.01:
        raise AssertionError(f"51/101 I_TE change {quadrature_relative:.3e} exceeds 1%")

    # Expected rejection remains explicit using a parser-valid checked-in
    # Landau fixture, so the semantic optical route guard is exercised.
    landau_config_path = source_dir / "tests" / "regression" / "configs" / "optical_certificate_landau_rejection.toml"
    if not landau_config_path.is_file():
        raise AssertionError(f"missing checked-in Landau rejection config: {landau_config_path}")
    rejection_text = _run_rejection(executable, landau_config_path, root)
    if "does not support confinement='landau'" not in rejection_text:
        raise AssertionError("unsupported Landau optical route did not fail closed")

    stdout_checks = _validate_stdout_checks(dense_stdout, feast_stdout)
    payload: dict[str, object] = {
        "schema": "qw-optical-certificate-v1",
        "status": "physically_validated",
        "fixture": "symmetric Al0.3Ga0.7As/GaAs QW, Vurgaftman 2001",
        "production_route": "opticalProperties",
        "backends": ["DENSE-LAPACK", "FEAST"],
        "oracle_jobs": min(oracle_jobs, oracle.MAX_ORACLE_JOBS),
        "sweep_threads": min(
            int(os.environ.get("QW_OPTICS_THREADS", _REQUESTED_SWEEP_THREADS)),
            MAX_SWEEP_THREADS,
        ),
        "oracle": oracle.ORACLE_VERSION,
        "gates": {
            "max_transition_energy_error_eV": energy_error,
            "aggregate_TE_relative_error": te_relative,
            "gamma_TM_TE_ratio": gamma_ratio,
            "complete_gamma_TRK_residual": trk_residual,
            "off_gamma_TM_min": float(np.min(off_gamma)),
            "I_TE_101": i_te_101,
            "I_TE_51": i_te_51,
            "I_TE_51_to_101_relative_change": quadrature_relative,
            "DENSE_FEAST_transition_table_max_relative_error": table_error,
            "DENSE_FEAST_enabled_spectrum_max_relative_error": max(spectrum_errors.values()),
            "FEAST_complete_gamma_TRK_residual": feast_trk,
        },
        "feast_candidate_contract": feast_candidate_contract,
        "artifact_directory": os.path.relpath(root, Path(build_dir).resolve()),
        "artifacts": {
            "dense_input": "run_dense/input.toml",
            "production_transition_table": "run_dense/output/" + TABLE_NAME,
            "production_certificate": "run_dense/output/" + CERTIFICATE_NAME,
            "production_logs": ["run_dense/stdout.log", "run_dense/stderr.log"],
            "oracle_transition_table": "oracle/optical_oracle_transition_sweep.dat",
            "oracle_provenance": "oracle/optical_oracle_v1.json",
            "derived_spectra": ["run_dense/output/" + name for name in ENABLED_SPECTRA],
            "feast_input": "run_feast/input.toml",
            "feast_transition_table": "run_feast/output/" + TABLE_NAME,
            "feast_certificate": "run_feast/output/" + CERTIFICATE_NAME,
            "feast_spectra": ["run_feast/output/" + name for name in ENABLED_SPECTRA],
            "feast_logs": ["run_feast/stdout.log", "run_feast/stderr.log"],
            "landau_rejection_input": "reject/input.toml",
            "landau_rejection_logs": ["reject/stdout.log", "reject/stderr.log"],
        },
        "expected_rejection": "Landau opticalProperties request rejected before computation",
        "warnings": {
            "dense": _warning_lines(dense_stdout),
            "feast": _warning_lines(feast_stdout),
        },
        "stdout_checks": stdout_checks,
    }
    if evidence is not None:
        Path(evidence).parent.mkdir(parents=True, exist_ok=True)
        Path(evidence).write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return payload


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("build_dir", type=Path)
    parser.add_argument("source_dir", type=Path)
    parser.add_argument("--evidence", type=Path)
    parser.add_argument(
        "--artifact-dir", type=Path,
        help="persistent verifier artifact directory (default: <build>/qw_optical_certificate_artifacts)",
    )
    args = parser.parse_args()
    payload = verify(args.build_dir, args.source_dir, args.evidence, args.artifact_dir)
    print(json.dumps(payload, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
