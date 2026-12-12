#!/usr/bin/env python3
"""Certify the fixture-only De Caro-Tapfer periodic-strip strain seam."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np


T_ANGSTROM = 113.0
A_ANGSTROM = 90.0
WIDTH_ANGSTROM = 100.0
GAAS_A0 = 5.65325
INAS_A0 = 6.0583
ALLOY_A0 = 0.8 * GAAS_A0 + 0.2 * INAS_A0
DBAR = (A_ANGSTROM * GAAS_A0 + (T_ANGSTROM - A_ANGSTROM) * ALLOY_A0) / T_ANGSTROM
C11 = (A_ANGSTROM * 1221.0 + (T_ANGSTROM - A_ANGSTROM) * (0.8 * 1221.0 + 0.2 * 832.9)) / T_ANGSTROM
C12 = (A_ANGSTROM * 566.0 + (T_ANGSTROM - A_ANGSTROM) * (0.8 * 566.0 + 0.2 * 452.6)) / T_ANGSTROM
C44 = (A_ANGSTROM * 599.0 + (T_ANGSTROM - A_ANGSTROM) * (0.8 * 599.0 + 0.2 * 395.9)) / T_ANGSTROM
REFERENCE = "De Caro, Tapfer, Giuffrida, Phys. Rev. B 54, 10575 (1996), Eqs. 5, 8, A1-A4"


def run_production(driver: Path, nx: int, ny: int, destination: Path) -> np.ndarray:
    result = subprocess.run(
        [str(driver), str(destination), str(nx), str(ny)],
        check=False,
        capture_output=True,
        text=True,
        timeout=300,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    data = np.loadtxt(destination, delimiter=",", comments="#")
    assert data.shape == (nx * ny, 20), data.shape
    assert np.all(np.isfinite(data)), "production payload contains non-finite values"
    return data.reshape(ny, nx, 20)


def fourier_coefficients(nterms: int) -> tuple[np.ndarray, np.ndarray]:
    p = np.arange(1, nterms + 1, dtype=float)
    alpha = 2.0 * np.pi * p / T_ANGSTROM
    contrast = (ALLOY_A0 - GAAS_A0) / DBAR
    eps_p = 4.0 * contrast * np.sin(0.5 * alpha * A_ANGSTROM) / (alpha * T_ANGSTROM)
    # Equation (2) uses the layer-A origin. Shift by T/2 and apply the
    # Eq. (A3) composition sign so x=0 is the InGaAs well center used by
    # the production fixture.
    eps_p *= (-1.0) ** (p + 1.0)
    # Lanczos sigma factors, as used by the paper for the 40-term series.
    eps_p *= np.sinc(p / (nterms + 1.0))
    return alpha, eps_p


def _chebyshev_derivative(order: int) -> tuple[np.ndarray, np.ndarray]:
    nodes = np.cos(np.pi * np.arange(order) / (order - 1))
    weights = np.ones(order)
    weights[[0, -1]] = 2.0
    weights *= (-1.0) ** np.arange(order)
    delta = nodes[:, None] - nodes[None, :]
    derivative = (weights[:, None] / weights[None, :]) / (delta + np.eye(order))
    derivative -= np.diag(np.sum(derivative, axis=1))
    return 2.0 * derivative / WIDTH_ANGSTROM, 0.5 * WIDTH_ANGSTROM * nodes


def appendix_a_oracle(x: np.ndarray, y: np.ndarray, nterms: int) -> np.ndarray:
    """Solve the Appendix-A Fourier modes for [001] with NumPy only."""
    order = 101
    derivative, collocation_y = _chebyshev_derivative(order)
    derivative2 = derivative @ derivative
    identity = np.eye(order)
    zero = np.zeros_like(identity)
    xx, yy = np.meshgrid(x, y)
    result = np.zeros((*xx.shape, 6))
    alpha, eps_p = fourier_coefficients(nterms)

    for ap, ep in zip(alpha, eps_p, strict=True):
        matrix = np.block([
            [C44 * derivative2 - ap**2 * C11 * identity,
             -ap * (C12 + C44) * derivative],
            [ap * (C12 + C44) * derivative,
             C11 * derivative2 - ap**2 * C44 * identity],
        ])
        rhs = np.concatenate((np.full(order, ap * (C11 + C12) * ep), np.zeros(order)))
        for boundary in (0, order - 1):
            matrix[boundary, :] = 0.0
            matrix[boundary, :order] = C44 * derivative[boundary]
            matrix[boundary, order + boundary] = -C44 * ap
            rhs[boundary] = 0.0
            row = order + boundary
            matrix[row, :] = 0.0
            matrix[row, boundary] = C12 * ap
            matrix[row, order:] = C11 * derivative[boundary]
            rhs[row] = -(C11 + C12) * ep

        displacement = np.linalg.solve(matrix, rhs)
        u = displacement[:order]
        v = displacement[order:]
        du = derivative @ u
        dv = derivative @ v
        ascending = np.argsort(collocation_y)
        u_y = np.interp(y, collocation_y[ascending], u[ascending])
        v_y = np.interp(y, collocation_y[ascending], v[ascending])
        du_y = np.interp(y, collocation_y[ascending], du[ascending])
        dv_y = np.interp(y, collocation_y[ascending], dv[ascending])
        cosx = np.cos(ap * xx)
        sinx = np.sin(ap * xx)
        result[..., 0] += ap * u_y[:, None] * cosx
        result[..., 1] += dv_y[:, None] * cosx
        result[..., 2] -= ep * cosx
        result[..., 3] += 0.5 * (du_y[:, None] - ap * v_y[:, None]) * sinx
    return result


def _interface_mask(x: np.ndarray, margin: float) -> np.ndarray:
    well_half_width = 0.5 * (T_ANGSTROM - A_ANGSTROM)
    return np.abs(np.abs(x) - well_half_width) > margin


def normalized_residual(data: np.ndarray) -> tuple[float, float]:
    dx = T_ANGSTROM / data.shape[1]
    dy = WIDTH_ANGSTROM / (data.shape[0] - 1)
    sx, sy, sxy = data[..., 10], data[..., 11], data[..., 12]
    div_x = (np.roll(sx, -1, axis=1) - np.roll(sx, 1, axis=1)) / (2.0 * dx)
    div_x += np.gradient(sxy, dy, axis=0, edge_order=2)
    div_y = (np.roll(sxy, -1, axis=1) - np.roll(sxy, 1, axis=1)) / (2.0 * dx)
    div_y += np.gradient(sy, dy, axis=0, edge_order=2)
    scale = max(np.max(np.abs(sx)), np.max(np.abs(sy)), np.max(np.abs(sxy)), 1e-14)
    mask = _interface_mask(data[0, :, 0], max(3.0 * dx, 2.0))
    divergence = np.concatenate((div_x[1:-1, mask].ravel(), div_y[1:-1, mask].ravel()))
    surface = np.concatenate((sy[[0, -1]][:, mask].ravel(), sxy[[0, -1]][:, mask].ravel()))
    equilibrium = np.sqrt(np.mean(divergence**2)) * max(dx, dy) / scale
    traction = np.sqrt(np.mean(surface**2)) / scale
    return float(equilibrium), float(traction)


def component_rms(production: np.ndarray, reference: np.ndarray, margin: float) -> np.ndarray:
    mask = _interface_mask(production[0, :, 0], margin)
    return np.array([
        np.sqrt(np.mean((production[..., 4 + index][:, mask] - reference[..., index][:, mask]) ** 2))
        for index in range(6)
    ])


def component_error(
    production: np.ndarray,
    oracle: np.ndarray,
    grid_uncertainty: np.ndarray,
    fourier_uncertainty: np.ndarray,
) -> dict[str, float]:
    names = ("eps_xx", "eps_yy", "eps_zz", "eps_xy", "eps_xz", "eps_yz")
    rms = component_rms(production, oracle, 3.0)
    tolerance = grid_uncertainty + fourier_uncertainty + 2e-5
    return {name: float(rms[index] / tolerance[index]) for index, name in enumerate(names)}


def hamiltonian_gates(data: np.ndarray) -> dict[str, float | bool]:
    # Columns 13:20 are the seven production Bir-Pikus fields, with complex
    # fields split into real/imaginary pairs.
    row = data[data.shape[0] // 2, np.argmax(np.abs(data[data.shape[0] // 2, :, 3]))]
    ehh, elh, eso, ec = row[13:17]
    r_eps = row[17] + 1j * row[18]
    qt2 = row[19]
    h = np.diag([ehh, elh, elh, ehh, eso, eso, ec, ec]).astype(complex)
    h[0, 2] = np.conj(r_eps); h[2, 0] = r_eps
    h[1, 3] = np.conj(r_eps); h[3, 1] = r_eps
    h[0, 5] = 1j * np.sqrt(2.0) * np.conj(r_eps)
    h[5, 0] = -1j * np.sqrt(2.0) * r_eps
    h[3, 4] = -1j * np.sqrt(2.0) * r_eps
    h[4, 3] = 1j * np.sqrt(2.0) * np.conj(r_eps)
    h[1, 4] = 1j * qt2 / np.sqrt(2.0); h[4, 1] = -1j * qt2 / np.sqrt(2.0)
    h[2, 5] = 1j * qt2 / np.sqrt(2.0); h[5, 2] = -1j * qt2 / np.sqrt(2.0)
    hermiticity = float(np.max(np.abs(h - h.conj().T)))
    values, vectors = np.linalg.eigh(h)
    cb_weight = np.sum(np.abs(vectors[6:8, :]) ** 2, axis=0)
    vb_weight = np.sum(np.abs(vectors[:6, :]) ** 2, axis=0)
    cb = np.flatnonzero(cb_weight > 0.9)
    vb = np.flatnonzero(vb_weight > 0.9)
    return {
        "hermiticity_max_abs": hermiticity,
        "finite_complete_eigenpairs": bool(values.size == 8 and np.all(np.isfinite(values))),
        "cb_leading_doublet_identified": bool(cb.size == 2),
        "vb_leading_manifold_identified": bool(vb.size == 6),
        "minimum_character_weight": float(min(np.min(cb_weight[cb]), np.min(vb_weight[vb]))),
    }


def certify(driver: Path) -> dict[str, object]:
    with tempfile.TemporaryDirectory(prefix="de-caro-periodic-") as tmp:
        tmpdir = Path(tmp)
        coarse = run_production(driver, 113, 51, tmpdir / "coarse.csv")
        fine = run_production(driver, 226, 101, tmpdir / "fine.csv")

    oracle_30 = appendix_a_oracle(fine[0, :, 0], fine[:, 0, 1], 30)
    oracle_40 = appendix_a_oracle(fine[0, :, 0], fine[:, 0, 1], 40)
    fourier_delta = np.sqrt(np.mean((oracle_40 - oracle_30) ** 2, axis=(0, 1)))
    fine_on_coarse = fine[::2, ::2]
    grid_delta = component_rms(coarse, fine_on_coarse[..., 4:10], 3.0)
    errors = component_error(fine, oracle_40, grid_delta, fourier_delta)
    equilibrium, traction = normalized_residual(fine)
    coarse_equilibrium, coarse_traction = normalized_residual(coarse)
    tensor_finite = bool(np.all(np.isfinite(fine[..., 4:10])))
    axial_exact = float(np.max(np.abs(fine[..., 6] + fine[..., 3])))
    hamiltonian = hamiltonian_gates(fine)

    gates = {
        "tensor_finite": tensor_finite,
        "eps_zz_equals_minus_composition_max_abs": axial_exact,
        "normalized_equilibrium_residual": equilibrium,
        "normalized_free_y_traction": traction,
        "coarse_normalized_equilibrium_residual": coarse_equilibrium,
        "coarse_normalized_free_y_traction": coarse_traction,
        "fourier_30_to_40_component_rms": fourier_delta.tolist(),
        "grid_refinement_component_rms": grid_delta.tolist(),
        "component_rms_over_grid_plus_fourier_uncertainty": errors,
        **hamiltonian,
    }
    passed = (
        tensor_finite
        and axial_exact < 1e-12
        and equilibrium < 0.01
        and traction < 0.03
        and equilibrium < coarse_equilibrium
        and traction < coarse_traction
        and np.max(fourier_delta) < 4e-4
        and max(errors.values()) < 1.0
        and hamiltonian["hermiticity_max_abs"] < 1e-12
        and hamiltonian["finite_complete_eigenpairs"]
        and hamiltonian["cb_leading_doublet_identified"]
        and hamiltonian["vb_leading_manifold_identified"]
        and hamiltonian["minimum_character_weight"] > 0.9
    )
    return {
        "schema": "de-caro-periodic-eigenstrain-certificate-v1",
        "status": "physically_validated" if passed else "expected_rejection",
        "fixture": "GaAs/In0.2Ga0.8As [001] periodic strip, a=9 nm, b=2.3 nm, T=11.3 nm, t=10 nm",
        "axis_map": "x_repo=x_ref, y_repo=z_ref, z_repo=-y_ref",
        "reference": REFERENCE,
        "production_route": "compute_strain_wire(eps_composition, periodic_x=.true.)",
        "oracle": "independent NumPy implementation of Appendix A with Eq. 5 and Lanczos averaging",
        "grids": ["113x51", "226x101"],
        "gates": gates,
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("build_dir", type=Path)
    parser.add_argument("source_dir", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    driver = args.build_dir.resolve() / "tests" / "periodic_eigenstrain_driver"
    assert driver.is_file(), f"missing production driver: {driver}"
    payload = certify(driver)
    if args.output:
        args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(payload, indent=2))
    assert payload["status"] == "physically_validated", "certificate gates did not all pass"
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
