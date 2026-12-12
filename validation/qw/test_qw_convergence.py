"""QW convergence study with Richardson extrapolation.

Runs both our Fortran code and kdotpy at multiple grid resolutions,
extracts CB1 at k_par=0 and compares Richardson estimates from measured
orders on nested grids with the interfaces on nodes.

Tolerance: < 1.0 meV for Richardson-extrapolated CB1 energy.
"""

import os
import sys
import json

import numpy as np

project_root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, project_root)

from validation.shared.param_mapper import map_material
from validation.shared.kdotpy_runner import run_qw
from validation.shared.fortran_runner import run_qw as fortran_run_qw
from validation.qw.test_qw_subbands import get_unique_evals, classify_bands
from validation.shared.param_mapper import FORTRAN_MATERIALS

BUILD_DIR = os.path.join(project_root, "build")
ANG_TO_NM = 10.0
MEV_PER_EV = 1000.0
TOL_RICHARDSON_MEV = 1.0

QW_CONFIG = {
    "barrier": "Al20Ga80As", "well": "GaAs",
    "l_well_nm": 10.0, "l_barrier_nm": 15.0,
}

FORTRAN_RESOLUTIONS = [
    {"fdstep": 161, "label": "N=161"},
    {"fdstep": 321, "label": "N=321"},
    {"fdstep": 641, "label": "N=641"},
]

KDOTPY_RESOLUTIONS = [
    {"zres": 0.125, "label": "dz=0.125nm"},
    {"zres": 0.0625, "label": "dz=0.0625nm"},
    {"zres": 0.03125, "label": "dz=0.03125nm"},
]


def extract_cb1_k0(evals_eV, well_material):
    """Extract CB1 energy at k=0 from eigenvalue list (in eV)."""
    evals_meV = [e * MEV_PER_EV for e in evals_eV]
    unique = get_unique_evals(sorted(evals_meV))
    cb, vb = classify_bands(unique, well_material)
    return cb[0] if cb else None


def richardson_extrapolate(h_vals, E_vals):
    """Return a three-grid estimate and observed order, or no estimate."""
    if len(h_vals) != 3 or len(E_vals) != 3:
        return None
    h = np.asarray(h_vals)
    energy = np.asarray(E_vals)
    factors = h[:-1] / h[1:]
    change_coarse, change_fine = np.diff(energy)
    if (not np.allclose(factors, 2.0, rtol=0.0, atol=1e-12)
            or not np.isfinite(energy).all()
            or change_coarse * change_fine <= 0
            or abs(change_fine) >= abs(change_coarse)):
        return None
    order = np.log2(abs(change_coarse / change_fine))
    estimate = energy[-1] + change_fine / (2**order - 1)
    return float(estimate), float(order)


def test_qw_convergence():
    """Run convergence study and Richardson extrapolation for both codes."""
    barrier = QW_CONFIG["barrier"]
    well = QW_CONFIG["well"]
    l_well_nm = QW_CONFIG["l_well_nm"]
    l_barrier_nm = QW_CONFIG["l_barrier_nm"]
    l_well_ang = l_well_nm * ANG_TO_NM
    l_barrier_ang = l_barrier_nm * ANG_TO_NM
    total_ang = 2 * l_barrier_ang + l_well_ang

    print("=" * 70)
    print("QW CONVERGENCE STUDY WITH RICHARDSON EXTRAPOLATION")
    print("=" * 70)
    print(f"QW: {well}/{barrier} {l_well_nm}nm")
    print(f"Tolerance: extrapolated CB1 delta < {TOL_RICHARDSON_MEV} meV")
    print()

    # Check kdotpy availability
    try:
        from kdotpy.config import initialize_config
        initialize_config()
    except ImportError:
        print("SKIP: kdotpy not available (activate kdotpy_env first)")
        return False

    # --- Fortran convergence ---
    print("Fortran FD2, terminal half-face penalties at z=±200 Å, inclusive interfaces:")
    print(f"  {'Resolution':>12s}  {'CB1 (meV)':>12s}  {'h (A)':>10s}")
    f_sweep = []

    for res in FORTRAN_RESOLUTIONS:
        fdstep = res["fdstep"]
        h_ang = total_ang / (fdstep - 1)
        try:
            f_results = fortran_run_qw(
                BUILD_DIR, barrier, well,
                l_well_ang, l_barrier_ang, total_ang,
                [(0.0, 0.0)], fdstep=fdstep, numcb=6, numvb=12, timeout=220,
            )
            cb1 = extract_cb1_k0(f_results[0][1], well)
            if cb1 is not None:
                f_sweep.append({"label": res["label"], "cb1_meV": cb1, "h_ang": h_ang})
                print(f"  {res['label']:>12s}  {cb1:>12.3f}  {h_ang:>10.3f}")
        except (FileNotFoundError, RuntimeError, OSError) as e:
            print(f"  {res['label']:>12s}  ERROR ({type(e).__name__}): {e}")

    # --- kdotpy convergence ---
    print("\nkdotpy finite z lattice, no wrap, interface smoothing 0.075 nm:")
    print(f"  {'Resolution':>12s}  {'CB1 (meV)':>12s}  {'dz (nm)':>10s}")
    kd_sweep = []

    try:
        barrier_mat = map_material(barrier, qw_mode=True)
        well_mat = map_material(well, qw_mode=True)
    except (ImportError, KeyError) as e:
        print(f"  ERROR: material mapping failed ({type(e).__name__}): {e}")
        return False

    for res in KDOTPY_RESOLUTIONS:
        zres = res["zres"]
        try:
            kd_results = run_qw(
                barrier_mat, well_mat, l_well_nm, l_barrier_nm,
                [(0.0, 0.0)], zres=zres, neig=50, energy=700.0, rel_strain="none",
            )
            evals_meV = sorted(kd_results[0])
            unique = get_unique_evals(evals_meV)
            cb, vb = classify_bands(unique, well)
            if cb:
                kd_sweep.append({"label": res["label"], "cb1_meV": cb[0], "zres_nm": zres})
                print(f"  {res['label']:>12s}  {cb[0]:>12.3f}  {zres:>10.4f}")
        except (ImportError, RuntimeError, ValueError, OSError) as e:
            print(f"  {res['label']:>12s}  ERROR ({type(e).__name__}): {e}")

    # --- Richardson extrapolation ---
    f_fit = richardson_extrapolate([s["h_ang"] for s in f_sweep],
                                  [s["cb1_meV"] for s in f_sweep])
    kd_fit = richardson_extrapolate([s["zres_nm"] for s in kd_sweep],
                                   [s["cb1_meV"] for s in kd_sweep])
    f_extrap, f_order = f_fit if f_fit is not None else (None, None)
    kd_extrap, kd_order = kd_fit if kd_fit is not None else (None, None)
    if f_fit is not None:
        print(f"\nFortran Richardson CB1: {f_extrap:.3f} meV (observed p={f_order:.3f})")
    if kd_fit is not None:
        print(f"kdotpy Richardson CB1:  {kd_extrap:.3f} meV (observed p={kd_order:.3f})")

    # --- Compare extrapolated values ---
    passed = False
    if f_extrap is not None and kd_extrap is not None:
        delta = abs(f_extrap - kd_extrap)
        passed = delta < TOL_RICHARDSON_MEV
        print(f"\nExtrapolated CB1 delta: {delta:.3f} meV "
              f"(tolerance: {TOL_RICHARDSON_MEV} meV)")
        print(f"Overall: {'PASS' if passed else 'FAIL'}")
    else:
        print("\nERROR: three nested grids with nonzero, contracting shifts are required")

    results = {
        "fortran_resolution_sweep": [
            {"label": s["label"], "cb1_meV": float(s["cb1_meV"]),
             "h_ang": float(s["h_ang"])}
            for s in f_sweep
        ],
        "kdotpy_resolution_sweep": [
            {"label": s["label"], "cb1_meV": float(s["cb1_meV"]),
             "zres_nm": float(s["zres_nm"])}
            for s in kd_sweep
        ],
        "fortran_boundary": "FD2 terminal half-face penalties at z=±200 Å; inclusive interfaces",
        "kdotpy_boundary": "Finite z lattice over ±20 nm without wrap; 0.075 nm interface smoothing",
        "fortran_observed_order": f_order,
        "kdotpy_observed_order": kd_order,
        "fortran_richardson_cb1": f_extrap,
        "kdotpy_richardson_cb1": kd_extrap,
        "delta_meV": abs(f_extrap - kd_extrap) if f_fit is not None and kd_fit is not None else None,
        "passed": bool(passed),
    }

    results_dir = os.path.join(os.path.dirname(__file__), "results")
    os.makedirs(results_dir, exist_ok=True)
    with open(os.path.join(results_dir, "qw_convergence.json"), "w") as f:
        json.dump(results, f, indent=2)

    return passed


if __name__ == "__main__":
    success = test_qw_convergence()
    sys.exit(0 if success else 1)
