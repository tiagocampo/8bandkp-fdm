"""Dense QW spectral regression with electric and magnetic fields. No phase claim."""
import re
import sys
import tempfile
import tomllib
from pathlib import Path

import numpy as np

from star_helpers import run_executable_capture


def spectrum(exe, template, k, field, bx=0.0):
    cfg = tomllib.loads(template)
    layer, = cfg["material"]
    if cfg["bdg"]["B_vec"] != [0, 0, 0] or layer["z_min"] != -layer["z_max"]:
        raise ValueError("Expected a centered well at B=0")
    # Remove the constant offset of the linear potential at the well center.
    mu = cfg["bdg"]["mu"] - field * layer["z_max"]
    for key, value in (("mu", mu), ("kz", k)):
        template, count = re.subn(rf"(?m)^{key}\s*=.*$", f"{key} = {value}", template)
        if count != 1:
            raise ValueError(f"Expected one {key} assignment")
    if bx:
        template, count = re.subn(r"(?m)^B_vec\s*=.*$", f"B_vec = [{bx}, 0.0, 0.0]", template)
        if count != 1:
            raise ValueError("Expected one B_vec assignment")
    if field:
        template += f'\n[external_field]\ntype = "EF"\nvalue = {field}\n'
    with tempfile.TemporaryDirectory() as work:
        path = Path(work) / "input.toml"
        path.write_text(template)
        proc, output = run_executable_capture(exe, path, work, timeout=15)
        if proc.returncode:
            raise RuntimeError(f"{k=} {field=}: {proc.stdout} {proc.stderr}")
        data = Path(output) / "bdg_eigenvalues.dat"
        with data.open() as stream:
            next(stream)
            momentum = next(stream).strip()
        if not momentum.startswith("# k_par (1/A) =") or float(momentum.split("=")[1]) != k:
            raise ValueError(f"Expected {k=}, got {momentum}")
        levels = np.sort(np.loadtxt(data, usecols=1))
    if levels.shape != (128,) or not np.isfinite(levels).all() or levels[64] <= 0:
        raise ValueError(f"Invalid spectrum for {k=} {field=}")
    if not bx or not k:
        np.testing.assert_allclose(levels, -levels[::-1], atol=1e-8, rtol=0)
    return levels


def check_zeeman_response(exe, template):
    # Estimate the Γ minimum from the full zero-field gap and bare spin slope.
    # Use the same asymmetric well that resolves the 11.68 µeV splitting.
    field = 0.0001
    gap0 = 2 * spectrum(exe, template, 0.0, field)[64]
    slope = tomllib.loads(template)["bdg"]["g_factor"] * 5.7883818012e-5
    estimate = gap0 / slope
    if not 0 < estimate < 6:
        raise ValueError(f"Expected an interior field estimate, got {estimate} T")
    for bx in (estimate, 6.0):
        gap = 2 * spectrum(exe, template, 0.0, field, bx)[64]
        # Same suppression and recovery ratios as the dense QW rung.
        if (bx == estimate and gap > 0.1 * gap0) or (bx == 6 and gap < 0.5 * gap0):
            raise ValueError(f"Unexpected Γ gap {gap} eV at {bx} T, zero-field gap {gap0}")
        paired_minimum(exe, template, 0.003, field, bx)


def paired_minimum(exe, template, k, field, bx):
    # Particle-hole symmetry relates opposite momenta at finite field.
    plus = spectrum(exe, template, k, field, bx)
    minus = spectrum(exe, template, -k, field, bx)
    np.testing.assert_allclose(plus, -minus[::-1], atol=1e-8, rtol=0)
    return min(np.min(np.abs(plus)), np.min(np.abs(minus)))


def check_finite_k_bracket(exe, template):
    # Dense InAsW driver (ccc2359), min |E| in µeV around the Gamma
    # sign change. These discrete samples cannot certify a global gap.
    momenta = (3.0e-5, 3.36e-5, 4.0e-5)
    for bx, reference in (
        (3.879, (0.649634, 0.689827, 0.772438)),
        (3.883, (0.063228, 0.049089, 0.095737)),
    ):
        minima = [paired_minimum(exe, template, k, 0.0001, bx) for k in momenta]
        np.testing.assert_allclose(minima, np.array(reference) * 1e-6,
                                   atol=1e-10, rtol=0, err_msg=f"{bx=} T")


def main(exe, template):
    # First positive doublet in topology_dense_qw_bdg.toml, centered potential.
    # kx (1/A), electric field (V/A), reference splitting (eV), tolerance (eV).
    gamma = spectrum(exe, template, 0.0, 0.0)
    for k, field, expected, tol in (
        (0.0, 0.001, 0.0, 1e-9),
        (0.01, 0.001, 360.063e-6, 1e-6),
        (0.0, 0.0001, 0.0, 1e-9),
        (0.003, 0.0001, 11.68008e-6, 1e-9),
    ):
        zero = gamma if k == 0 else spectrum(exe, template, k, 0.0)
        plus = spectrum(exe, template, k, field)
        minus = spectrum(exe, template, k, -field)
        np.testing.assert_allclose(plus, minus, atol=1e-9, rtol=0)
        np.testing.assert_allclose(zero[::2], zero[1::2], atol=1e-9, rtol=0)
        if k == 0:
            np.testing.assert_allclose(plus[::2], plus[1::2], atol=1e-9, rtol=0)
        else:
            for f, levels in ((0, zero), (field, plus), (-field, minus)):
                reversed_k = spectrum(exe, template, -k, f)
                np.testing.assert_allclose(levels, reversed_k, atol=1e-9, rtol=0)
            np.testing.assert_allclose(plus[65] - plus[64], expected, atol=tol, rtol=0)

    check_zeeman_response(exe, template)
    check_finite_k_bracket(exe, template)


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).read_text())
