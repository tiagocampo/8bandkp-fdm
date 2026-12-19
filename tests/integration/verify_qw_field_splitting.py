"""Dense QW spectral regression at zero magnetic field. No phase claim."""
import re
import sys
import tempfile
import tomllib
from pathlib import Path

import numpy as np

from star_helpers import run_executable_capture


def spectrum(exe, template, k, field):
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
    np.testing.assert_allclose(levels, -levels[::-1], atol=1e-8, rtol=0)
    return levels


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


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).read_text())
