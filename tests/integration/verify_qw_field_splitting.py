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
        levels = np.sort(np.loadtxt(Path(output) / "bdg_eigenvalues.dat", usecols=1))
    if levels.shape != (128,) or not np.isfinite(levels).all() or levels[64] <= 0:
        raise ValueError(f"Invalid spectrum for {k=} {field=}")
    np.testing.assert_allclose(levels, -levels[::-1], atol=1e-8, rtol=0)
    return levels


def main(exe, template):
    for k in (0.0, 0.01):
        zero, plus, minus = [spectrum(exe, template, k, f) for f in (0, 0.001, -0.001)]
        np.testing.assert_allclose(plus, minus, atol=1e-9, rtol=0)
        np.testing.assert_allclose(zero[::2], zero[1::2], atol=1e-9, rtol=0)
        if k == 0:
            np.testing.assert_allclose(plus[::2], plus[1::2], atol=1e-9, rtol=0)
        else:
            # First positive doublet in the fixed eight-point InAsW fixture.
            np.testing.assert_allclose(plus[65] - plus[64], 360.063e-6, atol=1e-6, rtol=0)


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).read_text())
