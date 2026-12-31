"""Compare repeated QW Γ output with one-point runs and a dispersive control."""

from hashlib import sha256
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

from compare_output import parse_numeric_lines


def describe_parts(label, data):
    # The temporary directories are gone by the time the comparison runs.
    return f"{label} parts.dat ({len(data)} bytes, sha256={sha256(data).hexdigest()}): {data!r}"


def run(exe, config, threads):
    with tempfile.TemporaryDirectory() as directory:
        work = Path(directory)
        (work / "input.toml").write_text(config)
        process = subprocess.run(
            [exe], cwd=work, capture_output=True, text=True, timeout=30,
            env=dict(os.environ, OMP_NUM_THREADS=str(threads), MKL_NUM_THREADS="1"),
        )
        if process.returncode:
            raise RuntimeError(process.stdout + process.stderr)
        output = work / "output"
        rows = parse_numeric_lines(output / "eigenvalues.dat")
        files = {path.name: path.read_bytes() for path in output.glob("*.dat")}
        return process.stdout, rows, files


def check(exe):
    fixture = Path(__file__).parent / "configs" / "qw_gaas_algaas_qcse_scattering.toml"
    base = fixture.read_text().replace("fd_step = 201", "fd_step = 31")
    base += '\n[exciton]\nmethod = "variational"\n'
    spectra = []
    for method in ("DENSE", "FEAST"):
        case = base + f'\n[solver]\nmethod = "{method}"\n'
        _, single, reference = run(exe, case, 1)
        repeated = case.replace("nsteps = 1", "nsteps = 5")
        log, rows, files = run(exe, repeated, 1)
        if method not in log or "one certified solve for 5 output rows" not in log:
            raise ValueError(f"Missing {method} Γ reuse diagnostic: {log}")
        if len(single) != 1 or len(single[0]) != 13 or single[0][0] != 0 or rows != single * 5:
            raise ValueError(f"{method} repeated spectrum differs from single Γ")
        spectra.append(single)
        for name in ("exciton.dat", "scattering_rates.dat"):
            if not files[name] or files[name] != reference[name]:
                raise ValueError(f"{method} changed {name}")
        # Independent FEAST processes may rotate the basis of a degenerate
        # doublet. Repeated samples must reuse the basis of their own first solve.
        if not files["parts.dat"] or (method == "DENSE" and files["parts.dat"] != reference["parts.dat"]):
            raise ValueError(
                f"{method} invalid Γ band decomposition\n"
                + describe_parts("single", reference["parts.dat"]) + "\n"
                + describe_parts("repeated", files["parts.dat"])
            )
        for k in (1, 2, 5):
            for state in range(1, 13):
                name = f"eigenfunctions_k_{k:05d}_ev_{state:05d}.dat"
                first = f"eigenfunctions_k_00001_ev_{state:05d}.dat"
                if not files[name] or files[name] != files[first]:
                    raise ValueError(f"{method} changed {name}")
                if method == "DENSE" and files[name] != reference[first]:
                    raise ValueError(f"DENSE differs from single-point run for {name}")
        if method == "DENSE" and run(exe, repeated, 4)[2] != files:
            raise ValueError("Repeated Γ output changed with four OpenMP threads")
    if spectra[0] != spectra[1]:
        raise ValueError("DENSE and FEAST disagree at printed precision")

    sweep = base.replace('mode = "k0"', 'mode = "kx"').replace("max = 0.0", "max = 0.02")
    log, rows, files = run(exe, sweep.replace("nsteps = 1", "nsteps = 3"), 4)
    if ("one certified solve" in log or [row[0] for row in rows] != [0, 0.01, 0.02]
            or rows[0][1:] == rows[-1][1:]):
        raise ValueError("Nonzero kx sweep was collapsed")

    blocks = files["parts.dat"].decode().split("# k_index = ")
    if len(blocks) != 3 or blocks[0].strip():
        raise ValueError("Expected two indexed QW character blocks")
    for k, block in zip((1, 3), blocks[1:]):
        index, *data = block.splitlines()
        if int(index) != k:
            raise ValueError(f"Expected QW character at index {k}")
        expected = []
        for state in range(1, 13):
            name = f"eigenfunctions_k_{k:05d}_ev_{state:05d}.dat"
            wave = np.loadtxt(files[name].splitlines())
            dz = (wave[-1, 0] - wave[0, 0]) / (len(wave) - 1)
            expected.append(dz * np.sum(wave[:, 1:] ** 2, axis=0))
        # Both exported amplitudes and integrated weights have six significant digits.
        np.testing.assert_allclose(np.loadtxt(data), expected, rtol=2e-5, atol=1e-10)


if __name__ == "__main__":
    check(Path(sys.argv[1]).resolve())
