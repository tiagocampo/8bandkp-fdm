"""Run the application baseline in fresh directories, without touching user data."""
import argparse
import math
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent


def require(condition, message):
    if not condition:
        raise ValueError(message)


def rows(path, count, width):
    data = [list(map(float, line.split())) for line in path.read_text().splitlines()
            if line.strip() and not line.lstrip().startswith("#")]
    require(len(data) == count and all(len(row) == width and
            all(map(math.isfinite, row)) for row in data), f"Invalid data in {path}")
    return data


def check(name, output):
    if name == "bulk_gaas_kx":
        data = rows(output / "eigenvalues.dat", 11, 9)
        ref = rows(HERE / "data" / name / "eigenvalues.dat", 11, 9)
        require(max(abs(x-y) for a, b in zip(data, ref)
                    for x, y in zip(a, b)) < 1e-5, "GaAs dispersion changed")
    elif name == "gfactor_bulk_gaas_cb":
        g = rows(output / "gfactor.dat", 1, 3)[0]
        require(all(abs(x + 0.315004) < 1e-5 for x in g), f"Unexpected g: {g}")
        require("status=certified" in (output / "gfactor_certificate.dat")
                .read_text().splitlines(), "Missing bulk certificate")
    elif name == "bulk_gaas_optics":
        for pol in ("TE", "TM"):
            spectrum = rows(output / f"absorption_{pol}.dat", 300, 2)
            require(all(a[0] < b[0] for a, b in zip(spectrum, spectrum[1:]))
                    and max(y for _, y in spectrum) > 0, f"Invalid {pol} spectrum")
    elif name.startswith("topology_"):
        require("# Z2 invariant: 1" in (output / "topology_result.dat")
                .read_text().splitlines(), "Unexpected BHZ Z2")
    elif name == "wire_gaas_full_5x5":
        k, *e = rows(output / "eigenvalues.dat", 1, 13)[0]
        require(k == 0 and e == sorted(e) and e[-1] > e[0] and
                all(abs(a-b) < 1e-5 for a, b in zip(e[::2], e[1::2])),
                "Expected six ordered pairs at Gamma")
    elif name == "qw_gaas_algaas":
        gamma = rows(output / "eigenvalues.dat", 21, 13)[0]
        spacing = 1000 * (gamma[11] - gamma[9])
        require(gamma[0] == 0 and abs(spacing - 144.36) < 0.2,
                f"Unexpected QW spacing: {spacing} meV")
    else:
        raise ValueError(name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("--quick", action="store_true", help="skip the 201-node QW")
    args = parser.parse_args()
    cases = [
        ("bandStructure", "bulk_gaas_kx"),
        ("gfactorCalculation", "gfactor_bulk_gaas_cb"),
        ("opticalProperties", "bulk_gaas_optics"),
        ("bandStructure", "wire_gaas_full_5x5"),
        ("topologicalAnalysis", "topology_bhz_z2_topological"),
    ]
    if not args.quick:
        cases.append(("bandStructure", "qw_gaas_algaas"))
    for app, name in cases:
        print("Running", name, flush=True)
        with tempfile.TemporaryDirectory() as tmp:
            shutil.copyfile(HERE / "configs" / (name + ".toml"), Path(tmp) / "input.toml")
            result = subprocess.run([args.build.resolve() / "src" / app], cwd=tmp,
                                    env=dict(os.environ, OMP_NUM_THREADS="2", MKL_NUM_THREADS="1"),
                                    stdout=subprocess.PIPE, text=True)
            if result.returncode:
                print(result.stdout)
                result.check_returncode()
            check(name, Path(tmp) / "output")
        print("PASS", name, flush=True)


if __name__ == "__main__":
    main()
