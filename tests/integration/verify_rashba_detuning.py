"""Fixed-kz wire control at 6 T. No phase or historical acceptance claim."""
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import tomllib


def full_gap(path):
    levels = []
    for line in path.read_text().splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        index, energy = line.split()
        if int(index) != len(levels) + 1 or not math.isfinite(float(energy)):
            raise ValueError(f"Invalid eigenvalue row: {line}")
        levels.append(float(energy))
    levels.sort()
    if len(levels) != 4 or any(abs(a + b) > 1e-10 for a, b in zip(levels, reversed(levels))):
        raise ValueError(f"Expected two particle-hole pairs, got {levels}")
    return 2 * min(map(abs, levels))


def run(exe, text):
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        (root / "input.toml").write_text(text)
        (root / "output").mkdir()
        subprocess.run([exe], cwd=root, check=True, timeout=300)
        return full_gap(root / "output/bdg_eigenvalues.dat")


def main(exe, config):
    original = config.read_text()
    aligned = original.replace("mu = 0.637928", "mu = 0.636095")
    expected = tomllib.loads(original)
    bdg = expected["bdg"]
    if bdg["B_vec"] != [6, 0, 0] or bdg["kz"] != 0 or bdg["mu"] != 0.637928:
        raise ValueError("Unexpected Rashba reference point")
    # Normal-state conduction doublet at Gamma, independently measured in HANDOFF.md.
    bdg["mu"] = 0.636095
    if tomllib.loads(aligned) != expected:
        raise ValueError("Control must change only the chemical potential")
    detuned_gap = run(exe, original)
    aligned_gap = run(exe, aligned)
    print(f"Full gaps (meV): detuned={detuned_gap*1000:.6f}, aligned={aligned_gap*1000:.6f}")
    # Isolated-doublet estimate, allowing 10 micro-eV for band mixing.
    splitting = abs(bdg["g_factor"]) * 5.7883818012e-5 * 6
    prediction = abs(splitting - 2 * bdg["delta_0"])
    if abs(aligned_gap - prediction) > 1e-5 or aligned_gap >= detuned_gap:
        raise SystemExit("FAIL: expected a smaller gap near the aligned doublet estimate")


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve(), Path(sys.argv[2]))
