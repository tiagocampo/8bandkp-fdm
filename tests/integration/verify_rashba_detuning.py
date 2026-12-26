"""Fixed-kz InAs wire gaps at 6 T. These samples cannot establish a phase."""
# COVERAGE: observable=rashba_gap geometry=wire material=InAs ctest=regression_topology_rashba_phase
import argparse
import math
from pathlib import Path
import re
import subprocess
import tempfile
import tomllib


# Independently measured normal-state conduction doublet at Gamma (HANDOFF.md).
CB_GAMMA = 0.636095
HISTORICAL_MU = 0.637928
MIXING_TOL = 1e-5


def full_gap(output, log):
    spectrum = (output / "bdg_eigenvalues.dat").read_text()
    counts = re.findall(r"Eigenvalues found:\s*(\d+)", log)
    declared = re.findall(r"^# n_eigenvalues =\s*(\d+)", spectrum, re.MULTILINE)
    if counts != ["4"] or declared != counts:
        raise ValueError("Expected four eigenvalues in the log and spectrum header")

    levels = []
    for line in spectrum.splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        index, energy = line.split()
        if index != str(len(levels) + 1) or not math.isfinite(float(energy)):
            raise ValueError(f"Invalid eigenvalue row: {line}")
        levels.append(float(energy))
    levels.sort()
    if len(levels) != 4 or any(abs(a + b) > 1e-10 for a, b in zip(levels, reversed(levels))):
        raise ValueError(f"Expected two particle-hole pairs, got {levels}")

    # Use the spectrum for the limits. The summary rounds to six decimals in eV.
    gap = 2 * min(map(abs, levels))
    summary = (output / "topology_result.dat").read_text()
    values = re.findall(r"^# Min gap \(eV\):[ \t]*(\S+)", summary, re.MULTILINE)
    if len(values) != 1 or not math.isclose(float(values[0]), gap, rel_tol=0, abs_tol=0.5e-6 + 1e-14):
        raise ValueError("Summary gap disagrees with BdG eigenvalues")
    return gap


def run(exe, text):
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        (root / "input.toml").write_text(text)
        (root / "output").mkdir()
        result = subprocess.run([exe], cwd=root, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, text=True, timeout=300)
        if result.returncode:
            raise SystemExit(f"FAIL: topologicalAnalysis returned {result.returncode}\n{result.stdout}")
        return full_gap(root / "output", result.stdout)


def main(exe, config, aligned):
    text = config.read_text()
    expected = tomllib.loads(text)
    bdg = expected["bdg"]
    if (bdg["B_vec"] != [6, 0, 0] or bdg["kz"] != 0 or bdg["mu"] != CB_GAMMA
            or bdg["g_factor"] != 2 or bdg["delta_0"] != 0.0002):
        raise ValueError("Unexpected Rashba reference point")
    if not aligned:
        text = text.replace(f"mu = {CB_GAMMA}", f"mu = {HISTORICAL_MU}")
        bdg["mu"] = HISTORICAL_MU
        if tomllib.loads(text) != expected:
            raise ValueError("Control must change only the chemical potential")

    gap = run(exe, text)
    # Bare-spin shifts are +/- g mu_B B / 2. Allow 10 micro-eV for band mixing
    # in the isolated-doublet estimate, as in the original aligned control.
    splitting = abs(bdg["g_factor"]) * 5.7883818012e-5 * bdg["B_vec"][0]
    aligned_estimate = abs(2 * bdg["delta_0"] - splitting)
    detuned_estimate = abs(2 * math.hypot(CB_GAMMA - HISTORICAL_MU, bdg["delta_0"]) - splitting)
    # Disjoint bounds preserve gap(aligned) < gap(detuned) across the two
    # independent tests without repeating the aligned FEAST solve.
    if aligned_estimate + MIXING_TOL >= detuned_estimate - MIXING_TOL:
        raise ValueError("Detuning control cannot distinguish the two gaps")
    prediction = aligned_estimate if aligned else detuned_estimate
    print(f"mu={bdg['mu']} eV, full gap={gap*1000:.9f} meV, estimate={prediction*1000:.9f} meV")
    if aligned and not 0.00005 <= gap <= 0.002:
        raise SystemExit("FAIL: Rashba wire gap outside [0.05, 2.0] meV")
    if abs(gap - prediction) > MIXING_TOL:
        raise SystemExit("FAIL: wire gap disagrees with isolated-doublet estimate")
    print("PASS: aligned wire gap" if aligned else "PASS: historical detuning control")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    parser.add_argument("config", type=Path)
    parser.add_argument("--aligned", action="store_true", help="Use the aligned reference point")
    args = parser.parse_args()
    main(args.exe.resolve(), args.config, args.aligned)
