#!/usr/bin/env python3
"""Report the limits of a single-state wire BdG polarization artifact.

The emitted fourth column repeats one half-wire integral on every row.  It
does not contain an independent accidental-state reference, so the historical
four-to-one comparison cannot be evaluated and the verdict is inconclusive.
An optional explicit artifact may be parsed for inspection; no physical solve
or magnetic-field scan is launched by this entry point.
"""
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
CONFIG = REPO / "tests" / "regression" / "configs" / "wire_inas_gaas_bdg_topological.toml"
EXECUTABLE = REPO / "build" / "src" / "topologicalAnalysis"


def gate_row_colormap_present(repo_root, mu_target=0.6601, mu_tol=0.0001):
    """Return True iff `output/z2_phase_diagram.dat` has a row with
    mu ≈ mu_target (± mu_tol) and z2 == -1.

    This is a separate projected witness and cannot replace polarization data.
    """
    colormap = Path(repo_root) / "output" / "z2_phase_diagram.dat"
    if not colormap.exists():
        return False
    with open(colormap) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) < 4:
                continue
            try:
                mu = float(parts[1])
                z2 = int(float(parts[2]))
            except ValueError:
                continue
            if abs(mu - mu_target) <= mu_tol and z2 == -1:
                return True
    return False


def run_topological_analysis(workdir):
    """Legacy isolated runner, retained for callers; main does not invoke it."""
    if not CONFIG.exists():
        print(f"FAIL: config not found: {CONFIG}")
        sys.exit(1)
    if not EXECUTABLE.exists():
        print(f"FAIL: executable not built: {EXECUTABLE}")
        sys.exit(1)

    # The executable reads input.toml by name; stage it away from user files.
    input_toml = Path(workdir) / "input.toml"
    text = CONFIG.read_text()
    text = text.replace("B_vec = [0.0, 0.0, 0.0]", "B_vec = [3.0, 0.0, 0.0]")
    input_toml.write_text(text)

    result = subprocess.run(
        [str(EXECUTABLE)],
        cwd=str(workdir), capture_output=True, text=True, timeout=600
    )
    if result.returncode != 0:
        print(f"FAIL: topologicalAnalysis exited {result.returncode}")
        print(f"stderr: {result.stderr}")
        sys.exit(1)


def parse_polarization(path):
    """Parse output/majorana_polarization.dat. Returns (P_M_array, half_wire_integral).

    A missing artifact is inconclusive when a Pfaffian row exists and is
    otherwise an input failure; neither case supplies polarization data.
    """
    if not path.exists():
        if gate_row_colormap_present(path.parent.parent):
            print(f"INCONCLUSIVE: {path} not produced; a Pfaffian row does not supply polarization evidence")
            sys.exit(2)
        else:
            print(f"FAIL: {path} not produced by topologicalAnalysis AND slim Pfaffian "
                  f"gate row absent from output/z2_phase_diagram.dat (ticket 05).")
            sys.exit(1)
    rows = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            rows.append((int(parts[0]), float(parts[1]), float(parts[2]), float(parts[3])))
    if not rows:
        print(f"FAIL: {path} is empty")
        sys.exit(1)
    return rows


def main():
    if len(sys.argv) > 2:
        print("Usage: verify_majorana_polarization.py [explicit-polarization-file]")
        return 2
    if len(sys.argv) == 2:
        rows = parse_polarization(Path(sys.argv[1]))
        print(f"Read {len(rows)} polarization rows from one state.")
    print("INCONCLUSIVE: a single-state profile supplies no independent accidental-state reference;")
    print("the historical four-to-one comparison and Majorana certification cannot be evaluated.")
    return 2


if __name__ == "__main__":
    sys.exit(main())
