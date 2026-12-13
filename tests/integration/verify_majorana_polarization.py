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
    """Read the requested polarization rows independently of any nearby phase map."""
    if not path.is_file():
        print(f"FAIL: polarization file missing or not a file: {path}")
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
