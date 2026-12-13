#!/bin/bash
# Issue 07 (U10): 2D wire BdG minigap colormap regression.
# Five fields and two chemical potentials at fixed kz=0.
# AC: colormap is non-flat (gap varies across the grid). Compares against
# golden reference at tests/regression/data/.
#
# Args: <topologicalAnalysis_exe> <config_file> <golden_phase_dat>
set -euo pipefail
EXE="$(realpath "$1")"
CONFIG="$(realpath "$2")"
GOLDEN="$(realpath "$3")"

WORKDIR=$(mktemp -d)
trap 'rm -rf "$WORKDIR"' EXIT

cp "$CONFIG" "$WORKDIR/input.toml"

cd "$WORKDIR"
OMP_NUM_THREADS=4 "$EXE" > run.log 2>&1 || {
  echo "FAIL: topologicalAnalysis exited non-zero on 2D config"
  tail -20 run.log | sed 's/^/  /'
  exit 1
}

if [ ! -f output/z2_phase_diagram.dat ]; then
  echo "FAIL: output/z2_phase_diagram.dat not produced"
  exit 1
fi

# A local projection cannot certify a phase boundary.
if ! grep -q 'Z2 phase undetermined' output/z2_phase_diagram.dat ||
   ! grep -q 'projected_sign' output/z2_phase_diagram.dat ||
   ! grep -q 'Z2 transitions undetermined' output/z2_transitions.dat ||
   grep -Eq '^[[:space:]]*[^#[:space:]]' output/z2_transitions.dat ||
   ! grep -q 'Z2 transitions undetermined' run.log; then
  echo "FAIL: fixed-kz projection must leave the Z2 phase undetermined"
  exit 1
fi

python3 - "$GOLDEN" "output/z2_phase_diagram.dat" <<'PYEOF'
"""Check numerical gaps. Projected signs alone do not establish a transition."""
import math
import sys

GOLDEN = sys.argv[1]
ACTUAL = sys.argv[2]


def read_phase(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            parts = line.split()
            row = list(map(float, parts))
            if len(row) != 4 or not all(map(math.isfinite, row)) or row[3] < 0:
                raise SystemExit(f"FAIL: invalid phase row in {path}: {line}")
            if row[2] not in (-1, 0, 1):
                raise SystemExit(f"FAIL: invalid projected sign in {path}: {line}")
            rows.append(row)
    return rows


golden = read_phase(GOLDEN)
actual = read_phase(ACTUAL)

if len(golden) != 10 or len(actual) != 10:
    print(f"FAIL: row count mismatch (golden={len(golden)}, actual={len(actual)})")
    sys.exit(1)

with open("output/topology_result.dat") as fh:
    summary = fh.read().splitlines()
if "# Z2 invariant: undetermined (fixed-kz projection)" not in summary:
    raise SystemExit("FAIL: fixed-kz summary must leave Z2 undetermined")
reported = [float(line.split(":")[1]) for line in summary if line.startswith("# Sampled min gap (eV):")]
if len(reported) != 1 or not math.isclose(reported[0], min(row[3] for row in actual), rel_tol=1e-8):
    raise SystemExit("FAIL: summary minimum differs from sampled gap map")

# ADR 0008 §4 uses the minigap as the numerical observable.
max_gap_err = 0.0
for g, a in zip(golden, actual):
    if abs(g[0] - a[0]) > 1e-9 or abs(g[1] - a[1]) > 1e-9:
        print(f"FAIL: grid point mismatch B={g[0]} mu={g[1]} vs B={a[0]} mu={a[1]}")
        sys.exit(1)
    max_gap_err = max(max_gap_err, abs(g[3] - a[3]))

if max_gap_err > 1e-8:
    print(f"FAIL: max gap drift {max_gap_err:.3e} eV exceeds 1e-8 tolerance")
    sys.exit(1)

# The original field range ends before reopening. Require non-flatness
# with strong suppression at both chemical potentials. Retain the historical
# near/far diagnostic for comparison without certifying a phase change.
for mu in (0.6491, 0.6493):
    curve = [row[3] for row in actual if row[1] == mu]
    if len(curve) != 5 or not all(a > b for a, b in zip(curve, curve[1:])):
        raise SystemExit(f"FAIL: non-decreasing gap or missing field at mu={mu}: {curve}")
    if curve[0] <= 5 * curve[-1]:
        raise SystemExit(f"FAIL: expected >5x gap suppression at mu={mu}")
near_max = max(row[3] for row in actual if 1.25 <= row[0] <= 2.5)
far_min = min(row[3] for row in actual if row[0] < 0.5 or row[0] > 4.0)
print(f"INFO: historical far/near ratio {far_min/near_max:.4f}; no reopening claimed")
print(f"PASS: 10 fixed-kz gaps agree with the full-spectrum reference to {max_gap_err:.3e} eV")
PYEOF
