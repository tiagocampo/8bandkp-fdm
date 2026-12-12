#!/bin/bash
# COVERAGE: observable=SC_convergence geometry=wire material=GaAs
# Integration test: SC wire self-consistent convergence regression
# Args: <bandStructure_exe> <config_file> <ref_data_dir> <compare_script>
set -euo pipefail

EXE="$1"
CONFIG="$2"
REF_DIR="$3"
COMPARE="$4"

WORKDIR=$(mktemp -d)
trap "rm -rf $WORKDIR" EXIT

# Setup
/bin/cp "$CONFIG" "$WORKDIR/input.toml"
mkdir -p "$WORKDIR/output"

# Run
cd "$WORKDIR"
if "$EXE" > test_output.log 2>&1; then
    RC=0
else
    RC=$?
fi
if [ $RC -ne 0 ]; then
    echo "FAIL: bandStructure returned exit code $RC"
    cat test_output.log
    exit 1
fi

# The undoped GaAs control has a zero potential fixed point. A printed
# "loop complete" also occurs after exhausting the iteration budget.
python3 - <<'CHECK'
from pathlib import Path
import math

def rows(name):
    lines = Path("output", name).read_text().splitlines()
    return [line.split() for line in lines if line.strip() and not line.lstrip().startswith("#")]

(flag, steps, delta, fermi), = rows("sc_summary.dat")
if not (flag == "T" and 1 <= int(steps) <= 20 and 0 <= float(delta) < 0.001
        and math.isfinite(float(fermi))):
    raise SystemExit(f"FAIL: SC convergence flag={flag}, steps={steps}, |dPhi|={delta}, mu={fermi}")
phi = rows("sc_phi.dat")
if len(phi) != 121 or not all(abs(float(v)) < 1e-12 for x, y, v in phi):
    raise SystemExit("FAIL: expected zero potential on the 11x11 undoped grid")
print(f"PASS: SC converged after {steps} steps, |dPhi|={delta}")
CHECK

# The signed kz sweep is stored as |k|. Check both endpoints as well as Gamma.
python3 "$COMPARE" "$REF_DIR/eigenvalues.dat" "$WORKDIR/output/eigenvalues.dat" --tolerance 1e-8
