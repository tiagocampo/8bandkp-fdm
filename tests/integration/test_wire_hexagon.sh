#!/bin/bash
# COVERAGE: observable=CB_ground_state geometry=wire material=GaAs
# The historical hexagon setting leaves every cell inside the shape.
# This regression covers the interior box and does not exercise cut cells.
# Args: <bandStructure_exe> <config_file> <ref_data_file> <compare_script>
set -euo pipefail

EXE="$1"
CONFIG="$2"
REF_FILE="$3"
COMPARE="$4"
EXPECTED_STATES=12

WORKDIR=$(mktemp -d)
trap "rm -rf $WORKDIR" EXIT

# Setup
/bin/cp "$CONFIG" "$WORKDIR/input.toml"
mkdir -p "$WORKDIR/output"

# Run
cd "$WORKDIR"
"$EXE" > test_output.log 2>&1 || {
    echo "FAIL: bandStructure returned exit code $?"
    cat test_output.log
    exit 1
}

# Compare eigenvalues
if [ ! -f "$WORKDIR/output/eigenvalues.dat" ]; then
    echo "FAIL: eigenvalues.dat not produced"
    exit 1
fi

# The physics-facing fixture is deliberately k=0-only. Require exactly one
# row and the exact 8 VB + 4 CB public state count before comparing values.
DATA_ROWS=$(awk '$1 ~ /^[-+0-9]/ {count++} END {print count + 0}' "$WORKDIR/output/eigenvalues.dat")
DATA_COLS=$(awk '$1 ~ /^[-+0-9]/ {print NF; exit}' "$WORKDIR/output/eigenvalues.dat")
if [ "$DATA_ROWS" -ne 1 ] || [ "$DATA_COLS" -ne $((EXPECTED_STATES + 1)) ]; then
    echo "FAIL: expected one k=0 row with $EXPECTED_STATES states, got rows=$DATA_ROWS columns=$DATA_COLS"
    cat test_output.log
    exit 1
fi

python3 "$COMPARE" "$REF_FILE" "$WORKDIR/output/eigenvalues.dat" --tolerance 1e-8

echo "PASS: wire interior-box eigenvalues match golden data"
