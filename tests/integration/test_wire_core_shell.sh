#!/bin/bash
# COVERAGE: observable=CB_ground_state geometry=wire material=InAs/GaAs-core-shell
# Integration test: InAs/GaAs core-shell wire with strain (Stier & Bimberg benchmark)
# Args: <bandStructure_exe> <config_file> <ref_data_dir> <compare_script>
set -euo pipefail

EXE="$1"
CONFIG="$2"
REF_DIR="$3"
COMPARE="$4"
EXPECTED_STATES=12

WORKDIR=$(mktemp -d)
trap "rm -rf $WORKDIR" EXIT

# Setup
/bin/cp "$CONFIG" "$WORKDIR/input.toml"
mkdir -p "$WORKDIR/output"

# Run
cd "$WORKDIR"
"$EXE" > test_output.log 2>&1
RC=$?
if [ $RC -ne 0 ]; then
    echo "FAIL: bandStructure returned exit code $RC"
    cat test_output.log
    exit 1
fi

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

python3 "$COMPARE" "$REF_DIR/eigenvalues.dat" "$WORKDIR/output/eigenvalues.dat" --tolerance 1e-5

echo "PASS: InAs/GaAs core-shell wire eigenvalues match"
