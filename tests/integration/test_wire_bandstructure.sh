#!/bin/bash
# COVERAGE: observable=CB_ground_state geometry=wire material=GaAs
# Integration test: wire band structure regression
# Args: <bandStructure_exe> <config_file> <ref_data_dir> <compare_script>
set -euo pipefail

EXE="$1"
CONFIG="$2"
REF_DIR="$3"
COMPARE="$4"
EXPECTED_STATES=24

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
# row and the exact 16 VB + 8 CB public state count before comparing values.
DATA_ROWS=$(awk '$1 ~ /^[-+0-9]/ {count++} END {print count + 0}' "$WORKDIR/output/eigenvalues.dat")
DATA_COLS=$(awk '$1 ~ /^[-+0-9]/ {print NF; exit}' "$WORKDIR/output/eigenvalues.dat")
if [ "$DATA_ROWS" -ne 1 ] || [ "$DATA_COLS" -ne $((EXPECTED_STATES + 1)) ]; then
    echo "FAIL: expected one k=0 row with $EXPECTED_STATES states, got rows=$DATA_ROWS columns=$DATA_COLS"
    cat test_output.log
    exit 1
fi

python3 "$COMPARE" "$REF_DIR/eigenvalues.dat" "$WORKDIR/output/eigenvalues.dat" --tolerance 1e-8

# Check parts.dat exists and has correct dimensions (nev rows x 8 columns)
if [ ! -f "$WORKDIR/output/parts.dat" ]; then
    echo "FAIL: parts.dat not produced"
    exit 1
fi

PARTS_ROWS=$(grep -v '^#' "$WORKDIR/output/parts.dat" | grep -v '^$' | wc -l)
PARTS_COLS=$(awk '/^[^#]/&&/[^[:space:]]/{print; exit}' "$WORKDIR/output/parts.dat" | wc -w)
if [ "$PARTS_COLS" -ne 8 ]; then
    echo "FAIL: parts.dat has $PARTS_COLS columns, expected 8"
    exit 1
fi
if [ "$PARTS_ROWS" -ne "$EXPECTED_STATES" ]; then
    echo "FAIL: parts.dat has $PARTS_ROWS rows, expected $EXPECTED_STATES"
    exit 1
fi
echo "PASS: parts.dat has $PARTS_ROWS rows x $PARTS_COLS columns"

# Check eigenfunctions files use new naming convention
EIGENFUNCTION_COUNT=$(find "$WORKDIR/output" -maxdepth 1 -type f \
    -name 'eigenfunctions_k_00001_ev_*.dat' | wc -l)
if [ "$EIGENFUNCTION_COUNT" -ne "$EXPECTED_STATES" ]; then
    echo "FAIL: found $EIGENFUNCTION_COUNT eigenfunction files, expected $EXPECTED_STATES"
    exit 1
fi
echo "PASS: eigenfunctions files use correct naming convention and count"
