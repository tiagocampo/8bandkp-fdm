#!/bin/bash
# COVERAGE: observable=CB_ground_state geometry=wire material=GaAs
# Integration test: wire band structure regression
# Args: <bandStructure_exe> <config_file> <ref_data_dir> <compare_script>
set -euo pipefail

EXE="$1"
CONFIG="$2"
REF_DIR="$3"
COMPARE="$4"
WORKDIR=$(mktemp -d)
trap 'rm -rf "$WORKDIR"' EXIT
cp "$CONFIG" "$WORKDIR/input.toml"
mkdir -p "$WORKDIR/output"
(cd "$WORKDIR" && timeout 600 "$EXE") >"$WORKDIR/test_output.log" 2>&1 || {
    cat "$WORKDIR/test_output.log"
    exit 1
}

python3 "$(dirname "$COMPARE")/check_wire_gamma.py" "$WORKDIR/output" 16 8
python3 "$COMPARE" "$REF_DIR/eigenvalues.dat" "$WORKDIR/output/eigenvalues.dat" --tolerance 1e-8

EXPECTED_STATES=24
# Check eigenfunctions files use new naming convention
EIGENFUNCTION_COUNT=$(find "$WORKDIR/output" -maxdepth 1 -type f \
    -name 'eigenfunctions_k_00001_ev_*.dat' | wc -l)
if [ "$EIGENFUNCTION_COUNT" -ne "$EXPECTED_STATES" ]; then
    echo "FAIL: found $EIGENFUNCTION_COUNT eigenfunction files, expected $EXPECTED_STATES"
    exit 1
fi
echo "PASS: eigenfunctions files use correct naming convention and count"
