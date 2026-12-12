#!/bin/bash
# COVERAGE: observable=CB_ground_state geometry=wire material=InAs/GaAs-core-shell
# Integration test: InAs/GaAs core-shell wire with strain (Stier & Bimberg benchmark)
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

python3 "$(dirname "$COMPARE")/check_wire_gamma.py" "$WORKDIR/output" 8 4
python3 "$COMPARE" "$REF_DIR/eigenvalues.dat" "$WORKDIR/output/eigenvalues.dat" --tolerance 1e-5


echo "PASS: InAs/GaAs core-shell wire eigenvalues match"
