#!/bin/bash
# COVERAGE: observable=landau_levels geometry=bulk material=GaAs
# COVERAGE: observable=landau_levels geometry=bulk material=InAs
# Integration test: Landau mode (confinement="landau") bulk band structure regression
# Args: <bandStructure_exe> <config_file> <ref_data_dir> <compare_script>
set -euo pipefail

EXE=$(realpath "$1")
CONFIG="$2"
REF_DIR="$3"
COMPARE="$4"

WORKDIR=$(mktemp -d)
trap 'rm -rf -- "$WORKDIR"' EXIT

# Setup
/bin/cp "$CONFIG" "$WORKDIR/input.toml"
mkdir -p "$WORKDIR/output"

(cd "$WORKDIR" && "$EXE" > test_output.log 2>&1) || {
    rc=$?
    echo "FAIL: bandStructure returned exit code $rc for $CONFIG"
    cat "$WORKDIR/test_output.log"
    exit 1
}

python3 "$COMPARE" "$REF_DIR/eigenvalues.dat" "$WORKDIR/output/eigenvalues.dat" --tolerance 1e-8

python3 "$(dirname "$0")/../regression/check_landau.py" fan "$WORKDIR"
