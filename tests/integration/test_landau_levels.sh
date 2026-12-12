#!/bin/bash
# COVERAGE: observable=landau_levels geometry=bulk material=InAs
# Integration test: Zeeman splitting for InAs at B=5T
# Verifies conduction band eigenvalues show correct Zeeman splitting
# Delta_E = g_factor * mu_B * B where mu_B = 5.788e-5 eV/T
# Args: <bandStructure_exe> <config_file>
set -euo pipefail

EXE=$(realpath "$1")
CONFIG="$2"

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

python3 "$(dirname "$0")/../regression/check_landau.py" bulk "$WORKDIR"
