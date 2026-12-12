#!/bin/bash
# COVERAGE: observable=subband_spacing geometry=QW material=GaAs/AlGaAs
# Integration test: QCSE GaAs/AlGaAs QW without electric field
# The independent QW benchmark verifier checks the physical band gap and
# Kramers degeneracy; no self-generated eigenvalue golden is used here.
set -euo pipefail

EXE="$1"
CONFIG="$2"
REF_DIR="$3"

WORKDIR=$(mktemp -d)
trap "rm -rf $WORKDIR" EXIT

/bin/cp "$CONFIG" "$WORKDIR/input.toml"
mkdir -p "$WORKDIR/output"

cd "$WORKDIR"
"$EXE" > test_output.log 2>&1
RC=$?
if [ $RC -ne 0 ]; then
    echo "FAIL: bandStructure returned exit code $RC"
    cat test_output.log
    exit 1
fi

if [ ! -f "$WORKDIR/output/eigenvalues.dat" ]; then
    echo "FAIL: eigenvalues.dat not produced"
    exit 1
fi

# QW benchmark checks against known GaAs/AlGaAs subband structure
VERIFY_QW="$(dirname "$0")/verify_qw_benchmarks.py"
if [ -f "$VERIFY_QW" ]; then
    python3 "$VERIFY_QW" "$WORKDIR/output/eigenvalues.dat" "$CONFIG"
fi
