#!/bin/bash
# COVERAGE: observable=stark_shift geometry=QW material=GaAs/AlGaAs
# Integration test: QCSE GaAs/AlGaAs QW with electric field from config EFParams
# Validates the spectrum with the independent QW and Stark physical contracts.
set -euo pipefail

EXE="$1"
CONFIG="$2"
REF_DIR="$3"
VERIFY_STARK="$(dirname "$0")/verify_stark_shift.py"
ZERO_FIELD_CONFIG="$(dirname "$CONFIG")/sc_qcse_gaas_algaas.toml"

WORKDIR=$(mktemp -d)
trap "rm -rf $WORKDIR" EXIT

mkdir -p "$WORKDIR/no_field/output" "$WORKDIR/with_field/output"
/bin/cp "$ZERO_FIELD_CONFIG" "$WORKDIR/no_field/input.toml"
/bin/cp "$CONFIG" "$WORKDIR/with_field/input.toml"

cd "$WORKDIR/no_field"
"$EXE" > test_output.log 2>&1
RC=$?
if [ $RC -ne 0 ]; then
    echo "FAIL: zero-field bandStructure returned exit code $RC"
    cat test_output.log
    exit 1
fi
if [ ! -f "$WORKDIR/no_field/output/eigenvalues.dat" ]; then
    echo "FAIL: zero-field eigenvalues.dat not produced"
    exit 1
fi

cd "$WORKDIR/with_field"
"$EXE" > test_output.log 2>&1
RC=$?
if [ $RC -ne 0 ]; then
    echo "FAIL: bandStructure returned exit code $RC"
    cat test_output.log
    exit 1
fi

if [ ! -f "$WORKDIR/with_field/output/eigenvalues.dat" ]; then
    echo "FAIL: eigenvalues.dat not produced"
    exit 1
fi

python3 "$VERIFY_STARK" "$CONFIG" \
    "$WORKDIR/no_field/output/eigenvalues.dat" \
    "$WORKDIR/with_field/output/eigenvalues.dat"

# QW benchmark checks on the zero-field reference data
VERIFY_QW="$(dirname "$0")/verify_qw_benchmarks.py"
if [ -f "$VERIFY_QW" ]; then
    python3 "$VERIFY_QW" "$WORKDIR/no_field/output/eigenvalues.dat" "$ZERO_FIELD_CONFIG"
fi
