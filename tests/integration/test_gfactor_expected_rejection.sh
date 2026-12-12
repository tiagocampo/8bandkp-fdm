#!/bin/bash
# Integration test: an unresolved bulk Gamma-point VB target must fail loudly.
# Args: <gfactorCalculation_exe> <config_file>
set -euo pipefail

EXE="$1"
CONFIG="$2"

WORKDIR=$(mktemp -d)
trap "rm -rf $WORKDIR" EXIT

/bin/cp "$CONFIG" "$WORKDIR/input.toml"
mkdir -p "$WORKDIR/output"

cd "$WORKDIR"
RC=0
"$EXE" > test_output.log 2>&1 || RC=$?

if [ "$RC" -eq 0 ]; then
    echo "FAIL: unresolved bulk VB target unexpectedly succeeded"
    cat test_output.log
    exit 1
fi

if ! grep -qi "unresolved" test_output.log; then
    echo "FAIL: rejection did not identify the unresolved target"
    cat test_output.log
    exit 1
fi

CERTIFICATE="$WORKDIR/output/gfactor_certificate.dat"
if [ ! -f "$CERTIFICATE" ] || ! grep -qx "status=expected-rejection" "$CERTIFICATE"; then
    echo "FAIL: expected-rejection certificate was not written"
    cat test_output.log
    exit 1
fi

for expected in "complete_complement=false" "solver_complete=false" "complement_count=0"; do
    if ! grep -qx "$expected" "$CERTIFICATE"; then
        echo "FAIL: rejection certificate has wrong typed alias: $expected"
        cat "$CERTIFICATE"
        exit 1
    fi
done

if ! grep -qi "HH/LH" "$CERTIFICATE"; then
    echo "FAIL: rejection certificate lacks the HH/LH physical reason"
    cat "$CERTIFICATE"
    exit 1
fi

echo "PASS: unresolved bulk VB target rejected with physical diagnostic"
