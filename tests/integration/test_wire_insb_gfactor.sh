#!/bin/bash
# COVERAGE: observable=g*_cb geometry=wire material=InSbW ref=certified-rejection
# Regression guard: the historical InSb window is intentionally incomplete.
# A numerical g-factor from that prefix must not be accepted as certified.
# Args: <gfactor-exe> <config-file> <reference-dir-unused> <compare-unused>
set -u

EXE="$1"
CONFIG="$2"
WORKDIR=$(mktemp -d)
trap 'rm -rf "$WORKDIR"' EXIT

/bin/cp "$CONFIG" "$WORKDIR/input.toml"
mkdir -p "$WORKDIR/output"

set +e
(cd "$WORKDIR" && "$EXE") >"$WORKDIR/test_output.log" 2>&1
RC=$?
set -e

if [ "$RC" -eq 0 ]; then
    echo "FAIL: incomplete InSb wire window was accepted"
    cat "$WORKDIR/test_output.log"
    exit 1
fi

if grep -Fq "wire g-factor Lowdin certification failed" "$WORKDIR/test_output.log" \
    && grep -Fq "complete complement gate failed" "$WORKDIR/test_output.log" \
    && grep -Fq "solver_complete=false" "$WORKDIR/test_output.log"; then
    CERTIFICATE="$WORKDIR/output/gfactor_certificate.dat"
    if [ ! -f "$CERTIFICATE" ]; then
        echo "FAIL: typed Lowdin rejection did not write its certificate"
        cat "$WORKDIR/test_output.log"
        exit 1
    fi
    for expected in "status=expected-rejection" "complete_complement=false" \
                    "solver_complete=false" "complement_count=0"; do
        if ! grep -qx "$expected" "$CERTIFICATE"; then
            echo "FAIL: typed rejection certificate has wrong alias: $expected"
            cat "$CERTIFICATE"
            exit 1
        fi
    done
    if ! grep -Fq "complete complement gate failed" "$CERTIFICATE"; then
        echo "FAIL: typed rejection certificate lacks the gate diagnostic"
        cat "$CERTIFICATE"
        exit 1
    fi
    if [ -e "$WORKDIR/output/gfactor.dat" ]; then
        echo "FAIL: early typed rejection unexpectedly mutated legacy gfactor.dat"
        cat "$WORKDIR/output/gfactor.dat"
        exit 1
    fi
    echo "PASS: partial wire certificate parsed; gfactor.dat remains unproduced on early rejection"
    exit 0
fi

echo "FAIL: incomplete InSb wire window did not report the certified rejection"
cat "$WORKDIR/test_output.log"
exit 1
