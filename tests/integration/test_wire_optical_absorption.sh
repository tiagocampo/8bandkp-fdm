#!/bin/bash
# Direct opticalProperties regression for near-gap wire TE/TM absorption.
set -euo pipefail

EXE="$1"
CONFIG="$2"
VERIFY="$3"

WORKDIR=$(mktemp -d)
trap 'rm -rf "$WORKDIR"' EXIT

cp "$CONFIG" "$WORKDIR/input.toml"
mkdir -p "$WORKDIR/output"
cd "$WORKDIR"
OMP_NUM_THREADS=2 MKL_NUM_THREADS=1 "$EXE" > test_output.log 2>&1 || {
    echo "FAIL: opticalProperties returned nonzero"
    cat test_output.log
    exit 1
}

python3 "$VERIFY" output/absorption_TE.dat output/absorption_TM.dat
