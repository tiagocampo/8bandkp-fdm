#!/bin/bash
# COVERAGE: observable=g*_cb geometry=wire material=InSbW ref=certified-rejection
# Regression guard: the historical InSb window is intentionally incomplete.
# A numerical g-factor from that prefix must not be accepted as certified.
# Args: <gfactor-exe> <config-file> <reference-dir-unused> <compare-unused>
set -euo pipefail

EXE="$1"
CONFIG="$2"
WORKDIR=$(mktemp -d)
trap 'rm -rf "$WORKDIR"' EXIT

expect_rejection() {
    local dir="$1"
    if (cd "$dir" && "$EXE") >"$dir/test_output.log" 2>&1; then
        echo "FAIL: incomplete InSb wire window was accepted"
        cat "$dir/test_output.log"
        exit 1
    fi
    if [ -e "$dir/output/gfactor.dat" ]; then
        echo "FAIL: rejected wire window produced gfactor.dat"
        exit 1
    fi
}

# The original 4.7 eV cutoff includes an extra Kramers pair. This must
# fail in the eigensolver, before the complete-complement test below.
wide="$WORKDIR/wide"
mkdir -p "$wide/output" "$WORKDIR/output"
sed 's/^emax = .*/emax = 4.7/' "$CONFIG" >"$wide/input.toml"
expect_rejection "$wide"
if ! grep -Fq "wire g-factor eigenpair certification failed" "$wide/test_output.log" ||
   ! grep -Fq "requested global window=[1,12]" "$wide/test_output.log" ||
   ! grep -Fq "FEAST incomplete: info=0 returned 14 of 968 eigenpairs" "$wide/test_output.log"; then
    echo "FAIL: missing 14-for-12 rejection at the historical upper cutoff"
    cat "$wide/test_output.log"
    exit 1
fi

cp "$CONFIG" "$WORKDIR/input.toml"
expect_rejection "$WORKDIR"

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
    echo "PASS: partial wire certificate parsed; gfactor.dat remains unproduced on early rejection"
    exit 0
fi

echo "FAIL: incomplete InSb wire window did not report the certified rejection"
cat "$WORKDIR/test_output.log"
exit 1
