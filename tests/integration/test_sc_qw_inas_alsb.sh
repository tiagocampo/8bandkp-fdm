#!/bin/bash
# COVERAGE: observable=SC_convergence geometry=QW material=InAsW/AlSbW ref=Winkler2003
# Integration test: InAs/AlSb QW self-consistent (narrow-gap Type-II, Winkler parameters)
# Args: <bandStructure_exe> <config_file> <ref_data_dir> <compare_script>
set -euo pipefail

EXE="$1"
CONFIG="$2"
REF_DIR="$3"
COMPARE="$4"

VERIFY_SC="$(realpath "$(dirname "$0")/verify_sc_benchmarks.py")"
WORKDIR=$(mktemp -d)
trap 'rm -rf "$WORKDIR"' EXIT

/bin/cp "$CONFIG" "$WORKDIR/input.toml"
mkdir -p "$WORKDIR/output"

cd "$WORKDIR"
RC=0
"$EXE" > test_output.log 2>&1 || RC=$?
if [ $RC -ne 0 ]; then
    echo "FAIL: bandStructure returned exit code $RC"
    cat test_output.log
    exit 1
fi

if [ ! -f "$WORKDIR/output/eigenvalues.dat" ]; then
    echo "FAIL: eigenvalues.dat not produced"
    exit 1
fi

# Check that SC convergence message appears in output
if ! grep -q "SC loop converged" test_output.log; then
    echo "FAIL: SC loop did not converge"
    cat test_output.log
    exit 1
fi

# Verify W-variant materials were used
if ! grep -q "InAsW" test_output.log; then
    echo "FAIL: InAsW material not detected in output"
    cat test_output.log
    exit 1
fi

if ! grep -q "AlSbW" test_output.log; then
    echo "FAIL: AlSbW material not detected in output"
    cat test_output.log
    exit 1
fi

# Report both checks even when the historical spectrum differs.
compare_rc=0
python3 "$COMPARE" "$REF_DIR/eigenvalues.dat" "$WORKDIR/output/eigenvalues.dat" --tolerance 1e-8 || compare_rc=$?
python3 "$VERIFY_SC" "$WORKDIR/test_output.log" "$WORKDIR/output/eigenvalues.dat" "$WORKDIR/input.toml"
exit "$compare_rc"
