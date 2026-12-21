#!/bin/bash
# COVERAGE: observable=CB_ground_state geometry=wire material=GaAs
# Integration test: optional external_field and strain sections must not
# consume subsequent solver settings in wire configs.
#
# Verifies that a staged DENSE/FULL wire run certifies its requested states
# and that the parsed strain section produces strain.dat.
#
# Args:
#   <bandStructure_exe> <wire_dense_cfg> <wire_strain_cfg>
set -euo pipefail

EXE=$(realpath "$1")
DENSE_CFG=$(realpath "$2")
STRAIN_CFG=$(realpath "$3")

run_case() {
    local cfg="$1"
    local workdir
    workdir=$(mktemp -d)
    /bin/cp "$cfg" "$workdir/input.toml"
    sed -i 's/^nsteps = .*/nsteps = 3/' "$workdir/input.toml"
    sed -i 's/^nx = .*/nx = 7/' "$workdir/input.toml"
    sed -i 's/^ny = .*/ny = 7/' "$workdir/input.toml"
    sed -i '/^\[solver\]$/,/^\[/ {
        s/^method = .*/method = "DENSE"/
        s/^mode = .*/mode = "FULL"/
        s/^emin = .*/emin = 0.0/
        s/^emax = .*/emax = 0.0/
        /^emax = /a\
m0 = 0
    }' "$workdir/input.toml"
    mkdir -p "$workdir/output"
    local rc=0
    (
        cd "$workdir"
        "$EXE" > test_output.log 2>&1
    ) || rc=$?
    if [ "$rc" -ne 0 ]; then
        echo "FAIL: bandStructure returned exit code $rc" >&2
        cat "$workdir/test_output.log" >&2
        return "$rc"
    fi
    echo "$workdir"
}

WORKDIR_DENSE=$(run_case "$DENSE_CFG")
trap 'rm -rf "$WORKDIR_DENSE" "${WORKDIR_STRAIN:-}"' EXIT

# Verify the staged DENSE/FULL solver completed the exact certified state request.
if ! grep -Eq 'Found[[:space:]]+24[[:space:]]+certified eigenvalues[[:space:]]+\(requested[[:space:]]+24[[:space:]]*\)' "$WORKDIR_DENSE/test_output.log"; then
    echo "FAIL: staged DENSE/FULL solver did not certify 24 states"
    cat "$WORKDIR_DENSE/test_output.log"
    exit 1
fi

# The three-point sweep must report every branch, including the final sample.
awk '
    /^#/ || !NF { next }
    NF != 12 || $3 < 1 || $3 > 24 || seen[$1, $3]++ { exit 1 }
    { count[$1]++ }
    END {
        for (k in count) {
            if (count[k] != 24) exit 1
            points++
        }
        if (points != 3) exit 1
    }
' "$WORKDIR_DENSE/output/wire_kz_identity.dat" || {
    echo "FAIL: expected 24 distinct wire branches at each of three kz points"
    exit 1
}

WORKDIR_STRAIN=$(run_case "$STRAIN_CFG")

# Verify strain computation ran by checking for strain.dat output
if [ ! -f "$WORKDIR_STRAIN/output/strain.dat" ]; then
    echo "FAIL: strain.dat was not produced for strained wire config"
    cat "$WORKDIR_STRAIN/test_output.log"
    exit 1
fi

# Verify strain output is non-empty (has data rows beyond header)
STRAIN_LINES=$(grep -c -v '^#' "$WORKDIR_STRAIN/output/strain.dat" 2>/dev/null || echo 0)
if [ "$STRAIN_LINES" -lt 1 ]; then
    echo "FAIL: strain.dat has no data rows"
    cat "$WORKDIR_STRAIN/test_output.log"
    exit 1
fi

echo "PASS: wire optional-section parsing preserves solver and strain settings"
