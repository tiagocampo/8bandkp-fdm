#!/bin/bash
# COVERAGE: observable=z2_invariant geometry=QW
# Integration test: topological sweep mode.
# Args: <topologicalAnalysis_exe> <config_file> <expected_model>
set -euo pipefail

EXE="$(realpath "$1")"
CONFIG="$(realpath "$2")"
EXPECTED_MODEL="$3"

WORKDIR=$(mktemp -d)
trap "rm -rf $WORKDIR" EXIT

/bin/cp "$CONFIG" "$WORKDIR/input.toml"
mkdir -p "$WORKDIR/output"

cd "$WORKDIR"
"$EXE" > test_output.log 2>&1

if ! grep -q "sweep_model=${EXPECTED_MODEL}" test_output.log; then
    echo "FAIL: expected sweep_model=${EXPECTED_MODEL}"
    cat test_output.log
    exit 1
fi

if [ ! -s "$WORKDIR/output/z2_phase_diagram.dat" ]; then
    echo "FAIL: z2_phase_diagram.dat not produced or empty"
    cat test_output.log
    exit 1
fi

if [ ! -s "$WORKDIR/output/z2_transitions.dat" ]; then
    echo "FAIL: z2_transitions.dat not produced or empty"
    cat test_output.log
    exit 1
fi

ROWS=$(awk '$1 !~ /^#/ && NF >= 4 {n++} END{print n+0}' "$WORKDIR/output/z2_phase_diagram.dat")
if [ "$ROWS" -ne 6 ]; then
    echo "FAIL: expected 6 sweep rows for nB=3,nMu=2, got $ROWS"
    cat "$WORKDIR/output/z2_phase_diagram.dat"
    exit 1
fi

awk '$1 !~ /^#/ && NF >= 4 {if ($4+0 < 0.0) bad=1} END{exit bad ? 1 : 0}' \
    "$WORKDIR/output/z2_phase_diagram.dat" || {
    echo "FAIL: sweep gap contains negative values"
    cat "$WORKDIR/output/z2_phase_diagram.dat"
    exit 1
}

check_summary() {
    # Compare at the precision of the phase diagram (ES16.8).
    awk '
        NR == FNR && !/^#/ && NF >= 4 {if (!n++ || $4 < low) low = $4; next}
        /^# Sampled min gap [(]eV[)]:/ {gap = $NF; seen++}
        /^# (Z2 invariant:|Chern number:|Min gap |Majorana |Hall |Conductance |Edge )/ {bad = 1}
        END {exit !(n && seen == 1 && !bad && sprintf("%.8e", gap) == sprintf("%.8e", low))}
    ' output/z2_phase_diagram.dat output/topology_result.dat || {
        echo "FAIL: $EXPECTED_MODEL summary must report the sampled minimum without unrelated scalar results"
        cat output/topology_result.dat
        exit 1
    }
}
check_summary

if [[ "$EXPECTED_MODEL" == bhz_analytic ]]; then
    grep -Fq 'BHZ heuristic by grid point' output/topology_result.dat
    # The original grid includes a zero gap, which masks a default zero.
    mkdir -p shifted/output
    cd shifted
    sed 's/^gap_sweep_B_min = .*/gap_sweep_B_min = 0.0/' "$CONFIG" > input.toml
    "$EXE" > test_output.log 2>&1
    check_summary
    awk '/^# Sampled min gap / {ok = ($NF > 0)} END {exit !ok}' output/topology_result.dat
elif [[ "$EXPECTED_MODEL" == qw_fukane ]]; then
    grep -Fq 'QW Fu-Kane parity' output/z2_phase_diagram.dat
    mkdir -p asymmetric/output
    cd asymmetric
    cp "$CONFIG" input.toml
    printf '\n[external_field]\ntype = "EF"\nvalue = 0.0001\n' >> input.toml
    if "$EXE" > test_output.log 2>&1; then
        echo "FAIL: asymmetric well accepted for Fu-Kane parity"
        exit 1
    fi
    grep -Fq 'requires an inversion-symmetric profile' test_output.log
    for file in z2_phase_diagram.dat z2_transitions.dat topology_result.dat; do
        if [[ -e "output/$file" ]]; then
            echo "FAIL: invalid sweep published $file"
            exit 1
        fi
    done
fi

echo "PASS: topology sweep regression (${EXPECTED_MODEL})"
