#!/bin/bash
# Issue 08 / Unit U12: Lecture 13 acceptance gate.
#
# Runs scripts/lecture_13_topological.py (the 5-section lecture test-pair
# script) and asserts four invariants:
#
#   1. Lecture script reports PASS (exit 0).
#   2. Three finite field estimates agree within 1.0 T inside [0.5, 6.0] T.
#      The local projected Pfaffian remains diagnostic only.
#   3. The previous false-PASS line at docs/lecture/13-topological-superconductivity.md
#      ("Majorana phase diagram | InAs Rashba wire | PASS | Auto energy-window
#      fallback via Gershgorin bounds; B_crit ~ 1.22 T") is NO LONGER in the
#      markdown (grep -F must return 0 matches).
#   4. The Issue 07 regression test (regression_wire_bdg_topological) is green.
#
# Args: <build_dir> (default: ./build).
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"
BUILD_DIR="$(realpath "${1:-$REPO/build}")"
LECTURE="$REPO/scripts/lecture_13_topological.py"
DOC="$REPO/docs/lecture/13-topological-superconductivity.md"

if [ ! -x "$BUILD_DIR/src/topologicalAnalysis" ]; then
    echo "FAIL: $BUILD_DIR/src/topologicalAnalysis not built"
    exit 1
fi

if [ ! -f "$LECTURE" ]; then
    echo "FAIL: $LECTURE not found (Issue 08 deliverable)"
    exit 1
fi

# ---- Step 1: Run the lecture script, capture output ----
WORKDIR=$(mktemp -d)
trap "rm -rf $WORKDIR" EXIT

echo "=== Running scripts/lecture_13_topological.py ==="
cd "$WORKDIR"
OMP_NUM_THREADS=4 python3 "$LECTURE" --build-dir "$BUILD_DIR" > "$WORKDIR/lecture.log" 2>&1 || LECTURE_RC=$?
LECTURE_RC="${LECTURE_RC:-0}"
if [ "$LECTURE_RC" -ne 0 ]; then
    echo "FAIL: lecture script exited non-zero (rc=$LECTURE_RC)"
    tail -40 "$WORKDIR/lecture.log" | sed 's/^/  /'
    exit 1
fi

# ---- Step 2: validate the lecture log as data ----
BCRIT_RANGE=$(python3 "$HERE/verify_lecture_13_fields.py" "$WORKDIR/lecture.log")
echo "PASS: three field estimates span $BCRIT_RANGE T (limit 1.0 T)"

# ---- Step 3: false-PASS line must be gone ----
# The previous line was:
#   | Majorana phase diagram | InAs Rashba wire | PASS | Auto energy-window fallback via Gershgorin bounds; B_crit~1.22 T |
# Per ADR 0008 §4: regex anchor catches any reference to legacy false-PASS values.
if grep -E -q '(Auto energy-window fallback via Gershgorin|<1\.5\s*T)' "$DOC"; then
    echo "FAIL: lecture 13 contains legacy B_crit value < 1.5 T or Gershgorin fallback reference"
    grep -nE '(Auto energy-window fallback via Gershgorin|<1\.5\s*T)' "$DOC" | sed 's/^/  /'
    exit 1
fi
echo "PASS: false-PASS line removed from $DOC"

# Also: the 0.25 T legacy value must be annotated if it appears.
# The annotation is added by the lecture script iff the dense-QW B_crit is
# within tolerance of 0.25 T. Since the simulated value is ~2.0 T, the
# annotation should NOT be present (it would surface a discrepancy).
# This is informational; we don't fail the gate on it.

# ---- Step 4: Issue 07 regression test must be green ----
REGRESSION_SCRIPT="$HERE/test_wire_bdg_topological.sh"
REGRESSION_CONFIG="$REPO/tests/regression/configs/wire_inas_gaas_bdg_topological.toml"
if [ ! -f "$REGRESSION_SCRIPT" ] || [ ! -f "$REGRESSION_CONFIG" ]; then
    echo "FAIL: regression script or config missing"
    exit 1
fi

cd "$WORKDIR"
if OMP_NUM_THREADS=4 bash "$REGRESSION_SCRIPT" \
    "$(realpath "$BUILD_DIR/src/topologicalAnalysis")" \
    "$(realpath "$REGRESSION_CONFIG")" > "$WORKDIR/regression.log" 2>&1; then
    echo "PASS: Issue 07 regression (regression_wire_bdg_topological) is green"
else
    echo "FAIL: Issue 07 regression test failed"
    tail -20 "$WORKDIR/regression.log" | sed 's/^/  /'
    exit 1
fi

echo
echo "=== Lecture 13 acceptance gate: ALL PASS ==="
echo "  Lecture script exit: 0"
echo "  Three-estimate spread: $BCRIT_RANGE T (limit 1.0 T)"
echo "  False-PASS line: removed"
echo "  Issue 07 regression: green"
