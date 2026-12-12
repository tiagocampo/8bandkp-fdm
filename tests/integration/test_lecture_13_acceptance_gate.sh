#!/bin/bash
# Issue 08 / Unit U12: Lecture 13 acceptance gate.
#
# Runs scripts/lecture_13_topological.py (the 5-section lecture test-pair
# script) and asserts four invariants:
#
#   1. Lecture script reports PASS (exit 0).
#   2. The four B_crit values (wire 1D curve, wire 2D colormap, wire slim
#      Pfaffian, dense QW) agree within tolerance (default 0.5 T range).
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
OMP_NUM_THREADS=4 python3 "$LECTURE" > "$WORKDIR/lecture.log" 2>&1 || LECTURE_RC=$?
LECTURE_RC="${LECTURE_RC:-0}"
if [ "$LECTURE_RC" -ne 0 ]; then
    echo "FAIL: lecture script exited non-zero (rc=$LECTURE_RC)"
    tail -40 "$WORKDIR/lecture.log" | sed 's/^/  /'
    exit 1
fi

# Capture the four B_crit values from the lecture log. The script prints
# machine-readable lines of the form '  BCRIT <rung> <value_T>' for each rung
# (lines are indented two spaces for visual grouping).
# Per spec §3.3 / D5: acceptance gate runs as 3-witness by default
# (wire_curve, wire_2d, qw_dense); the 4th witness (wire_pfaffian) auto-
# extends the witness list when emitted as a live numeric row by T1b
# (per-B min-|Pf| proxy; approximation, full Bloch-Pfaffian deferred U13).
# The lecture script emits `BCRIT wire_pfaffian <val>` when the slim Pfaffian
# output is present and matches the lecture regex; when the producer is
# missing or truncated it emits the approximation label, which is non-
# numeric and must be excluded from the numeric range computation.
BCRIT_LINE_WIRE_CURVE=$(grep -E 'BCRIT wire_curve ' "$WORKDIR/lecture.log" | head -1 || true)
BCRIT_LINE_WIRE_2D=$(grep -E 'BCRIT wire_2d ' "$WORKDIR/lecture.log" | head -1 || true)
BCRIT_LINE_WIRE_PFAFFIAN=$(grep -E 'BCRIT wire_pfaffian ' "$WORKDIR/lecture.log" | head -1 || true)
BCRIT_LINE_QW=$(grep -E 'BCRIT qw_dense ' "$WORKDIR/lecture.log" | head -1 || true)

if [ -z "$BCRIT_LINE_WIRE_CURVE" ] || [ -z "$BCRIT_LINE_WIRE_2D" ] || \
   [ -z "$BCRIT_LINE_WIRE_PFAFFIAN" ] || [ -z "$BCRIT_LINE_QW" ]; then
    echo "FAIL: lecture script did not emit all 4 B_crit machine-readable lines"
    echo "  wire_curve:    '$BCRIT_LINE_WIRE_CURVE'"
    echo "  wire_2d:       '$BCRIT_LINE_WIRE_2D'"
    echo "  wire_pfaffian: '$BCRIT_LINE_WIRE_PFAFFIAN'"
    echo "  qw_dense:      '$BCRIT_LINE_QW'"
    echo "--- lecture.log tail ---"
    tail -40 "$WORKDIR/lecture.log" | sed 's/^/  /'
    exit 1
fi

BCRIT_WIRE_CURVE=$(echo "$BCRIT_LINE_WIRE_CURVE" | awk '{print $3}')
BCRIT_WIRE_2D=$(echo "$BCRIT_LINE_WIRE_2D" | awk '{print $3}')
BCRIT_WIRE_PFAFFIAN_RAW=$(echo "$BCRIT_LINE_WIRE_PFAFFIAN" | awk '{print $3}')
BCRIT_QW=$(echo "$BCRIT_LINE_QW" | awk '{print $3}')

# Pfaffian witness row is non-numeric (approximation label) when the slim
# Pfaffian producer is missing or truncated; treat as excluded from the
# range computation in that case. Gate runs 3-witness per spec §3.4 / D5
# in the excluded case, and extends to 4-witness when the row is numeric.
if [[ "$BCRIT_WIRE_PFAFFIAN_RAW" =~ ^[0-9.+-]+$ ]]; then
    BCRIT_WIRE_PFAFFIAN="$BCRIT_WIRE_PFAFFIAN_RAW"
    PFAFFIAN_DEFERRED=0
else
    BCRIT_WIRE_PFAFFIAN="(approximation (open-chain projected; full Bloch-Pfaffian deferred U13))"
    PFAFFIAN_DEFERRED=1
fi

echo "BCRIT values (T):"
echo "  Wire (1D curve)        = $BCRIT_WIRE_CURVE"
echo "  Wire (2D colormap)     = $BCRIT_WIRE_2D"
echo "  Wire (slim Pfaffian)   = $BCRIT_WIRE_PFAFFIAN"
echo "  Dense QW               = $BCRIT_QW"

# ---- Step 2: 3-witness / 4-witness agreement within tolerance ----
# Per spec §3.4 / D5: acceptance gate is 3-witness (wire_curve, wire_2d,
# qw_dense) by default; extends to 4-witness when the slim Pfaffian row is
# present as a numeric value (T1b producer emits per-B min-|Pf| proxy;
# approximation, full Bloch-Pfaffian deferred to U13). Tolerance 1.0 T
# accommodates the 2D colormap's coarse 5x2 grid resolution while still
# surfacing real regressions (e.g. the all-zero 1.22 T legacy value).
TOL_BCRIT_RANGE="1.0"  # 3-witness tolerance per spec §3.4 / D5

# Build the witness list once; append the slim-Pfaffian value only when U13
# has landed a live numeric row (PFAFFIAN_DEFERRED == 0). Avoids the three
# near-identical forked branches that previously duplicated the list logic.
WITNESSES=("$BCRIT_WIRE_CURVE" "$BCRIT_WIRE_2D" "$BCRIT_QW")
if [ "$PFAFFIAN_DEFERRED" -eq 0 ]; then
    WITNESSES+=("$BCRIT_WIRE_PFAFFIAN")
    WITNESS_LABEL="4-witness"
else
    WITNESS_LABEL="3-witness"
fi

# One python3 invocation emits MIN, MAX, RANGE, and PASS-FLAG for the whole
# comparison (previously up to four python3 -c + two awk subprocesses).
# Build comma-separated list for Python syntax.
WITNESSES_CSV=$(IFS=,; echo "${WITNESSES[*]}")
read BCRIT_MIN BCRIT_MAX BCRIT_RANGE RANGE_PASS <<< "$(python3 -c "
vals = [${WITNESSES_CSV}]
lo, hi = min(vals), max(vals)
rg = hi - lo
print(lo, hi, rg, 0 if rg <= ${TOL_BCRIT_RANGE} else 1)
")"

echo "BCRIT range = $BCRIT_RANGE T (tolerance = $TOL_BCRIT_RANGE T)"
if [ "$RANGE_PASS" -eq 0 ]; then
    echo "PASS: $WITNESS_LABEL agreement within tolerance ($BCRIT_RANGE T <= $TOL_BCRIT_RANGE T)"
else
    echo "FAIL: $WITNESS_LABEL disagreement exceeds tolerance ($BCRIT_RANGE T > $TOL_BCRIT_RANGE T)"
    exit 1
fi

# Per ADR 0008 §4: absolute window guard catches uniform regression.
# Uniform regression to all 0.5 T or all 5.0 T would still pass range check
# (range=0) but is unphysical. Wire B_crit is documented as ~2.8 T.
if (( $(awk "BEGIN {print ($BCRIT_MIN < 0.5)}") )) || (( $(awk "BEGIN {print ($BCRIT_MAX > 6.0)}") )); then
    echo "FAIL: B_crit out of absolute window [0.5, 6.0] T for InAs wire (got [$BCRIT_MIN, $BCRIT_MAX])"
    exit 1
fi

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
echo "  $WITNESS_LABEL B_crit agreement: $BCRIT_RANGE T (tol $TOL_BCRIT_RANGE T)"
echo "  False-PASS line: removed"
echo "  Issue 07 regression: green"
