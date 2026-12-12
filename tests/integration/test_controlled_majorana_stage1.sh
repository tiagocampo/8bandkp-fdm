#!/bin/bash
# Integration test: controlled Stage 1 config dispatches to its artifact emitter.
# Args: <topologicalAnalysis_exe> <config_file>
set -euo pipefail

EXE="$(realpath "$1")"
CONFIG="$(realpath "$2")"
SCRIPT_DIR="$(dirname "$(realpath "$0")")"
WORKDIR="$(mktemp -d)"
trap 'rm -rf "$WORKDIR"' EXIT

cp "$CONFIG" "$WORKDIR/input.toml"
cd "$WORKDIR"

if ! "$EXE" > run.log 2>&1; then
    echo "FAIL: topologicalAnalysis exited non-zero"
    cat run.log
    exit 1
fi

python3 - "$WORKDIR/output" "$SCRIPT_DIR" <<'PY'
import sys
from pathlib import Path

sys.path.insert(0, sys.argv[2])
from benchmark_controlled_majorana_stage1 import _validate_artifacts
from verify_majorana_observables import EXPECTED_ARTIFACTS

certificate = _validate_artifacts(Path(sys.argv[1]))
if certificate["artifacts"] != list(EXPECTED_ARTIFACTS):
    raise SystemExit("FAIL: expected the full Stage 1 manifest including the lattice witness")
if certificate.get("verdict") != "FAIL" or certificate.get("overall_pass") is not False:
    raise SystemExit(
        "FAIL: 2 um short-control fixture must preserve its valid FAIL verdict"
    )
metadata = certificate["metadata"]
if (metadata["B_cert_T"], metadata["length_z_A"], metadata["a_z_A"]) != (0.631, 20000, 100):
    raise SystemExit("FAIL: expected the nominal 200-site wire at 0.631 T")
finite = certificate["tier3_finite_wire_majorana"]
if finite["tolerances"]["gap_isolation_ratio_gt"] != 100:
    raise SystemExit("FAIL: physical isolation threshold changed")
if finite["pass"] is not False or not 0 < finite["gap_isolation_ratio"] < 100:
    raise SystemExit("FAIL: near-zero pair must fail isolation in the 2 um wire")
if not 0 < finite["near_zero_pair_max_eV"] < 1e-6:
    raise SystemExit("FAIL: missing the short wire's near-zero pair")
if finite["tolerances"]["localization_each_gt"] != 0.95:
    raise SystemExit("FAIL: physical localization threshold changed")
for side in ("left", "right"):
    if not 0 < finite[f"localization_{side}_half"] < 0.95:
        raise SystemExit(f"FAIL: 2 um wire should miss the {side} localization gate")
if finite["tolerances"]["overlap_lt"] != 0.05 or not 0.05 <= finite["left_right_overlap"] <= 1:
    raise SystemExit("FAIL: missing the 2 um wire overlap rejection")
PY

echo "PASS: controlled Majorana Stage 1 emitted all eight artifacts"

# The controlled-wire preflight must observe legacy [bdg] values after the
# [bdg] table is parsed.  A nonzero legacy B_vec is an orbital-coupling
# rejection, even when [topology.controlled_wire] appears first in the parser.
INVALID_DIR="$WORKDIR/invalid-bdg"
mkdir -p "$INVALID_DIR"
cp "$CONFIG" "$INVALID_DIR/input.toml"
python3 - "$INVALID_DIR/input.toml" <<'PY'
from pathlib import Path
import sys

path = Path(sys.argv[1])
text = path.read_text(encoding="utf-8")
path.write_text(text.replace("B_vec = [0.0, 0.0, 0.0]", "B_vec = [0.25, 0.0, 0.0]"), encoding="utf-8")
PY
if (cd "$INVALID_DIR" && timeout 5 "$EXE") >"$INVALID_DIR/run.log" 2>&1; then
    echo "FAIL: nonzero legacy bdg B_vec was accepted"
    cat "$INVALID_DIR/run.log"
    exit 1
fi
if ! grep -q "legacy bdg B_vec activates Peierls orbital coupling" "$INVALID_DIR/run.log"; then
    echo "FAIL: nonzero legacy bdg B_vec did not fail at controlled-wire preflight"
    cat "$INVALID_DIR/run.log"
    exit 1
fi

echo "PASS: controlled Majorana preflight rejects nonzero legacy bdg B_vec"

TYPE_DIR="$WORKDIR/invalid-type"
mkdir -p "$TYPE_DIR"
cp "$CONFIG" "$TYPE_DIR/input.toml"
python3 - "$TYPE_DIR/input.toml" <<'PY'
from pathlib import Path
import sys

path = Path(sys.argv[1])
text = path.read_text(encoding="utf-8")
path.write_text(text.replace("alpha_rashba = 0.20", 'alpha_rashba = "invalid"'), encoding="utf-8")
PY
if (cd "$TYPE_DIR" && timeout 5 "$EXE") >"$TYPE_DIR/run.log" 2>&1; then
    echo "FAIL: malformed alpha_rashba was accepted"
    cat "$TYPE_DIR/run.log"
    exit 1
fi
if ! grep -q "alpha_rashba must be a number" "$TYPE_DIR/run.log"; then
    echo "FAIL: malformed alpha_rashba did not fail closed at parse time"
    cat "$TYPE_DIR/run.log"
    exit 1
fi

RANGE_DIR="$WORKDIR/invalid-range"
mkdir -p "$RANGE_DIR"
cp "$CONFIG" "$RANGE_DIR/input.toml"
python3 - "$RANGE_DIR/input.toml" <<'PY'
from pathlib import Path
import sys

path = Path(sys.argv[1])
text = path.read_text(encoding="utf-8")
path.write_text(text.replace("b_x_points = 151", "b_x_points = 10"), encoding="utf-8")
PY
if (cd "$RANGE_DIR" && timeout 5 "$EXE") >"$RANGE_DIR/run.log" 2>&1; then
    echo "FAIL: b_x_points below the fixed artifact schema was accepted"
    cat "$RANGE_DIR/run.log"
    exit 1
fi
if ! grep -q "b_x_points must be >= 11" "$RANGE_DIR/run.log"; then
    echo "FAIL: insufficient b_x_points did not fail closed before construction"
    cat "$RANGE_DIR/run.log"
    exit 1
fi

echo "PASS: controlled Majorana parser and point-count gates fail closed"

STRAIN_DIR="$WORKDIR/invalid-strain"
mkdir -p "$STRAIN_DIR"
cp "$CONFIG" "$STRAIN_DIR/input.toml"
cat >>"$STRAIN_DIR/input.toml" <<'TOML'

[strain]
enabled = true
TOML
if (cd "$STRAIN_DIR" && timeout 5 "$EXE") >"$STRAIN_DIR/run.log" 2>&1; then
    echo "FAIL: enabled strain was accepted by the controlled-wire preflight"
    cat "$STRAIN_DIR/run.log"
    exit 1
fi
if ! grep -q "material strain is enabled but forbidden in Stage 1" "$STRAIN_DIR/run.log"; then
    echo "FAIL: enabled strain did not fail at controlled-wire preflight"
    cat "$STRAIN_DIR/run.log"
    exit 1
fi

echo "PASS: controlled Majorana preflight rejects enabled strain"

EXTERNAL_DIR="$WORKDIR/invalid-external-field"
mkdir -p "$EXTERNAL_DIR"
cp "$CONFIG" "$EXTERNAL_DIR/input.toml"
cat >>"$EXTERNAL_DIR/input.toml" <<'TOML'

[external_field]
type = "EF"
value = 1.0e-3
TOML
if (cd "$EXTERNAL_DIR" && timeout 5 "$EXE") >"$EXTERNAL_DIR/run.log" 2>&1; then
    echo "FAIL: active external field was accepted by the controlled-wire preflight"
    cat "$EXTERNAL_DIR/run.log"
    exit 1
fi
if ! grep -q "external electrostatic field is active but forbidden in Stage 1" "$EXTERNAL_DIR/run.log"; then
    echo "FAIL: active external field did not fail at controlled-wire preflight"
    cat "$EXTERNAL_DIR/run.log"
    exit 1
fi

echo "PASS: controlled Majorana preflight rejects active external field"

SC_DIR="$WORKDIR/invalid-sc"
mkdir -p "$SC_DIR"
cp "$CONFIG" "$SC_DIR/input.toml"
cat >>"$SC_DIR/input.toml" <<'TOML'

[sc]
max_iterations = 1
TOML
if (cd "$SC_DIR" && timeout 5 "$EXE") >"$SC_DIR/run.log" 2>&1; then
    echo "FAIL: self-consistency was accepted by the controlled-wire preflight"
    cat "$SC_DIR/run.log"
    exit 1
fi
if ! grep -q "Poisson self-consistency is enabled but forbidden in Stage 1" "$SC_DIR/run.log"; then
    echo "FAIL: self-consistency did not fail at controlled-wire preflight"
    cat "$SC_DIR/run.log"
    exit 1
fi

echo "PASS: controlled Majorana preflight rejects self-consistency"
