#!/bin/bash
# Integration test: controlled Stage 1 config dispatches to its artifact emitter.
# Args: <topologicalAnalysis_exe> <config_file>
set -euo pipefail

EXE="$(realpath "$1")"
CONFIG="$(realpath "$2")"
WORKDIR="$(mktemp -d)"
trap 'rm -rf "$WORKDIR"' EXIT

cp "$CONFIG" "$WORKDIR/input.toml"
cd "$WORKDIR"

if ! "$EXE" > run.log 2>&1; then
    echo "FAIL: topologicalAnalysis exited non-zero"
    cat run.log
    exit 1
fi

python3 - "$WORKDIR/output" <<'PY'
import json
import sys
from pathlib import Path

output = Path(sys.argv[1])
expected = {
    "bulk_bdg_dispersion.dat",
    "bulk_bdg_spectral.dat",
    "bulk_bdg_minigap_sweep.dat",
    "finite_wire_spectrum.dat",
    "finite_wire_majorana_profiles.dat",
    "finite_wire_ldos_ends.dat",
    "selected_field_lattice_witness.dat",
    "topology_stage1_numerical_certificate.json",
}
actual = {path.name for path in output.iterdir() if path.is_file()}
if actual != expected:
    raise SystemExit(
        f"FAIL: Stage 1 manifest mismatch; missing={sorted(expected - actual)}, "
        f"extra={sorted(actual - expected)}"
    )

empty = sorted(name for name in expected if (output / name).stat().st_size == 0)
if empty:
    raise SystemExit(f"FAIL: empty Stage 1 artifacts: {empty}")

with (output / "topology_stage1_numerical_certificate.json").open() as handle:
    certificate = json.load(handle)
if certificate.get("schema") != "controlled-majorana-stage1-v1":
    raise SystemExit(f"FAIL: unexpected certificate schema: {certificate.get('schema')!r}")
if certificate.get("verdict") != "FAIL" or certificate.get("overall_pass") is not False:
    raise SystemExit(
        "FAIL: 2 um short-control fixture must preserve its valid FAIL verdict"
    )
witness=certificate["selected_field_lattice"]
if witness["source"] != "same_original_finite_wire_blocks" or witness["original_blocks_modified"] is not False:
    raise SystemExit("FAIL: selected lattice provenance changed")
if witness["original_class_d_certified"] is not False or witness["reference"]["physical_certificate"] is not False:
    raise SystemExit("FAIL: canonical-reference diagnostic promoted to original-block physics")
if "selected_field_lattice_witness.dat" not in certificate["artifacts"]:
    raise SystemExit("FAIL: selected-field text witness absent from certificate manifest")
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
