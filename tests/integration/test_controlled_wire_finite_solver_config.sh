#!/usr/bin/env bash
set -euo pipefail

exe=$(realpath "$1")
base=$(realpath "$2")
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

for case in bad_value bad_type; do
    mkdir -p "$work/$case"
    python3 - "$base" "$work/$case/input.toml" "$case" <<'PY'
from pathlib import Path
import sys
source=Path(sys.argv[1]).read_text()
value='"AUTO"' if sys.argv[3]=='bad_value' else 'true'
source=source.replace('tolerance_zero_energy = 1.0e-6',
                      'tolerance_zero_energy = 1.0e-6\nfinite_solver = '+value)
Path(sys.argv[2]).write_text(source)
PY
    (
        cd "$work/$case"
        if "$exe" >run.log 2>&1; then
            echo "FAIL: $case finite_solver input was accepted" >&2
            exit 1
        fi
        grep -q 'finite_solver' run.log || { cat run.log; exit 1; }
    )
done

echo "PASS: finite_solver rejects invalid values and non-string values"
