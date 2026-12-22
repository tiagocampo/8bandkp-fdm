#!/bin/bash
# COVERAGE: observable=dense_sparse_agreement geometry=wire material=GaAs
# Integration test: reduced wire repro should produce identical eigenvalue
# ordering for dense fallback and FEAST once branch tracking is deterministic.
# Every k-point must expose exactly the configured num_cb+num_vb states.
# Args: <bandStructure_exe> <dense_config> <sparse_config>
set -euo pipefail

EXE="$1"
DENSE_CFG="$2"
SPARSE_CFG="$3"

DENSE_DIR=$(mktemp -d)
SPARSE_DIR=$(mktemp -d)
trap "rm -rf $DENSE_DIR $SPARSE_DIR" EXIT

/bin/cp "$DENSE_CFG" "$DENSE_DIR/input.toml"
/bin/cp "$SPARSE_CFG" "$SPARSE_DIR/input.toml"
mkdir -p "$DENSE_DIR/output" "$SPARSE_DIR/output"

(cd "$DENSE_DIR" && "$EXE" > test_output.log 2>&1)
(cd "$SPARSE_DIR" && "$EXE" > test_output.log 2>&1)

python3 - "$DENSE_DIR/output/eigenvalues.dat" "$SPARSE_DIR/output/eigenvalues.dat" <<'PY'
import sys
from pathlib import Path

def parse(path):
    rows = []
    for line in Path(path).read_text().splitlines():
        s = line.strip()
        if not s or s.startswith('#'):
            continue
        rows.append([float(x) for x in s.split()])
    return rows

dense = parse(sys.argv[1])
sparse = parse(sys.argv[2])
expected_points = 9  # nsteps in both wire_gaas_dense_sparse fixtures
if len(dense) != expected_points or len(sparse) != expected_points:
    raise SystemExit(
        f"row count mismatch: dense={len(dense)} sparse={len(sparse)} expected={expected_points}"
    )

tol = 1.0e-8
expected_eigenvalues = 24  # 8 CB + 16 VB; row column zero is k
for name, rows in (("dense", dense), ("sparse", sparse)):
    for i, row in enumerate(rows, start=1):
        if len(row) - 1 != expected_eigenvalues:
            raise SystemExit(
                f"{name} column count mismatch at row {i}: "
                f"got={len(row) - 1} expected={expected_eigenvalues}"
            )
        if any(not (value == value and abs(value) != float("inf")) for value in row):
            raise SystemExit(f"{name} contains NaN/Inf at row {i}")

for i, (drow, srow) in enumerate(zip(dense, sparse), start=1):
    if len(drow) != len(srow):
        raise SystemExit(f"column count mismatch at row {i}: dense={len(drow)} sparse={len(srow)}")
    for j, (dv, sv) in enumerate(zip(drow, srow), start=1):
        if abs(dv - sv) > tol:
            raise SystemExit(
                f"eigenvalue mismatch at row {i}, col {j}: dense={dv:.12g} sparse={sv:.12g}"
            )

print(f"PASS: dense and FEAST wire sweeps agree at {expected_points} points within {tol:g}")
PY
