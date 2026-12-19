#!/bin/bash
# U13 sampled gaps are minima on the supplied grid, not a continuous BZ bound.
set -euo pipefail
EXE="$(realpath "$1")"
CONFIG="$(realpath "$2")"
HERE="$(cd "$(dirname "$0")" && pwd)"
WORKDIR=$(mktemp -d)
trap 'rm -rf "$WORKDIR"' EXIT

cd "$WORKDIR"
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=1
mkdir oversized narrow
# Reject the principal matrix allocation before creating a large stack.
sed 's/^nk_par = 4$/nk_par = 16/' "$CONFIG" > oversized/input.toml
if (cd oversized && "$EXE" >run.log 2>&1) ||
   ! grep -q 'principal matrices exceed 2 GiB' oversized/run.log; then
  echo "FAIL: expected the dense stack memory guard"
  tail -20 oversized/run.log
  exit 1
fi

# Preserve the original FEAST window as a negative control. Only Gamma has
# modes within ±5 meV. An empty slice must never publish a phase diagram.
sed '/^\[solver\]/,$d' "$CONFIG" > narrow/input.toml
cat >> narrow/input.toml <<'TOML'
[solver]
method = "FEAST"
mode = "ENERGY"
emin = -0.005
emax = 0.005
m0 = 128
TOML
if (cd narrow && "$EXE" > run.log 2>&1) ||
   ! grep -Eq 'incomplete FEAST result at k index +2' narrow/run.log ||
   ! grep -Eq 'nev_found= +0 ' narrow/run.log || test -e narrow/output/z2_phase_diagram.dat; then
  echo "FAIL: expected a rejected empty second slice"
  tail -20 narrow/run.log
  exit 1
fi

cp "$CONFIG" input.toml
"$EXE" > run.log 2>&1 || { tail -20 run.log; exit 1; }
python3 "$HERE/../integration/verify_bdg_u13_strict_phase.py" \
  output/z2_phase_diagram.dat "$CONFIG" output/wire_slim_pfaffian_witness.dat
# Reject corrupted copies of the validated single-row map.
for replacement in "3 0.49" "4 -0.001" "4 NaN" "4 Inf" "1 NaN" "2 Inf"; do
  read -r column value <<< "$replacement"
  awk -v col="$column" -v val="$value" '!/^#/ && NF { $col = val } {print}' \
    output/z2_phase_diagram.dat > invalid.dat
  if python3 "$HERE/../integration/verify_bdg_u13_strict_phase.py" \
      invalid.dat "$CONFIG" output/wire_slim_pfaffian_witness.dat > invalid.log 2>&1 ||
      ! grep -q '^FAIL: invalid.dat:' invalid.log; then
    echo "FAIL: expected a validation error for column $column = $value"
    cat invalid.log
    exit 1
  fi
done

# One valid witness must not hide a corrupt row.
for row in "truncated" "B=1 |Pf|=-1 reason=0" "B=1 |Pf|=1e999 reason=0" \
           "B=1e999 |Pf|=0 reason=1" "B=1 |Pf|=1e reason=0" "B=1 |Pf|=0 reason=4"; do
  { cat output/wire_slim_pfaffian_witness.dat; echo "$row"; } > bad-witness.dat
  if python3 "$HERE/../integration/verify_bdg_u13_strict_phase.py" \
      output/z2_phase_diagram.dat "$CONFIG" bad-witness.dat > invalid.log 2>&1 ||
      ! grep -q '^FAIL: bad-witness.dat:' invalid.log; then
    echo "FAIL: expected a validation error for witness row $row"
    cat invalid.log
    exit 1
  fi
done

# Validate coordinates against the requested sweep, even if both files
# omit the same field or have the correct number of rows.
expect_grid_failure() {
  local message=$1
  shift
  if python3 "$HERE/../integration/verify_bdg_u13_strict_phase.py" "$@" > invalid.log 2>&1 ||
      ! grep -Fq "FAIL: $message" invalid.log; then
    cat invalid.log
    echo "FAIL: expected $message"
    exit 1
  fi
}
map_file=output/z2_phase_diagram.dat
witness_file=output/wire_slim_pfaffian_witness.dat
sed 's/^B=[^ ]*/B=1/' "$witness_file" > shifted.dat
expect_grid_failure "wrong witness field" "$map_file" "$CONFIG" shifted.dat
sed 's/^gap_sweep_nB = 1$/gap_sweep_nB = 2/' "$CONFIG" > two-fields.toml
expect_grid_failure "expected 2 map rows" "$map_file" two-fields.toml "$witness_file"
for col in 1 2; do
  awk -v col="$col" '!/^#/ && NF { $col = 1 } {print}' "$map_file" > shifted.dat
  expect_grid_failure "wrong (B, mu)" shifted.dat "$CONFIG" "$witness_file"
done

python3 - <<'PY'
from math import isclose
from pathlib import Path

# LAPACK ZHEEV('N','L') over every 2704 x 2704 slice, independent of
# the production eigenvector, certification, and gap-reduction paths.
expected = [0.004761941293324628, 2.857902486400155, 4.442837871087054, 7.736884790613833]
records = [line.replace("=", " ").split() for line in Path("run.log").read_text().splitlines()
           if line.startswith("DENSE FULL slice=")]
if len(records) != len(expected):
    raise SystemExit(f"FAIL: expected four certified spectra, got {len(records)}")
for i, (record, gap) in enumerate(zip(records, expected)):
    if (len(record) != 10 or record[2::2] != ["slice", "kz", "states", "gap_eV"]
            or int(record[3]) != i + 1 or int(record[7]) != 2704
            or not isclose(float(record[5]), i * (0.5557 / 3), rel_tol=0, abs_tol=1e-14)
            or not isclose(float(record[9]), gap, rel_tol=0, abs_tol=1e-8)):
        raise SystemExit(f"FAIL: unexpected slice {i + 1}: {record}")
rows = [line.split() for line in Path("output/z2_phase_diagram.dat").read_text().splitlines()
        if line.strip() and not line.lstrip().startswith("#")]
if len(rows) != 1:
    raise SystemExit("FAIL: expected one phase row")
field, mu, sign, gap = map(float, rows[0])
if (field != 0 or mu != 0.6492 or sign not in (-1, 0, 1)
        or not isclose(gap, min(expected), abs_tol=1e-8)):
    raise SystemExit(f"FAIL: unexpected sampled minimum: {rows[0]}")
summary = Path("output/topology_result.dat").read_text().splitlines()
minima = [float(line.split()[-1]) for line in summary if line.startswith("# Sampled min gap (eV):")]
if len(minima) != 1 or not isclose(minima[0], gap, rel_tol=5e-9, abs_tol=1e-14):
    raise SystemExit("FAIL: wire summary disagrees with sampled gap map")
if any(line.startswith(("# Z2 invariant:", "# Min gap ", "# Chern number:")) for line in summary):
    raise SystemExit("FAIL: wire sweep reported unrelated scalar results")
print("PASS: four complete spectra, minimum at Gamma and explicit FEAST rejection")
PY
