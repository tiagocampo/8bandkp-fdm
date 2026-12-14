#!/bin/bash
# COVERAGE: observable=rashba_gap geometry=wire material=InAs
# Single-point wire gap check at Bx=6 T and kz=0. The original 720ba28
# fixture used Bz=6 T. The change to Bx in 782ac03 retained both limits.
# This sample alone cannot establish a phase boundary or Majorana modes.
# Args: <topologicalAnalysis_exe> <config_file>
set -euo pipefail

EXE="$(realpath "$1")"
CONFIG="$2"

WORKDIR=$(mktemp -d)
trap 'rm -rf -- "$WORKDIR"' EXIT

mkdir -p "$WORKDIR/output"

echo "Checking Rashba wire gap using $CONFIG"
/bin/cp "$CONFIG" "$WORKDIR/input.toml"
cd "$WORKDIR"
RC=0
timeout 300 "$EXE" > test_output.log 2>&1 || RC=$?
if [ $RC -eq 124 ]; then
    echo "FAIL: topologicalAnalysis timed out after 300s"
    exit 1
fi
if [ $RC -ne 0 ]; then
    echo "FAIL: topologicalAnalysis returned exit code $RC"
    cat test_output.log
    exit 1
fi

python3 - <<'PY'
import math
import re
from pathlib import Path

log = Path("test_output.log").read_text()
counts = re.findall(r"Eigenvalues found:\s*(\d+)", log)
spectrum = Path("output/bdg_eigenvalues.dat").read_text()
energies = []
for line in spectrum.splitlines():
    if not line.strip() or line.lstrip().startswith("#"):
        continue
    fields = line.split()
    if len(fields) != 2 or fields[0] != str(len(energies) + 1):
        raise SystemExit(f"FAIL: invalid eigenvalue row: {line}")
    energy = float(fields[1])
    if not math.isfinite(energy):
        raise SystemExit("FAIL: nonfinite BdG energy")
    energies.append(energy)

declared = re.findall(r"^# n_eigenvalues =\s*(\d+)", spectrum, re.MULTILINE)
if not energies or counts != [str(len(energies))] or declared != counts:
    raise SystemExit("FAIL: empty spectrum or inconsistent eigenvalue counts")

# Use the spectrum for the limits. The summary rounds to six decimals in eV.
gap = 2 * min(map(abs, energies))
summary = Path("output/topology_result.dat").read_text()
values = re.findall(r"^# Min gap \(eV\):[ \t]*(\S+)", summary, re.MULTILINE)
if len(values) != 1 or not math.isclose(float(values[0]), gap, rel_tol=0, abs_tol=0.5e-6 + 1e-14):
    raise SystemExit("FAIL: summary gap disagrees with BdG eigenvalues")

print(f"Eigenvalues found: {len(energies)}, full gap: {gap * 1000:.10g} meV")
if not 0.00005 <= gap <= 0.002:
    raise SystemExit("FAIL: Rashba wire gap outside [0.05, 2.0] meV")
print("PASS: Rashba wire gap within the historical interval")
PY
