#!/bin/bash
set -euo pipefail
exe=$(realpath "$1")
config=$(realpath "$2")
workdir=$(mktemp -d)
trap 'rm -rf "$workdir"' EXIT
sed 's/spectral_nE = 21/spectral_nE = 2/' "$config" > "$workdir/input.toml"
cd "$workdir"
if OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 "$exe" > run.log 2>&1; then
  echo 'injected Nambu solve failure unexpectedly succeeded'
  exit 1
fi
grep -q 'PARDISO numeric factorization failed' run.log
grep -q 'mock symbolic phases=1' run.log
grep -qx in_progress output/bdg_spectral_status.dat
test ! -e output/bdg_ldos.dat
test ! -e output/bdg_ldos_nambu.dat
test ! -e output/bdg_spectral.dat
