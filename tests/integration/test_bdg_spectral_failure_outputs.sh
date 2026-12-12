#!/bin/bash
set -euo pipefail
exe=$(realpath "$1")
config=$(realpath "$2")
workdir=$(mktemp -d)
trap 'rm -rf "$workdir"' EXIT
cp "$config" "$workdir/input.toml"
cd "$workdir"
mkdir -p output
printf 'complete\n' > output/bdg_spectral_status.dat
printf 'prior output\n' > output/prior.dat
set +e
OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 "$exe" > run.log 2>&1
status=$?
set -e
test "$status" -ne 0
grep -q 'BdG spectral calculation failed' run.log
grep -qx 'in_progress' output/bdg_spectral_status.dat
grep -qx 'prior output' output/prior.dat
test ! -e output/bdg_ldos.dat
test ! -e output/bdg_ldos_nambu.dat
test ! -e output/bdg_spectral.dat

sed -e 's/spectral_k_min = 0.0/spectral_k_min = -0.01/' \
    -e 's/spectral_k_max = 0.0/spectral_k_max = 0.01/' \
    -e 's/spectral_nk = 1/spectral_nk = 2/' "$config" > input.toml
if OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 "$exe" > multi.log 2>&1; then
  echo 'injected multi-k solver failure unexpectedly succeeded'
  exit 1
fi
mapfile -t runs < <(find output -mindepth 1 -maxdepth 1 -type d -name 'bdg_run_*')
test "${#runs[@]}" -eq 1
grep -qx in_progress "${runs[0]}/bdg_spectral_status.dat"
test ! -e "${runs[0]}/bdg_ldos_k1.dat"
test ! -e "${runs[0]}/bdg_spectral_k1.dat"
grep -qx 'prior output' output/prior.dat
