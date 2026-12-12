#!/bin/bash
set -euo pipefail
exe=$(realpath "$1")
config=$(realpath "$2")
workdir=$(mktemp -d)
trap 'rm -rf "$workdir"' EXIT
cd "$workdir"
cp "$config" input.toml
mkdir output
printf 'complete\n' > output/bdg_spectral_status.dat
exec 9>output/.bdg_spectral.lock
flock -n 9
OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 "$exe" > run.log 2>&1 &
pid=$!
sleep 0.2
if ! kill -0 "$pid" 2>/dev/null || ! grep -qx complete output/bdg_spectral_status.dat; then
  echo 'application did not wait before touching prior status'
  wait "$pid" || true
  exit 1
fi
flock -u 9
if wait "$pid"; then
  echo 'injected solver failure unexpectedly succeeded'
  exit 1
fi
grep -q 'BdG spectral calculation failed' run.log
grep -qx in_progress output/bdg_spectral_status.dat
flock -n 9
