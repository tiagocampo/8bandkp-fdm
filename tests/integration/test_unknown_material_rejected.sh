#!/bin/bash
set -euo pipefail
exe=$(realpath "$1")
config=$(realpath "$2")
workdir=$(mktemp -d)
trap 'rm -rf "$workdir"' EXIT
sed 's/material = "GaAs"/material = "NotAMaterial"/' "$config" > "$workdir/input.toml"
cd "$workdir"
mkdir -p output
printf 'complete\n' > output/bdg_spectral_status.dat
printf 'previous result\n' > output/previous.dat
set +e
"$exe" > run.log 2>&1
status=$?
set -e
if [ "$status" -eq 0 ]; then
  echo 'unknown material returned success'
  cat run.log
  exit 1
fi
grep -q 'material not defined' run.log
test ! -e output/spectral_function.dat
grep -qx 'in_progress' output/bdg_spectral_status.dat
grep -qx 'previous result' output/previous.dat
