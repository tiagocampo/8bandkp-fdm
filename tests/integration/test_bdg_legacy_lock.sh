#!/bin/bash
set -euo pipefail
exe=$(realpath "$1")
workdir=$(mktemp -d)
trap 'rm -rf "$workdir"' EXIT
cd "$workdir"
mkdir output
exec 9>output/.bdg_spectral.lock
flock -n 9
if "$exe" > busy.log 2>&1; then
  echo 'lock acquisition unexpectedly succeeded'
  exit 1
fi
grep -q 'BdG spectral output is in use' busy.log
flock -u 9
"$exe"
"$exe"
