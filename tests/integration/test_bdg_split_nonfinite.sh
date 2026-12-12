#!/bin/bash
set -euo pipefail
exe=$(realpath "$1")
workdir=$(mktemp -d)
trap 'rm -rf "$workdir"' EXIT
if "$exe" > "$workdir/log" 2>&1; then
  echo 'nonfinite LDOS was accepted'
  exit 1
fi
grep -q 'Nambu LDOS must be finite' "$workdir/log"
