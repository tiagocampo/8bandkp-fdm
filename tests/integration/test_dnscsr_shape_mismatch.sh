#!/bin/bash
# Verify dnscsr_z_mkl rejects an N argument that does not match its dense input.
set -uo pipefail

EXE="$1"
WORKDIR=$(mktemp -d)
trap 'rm -rf "$WORKDIR"' EXIT

"$EXE" >"$WORKDIR/output.log" 2>&1
rc=$?

if [ "$rc" -eq 0 ]; then
  echo "FAIL: dnscsr_z_mkl accepted a mismatched N"
  exit 1
fi
if ! grep -qi 'N does not match dense matrix shape' "$WORKDIR/output.log"; then
  echo "FAIL: missing dimension-contract diagnostic"
  sed -n '1,5p' "$WORKDIR/output.log"
  exit 1
fi

echo "PASS: dnscsr_z_mkl rejects mismatched N (exit=$rc)"
