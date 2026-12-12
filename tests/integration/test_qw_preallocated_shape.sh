#!/bin/sh
set -eu
out=$(mktemp)
trap 'rm -f "$out"' EXIT
for axis in first second third; do
  if "$1" "$axis" >"$out" 2>&1; then
    echo "FAIL: undersized $axis dimension accepted"
    exit 1
  fi
  if ! grep -Fq 'confinementInitialization: kpterms shape mismatch' "$out"; then
    cat "$out"
    echo "FAIL: wrong rejection for $axis dimension"
    exit 1
  fi
done
