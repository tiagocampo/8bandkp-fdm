#!/bin/bash
set -euo pipefail
exe=$(realpath "$1")
dir=$(mktemp -d)
trap 'rm -rf "$dir"' EXIT
if "$exe" fail_second > "$dir/second.log" 2>&1; then exit 1; fi
grep -q 'solve failed at r= *17' "$dir/second.log"
grep -q 'mock release called' "$dir/second.log"
if "$exe" nan_second > "$dir/nan.log" 2>&1; then exit 1; fi
grep -q 'PARDISO solution is nonfinite' "$dir/nan.log"
grep -q 'mock release called' "$dir/nan.log"
if "$exe" fail_release > "$dir/release.log" 2>&1; then exit 1; fi
grep -q 'PARDISO release failed' "$dir/release.log"
for mode in bad_eta nan_eta nan_energy; do
  if "$exe" "$mode" > "$dir/$mode.log" 2>&1; then exit 1; fi
  grep -q 'LDOS energy and broadening must be finite and broadening positive' "$dir/$mode.log"
done
for mode in bad_rowptr bad_col; do
  if "$exe" "$mode" > "$dir/$mode.log" 2>&1; then exit 1; fi
  grep -q 'LDOS CSR structure invalid' "$dir/$mode.log"
done
for mode in nan_matrix nonsquare; do
  if "$exe" "$mode" > "$dir/$mode.log" 2>&1; then exit 1; fi
  grep -q 'LDOS matrix must be finite and square' "$dir/$mode.log"
done
if "$exe" fail_second_energy > "$dir/energy.log" 2>&1; then exit 1; fi
grep -q 'PARDISO numeric factorization failed' "$dir/energy.log"
grep -q 'mock release called' "$dir/energy.log"
