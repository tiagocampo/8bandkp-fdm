#!/bin/sh
set -eu
out=$(mktemp)
trap 'rm -f "$out"' EXIT
for method in DENSE FEAST; do
  "$1" valid "$method" >"$out" 2>&1 || { cat "$out"; exit 1; }
  for kind in nan_lo nan_hi inf_lo inf_hi; do
    if "$1" "$kind" "$method" >"$out" 2>&1; then
      echo "FAIL: $method accepted $kind"
      exit 1
    fi
    if ! grep -Fq 'eigensolver_config_validate: ENERGY bounds must be finite' "$out"; then
      cat "$out"
      exit 1
    fi
  done
done
if "$1" nan_matrix DENSE >"$out" 2>&1; then
  echo 'FAIL: automatic window accepted nonfinite matrix'
  exit 1
fi
if ! grep -Fq 'auto_compute_energy_window: matrix values must be finite' "$out"; then
  cat "$out"
  exit 1
fi
if "$1" nan_evals DENSE >"$out" 2>&1; then
  echo 'FAIL: spectral window accepted nonfinite eigenvalues'
  exit 1
fi
if ! grep -Fq 'apply_solver_window: eigenvalues must be finite' "$out"; then
  cat "$out"
  exit 1
fi
for kind in bad_full bad_energy bad_dense; do
  "$1" "$kind" FEAST >"$out" 2>&1 || { cat "$out"; echo "FAIL: $kind did not return INVALID"; exit 1; }
done
