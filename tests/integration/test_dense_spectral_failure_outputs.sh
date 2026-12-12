#!/bin/bash
set -euo pipefail
exe=$(realpath "$1")
shift
for input in "$@"; do
  config=$(realpath "$input")
  work=$(mktemp -d)
  cp "$config" "$work/input.toml"
  mkdir "$work/output"
  printf 'preserved\n' > "$work/output/prior.dat"
  set +e
  (cd "$work" && OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 "$exe" > run.log 2>&1)
  status=$?
  set -e
  if [ "$status" -eq 0 ] || ! grep -q 'spectral function calculation failed' "$work/run.log" || \
      [ -e "$work/output/spectral_function.dat" ] || ! grep -qx 'preserved' "$work/output/prior.dat"; then
    cat "$work/run.log"
    echo "FAIL: injected dense failure not propagated for $config"
    rm -rf "$work"
    exit 1
  fi
  rm -rf "$work"
done
