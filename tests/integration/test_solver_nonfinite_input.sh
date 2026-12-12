#!/bin/sh
set -eu
exe=$1
fixture=$2
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
for method in DENSE FEAST; do
  for bound in nan -inf; do
    cp "$fixture" "$work/input.toml"
    printf '\n[solver]\nmethod = "%s"\nmode = "ENERGY"\nemin = %s\nemax = 1.0\n' "$method" "$bound" >> "$work/input.toml"
    if (cd "$work" && timeout 30 "$exe" >log.txt 2>&1); then
      echo "FAIL: $method accepted $bound"
      exit 1
    else
      rc=$?
    fi
    if [ "$rc" -eq 124 ] || [ "$rc" -eq 137 ]; then
      echo "FAIL: $method $bound timed out"
      exit 1
    fi
    if ! grep -Fq 'eigensolver_config_validate: ENERGY bounds must be finite' "$work/log.txt"; then
      cat "$work/log.txt"
      echo "FAIL: $method $bound did not reach expected guard"
      exit 1
    fi
  done
done
