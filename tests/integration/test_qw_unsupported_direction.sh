#!/bin/sh
set -eu
log=$(mktemp)
trap 'rm -f "$log"' EXIT
if "$1" > "$log" 2>&1; then
  echo 'unsupported confinement direction exited successfully' >&2
  exit 1
fi
grep -q 'confinement not implemented for directions other than z' "$log"
