#!/bin/bash
set -euo pipefail
exe=$(realpath "$1")
workdir=$(mktemp -d)
trap 'rm -rf "$workdir"' EXIT
cd "$workdir"
mkdir output
printf 'preserved\n' > output/prior.dat
pids=()
for i in 1 2 3 4 5 6 7 8; do
  "$exe" > "path$i" &
  pids+=("$!")
done
for pid in "${pids[@]}"; do wait "$pid"; done
test "$(cat path* | sort -u | wc -l)" -eq 8
for pathfile in path*; do
  path=$(cat "$pathfile")
  test -d "$path"
done
grep -qx preserved output/prior.dat
