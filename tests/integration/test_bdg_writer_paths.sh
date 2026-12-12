#!/bin/bash
set -euo pipefail
exe=$(realpath "$1")
workdir=$(mktemp -d)
trap 'rm -rf "$workdir"' EXIT
cd "$workdir"
"$exe"
for file in bdg_ldos.dat bdg_ldos_nambu.dat bdg_spectral.dat ldos_k2.dat nambu_k2.dat spectral_k2.dat; do
  test -s "output/$file"
done
mkdir output/majorana_profile.dat
if "$exe" profile > profile.log 2>&1; then
  echo 'Majorana profile writer silently accepted an invalid path'
  exit 1
fi
grep -q 'Majorana profile output open failed' profile.log
rmdir output/majorana_profile.dat
"$exe" profile > profile-ok.log 2>&1
test -s output/majorana_profile.dat
grep -q '# n_spatial = 1' output/majorana_profile.dat
for spec in 'eigenvalues:bdg_eigenvalues.dat:BdG eigenvalues output open failed' \
            'lowest:bdg_lowest_state_profile.dat:BdG lowest-state profile output open failed'; do
  IFS=: read -r mode file message <<< "$spec"
  mkdir "output/$file"
  if "$exe" "$mode" > "$mode.log" 2>&1; then
    echo "$mode writer silently accepted an invalid path"
    exit 1
  fi
  grep -q "$message" "$mode.log"
  rmdir "output/$file"
  "$exe" "$mode" > "$mode-ok.log" 2>&1
  test -s "output/$file"
done
grep -q '1.00000000E-01' output/ldos_k2.dat
grep -q '1.00000000E-01' output/nambu_k2.dat
grep -q '1.00000000E-01' output/spectral_k2.dat
for mode in ldos nambu spectral; do
  if "$exe" "$mode" > "$mode.log" 2>&1; then
    echo "$mode writer silently accepted an invalid path"
    exit 1
  fi
  grep -q 'BdG output open failed' "$mode.log"
done
