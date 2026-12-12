#!/bin/bash
set -euo pipefail
exe=$(realpath "$1")
config=$(realpath "$2")
workdir=$(mktemp -d)
trap 'rm -rf "$workdir"' EXIT
mkdir -p "$workdir/multi" "$workdir/one" "$workdir/two"
sed -e 's/spectral_k_min = 0.0/spectral_k_min = -0.01/' \
    -e 's/spectral_k_max = 0.0/spectral_k_max = 0.01/' \
    -e 's/spectral_nk = 1/spectral_nk = 2/' "$config" > "$workdir/multi/input.toml"
sed 's/^kz = 0.0/kz = -0.01/' "$config" > "$workdir/one/input.toml"
sed 's/^kz = 0.0/kz = 0.01/' "$config" > "$workdir/two/input.toml"
for dir in one two; do
  (cd "$workdir/$dir" && OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 "$exe" > run.log 2>&1)
  grep -qx 'complete' "$workdir/$dir/output/bdg_spectral_status.dat"
done
mkdir -p "$workdir/multi/output"
printf 'preserve\n' > "$workdir/multi/output/previous.dat"
(cd "$workdir/multi" && OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 "$exe" > run1.log 2>&1) &
pid1=$!
(cd "$workdir/multi" && OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 "$exe" > run2.log 2>&1) &
pid2=$!
wait "$pid1"
wait "$pid2"
test ! -e "$workdir/multi/output/bdg_spectral_status.dat"
mapfile -t runs < <(find "$workdir/multi/output" -mindepth 1 -maxdepth 1 -type d -name 'bdg_run_*')
test "${#runs[@]}" -eq 2
grep -qx preserve "$workdir/multi/output/previous.dat"
for run in "${runs[@]}"; do
  grep -qx 'complete' "$run/bdg_spectral_status.dat"
  grep -qx 'nk = 2' "$run/bdg_spectral_status.dat"
  for stem in bdg_ldos bdg_ldos_nambu bdg_spectral; do
    cmp "$run/${stem}_k1.dat" "$workdir/one/output/${stem}.dat"
    cmp "$run/${stem}_k2.dat" "$workdir/two/output/${stem}.dat"
  done
done
