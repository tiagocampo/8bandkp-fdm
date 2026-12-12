#!/usr/bin/env bash
set -euo pipefail

repo_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source_file="$repo_dir/src/physics/hamiltonian_wire.f90"

extract_body() {
  local name="$1"
  awk -v name="$name" '
    index($0, "subroutine " name "(") { inside = 1; next }
    inside && index($0, "end subroutine " name) { exit }
    inside { print }
  ' "$source_file"
}

main_body="$(extract_body insert_main_blocks)"
g3_body="$(extract_body insert_g3_blocks)"

# A selector must alias the caller-owned CSR blocks; intrinsic assignment to
# an array element would deep-copy every allocatable CSR component.
for body in "$main_body" "$g3_body"; do
  if grep -Ein '^[[:space:]]*blks\(KP_[A-Z_]+\)(%p)?[[:space:]]*=[[:space:]]+' <<<"$body"; then
    echo "copy-producing CSR block selector assignment found" >&2
    exit 1
  fi
done

main_terms=(KP_Q KP_T KP_S KP_SC KP_R KP_RC KP_PP KP_PM KP_PZ KP_A KP_DIFF KP_HALF_SUM)
g3_terms=(KP_S KP_SC KP_PZ)

if [[ "$(grep -Ec '^[[:space:]]*blks\(KP_[A-Z_]+\)%p[[:space:]]*=>' <<<"$main_body")" -ne "${#main_terms[@]}" ]]; then
  echo "expected ${#main_terms[@]} main selector associations" >&2
  exit 1
fi
if [[ "$(grep -Ec '^[[:space:]]*blks\(KP_[A-Z_]+\)%p[[:space:]]*=>' <<<"$g3_body")" -ne "${#g3_terms[@]}" ]]; then
  echo "expected ${#g3_terms[@]} g3 selector associations" >&2
  exit 1
fi

for term in "${main_terms[@]}"; do
  if ! grep -Eq "blks\\(${term}\\)%p[[:space:]]*=>" <<<"$main_body"; then
    echo "missing main selector association for ${term}" >&2
    exit 1
  fi
done
for term in "${g3_terms[@]}"; do
  if ! grep -Eq "blks\\(${term}\\)%p[[:space:]]*=>" <<<"$g3_body"; then
    echo "missing g3 selector association for ${term}" >&2
    exit 1
  fi
done

if ! grep -Fq 'type(csr_matrix_ref)' "$source_file"; then
  echo "pointer-wrapper CSR block selector is missing" >&2
  exit 1
fi

echo "wire block selectors are copy-free"
