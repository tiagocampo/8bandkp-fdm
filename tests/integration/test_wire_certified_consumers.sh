#!/usr/bin/env bash
# Regression guard for wire consumers: an inexact ENERGY window must fail at
# the consumer/selector seam instead of being consumed as a positional prefix.
# The SC path has its own fixed 4-CB/8-VB storage contract and therefore fails
# earlier when this deliberately underspecified SC fixture is used.

set -u

if [[ $# -ne 6 ]]; then
  echo "usage: $0 <optics-exe> <sc-exe> <gfactor-exe> <optics-config> <sc-config> <gfactor-config>" >&2
  exit 2
fi

run_expected_failure() {
  local name="$1"
  local exe="$2"
  local config="$3"
  local context="$4"
  local selector_contract="${5:-1}"
  local work
  work="$(mktemp -d)"

  command cp "$config" "$work/input.toml"
  if (cd "$work" && "$exe") >"$work/run.log" 2>&1; then
    echo "FAIL: $name accepted an inexact wire ENERGY result" >&2
    command rm -rf "$work"
    return 1
  fi

  if ! command grep -Fq "$context" "$work/run.log"; then
    echo "FAIL: $name did not report context '$context'" >&2
    command tail -80 "$work/run.log" >&2
    command rm -rf "$work"
    return 1
  fi

  if [[ "$selector_contract" == 1 ]]; then
    # The context alone is insufficient: the consumer must expose the shared
    # selector's structured failure, including solver status and a reason.
    if ! command grep -Fq "status=" "$work/run.log" || \
       ! command grep -Fq "reason:" "$work/run.log"; then
      echo "FAIL: $name did not report selector status/reason" >&2
      command tail -80 "$work/run.log" >&2
      command rm -rf "$work"
      return 1
    fi
  fi

  echo "PASS: $name rejected the inexact wire result with context '$context'"
  command rm -rf "$work"
  return 0
}

run_expected_failure "wire optics" "$1" "$4" "geometry=wire optics point=1" 1 || exit 1
run_expected_failure "wire self-consistency" "$2" "$5" \
  "wire SC candidate contract requires bands%num_cb=4 and bands%num_vb=8" 0 || exit 1
run_expected_failure "wire g-factor" "$3" "$6" "geometry=wire g-factor" 1 || exit 1
