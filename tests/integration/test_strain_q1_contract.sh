#!/usr/bin/env bash
# Q1 API domain guards: preserve the explicit experimental route contract.
set -euo pipefail
exe="$1"
# A complete valid fixture must succeed before testing its rejected variations.
"$exe" valid
for mode in periodic cut implicit-boundary; do
    case "$mode" in
        periodic) expected='Q1 adapter: periodic strip uses the existing separate route' ;;
        cut) expected='Q1 adapter: full cells/faces required' ;;
        implicit-boundary) expected='Q1 adapter: explicit substrate/free boundary required' ;;
    esac
    if output=$("$exe" "$mode" 2>&1); then
        echo "FAIL: Q1 accepted unsupported input: $mode" >&2
        exit 1
    fi
    if [[ "$output" != *"$expected"* ]]; then
        echo "FAIL: wrong rejection for $mode: $output" >&2
        exit 1
    fi
    echo "PASS: rejected $mode with its specific diagnostic"
done
