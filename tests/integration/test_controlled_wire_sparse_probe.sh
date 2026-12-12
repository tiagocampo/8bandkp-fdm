#!/usr/bin/env bash
set -euo pipefail

exe=$1
short_config=$2
large_config=$3
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

run_probe() {
    local name=$1 config=$2 sites=$3 pitch=$4 emin=$5 emax=$6 limit=$7
    local dir="$work/$name"
    mkdir -p "$dir"
    cp "$config" "$dir/input.toml"
    printf 'PROBE=%s\n' "$name"
    sha256sum "$exe" "$dir/input.toml"
    (
        cd "$dir"
        set +e
        python3 - "$exe" "$sites" "$pitch" "$emin" "$emax" "$limit" <<'PY'
import resource
import re
import subprocess
import sys
import time

exe, sites, pitch, emin, emax, limit = sys.argv[1:]
start = time.monotonic()
try:
    run = subprocess.run([exe, sites, pitch, emin, emax], text=True,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                         timeout=None if limit == "0" else float(limit))
    status = run.returncode
    print(run.stdout, end="")
except subprocess.TimeoutExpired as error:
    status = 124
    if error.stdout:
        print(error.stdout.decode() if isinstance(error.stdout, bytes) else error.stdout, end="")
    print(f"PARTIAL_TIMEOUT=1 HARD_LIMIT_SECONDS={limit}")
if status == 0:
    selected = re.search(r"(?:^|\s)SELECTED=(\d+)(?:\s|$)", run.stdout, re.MULTILINE)
    if not selected or int(selected.group(1)) <= 0:
        print("ACCEPTANCE_FAILURE=missing or nonpositive SELECTED count")
        status = 2
print(f"ELAPSED_SECONDS={time.monotonic()-start:.3f} "
      f"MAX_RSS_KB={resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss} EXIT_STATUS={status}")
sys.exit(status)
PY
        status=$?
        set -e
        if [[ "$status" != 0 ]]; then return "$status"; fi
    )
}

run_probe short "$short_config" 40 100 -0.01 0.01 0
large_timeout=${CONTROLLED_SPARSE_PROBE_TIMEOUT_SECONDS:-60}
if [[ ! "$large_timeout" =~ ^[1-9][0-9]*$ ]]; then
    echo "invalid CONTROLLED_SPARSE_PROBE_TIMEOUT_SECONDS: $large_timeout" >&2
    exit 2
fi
run_probe large "$large_config" 400 200 -0.0005 0.0005 "$large_timeout"
