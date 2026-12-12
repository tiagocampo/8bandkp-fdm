#!/usr/bin/env bash
set -euo pipefail

exe=${1:?missing probe executable}
config=${2:?missing regression configuration}
[[ -x "$exe" ]] || { echo "missing executable: $exe" >&2; exit 2; }
[[ -f "$config" ]] || { echo "missing configuration: $config" >&2; exit 2; }
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
small_timeout=${CONTROLLED_LDOS_SMALL_TIMEOUT_SECONDS:-30}
large_timeout=${CONTROLLED_LDOS_LARGE_TIMEOUT_SECONDS:-120}
[[ "$small_timeout" =~ ^[1-9][0-9]*$ && "$large_timeout" =~ ^[1-9][0-9]*$ ]] || {
    echo "LDOS per-process timeouts must be positive integer seconds" >&2
    exit 2
}

for spec in "small 40 200 $small_timeout" "large 400 200 $large_timeout"; do
    read -r name sites pitch limit <<<"$spec"
    dir="$work/$name"
    mkdir -p "$dir"
    cp "$config" "$dir/input.toml"
    printf 'PROBE=%s\n' "$name"
    sha256sum "$exe" "$dir/input.toml"
    (
        cd "$dir"
        python3 - "$exe" "$sites" "$pitch" "$limit" <<'PY'
import math
import resource
import re
import subprocess
import sys
import time

exe, sites, pitch, limit = sys.argv[1:]
start = time.monotonic()
try:
    run = subprocess.run([exe, sites, pitch, "-0.0005", "0.0005", "ldos"],
                         text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                         timeout=float(limit))
    print(run.stdout, end="")
    status = run.returncode
except subprocess.TimeoutExpired as error:
    output = error.stdout or ""
    print(output.decode() if isinstance(output, bytes) else output, end="")
    print(f"LDOS_TIMEOUT=1 HARD_LIMIT_SECONDS={limit}")
    status = 124
if status == 0:
    metadata = re.search(
        r"(?m)^LDOS_COMPLETED=(\S+) SITES=(\S+) PITCH_A=\s*(\S+) "
        r"ENERGY_COUNT=(\S+) ETA_EV=\s*(\S+) ZERO_ENERGY_LEFT_CENTER_RIGHT=\s*"
        r"(\S+)\s+(\S+)\s+(\S+)\s*$", run.stdout)
    if not metadata:
        print("ACCEPTANCE_FAILURE=missing or malformed LDOS success metadata")
        status = 2
    else:
        try:
            completed, count_sites, reported_pitch, count_energies, eta, *contacts = metadata.groups()
            numeric = [float(reported_pitch), float(eta), *(float(x) for x in contacts)]
            if (completed != "1" or int(count_sites) != int(sites)
                    or numeric[0] != float(pitch) or int(count_energies) != 101
                    or numeric[1] != 1.0e-6 or any(not math.isfinite(x) or x < 0.0 for x in numeric[2:])):
                raise ValueError
        except (ValueError, OverflowError):
            print("ACCEPTANCE_FAILURE=invalid LDOS completion parameters or contact values")
            status = 2
    field = re.search(r"(?m)^B_X_T=\s*(\S+) G_STAR=\s*(\S+) MU_OFFSET_MEV=\s*(\S+)", run.stdout)
    try:
        if (not field or any(not math.isfinite(float(x)) for x in field.groups())
                or abs(float(field.group(1)) - 0.631) > 1.0e-12):
            raise ValueError
    except (ValueError, OverflowError):
        print("ACCEPTANCE_FAILURE=missing actual field metadata")
        status = 2
    if sites == "40":
        parity = re.findall(r"(?m)^LDOS_PARITY_CONTACT=(left|center|right) MAX_ABS_DIFF=\s*(\S+)\s*$", run.stdout)
        labels = [row[0] for row in parity]
        try:
            differences = [float(row[1]) for row in parity]
            if sorted(labels) != ["center", "left", "right"] or any(not math.isfinite(x) or x < 0.0 for x in differences):
                raise ValueError
        except (ValueError, OverflowError):
            print("ACCEPTANCE_FAILURE=missing, duplicate, or invalid contact parity metadata")
            status = 2
        eig = re.search(
            r"(?m)^DENSE_EIGENSYSTEM_RELATIVE_RESIDUAL=\s*(\S+) ORTHOGONALITY_MAX_ABS=\s*(\S+)\s*$", run.stdout)
        budget = re.search(
            r"(?m)^DENSE_EIGENSYSTEM_RESIDUAL_FRO=\s*(\S+) "
            r"REFERENCE_RESIDUAL_ETA_AMPLIFIED=\s*(\S+)\s*$", run.stdout)
        parity_limit = re.search(
            r"(?m)^LDOS_PARITY_TOLERANCE=\s*(\S+) ABSOLUTE_LIMIT=\s*(\S+) "
            r"DENSE_REFERENCE_MAX_ABS=\s*(\S+)\s*$", run.stdout)
        try:
            eig_values = [float(x) for x in eig.groups()] if eig else []
            budget_values = [float(x) for x in budget.groups()] if budget else []
            limit_values = [float(x) for x in parity_limit.groups()] if parity_limit else []
            if (len(budget_values) != 2 or len(eig_values) != 2 or len(limit_values) != 3
                    or any(not math.isfinite(x) or x < 0.0 for x in budget_values + eig_values + limit_values)
                    or limit_values[0] != 1.0e-6 or limit_values[1] == 0.0
                    or max(eig_values) > 1.0e-12):
                raise ValueError
        except (ValueError, OverflowError):
            print("ACCEPTANCE_FAILURE=missing or invalid parity error-budget metadata")
            status = 2
    if sites == "400":
        bounds = re.search(r"(?m)^LDOS_MIN=\s*(\S+) LDOS_MAX=\s*(\S+)\s*$", run.stdout)
        try:
            values = [float(x) for x in bounds.groups()] if bounds else []
            if len(values) != 2 or any(not math.isfinite(x) or x < 0.0 for x in values) or values[0] > values[1]:
                raise ValueError
        except (ValueError, OverflowError):
            print("ACCEPTANCE_FAILURE=missing finite/nonnegative LDOS range")
            status = 2
print(f"ELAPSED_SECONDS={time.monotonic()-start:.3f} "
      f"MAX_RSS_KB={resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss} EXIT_STATUS={status}")
sys.exit(status)
PY
    )
done
