#!/usr/bin/env python3
# COVERAGE: observable=majorana_polarization geometry=QW material=InAsW tier=required
"""Actual lowest-state polarization output; no positive Majorana criterion."""
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import tomllib


def main():
    executable = Path(sys.argv[1]).resolve(strict=True)
    config = Path(sys.argv[2]).resolve(strict=True)
    n = tomllib.loads(config.read_text())["fd_step"]
    with tempfile.TemporaryDirectory(prefix="qw-bdg-polarization-") as tmp:
        work = Path(tmp)
        (work / "input.toml").write_bytes(config.read_bytes())
        run = subprocess.run([str(executable)], cwd=work,
                             env=dict(os.environ, OMP_NUM_THREADS="1"),
                             capture_output=True, text=True, timeout=30)
        if run.returncode:
            raise RuntimeError(run.stdout + run.stderr)
        data = []
        for line in (work / "output/bdg_lowest_state_polarization.dat").read_text().splitlines():
            if not line.strip() or line.startswith("#"):
                continue
            row = [float(x) for x in line.split()]
            if len(row) != 4 or not all(math.isfinite(v) for v in row):
                raise RuntimeError("invalid polarization output")
            data.append(row)
        if len(data) != n or [v[0] for v in data] != list(range(1, n + 1)):
            raise RuntimeError("polarization site layout mismatch")
        if any(p < -1e-7 or p > 1+1e-7 or abs(tau) > 1+1e-7 for _, p, tau, _ in data):
            raise RuntimeError("normalized polarization/charge outside physical bounds")
        half = max(sum(v[1] for v in data[:n//2]), sum(v[1] for v in data[n//2:]))
        if any(not math.isclose(v[3], half, rel_tol=1e-6, abs_tol=1e-7) for v in data):
            raise RuntimeError("exported polarization half sum mismatch")
        print("PASS actual QW eigenstate polarization output; no Majorana certification")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
