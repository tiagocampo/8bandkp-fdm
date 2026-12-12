#!/usr/bin/env python3
"""Check full-BdG LDOS sum rules in the actual exported files.

No zero-mode, localization or Majorana acceptance is inferred from this test.
"""
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def rows(path, columns):
    result = []
    for line in path.read_text().splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        values = [float(x) for x in line.split()]
        if len(values) != columns or not all(math.isfinite(x) for x in values):
            raise RuntimeError(f"invalid spectral row in {path}")
        result.append(values)
    if not result:
        raise RuntimeError(f"empty output: {path}")
    return result


def main():
    executable = Path(sys.argv[1]).resolve(strict=True)
    config = Path(sys.argv[2]).resolve(strict=True)
    with tempfile.TemporaryDirectory(prefix="bdg-ldos-export-") as tmp:
        work = Path(tmp)
        (work / "input.toml").write_bytes(config.read_bytes())
        env = dict(os.environ, OMP_NUM_THREADS="1")
        run = subprocess.run([str(executable)], cwd=work, env=env,
                             capture_output=True, text=True, timeout=60)
        if run.returncode:
            raise RuntimeError(run.stdout + run.stderr)
        total = rows(work / "output/bdg_ldos.dat", 3)
        nambu = rows(work / "output/bdg_ldos_nambu.dat", 3)
        spectral = rows(work / "output/bdg_spectral.dat", 5)
        zero_total = [v for _, e, v in total if abs(e) < 1e-12]
        zero_spectral = [v for _, _, _, e, v in spectral if abs(e) < 1e-12]
        if len(zero_total) != 1 or len(zero_spectral) != 1:
            raise RuntimeError("fixture must export exactly one zero-energy slice")
        if any(e < -1e-12 or h < -1e-12 for _, e, h in nambu):
            raise RuntimeError("negative Nambu LDOS")
        projected = sum(e + h for _, e, h in nambu)
        for name, value in [("Nambu sum", projected), ("spectral trace", zero_spectral[0])]:
            if not math.isclose(value, zero_total[0], rel_tol=1e-7, abs_tol=1e-10):
                raise RuntimeError(f"{name} {value} != total LDOS {zero_total[0]}")
        print(f"PASS exported Nambu sum and spectral trace = total LDOS: {projected:.12e}/eV")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
