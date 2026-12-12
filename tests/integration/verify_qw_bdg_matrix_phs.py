#!/usr/bin/env python3
# COVERAGE: observable=particle_hole_pairing geometry=QW material=InAsW tier=required
"""Check canonical matrix PHS at signed finite k and signed fields.

This checks the application's full-matrix diagnostic, not paired eigenvalues
or a Majorana invariant. The spectral reopening regression remains separate.
"""
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile


def main():
    executable = Path(sys.argv[1]).resolve(strict=True)
    config = Path(sys.argv[2]).resolve(strict=True).read_text()
    pattern = r"QW BdG matrix PHS residual \(eV\):\s*(\S+)"
    with tempfile.TemporaryDirectory(prefix="qw-bdg-matrix-phs-") as tmp:
        root = Path(tmp)
        for k in (0.01, -0.01):
            for field in (0.0, 1.0, -1.0):
                text, count = re.subn(r"(?m)^kz\s*=.*$", f"kz = {k}", config)
                if count != 1:
                    raise RuntimeError("fixture must contain exactly one bdg kz")
                text, count = re.subn(r"(?m)^B_vec\s*=\s*\[[^\]]*\]",
                                      f"B_vec = [{field}, 0.0, 0.0]", text)
                if count != 1:
                    raise RuntimeError("fixture must contain exactly one field vector")
                work = root / f"k{k}_B{field}"
                work.mkdir()
                (work / "input.toml").write_text(text)
                env = dict(os.environ, OMP_NUM_THREADS="1", MPLCONFIGDIR=str(root / "mpl"))
                result = subprocess.run([str(executable)], cwd=work, env=env,
                                        capture_output=True, text=True, timeout=30)
                if result.returncode:
                    raise RuntimeError(f"QW run failed: {result.stdout}\n{result.stderr}")
                values = re.findall(pattern, result.stdout)
                if len(values) != 1:
                    raise RuntimeError("missing or ambiguous matrix PHS diagnostic")
                residual = float(values[0])
                if not math.isfinite(residual) or residual > 1.0e-8:
                    raise RuntimeError(f"matrix PHS failed k={k} B={field}: {residual} eV")
                print(f"PASS k={k:+g}/A Bx={field:+g}T matrix PHS={residual:.3e}eV")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
