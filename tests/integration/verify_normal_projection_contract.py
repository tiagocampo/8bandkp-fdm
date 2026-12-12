"""Native experimental API references and explicit rejection paths; no physical certificate."""
from pathlib import Path
import subprocess
import sys
import tempfile

exe = str(Path(sys.argv[1]).resolve())
cases = {
    "": None,
    "singular": "singular complement denominator",
    "overflow": "nonfinite complement denominator",
    "reciprocal": "nonfinite reciprocal denominator",
    "basis_nan": "nonfinite projection basis",
    "values_nan": "nonfinite derivative values",
    "output_overflow": "nonfinite projected derivative",
}
with tempfile.TemporaryDirectory(prefix="normal-projection-") as work:
    for mode, diagnostic in cases.items():
        result = subprocess.run([exe, mode], cwd=work, text=True,
                                capture_output=True, timeout=15)
        output = result.stdout + result.stderr
        if diagnostic is None:
            assert result.returncode == 0 and "checks PASS" in output, output
        else:
            assert result.returncode != 0 and diagnostic in output, (mode, output)
        print(f"{mode or 'analytic'}: PASS")
