"""Exercise the native parser before any topology outputs are opened."""
from pathlib import Path
import subprocess
import sys
import tempfile

config = (Path(__file__).parent / "configs/topology_bhz_z2_topological.toml").read_text()
for key in ("phase_diagram_file", "slim_pfaffian_witness_file"):
    for value in ("", ".", "..", "../outside.dat", "/absolute.dat", r"dir\name", "x"*65):
        with tempfile.TemporaryDirectory() as tmp:
            text = config.replace("[topology]", f"[topology]\n{key} = '{value}'", 1)
            Path(tmp, "input.toml").write_text(text)
            proc = subprocess.run([sys.argv[1]], cwd=tmp, capture_output=True, text=True, timeout=15)
            if not proc.returncode or f"Invalid [topology] {key}" not in proc.stderr + proc.stdout:
                sys.exit(f"Expected a filename diagnostic for {key}={value!r}: {proc.stderr}")
