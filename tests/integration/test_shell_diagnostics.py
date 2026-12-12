#!/usr/bin/env python3
"""Ensure shell regressions retain executable output after a failure."""

from __future__ import annotations

import os
from pathlib import Path
import stat
import subprocess
import tempfile


ROOT = Path(__file__).resolve().parents[2]
WRAPPERS = (
    ("test_bulk_bandstructure.sh", "bandStructure"),
    ("test_qw_bandstructure.sh", "bandStructure"),
    ("test_gfactor.sh", "gfactorCalculation"),
    ("test_landau_bulk.sh", "bandStructure"),
)


def test_wrapper(wrapper_name: str, executable_name: str) -> None:
    with tempfile.TemporaryDirectory(prefix="8bandkp-shell-diagnostic-") as temp:
        work = Path(temp)
        fake = work / executable_name
        fake.write_text(
            "#!/bin/sh\n"
            "echo FAKE_EXECUTABLE_MARKER >&2\n"
            "exit 7\n"
        )
        fake.chmod(fake.stat().st_mode | stat.S_IXUSR)

        wrapper = ROOT / "tests" / "integration" / wrapper_name
        result = subprocess.run(
            [
                "bash",
                str(wrapper),
                str(fake),
                "/dev/null",
                str(work),
                str(ROOT / "tests" / "regression" / "compare_output.py"),
            ],
            cwd=ROOT,
            env=os.environ.copy(),
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            timeout=30,
        )
        output = result.stdout

    assert result.returncode != 0, f"{wrapper_name} unexpectedly succeeded"
    assert "FAKE_EXECUTABLE_MARKER" in output, (
        f"{wrapper_name} lost executable diagnostics:\n{output}"
    )
    assert "returned exit code 7" in output, (
        f"{wrapper_name} lost contextual exit code:\n{output}"
    )


def main() -> None:
    for wrapper_name, executable_name in WRAPPERS:
        test_wrapper(wrapper_name, executable_name)
    print("PASS: shell wrappers preserve failure diagnostics")


if __name__ == "__main__":
    main()
