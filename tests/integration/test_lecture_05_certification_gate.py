#!/usr/bin/env python3
"""Self-check the Lecture 05 certificate gate before figures are generated."""

from __future__ import annotations

import importlib.util
from pathlib import Path


def load_lecture_module():
    path = Path(__file__).resolve().parents[2] / "scripts" / "lecture_05_gfactor.py"
    spec = importlib.util.spec_from_file_location("lecture_05_gfactor", path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def main() -> int:
    module = load_lecture_module()
    assert "status=expected-rejection" in module.validate_certificate(
        {"status": "expected-rejection"}, "fixture"
    )
    assert module.validate_certificate(
        {
            "status": "certified",
            "solver_complete": "true",
            "complete_complement": "true",
            "operator_provenance": "adapter=k-derivative,units=eV Angstrom",
        },
        "fixture",
    ) is None
    print("PASS: Lecture 05 rejects uncertified g-factor fixtures")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
