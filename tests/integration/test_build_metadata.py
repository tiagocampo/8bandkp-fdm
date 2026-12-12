#!/usr/bin/env python3
"""Check build metadata and the required CTest inventory contracts."""

from __future__ import annotations

import os
from pathlib import Path
import json
import subprocess
import sys
import tempfile


ROOT = Path(__file__).resolve().parents[2]


def require(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def test_source_metadata() -> None:
    root_cmake = (ROOT / "CMakeLists.txt").read_text()
    src_cmake = (ROOT / "src" / "CMakeLists.txt").read_text()
    tests_cmake = (ROOT / "tests" / "CMakeLists.txt").read_text()
    makefile = (ROOT / "Makefile").read_text()

    require(
        "set(CMAKE_Fortran_STANDARD 2018)" in root_cmake,
        "root CMake must declare the project Fortran 2018 contract",
    )
    require(
        "LINALG_BACKEND" not in root_cmake,
        "unused LINALG_BACKEND cache option must not be exposed",
    )
    require(
        "set_source_files_properties(\n    ${COMMON_SOURCES}" in src_cmake,
        "source properties must reuse COMMON_SOURCES",
    )
    require(
        "find_package(PFUNIT REQUIRED)" in tests_cmake,
        "BUILD_TESTING must require pFUnit",
    )
    require(
        "regression_stark_shift" in tests_cmake
        and 'regression_stark_shift PROPERTIES LABELS "regression"' in tests_cmake,
        "Stark-shift regression must be in the regression label",
    )
    require(
        "-DPFUNIT_DIR=$(PFUNIT_DIR)" in makefile,
        "make test must pass the documented PFUNIT_DIR",
    )


def test_testing_without_pfunit_fails() -> None:
    """BUILD_TESTING must not configure successfully without pFUnit."""

    mkl_root = os.environ.get("MKLROOT")
    require(mkl_root, "MKLROOT is required for the configure contract test")
    with tempfile.TemporaryDirectory(prefix="8bandkp-no-pfunit-") as temp:
        build_dir = Path(temp) / "build"
        missing_prefix = Path(temp) / "missing-pfunit"
        env = os.environ.copy()
        env.pop("CMAKE_PREFIX_PATH", None)
        result = subprocess.run(
            [
                "cmake",
                "-G",
                "Ninja",
                "-S",
                str(ROOT),
                "-B",
                str(build_dir),
                f"-DMKL_DIR={mkl_root}/lib/cmake/mkl",
                "-DBUILD_TESTING=ON",
                f"-DPFUNIT_DIR={missing_prefix}",
                f"-DCMAKE_PREFIX_PATH={missing_prefix}",
            ],
            cwd=ROOT,
            env=env,
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            timeout=120,
        )
    output = result.stdout
    require(
        result.returncode != 0,
        "configure unexpectedly succeeded with BUILD_TESTING=ON and no pFUnit",
    )
    require(
        "PFUNIT" in output.upper(),
        "configure failure did not identify the missing pFUnit dependency",
    )


def test_ctest_inventory(build_dir: str) -> None:
    """Check the generated CTest label, not only its CMake declaration."""

    result = subprocess.run(
        ["ctest", "--test-dir", build_dir, "--show-only=json-v1"],
        cwd=ROOT,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        check=True,
        timeout=30,
    )
    tests = json.loads(result.stdout)["tests"]
    stark = next((test for test in tests if test["name"] == "regression_stark_shift"), None)
    require(stark is not None, "CTest inventory is missing regression_stark_shift")
    labels = next(
        prop["value"]
        for prop in stark["properties"]
        if prop["name"] == "LABELS"
    )
    require("regression" in labels, "regression_stark_shift lacks the regression label")

    diagnostics = next(
        (test for test in tests if test["name"] == "test_shell_diagnostics"),
        None,
    )
    require(diagnostics is not None, "CTest inventory is missing test_shell_diagnostics")
    diagnostic_labels = next(
        prop["value"]
        for prop in diagnostics["properties"]
        if prop["name"] == "LABELS"
    )
    require(
        {"unit", "regression-meta"}.issubset(diagnostic_labels),
        "test_shell_diagnostics lacks unit;regression-meta labels",
    )


def main() -> None:
    test_source_metadata()
    test_testing_without_pfunit_fails()
    if len(sys.argv) == 2:
        test_ctest_inventory(sys.argv[1])
    print("PASS: build metadata and required pFUnit configuration")


if __name__ == "__main__":
    main()
