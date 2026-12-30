#!/usr/bin/env python3
"""Meta-tests for annotation-to-CTest coverage metadata.

The fixtures use a tiny ``ctest`` JSON-v1 shim so these tests exercise the
coverage command without configuring or building the production project.
"""

from __future__ import annotations

import json
import os
import re
import stat
import subprocess
import sys
import tempfile
import tomllib
from contextlib import ExitStack
from pathlib import Path


REPO = Path(__file__).resolve().parents[2]
TOOL = REPO / "tests" / "integration" / "coverage_matrix.py"
OPTICAL_VERIFIER = REPO / "tests" / "integration" / "verify_wire_optical_selection.py"


def _fixture(
    stack: ExitStack,
    *,
    annotation: str | list[str],
    cell: str | list[str],
    test_name: str = "fixture_test",
    disabled: bool = False,
    delegated: bool = False,
    registered: bool = True,
) -> tuple[Path, Path, Path]:
    root = Path(stack.enter_context(
        tempfile.TemporaryDirectory(prefix="coverage-metadata-")
    ))
    integration = root / "tests" / "integration"
    integration.mkdir(parents=True)
    build = root / "build"
    build.mkdir()
    cells = [cell] if isinstance(cell, str) else cell
    cell_yaml = "".join(
        "  - observable: " + item.split()[0] + "\n"
        "    geometry: " + item.split()[1] + "\n"
        "    material: " + item.split()[2] + "\n"
        "    tier: required\n"
        for item in cells
    )
    (integration / "validation_universe.yml").write_text(
        "metadata:\n"
        "  observables: [Eg, known, pending]\n"
        "  geometries: [bulk]\n"
        "  materials: [GaAs]\n"
        "cells:\n"
        + cell_yaml
    )
    annotated = integration / "verify_fixture.py"
    annotations = [annotation] if isinstance(annotation, str) else annotation
    annotated.write_text("".join(f"# COVERAGE: {item}\n" for item in annotations))
    wrapper = integration / "wrapper.sh"
    wrapper.write_text(
        "#!/bin/sh\n"
        + ("python3 tests/integration/verify_fixture.py\n" if delegated else "")
    )
    wrapper.chmod(wrapper.stat().st_mode | stat.S_IXUSR)

    command_target = annotated if not delegated else wrapper
    tests = []
    if registered:
        test = {
            "name": test_name,
            "command": ["/bin/sh", str(command_target)],
            "properties": [],
        }
        if disabled:
            test["properties"].append({"name": "DISABLED", "value": "TRUE"})
        tests.append(test)
    (build / "fixture.json").write_text(json.dumps({"version": 1, "tests": tests}))
    shim = root / "ctest"
    shim.write_text(
        "#!/usr/bin/env python3\n"
        "import json, pathlib\n"
        "print(pathlib.Path(__file__).with_name('build').joinpath('fixture.json').read_text())\n"
    )
    shim.chmod(shim.stat().st_mode | stat.S_IXUSR)
    return root, build, shim


def _add_annotation(
    root: Path,
    *,
    filename: str,
    annotation: str,
    test_name: str | None,
) -> None:
    integration = root / "tests" / "integration"
    annotated = integration / filename
    annotated.write_text(f"# COVERAGE: {annotation}\n")
    if test_name is None:
        return
    fixture_path = root / "build" / "fixture.json"
    fixture = json.loads(fixture_path.read_text())
    fixture["tests"].append({
        "name": test_name,
        "command": [sys.executable, str(annotated)],
        "properties": [],
    })
    fixture_path.write_text(json.dumps(fixture))


def _run(
    root: Path,
    build: Path,
    results_file: Path | None = None,
) -> subprocess.CompletedProcess[str]:
    env = os.environ.copy()
    env["PATH"] = f"{root}{os.pathsep}{env['PATH']}"
    command = [
        sys.executable, str(TOOL), "--source-dir", str(root),
        "--build-dir", str(build),
    ]
    if results_file is not None:
        command.extend(["--results-file", str(results_file)])
    return subprocess.run(
        command,
        text=True,
        capture_output=True,
        env=env,
        check=False,
    )


def _assert(condition: bool, message: str, result: subprocess.CompletedProcess[str]) -> None:
    if not condition:
        raise AssertionError(
            f"{message}\nstdout:\n{result.stdout}\nstderr:\n{result.stderr}"
        )


def _run_optical_verifier(stack: ExitStack, energy: str) -> subprocess.CompletedProcess[str]:
    root = Path(stack.enter_context(
        tempfile.TemporaryDirectory(prefix="optical-selection-")
    ))
    (root / "stdout.log").write_text(
        "Wire band edge selected by band character\n"
        "Selecting VB indices 1:20 and CB indices 21:23\n"
    )
    (root / "optical_transitions.dat").write_text(f"0 0 {energy}\n")
    return subprocess.run(
        [sys.executable, str(OPTICAL_VERIFIER),
         str(root / "stdout.log"), str(root / "optical_transitions.dat")],
        text=True,
        capture_output=True,
        check=False,
    )


def _check_sc_benchmark_material() -> None:
    from coverage_matrix import scan_annotations
    from verify_sc_benchmark import SC_CONFIG, SC_SECTION

    config = tomllib.loads(SC_CONFIG.format(sc_section=SC_SECTION))
    barrier, well = config["material"]
    material = f"{well['name']}/{barrier['name']}"
    geometry = config["confinement"].upper()
    claims = {(a["observable"], a["geometry"], a["material"])
              for a in scan_annotations(str(REPO))
              if a["file"] == "tests/integration/verify_sc_benchmark.py"}
    observables = {"charge_neutrality", "fermi_level", "subband_shift"}
    expected = {(name, geometry, material) for name in observables}
    if claims != expected:
        raise AssertionError(f"SC fixture requires {expected}, found {claims}")


def main() -> int:
    _check_sc_benchmark_material()
    with ExitStack() as stack:
        make_result = subprocess.run(
            ["make", "-n", "-f", str(REPO / "Makefile"), "coverage",
             "BUILD_DIR=coverage-test-build"],
            cwd=REPO,
            text=True,
            capture_output=True,
            check=False,
        )
        _assert(make_result.returncode == 0,
                "Makefile coverage entry point is missing", make_result)
        _assert("--output-junit coverage-test-build/coverage-junit.xml" in make_result.stdout,
                "coverage entry point must generate JUnit results", make_result)
        _assert("coverage_matrix.py" in make_result.stdout and
                "--results-file coverage-test-build/coverage-junit.xml" in make_result.stdout,
                "coverage entry point must pass JUnit results to coverage_matrix.py", make_result)

        cmake = (REPO / "tests" / "CMakeLists.txt").read_text()
        registered_tests = set(re.findall(
            r"add_test\s*\(\s*NAME\s+([A-Za-z0-9_]+)", cmake
        ))
        if "coverage_matrix" in registered_tests:
            raise AssertionError(
                "CTest must not register evidence evaluation without results"
            )
        if "coverage_metadata_contract" not in registered_tests:
            raise AssertionError("CTest metadata contract registration is missing")

        for invalid_energy in ("nan", "-0.1"):
            result = _run_optical_verifier(stack, invalid_energy)
            _assert(result.returncode != 0,
                    "invalid optical transition energies must fail closed", result)

        # A registered command is runnable metadata, but without CTest result
        # evidence the required cell must remain red.
        root, build, _ = _fixture(
            stack,
            annotation="observable=Eg geometry=bulk material=GaAs ref=fixture",
            cell="Eg bulk GaAs",
        )
        result = _run(root, build)
        _assert(result.returncode != 0,
                "missing CTest evidence must fail a required fixture", result)
        _assert("runnable=1" in result.stderr,
                "direct fixture is not runnable", result)
        _assert("executed=0" in result.stderr and "passed=0" in result.stderr,
                "missing results must not claim execution", result)
        _assert("UNCOVERED REQUIRED CELLS" in result.stderr,
                "missing CTest evidence must leave the cell uncovered", result)

        # A one-level shell delegation is independently discoverable.
        root, build, _ = _fixture(
            stack,
            annotation="observable=Eg geometry=bulk material=GaAs ref=fixture",
            cell="Eg bulk GaAs",
            delegated=True,
        )
        result = _run(root, build)
        _assert(result.returncode != 0,
                "missing delegated CTest evidence must fail", result)
        _assert("runnable=1" in result.stderr,
                "delegated fixture is not runnable", result)

        # A required declared cell without a matching annotation is red. The
        # separate Eg annotation remains valid and linked, so this proves the
        # required-red contract without conflating it with an orphan.
        root, build, _ = _fixture(
            stack,
            annotation="observable=Eg geometry=bulk material=GaAs ref=fixture",
            cell=["Eg bulk GaAs", "known bulk GaAs"],
        )
        result = _run(root, build)
        _assert(result.returncode != 0, "required red cell must fail", result)
        _assert("UNCOVERED REQUIRED CELLS" in result.stderr,
                "required red failure is not reported", result)
        _assert("orphan=0" in result.stderr,
                "required-red fixture has an orphan", result)

        # An undeclared but known-vocabulary annotation is an orphan. The Eg
        # annotation covers the only declared cell, so no required-red gap is
        # present in this fixture.
        root, build, _ = _fixture(
            stack,
            annotation=[
                "observable=Eg geometry=bulk material=GaAs ref=fixture",
                "observable=known geometry=bulk material=GaAs",
            ],
            cell="Eg bulk GaAs",
        )
        results_file = root / "results.xml"
        results_file.write_text('<testsuite><testcase name="fixture_test" /></testsuite>')
        result = _run(root, build, results_file)
        _assert(result.returncode != 0, "orphan annotation must fail", result)
        _assert("Orphan annotations: 1" in result.stderr,
                "orphan failure is not reported", result)
        _assert("UNCOVERED REQUIRED CELLS" not in result.stderr,
                "orphan fixture also has a required-red gap", result)

        # Duplicate-cell annotations are checked per source file: one linked
        # annotation must not hide an unregistered duplicate from another file.
        root, build, _ = _fixture(
            stack,
            annotation="observable=Eg geometry=bulk material=GaAs ref=fixture",
            cell="Eg bulk GaAs",
        )
        _add_annotation(
            root,
            filename="verify_unregistered.py",
            annotation="observable=Eg geometry=bulk material=GaAs ref=duplicate",
            test_name=None,
        )
        result = _run(root, build)
        _assert(result.returncode != 0,
                "unregistered duplicate annotation must fail", result)
        _assert("UNREGISTERED ANNOTATIONS" in result.stderr,
                "unregistered duplicate is not reported", result)

        # Duplicate universe keys are ambiguous metadata and must fail even
        # when the corresponding annotation is runnable.
        root, build, _ = _fixture(
            stack,
            annotation="observable=Eg geometry=bulk material=GaAs ref=fixture",
            cell=["Eg bulk GaAs", "Eg bulk GaAs"],
        )
        result = _run(root, build)
        _assert(result.returncode != 0, "duplicate universe cell must fail", result)
        _assert("duplicate universe cell" in result.stderr.lower(),
                "duplicate universe cell is not reported", result)

        # A passing wrapper for another material must not credit this verifier.
        root, build, _ = _fixture(
            stack, delegated=True,
            annotation="observable=Eg geometry=bulk material=GaAs ctest=gaas_test",
            cell="Eg bulk GaAs",
        )
        inventory = build / "fixture.json"
        data = json.loads(inventory.read_text())
        data["tests"].append({
            "name": "gaas_test",
            "command": [sys.executable, str(root / "tests/integration/verify_fixture.py")],
            "properties": [],
        })
        inventory.write_text(json.dumps(data))
        results_file = root / "results.xml"
        for name, expected in (("fixture_test", 1), ("gaas_test", 0)):
            results_file.write_text(f'<testsuite><testcase name="{name}"/></testsuite>')
            result = _run(root, build, results_file)
            _assert(result.returncode == expected, f"wrong evidence for {name}", result)

        # Explicit JUnit results distinguish runnable metadata from evidence
        # that actually executed and passed.
        root, build, _ = _fixture(
            stack,
            annotation="observable=Eg geometry=bulk material=GaAs ref=fixture",
            cell=["Eg bulk GaAs", "known bulk GaAs", "pending bulk GaAs"],
        )
        _add_annotation(
            root,
            filename="verify_failed.py",
            annotation="observable=known geometry=bulk material=GaAs",
            test_name="failed_test",
        )
        _add_annotation(
            root,
            filename="verify_unexecuted.py",
            annotation="observable=pending geometry=bulk material=GaAs",
            test_name="unexecuted_test",
        )
        results_file = root / "results.xml"
        results_file.write_text(
            '<testsuite tests="2" failures="1">'
            '<testcase name="fixture_test" />'
            '<testcase name="failed_test"><failure message="boom" /></testcase>'
            '</testsuite>'
        )
        result = _run(root, build, results_file)
        _assert(result.returncode != 0,
                "failed or unexecuted required cells must fail", result)
        _assert("executed=2" in result.stderr and "passed=1" in result.stderr,
                "executed/passed cell counts are wrong", result)
        _assert("UNCOVERED REQUIRED CELLS" in result.stderr,
                "failed or unexecuted required cells are not reported", result)

        # Duplicate attempts must not hide a failure, regardless of order.
        root, build, _ = _fixture(stack, annotation="observable=Eg geometry=bulk material=GaAs",
                                  cell="Eg bulk GaAs")
        results_file = root / "results.xml"
        passed = '<testcase name="fixture_test" status="run"/>'
        failed = '<testcase name="fixture_test" status="fail"/>'
        for records, executed in (
            (failed, 1), (failed + passed, 1), (passed + failed, 1),
            (passed + '<testcase name="fixture_test" status="timeout"/>', 1),
            (passed + '<testcase name="fixture_test"><error/></testcase>', 1),
            ('<testcase name="fixture_test" status="notrun"/>', 0),
            ('<testcase name="fixture_test" status="unknown"/>', 0),
        ):
            results_file.write_text(f"<testsuite>{records}</testsuite>")
            result = _run(root, build, results_file)
            _assert(result.returncode == 1 and f"executed={executed}, passed=0" in result.stderr,
                    f"unsafe JUnit evidence accepted: {records}", result)

        # Preserve the explicit JUnit outcome even across retries.
        for outcome, label in (
            ('<failure message="Failed"/>', 'failure'),
            ('<failure message="Timeout"/>', 'timeout'),
            ('<error/>', 'error'),
        ):
            record = f'<testcase name="fixture_test">{outcome}</testcase>'
            results_file.write_text(f"<testsuite>{record}{passed}</testsuite>")
            result = _run(root, build, results_file)
            _assert(result.returncode == 1 and f"JUnit {label}: fixture_test" in result.stderr,
                    f"missing JUnit {label} diagnostic", result)

        missing_results = root / "missing-results.xml"
        result = _run(root, build, missing_results)
        _assert(result.returncode != 0, "missing results file must fail", result)
        _assert("results file" in result.stderr.lower(),
                "missing results failure is not reported", result)

        malformed_results = root / "malformed-results.xml"
        malformed_results.write_text("<testsuite><testcase>")
        result = _run(root, build, malformed_results)
        _assert(result.returncode != 0, "malformed results file must fail", result)
        _assert("results file" in result.stderr.lower(),
                "malformed results failure is not reported", result)

        # A passing test must not mask a different failure in the same cell.
        for shared in (False, True):
            annotation = "observable=Eg geometry=bulk material=GaAs"
            root, build, _ = _fixture(stack, annotation=annotation, cell="Eg bulk GaAs")
            _add_annotation(root, filename="verify_fixture.py" if shared else "verify_second.py",
                            annotation=annotation, test_name="second_test")
            results_file = root / "results.xml"
            results_file.write_text(f'<testsuite>{passed}<testcase name="second_test" '
                                    'status="fail"/></testsuite>')
            result = _run(root, build, results_file)
            _assert(result.returncode == 1 and "executed=1, passed=0" in result.stderr,
                    f"mixed evidence accepted (shared={shared})", result)

        # Unknown annotation vocabulary is a hard error.
        root, build, _ = _fixture(
            stack,
            annotation="observable=unknown geometry=bulk material=GaAs",
            cell="Eg bulk GaAs",
        )
        result = _run(root, build)
        _assert(result.returncode != 0, "unknown vocabulary must fail", result)
        _assert("unknown" in result.stderr.lower(),
                "unknown vocabulary is not reported", result)

        # Disabled required tests are not runnable and fail closed.
        root, build, _ = _fixture(
            stack,
            annotation="observable=Eg geometry=bulk material=GaAs",
            cell="Eg bulk GaAs",
            disabled=True,
        )
        result = _run(root, build)
        _assert(result.returncode != 0, "disabled required fixture must fail", result)
        _assert("disabled" in result.stdout.lower(), "disabled count is not reported", result)

        # A registered disabled aspirational cell remains visible but is not
        # an unregistered source and therefore does not fail CI.
        root, build, _ = _fixture(
            stack,
            annotation="observable=Eg geometry=bulk material=GaAs",
            cell="Eg bulk GaAs",
            disabled=True,
        )
        universe = root / "tests" / "integration" / "validation_universe.yml"
        universe.write_text(
            universe.read_text().replace("tier: required", "tier: aspirational")
        )
        result = _run(root, build)
        _assert(result.returncode == 0,
                "aspirational disabled fixture must be non-fatal", result)
        _assert("disabled=1" in result.stderr,
                "aspirational disabled cell is not counted", result)
        _assert("UNREGISTERED ANNOTATIONS" not in result.stderr,
                "registered disabled annotation was called unregistered", result)

        # Aspirational red remains visible but non-fatal. Rewrite the
        # fixture's tier after creation to keep the fixture helper compact.
        root, build, _ = _fixture(
            stack,
            annotation="observable=Eg geometry=bulk material=GaAs",
            cell="Eg bulk GaAs",
            registered=False,
        )
        (root / "tests" / "integration" / "verify_fixture.py").unlink()
        universe = root / "tests" / "integration" / "validation_universe.yml"
        universe.write_text(
            universe.read_text().replace("tier: required", "tier: aspirational")
        )
        result = _run(root, build)
        _assert(result.returncode == 0, "aspirational red fixture must be non-fatal", result)
        _assert("aspirational" in result.stdout.lower(),
                "aspirational count is not reported", result)

    print("PASS: coverage metadata fixture contracts")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
