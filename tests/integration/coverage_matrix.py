#!/usr/bin/env python3
"""Validation Coverage Matrix generator.

Reads a YAML universe file declaring (observable, geometry, material) cells,
scans test source files for COVERAGE annotations, and cross-checks those
annotations against CTest's JSON-v1 test inventory.

Usage: coverage_matrix.py --source-dir <repo_root> --build-dir <build_dir>
                         [--output <file>]

Output: markdown report to stdout (or file), summary to stderr.
Exit: 1 if any required-tier cell is red/disabled, vocabulary is unknown, or
an annotation is orphaned; aspirational gaps are reported but non-fatal. A
green/yellow cell requires an enabled CTest entry with executed and passed
results supplied through --results-file.

For shared verifiers, append ctest=<exact test name> to restrict evidence
to a specific registered invocation of the annotated file.

Annotation format (in .sh and .py test files):
  # COVERAGE: observable=Eg geometry=bulk material=GaAs ref=Vurgaftman2001
  # COVERAGE: observable=m*_e geometry=bulk material=InAs
"""

from __future__ import annotations

import argparse
import glob
import json
import os
import re
import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any


UNIVERSE_FILE = "tests/integration/validation_universe.yml"
SCAN_PATTERNS = [
    "tests/integration/verify_*.py",
    "tests/integration/test_*.sh",
    "tests/integration/test_*.py",
]
ANNOTATION_RE = re.compile(r"^#\s*COVERAGE:\s*(.+)$", re.MULTILINE)
KV_RE = re.compile(r"(\w+)=([^\s]+)")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Validation Coverage Matrix")
    parser.add_argument("--source-dir", required=True, help="Repo root directory")
    parser.add_argument("--build-dir", required=True,
                        help="CTest build directory used for JSON-v1 inventory")
    parser.add_argument(
        "--results-file",
        help=("optional CTest --output-junit XML; when omitted, executed and "
              "passed counts are reported as zero"),
    )
    parser.add_argument("--output", help="Output file path (default: stdout)")
    return parser.parse_args()


def load_universe(source_dir: str) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    try:
        import yaml  # noqa: F811
    except ImportError:
        print("Error: PyYAML is required. Install with: pip install pyyaml",
              file=sys.stderr)
        sys.exit(1)

    path = os.path.join(source_dir, UNIVERSE_FILE)
    with open(path) as f:
        data = yaml.safe_load(f)
    cells = []
    for i, c in enumerate(data.get("cells", [])):
        for required in ("observable", "geometry", "tier"):
            if required not in c:
                print(f"Error: cell {i} missing required field '{required}'", file=sys.stderr)
                sys.exit(1)
        cells.append({
            "observable": c["observable"],
            "geometry": c["geometry"],
            "material": c.get("material"),
            "tier": c["tier"],
            "reference": c.get("reference"),
        })
    return cells, data.get("metadata", {})


def validate_vocabulary(
    cells: list[dict[str, Any]],
    annotations: list[dict[str, Any]],
    metadata: dict[str, Any],
) -> list[str]:
    """Return hard errors for values not declared by the universe metadata."""
    allowed = {
        "observable": set(metadata.get("observables", [])),
        "geometry": set(metadata.get("geometries", [])),
        "material": set(metadata.get("materials", [])),
    }
    errors: list[str] = []
    for kind, entries in (("cell", cells), ("annotation", annotations)):
        for entry in entries:
            for field in ("observable", "geometry", "material"):
                value = entry.get(field)
                if value is not None and value != "" and value not in allowed[field]:
                    errors.append(
                        f"Unknown {field} vocabulary in {kind}: {value!r}"
                    )
    tiers = {c["tier"] for c in cells}
    invalid_tiers = tiers - {"required", "aspirational", "cross-geometry-cert"}
    for tier in sorted(invalid_tiers):
        errors.append(f"Unknown universe tier: {tier!r}")
    seen: set[tuple[str, str, str]] = set()
    for cell in cells:
        key = cell_key(cell["observable"], cell["geometry"], cell["material"])
        if key in seen:
            errors.append(f"Duplicate universe cell: {key}")
        seen.add(key)
    return errors


def load_ctest_inventory(build_dir: str) -> list[dict[str, Any]]:
    """Read the generated CTest JSON-v1 inventory without running tests."""
    try:
        completed = subprocess.run(
            ["ctest", "--test-dir", build_dir, "--show-only=json-v1"],
            check=False, capture_output=True, text=True,
        )
    except OSError as exc:
        raise RuntimeError(f"could not execute ctest: {exc}") from exc
    if completed.returncode != 0:
        raise RuntimeError(completed.stderr.strip() or "ctest JSON inventory failed")
    try:
        data = json.loads(completed.stdout)
    except json.JSONDecodeError as exc:
        raise RuntimeError(f"invalid ctest JSON-v1 output: {exc}") from exc
    tests = data.get("tests")
    if not isinstance(tests, list):
        raise RuntimeError("ctest JSON-v1 output has no tests list")
    return tests


def load_ctest_results(results_file: str | None) -> dict[str, dict[str, bool]]:
    """Load explicit CTest JUnit evidence; absence means no execution claim."""
    if results_file is None:
        return {}
    path = Path(results_file)
    if not path.is_file():
        raise RuntimeError(f"results file not found: {path}")
    try:
        root = ET.parse(path).getroot()
    except (OSError, ET.ParseError) as exc:
        raise RuntimeError(f"invalid results file {path}: {exc}") from exc
    results: dict[str, dict[str, bool]] = {}
    for testcase in root.iter("testcase"):
        name = testcase.get("name")
        if not name:
            raise RuntimeError(f"invalid results file {path}: testcase missing name")
        # CTest emits status="run" on success. Plain JUnit may omit status.
        status = testcase.get("status", "run").strip().lower()
        executed = status in {"run", "passed", "pass", "fail", "failed", "error", "timeout"} and testcase.find("skipped") is None
        passed = (executed and status in {"run", "passed", "pass"}
                  and testcase.find("failure") is None and testcase.find("error") is None)
        # Report only explicit JUnit outcomes. A failure alone does not
        # distinguish a numerical mismatch from a crashed executable.
        timeout = status == "timeout" or any(
            node.get("message", "").strip().lower() == "timeout"
            for node in testcase.findall("failure")
        )
        error = status == "error" or testcase.find("error") is not None
        # Report any execution, but require every recorded attempt to pass.
        prior = results.get(name, {"executed": False, "passed": True})
        results[name] = {
            "executed": prior["executed"] or executed,
            "passed": prior["passed"] and passed,
            "timeout": prior.get("timeout", False) or timeout,
            "error": prior.get("error", False) or error,
            "failure": prior.get("failure", False) or (executed and not passed and not timeout and not error),
        }
    return results


def _property_map(test: dict[str, Any]) -> dict[str, Any]:
    return {p.get("name"): p.get("value") for p in test.get("properties", [])}


def _is_disabled(test: dict[str, Any]) -> bool:
    value = _property_map(test).get("DISABLED")
    return value is True or str(value).upper() in {"1", "ON", "TRUE", "YES"}


def _path_from_token(token: Any, source_dir: str) -> Path | None:
    if not isinstance(token, str):
        return None
    candidate = Path(token)
    if not candidate.is_absolute():
        candidate = Path(source_dir) / candidate
    try:
        candidate = candidate.resolve()
    except OSError:
        return None
    if not candidate.is_file():
        return None
    if candidate.suffix not in {".py", ".sh"}:
        return None
    try:
        candidate.relative_to(Path(source_dir).resolve())
    except ValueError:
        return None
    return candidate


def _delegated_files(path: Path, source_dir: str) -> list[Path]:
    """Resolve one level of explicit integration-script delegation."""
    try:
        content = path.read_text()
    except (OSError, UnicodeDecodeError):
        return []
    found: list[Path] = []
    patterns = [
        r"tests/integration/(?:verify_|test_)[A-Za-z0-9_.-]+\.(?:py|sh)",
        r"(?<![A-Za-z0-9_])(?:verify_|test_)[A-Za-z0-9_.-]+\.(?:py|sh)",
    ]
    matches: list[str] = []
    for pattern in patterns:
        matches.extend(re.findall(pattern, content))
    for match in matches:
        candidate = _path_from_token(match, source_dir)
        if candidate is None and not match.startswith("tests/"):
            candidate = _path_from_token(
                str(Path(path.parent, match).resolve()), source_dir
            )
        if candidate and candidate not in found:
            found.append(candidate)
    return found


def build_annotation_inventory(
    source_dir: str, tests: list[dict[str, Any]]
) -> dict[str, list[dict[str, Any]]]:
    """Map each scanned source file to CTest entries that invoke it."""
    inventory: dict[str, list[dict[str, Any]]] = {}
    root = Path(source_dir).resolve()
    for test in tests:
        command = test.get("command", [])
        candidates: list[Path] = []
        for token in command:
            path = _path_from_token(token, source_dir)
            if path and path not in candidates:
                candidates.append(path)
        # A shell wrapper can delegate once to a verifier not present in the
        # command argv. Do not recursively follow arbitrary scripts.
        for path in list(candidates):
            if path.suffix == ".sh":
                for delegated in _delegated_files(path, source_dir):
                    if delegated not in candidates:
                        candidates.append(delegated)
        entry = {
            "name": test.get("name", "<unnamed>"),
            "disabled": _is_disabled(test),
        }
        for path in candidates:
            try:
                rel = path.relative_to(root).as_posix()
            except ValueError:
                continue
            inventory.setdefault(rel, []).append(entry)
    return inventory


def scan_annotations(source_dir: str) -> list[dict[str, Any]]:
    annotations: list[dict[str, Any]] = []
    for pattern in SCAN_PATTERNS:
        full_pattern = os.path.join(source_dir, pattern)
        for filepath in sorted(glob.glob(full_pattern)):
            rel = os.path.relpath(filepath, source_dir)
            try:
                with open(filepath) as f:
                    content = f.read()
            except UnicodeDecodeError:
                continue
            except IOError as e:
                print(f"Warning: could not read {rel}: {e}", file=sys.stderr)
                continue
            for match in ANNOTATION_RE.finditer(content):
                kv_str = match.group(1)
                fields = dict(KV_RE.findall(kv_str))
                for req in ("observable", "geometry"):
                    if req not in fields:
                        print(f"Warning: COVERAGE annotation in {rel} missing required field '{req}'", file=sys.stderr)
                ann = {
                    "file": rel,
                    "observable": fields.get("observable", ""),
                    "geometry": fields.get("geometry", ""),
                    "material": fields.get("material"),
                    "ref": fields.get("ref"),
                    "ctest": fields.get("ctest"),
                }
                annotations.append(ann)
    return annotations


def cell_key(observable: str, geometry: str, material: str | None) -> tuple[str, str, str]:
    return (observable, geometry, material or "")


def cross_reference(
    cells: list[dict[str, Any]],
    annotations: list[dict[str, Any]],
    inventory: dict[str, list[dict[str, Any]]],
    test_results: dict[str, dict[str, bool]],
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    universe_keys: dict[tuple[str, str, str], dict[str, Any]] = {}
    for c in cells:
        k = cell_key(c["observable"], c["geometry"], c["material"])
        universe_keys[k] = c

    coverage: dict[tuple[str, str, str], list[dict[str, Any]]] = {}
    for ann in annotations:
        registered = inventory.get(ann["file"], [])
        if ann.get("ctest"):
            registered = [test for test in registered if test["name"] == ann["ctest"]]
        ann["registered_tests"] = registered
        ann["runnable"] = any(not t["disabled"] for t in registered)
        ann["disabled"] = bool(registered) and not ann["runnable"]
        enabled_results = [test_results.get(t["name"], {}) for t in registered
                           if not t["disabled"]]
        ann["executed"] = any(r.get("executed", False) for r in enabled_results)
        ann["passed"] = ann["executed"] and all(
            r["passed"] for r in enabled_results if r.get("executed")
        )
        k = cell_key(ann["observable"], ann["geometry"], ann["material"])
        if k not in coverage:
            coverage[k] = []
        coverage[k].append(ann)

    results: list[dict[str, Any]] = []
    for c in cells:
        k = cell_key(c["observable"], c["geometry"], c["material"])
        covering = coverage.get(k, [])
        runnable = [a for a in covering if a["runnable"]]
        disabled = [a for a in covering if a["disabled"]]
        executed = [a for a in runnable if a["executed"]]
        passed = bool(executed) and all(a["passed"] for a in executed)
        if passed:
            has_ref = any(a.get("ref") for a in executed)
            status = "green" if has_ref else "yellow"
        elif disabled and not executed:
            status = "disabled"
        else:
            status = "red"
        results.append({
            "cell": c,
            "status": status,
            "covering_annotations": covering,
            "runnable": bool(runnable),
            "disabled": bool(disabled),
            "executed": any(a["executed"] for a in covering),
            "passed": passed,
        })

    orphans = []
    for ann in annotations:
        k = cell_key(ann["observable"], ann["geometry"], ann["material"])
        if k not in universe_keys:
            orphans.append(ann)

    return results, orphans


def format_heat_map(results: list[dict[str, Any]]) -> str:
    by_geom: dict[str, list[dict[str, Any]]] = {}
    for r in results:
        geom = r["cell"]["geometry"]
        by_geom.setdefault(geom, []).append(r)

    lines: list[str] = ["## Physics Coverage Heat Map\n"]
    status_icon = {"green": "G", "yellow": "Y", "red": "R", "disabled": "D"}

    for geom in sorted(by_geom.keys()):
        rows = by_geom.get(geom, [])
        if not rows:
            continue
        lines.append(f"### {geom}\n")
        lines.append("| Observable | Material | Status | Reference |")
        lines.append("|---|---|---|---|")
        for r in sorted(rows, key=lambda x: (x["cell"]["observable"],
                                              x["cell"]["material"] or "")):
            c = r["cell"]
            icon = status_icon.get(r["status"], "?")
            ref = c.get("reference") or (r["covering_annotations"][0].get("ref", "")
                      if r["covering_annotations"] else "")
            mat = c["material"] or "N/A"
            ref_display = ref if ref else "-"
            lines.append(f"| {c['observable']} | {mat} | {icon} | {ref_display} |")
        lines.append("")

    lines.append("**Legend:** G = executed and passed with published reference, "
                 "Y = executed and passed (regression-only), D = disabled, "
                 "R = no passing evidence\n")
    return "\n".join(lines)


def format_traceability(results: list[dict[str, Any]]) -> str:
    lines: list[str] = ["## Infrastructure Traceability\n"]
    lines.append("| Observable | Geometry | Material | Test File | Executed | Passed | Reference |")
    lines.append("|---|---|---|---|---|---|---|")

    for r in sorted(results, key=lambda x: (x["cell"]["observable"],
                                             x["cell"]["geometry"],
                                             x["cell"]["material"] or "")):
        c = r["cell"]
        mat = c["material"] or "N/A"
        for ann in r["covering_annotations"]:
            ref = ann.get("ref") or c.get("reference") or "-"
            lines.append(
                f"| {c['observable']} | {c['geometry']} | {mat} "
                f"| `{ann['file']}` | {'yes' if ann['executed'] else 'no'} "
                f"| {'yes' if ann['passed'] else 'no'} | {ref} |")
        if not r["covering_annotations"]:
            lines.append(
                f"| {c['observable']} | {c['geometry']} | {mat} "
                f"| - | no | no | - |")
    return "\n".join(lines)


def main() -> None:
    args = parse_args()
    source_dir = os.path.abspath(args.source_dir)

    annotations = scan_annotations(source_dir)
    cells, metadata = load_universe(source_dir)
    vocabulary_errors = validate_vocabulary(cells, annotations, metadata)
    try:
        ctest_tests = load_ctest_inventory(args.build_dir)
        test_results = load_ctest_results(args.results_file)
    except RuntimeError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        sys.exit(1)
    inventory = build_annotation_inventory(source_dir, ctest_tests)
    results, orphans = cross_reference(
        cells, annotations, inventory, test_results
    )
    unregistered = [ann for ann in annotations if not ann["registered_tests"]]

    n_green = sum(1 for r in results if r["status"] == "green")
    n_yellow = sum(1 for r in results if r["status"] == "yellow")
    n_red = sum(1 for r in results if r["status"] == "red")
    n_disabled = sum(1 for r in results if r["status"] == "disabled")
    n_runnable = sum(1 for r in results if r["runnable"])
    n_executed = sum(1 for r in results if r["executed"])
    n_passed = sum(1 for r in results if r["passed"])
    n_aspirational = sum(1 for r in results
                         if r["cell"]["tier"] == "aspirational")
    n_orphan = len(orphans)

    required_tiers = {"required", "cross-geometry-cert"}
    red_required = [r for r in results
                    if r["status"] == "red" and r["cell"]["tier"] in required_tiers]
    red_aspirational = [r for r in results
                        if r["status"] in {"red", "disabled"}
                        and r["cell"]["tier"] == "aspirational"]
    disabled_required = [r for r in results
                         if r["status"] == "disabled"
                         and r["cell"]["tier"] in required_tiers]

    report_lines = ["# Validation Coverage Report\n"]
    report_lines.append(f"**Declared cells:** {len(cells)} "
                        f"({n_runnable} runnable, {n_executed} executed, "
                        f"{n_passed} passed, {n_disabled} disabled, "
                        f"{n_aspirational} aspirational, {n_red} red, "
                        f"{n_orphan} orphan annotations)\n")
    report_lines.append(format_heat_map(results))
    report_lines.append(format_traceability(results))

    if orphans:
        report_lines.append("## Orphan Annotations\n")
        report_lines.append("The following annotations reference cells not in the universe file:\n")
        for ann in orphans:
            report_lines.append(
                f"- `{ann['file']}`: observable={ann['observable']} "
                f"geometry={ann['geometry']} material={ann['material'] or 'N/A'}")
        report_lines.append("")

    if unregistered:
        report_lines.append("## Unregistered Annotations\n")
        report_lines.append(
            "These annotation sources have no registered CTest:\n"
        )
        for ann in unregistered:
            report_lines.append(
                f"- `{ann['file']}`: observable={ann['observable']} "
                f"geometry={ann['geometry']} material={ann['material'] or 'N/A'}"
            )
        report_lines.append("")

    report = "\n".join(report_lines)

    if args.output:
        with open(args.output, "w") as f:
            f.write(report)
    else:
        print(report)

    summary_lines = [
        f"Coverage: declared={len(cells)}, runnable={n_runnable}, "
        f"executed={n_executed}, passed={n_passed}, disabled={n_disabled}, "
        f"aspirational={n_aspirational}, "
        f"green={n_green}, yellow={n_yellow}, red={n_red}, orphan={n_orphan}",
    ]
    for name, evidence in sorted(test_results.items()):
        for outcome in ("timeout", "error", "failure"):
            if evidence[outcome]:
                summary_lines.append(f"JUnit {outcome}: {name}")
    if vocabulary_errors:
        summary_lines.append("UNKNOWN VOCABULARY:")
        summary_lines.extend(f"  - {error}" for error in vocabulary_errors)
    if red_required:
        summary_lines.append("UNCOVERED REQUIRED CELLS:")
        for r in red_required:
            c = r["cell"]
            summary_lines.append(
                f"  - {c['observable']}/{c['geometry']}/{c['material'] or 'N/A'}")
    if red_aspirational:
        summary_lines.append(f"Aspirational gaps: {len(red_aspirational)} cells")
    if disabled_required:
        summary_lines.append("DISABLED REQUIRED CELLS:")
        for r in disabled_required:
            c = r["cell"]
            summary_lines.append(
                f"  - {c['observable']}/{c['geometry']}/{c['material'] or 'N/A'}")
    if orphans:
        summary_lines.append(f"Orphan annotations: {n_orphan}")
    if unregistered:
        summary_lines.append("UNREGISTERED ANNOTATIONS:")
        for ann in unregistered:
            summary_lines.append(
                f"  - {ann['file']}: {ann['observable']}/"
                f"{ann['geometry']}/{ann['material'] or 'N/A'}"
            )

    for line in summary_lines:
        print(line, file=sys.stderr)

    sys.exit(1 if vocabulary_errors or red_required or disabled_required
             or orphans or unregistered else 0)


if __name__ == "__main__":
    main()
