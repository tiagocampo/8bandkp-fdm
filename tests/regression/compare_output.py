#!/usr/bin/env python3
"""Compare numerical output files against reference data for regression testing.

Usage: compare_output.py <reference_file> <test_file> [--tolerance <tol>]

Compares corresponding numerical columns. Blank lines and lines starting with
'#' are skipped; any other non-numeric content is an error. Exit code 0 = pass,
1 = fail.
"""

import sys
import argparse
import math

ATOL = 1e-14  # Absolute tolerance for near-zero reference values


def parse_numeric_lines(filepath):
    """Parse numeric rows, rejecting malformed non-comment content."""
    rows = []
    with open(filepath, encoding="utf-8") as f:
        for line_number, line in enumerate(f, start=1):
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            tokens = line.split()
            try:
                vals = [float(t) for t in tokens]
            except ValueError as exc:
                raise ValueError(
                    f"{filepath}:{line_number}: non-numeric content"
                ) from exc
            rows.append(vals)
    return rows


def compare(ref_rows, test_rows, tolerance):
    """Compare two parsed datasets. Returns (pass, max_rel_error, details)."""
    if not math.isfinite(tolerance) or tolerance < 0.0:
        return False, 0.0, (
            f"Tolerance must be finite and non-negative ({tolerance!r})"
        )

    if not ref_rows:
        return False, 0.0, "Reference contains no numeric rows"
    if not test_rows:
        return False, 0.0, "Test output contains no numeric rows"

    for dataset_name, rows in (("Reference", ref_rows), ("Test output", test_rows)):
        for row_number, row in enumerate(rows, start=1):
            if not row:
                return False, 0.0, (
                    f"{dataset_name} row {row_number} contains no numeric values"
                )

    if len(ref_rows) != len(test_rows):
        return False, 0.0, f"Row count mismatch: ref={len(ref_rows)} test={len(test_rows)}"

    max_rel_err = 0.0
    details = []
    for i, (ref_row, test_row) in enumerate(zip(ref_rows, test_rows)):
        if len(ref_row) != len(test_row):
            details.append(f"Line {i+1}: column count mismatch {len(ref_row)} vs {len(test_row)}")
            return False, max_rel_err, "\n".join(details)
        for j, (rv, tv) in enumerate(zip(ref_row, test_row)):
            if not math.isfinite(rv):
                return False, max_rel_err, (
                    f"Line {i+1} col {j+1}: reference value is non-finite ({rv!r})"
                )
            if not math.isfinite(tv):
                return False, max_rel_err, (
                    f"Line {i+1} col {j+1}: test value is non-finite ({tv!r})"
                )
            if abs(rv) < ATOL and abs(tv) < ATOL:
                continue
            if abs(rv) < ATOL:
                rel_err = abs(tv)
            else:
                rel_err = abs((tv - rv) / rv)
            if rel_err > tolerance:
                details.append(f"Line {i+1} col {j+1}: ref={rv:.10e} test={tv:.10e} rel_err={rel_err:.2e}")
            max_rel_err = max(max_rel_err, rel_err)

    if details:
        return False, max_rel_err, "\n".join(details)
    return True, max_rel_err, "All values match within tolerance"


def main():
    parser = argparse.ArgumentParser(description="Compare numerical output files")
    parser.add_argument("reference", help="Reference (golden) data file")
    parser.add_argument("test", help="Test output file to compare")
    parser.add_argument("--tolerance", type=float, default=1e-8, help="Relative tolerance (default: 1e-8)")
    args = parser.parse_args()

    try:
        ref_rows = parse_numeric_lines(args.reference)
        test_rows = parse_numeric_lines(args.test)
    except (OSError, ValueError) as exc:
        print(f"FAIL: {exc}")
        sys.exit(1)

    passed, max_err, details = compare(ref_rows, test_rows, args.tolerance)

    if passed:
        print(f"PASS: max relative error = {max_err:.2e} (tolerance = {args.tolerance:.2e})")
        sys.exit(0)
    else:
        print(f"FAIL: {details}")
        sys.exit(1)


if __name__ == "__main__":
    main()
