#!/usr/bin/env python3
"""Focused tests for the golden-output comparator's fail-closed contract."""

import math
import os
import tempfile
import unittest

from tests.regression.compare_output import compare, parse_numeric_lines


class CompareOutputTests(unittest.TestCase):
    def write_data(self, content):
        handle = tempfile.NamedTemporaryFile(
            mode="w", encoding="utf-8", delete=False
        )
        try:
            handle.write(content)
            return handle.name
        finally:
            handle.close()

    def tearDown(self):
        for path in getattr(self, "paths", []):
            try:
                os.unlink(path)
            except FileNotFoundError:
                pass

    def add_data(self, content):
        path = self.write_data(content)
        self.paths = getattr(self, "paths", []) + [path]
        return path

    def test_equal_finite_data_passes(self):
        self.assertEqual(
            compare([[1.0, -2.0]], [[1.0, -2.0]], 1.0e-8)[0], True
        )

    def test_nan_in_reference_is_rejected(self):
        passed, _, details = compare([[math.nan]], [[1.0]], 1.0e-8)
        self.assertFalse(passed)
        self.assertIn("non-finite", details)

    def test_nan_in_test_is_rejected(self):
        passed, _, details = compare([[1.0]], [[math.nan]], 1.0e-8)
        self.assertFalse(passed)
        self.assertIn("non-finite", details)

    def test_inf_in_either_side_is_rejected(self):
        for reference, test in (([[math.inf]], [[1.0]]), ([[1.0]], [[-math.inf]])):
            with self.subTest(reference=reference, test=test):
                passed, _, details = compare(reference, test, 1.0e-8)
                self.assertFalse(passed)
                self.assertIn("non-finite", details)

    def test_empty_datasets_are_rejected(self):
        passed, _, details = compare([], [], 1.0e-8)
        self.assertFalse(passed)
        self.assertIn("numeric rows", details)

    def test_invalid_tolerance_is_rejected(self):
        for tolerance in (math.nan, math.inf, -math.inf, -1.0):
            with self.subTest(tolerance=tolerance):
                passed, _, details = compare([[1.0]], [[2.0]], tolerance)
                self.assertFalse(passed)
                self.assertIn("tolerance", details.lower())

    def test_malformed_only_file_is_rejected(self):
        path = self.add_data("not numeric output\n")
        with self.assertRaisesRegex(ValueError, "non-numeric"):
            parse_numeric_lines(path)

    def test_mixed_text_and_numeric_corruption_is_rejected(self):
        path = self.add_data("1.0 2.0\ncorrupt output\n3.0 4.0\n")
        with self.assertRaisesRegex(ValueError, "non-numeric"):
            parse_numeric_lines(path)

    def test_comment_headers_are_still_ignored(self):
        path = self.add_data("# E(eV) value\n1.0 2.0\n")
        self.assertEqual(parse_numeric_lines(path), [[1.0, 2.0]])

    def test_row_mismatch_is_rejected(self):
        passed, _, details = compare([[1.0]], [[1.0], [2.0]], 1.0e-8)
        self.assertFalse(passed)
        self.assertIn("Row count mismatch", details)

    def test_column_mismatch_is_rejected(self):
        passed, _, details = compare([[1.0, 2.0]], [[1.0]], 1.0e-8)
        self.assertFalse(passed)
        self.assertIn("column count mismatch", details)


if __name__ == "__main__":
    unittest.main()
