#!/usr/bin/env python3
"""Fail-closed input checks for the fixed seven-channel optical comparison."""
import contextlib
import io
import tempfile
import unittest
from pathlib import Path

import numpy as np

from verify_qw_optics_dense_feast import _compare_spectrum, _load_spectrum


class SpectrumContract(unittest.TestCase):
    def test_nonfinite_values_cannot_match(self):
        energy = np.array([1.3, 1.5, 2.0])
        for value in (np.nan, np.inf, -np.inf):
            with self.subTest(value=value), contextlib.redirect_stdout(io.StringIO()):
                self.assertFalse(_compare_spectrum("spontaneous_TE.dat", (energy, np.array([1., value, 2.])), (energy, np.array([1., value, 2.])))[0])

    def test_zero_emission_cannot_certify_enabled_fixture(self):
        energy = np.array([1.3, 1.5, 2.0])
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertFalse(_compare_spectrum("spontaneous_TE.dat", (energy, np.zeros(3)), (energy, np.zeros(3)))[0])

    def test_malformed_files_are_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "absorption_TE.dat"
            for data in ("1.3 1\n1.5 nan\n", "1.3 1 4\n1.5 2 4\n", "1.5 1\n1.3 2\n", "1.3 1\n"):
                with self.subTest(data=data):
                    path.write_text(data)
                    with self.assertRaises(ValueError):
                        _load_spectrum(path)

    def test_valid_signed_gain_is_preserved(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "gain_TE.dat"
            path.write_text("1.3 -1\n1.5 2\n2.0 1\n")
            data = _load_spectrum(path)
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertTrue(_compare_spectrum(path.name, data, data)[0])


if __name__ == "__main__":
    unittest.main()
