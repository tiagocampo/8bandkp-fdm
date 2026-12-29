"""Analytical checks for convergence diagnostics on unequal mesh ratios."""
from pathlib import Path
import tempfile
import unittest

import numpy as np

from convergence_helpers import (
    extract_convergence_rates, make_convergence_report,
    richardson_extrapolate, richardson_extrapolate_3grid,
)


class ConvergenceChecks(unittest.TestCase):
    def test_sc_evidence_requires_explicit_publication(self):
        from test_sc_convergence import PUBLISHED_OUTPUT, RUNTIME_OUTPUT, parse_args

        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory)
            build = source / "build"
            argv = [str(build), str(source)]
            normal = parse_args(argv)
            self.assertEqual(normal.runtime_output, build / RUNTIME_OUTPUT)
            self.assertEqual(normal.certificate_output, build / PUBLISHED_OUTPUT)
            publish = parse_args(argv + ["--publish"])
            self.assertEqual(publish.runtime_output, source / RUNTIME_OUTPUT)
            self.assertEqual(publish.certificate_output, source / PUBLISHED_OUTPUT)

    def test_known_orders_on_unequal_and_equal_ratios(self):
        for h in ([55/31, 55/26, 55/21, 55/16], [0.1, 0.2, 0.4, 0.8]):
            h = np.array(h)
            for p in (0.5, 1, 2, 4):
                for coefficient in (-0.03, 0.03):
                    with self.subTest(h=h, p=p, coefficient=coefficient):
                        values = 0.8 + coefficient*h**p
                        rates = extract_convergence_rates(h[::-1], values[::-1])
                        self.assertEqual(len(rates), 2)
                        for _, rate in rates:
                            self.assertAlmostEqual(rate, p, places=8)
                        self.assertAlmostEqual(richardson_extrapolate(h, values, p), 0.8)

    def test_three_grid_eliminates_two_powers_on_unequal_ratios(self):
        h = np.array([0.13, 0.21, 0.39, 0.58])
        for p in (1, 2, 4):
            values = 0.8 + 0.3*h**p - 0.2*h**(2*p)
            self.assertAlmostEqual(richardson_extrapolate_3grid(h, values, p), 0.8, places=12)

    def test_missing_rate_cannot_pass_rate_assertion(self):
        for values in ([1, 1, 1], [1, 2, 1], [1, 2]):
            report = make_convergence_report('analytic', 'value', [1, 2, 4][:len(values)],
                                             values, theoretical_rate=2, rate_tolerance=0.1)
            self.assertFalse(report['passed'])
            self.assertFalse(report['rate_assertion']['passed'])

    def test_bad_samples_fail_closed(self):
        cases = [([], []), ([1, 2], [1]), ([0, 1], [1, 2]),
                 ([1, 1], [1, 2]), ([1, float('nan')], [1, 2]),
                 ([1, 2], [1, float('inf')]), ([[1, 2]], [[1, 2]])]
        for h, values in cases:
            for diagnostic in (richardson_extrapolate, richardson_extrapolate_3grid,
                               extract_convergence_rates):
                with self.subTest(h=h, values=values, diagnostic=diagnostic.__name__):
                    with self.assertRaises(ValueError):
                        diagnostic(h, values)


if __name__ == '__main__':
    unittest.main()
