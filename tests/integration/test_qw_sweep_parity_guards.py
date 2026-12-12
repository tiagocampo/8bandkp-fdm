"""Reject incomplete/nonfinite QW parity evidence through the real table parser."""
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import verify_qw_sparse_solver as verifier


class SweepParityGuards(unittest.TestCase):
    def compare(self, feast, dense):
        with tempfile.TemporaryDirectory() as tmp:
            paths = []
            for backend, rows in [('feast', feast), ('dense', dense)]:
                directory = Path(tmp)/backend
                directory.mkdir()
                (directory/'eigenvalues.dat').write_text('\n'.join(' '.join(map(str,row)) for row in rows)+'\n')
                paths.append((0, str(directory)))
            # Replace only launching a solver; parser and acceptance logic remain real.
            with patch.object(verifier, 'run_exe', side_effect=paths), redirect_stdout(StringIO()):
                return verifier.verify_qw_fastpath_vs_dense('unused', 'unused')

    @staticmethod
    def rows():
        return [[k, *[i*.1+k*k for i in range(12)]] for k in [0., .05, .1]]

    def test_complete_identical_sweep_passes(self):
        rows=self.rows()
        self.assertTrue(self.compare(rows, rows))

    def test_truncated_retained_state_set_rejected(self):
        rows=self.rows()
        self.assertFalse(self.compare([r[:-1] for r in rows], rows))

    def test_both_sweeps_missing_same_point_rejected(self):
        rows=self.rows()[:2]
        self.assertFalse(self.compare(rows, rows))

    def test_same_energies_at_different_k_rejected(self):
        rows=self.rows();other=self.rows();other[1][0]=.06
        self.assertFalse(self.compare(rows, other))

    def test_nan_energy_rejected(self):
        rows=self.rows();rows[1][5]=float('nan')
        self.assertFalse(self.compare(rows, self.rows()))

    def test_unsorted_energy_set_rejected(self):
        rows=self.rows();rows[1][2],rows[1][3]=rows[1][3],rows[1][2]
        self.assertFalse(self.compare(rows, rows))


if __name__=='__main__':
    unittest.main()
