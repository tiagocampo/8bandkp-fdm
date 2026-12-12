from pathlib import Path
import tempfile
import unittest
from diagnose_full_wire_region_window import diagnose

class WindowTests(unittest.TestCase):
    def test_discrete_failure_and_no_positive_certificate(self):
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/'spectrum.dat'
            header='# nodal Dirichlet FD2; full_Nambu_trace_per_eV\n# arithmetic means per cell; no length/volume division\n3 400 100 .2 .0001 3\n1 1 100 100 1\n2 2 200 200 1\n3 3 300 300 1\n'
            for center,failed in ((.2,True),(1e-6,False)):
                path.write_text(header+f'-.00005 1 {center} 1\n0 1 {center} 1\n.00005 1 {center} 1\n1e-14\n')
                report=diagnose(path,.00005)
                self.assertEqual(report['sampled_legacy_LDOS_necessary_condition_failed'],failed)
                self.assertFalse(report['Majorana_acceptance'])
                self.assertFalse(report['continuous_gap_verified'])
            path.write_text(path.read_text().replace('.00005 1',' .00004 1'))
            with self.assertRaises(ValueError):diagnose(path,.00005)

if __name__=='__main__':unittest.main()
