"""Comparison-measure contracts, not additional physical certification."""
from pathlib import Path
import tempfile
import unittest
from compare_full_wire_ldos_probes import contrast, compare_jobs, refinement_estimate
from run_full_wire_ldos_job import run_next
from test_full_wire_ldos_job import STUB

class ContrastTests(unittest.TestCase):
    def test_observed_order_and_unavailable_cases(self):
        samples=[dict(sites=n,point_contrast=c) for n,c in zip([3,7,15],[17.,5.,2.])]
        estimate=refinement_estimate(samples)
        self.assertEqual(estimate['observed_order'],2.)
        self.assertEqual(estimate['extrapolated_point_contrast'],1.)
        self.assertEqual(estimate['relative_fine_correction'],.5)
        self.assertFalse(refinement_estimate(samples[:2])['available'])
        for values in ([1.,1.,1.],[1.,2.,1.5],[1.,2.,4.]):
            for sample,value in zip(samples,values):sample['point_contrast']=value
            self.assertFalse(refinement_estimate(samples)['available'])
        samples[-1]['sites']=17
        self.assertFalse(refinement_estimate(samples)['available'])
    def test_common_cell_scale_cancels(self):
        self.assertAlmostEqual(contrast([2.,.4,3.]),contrast([.1,.02,.15]))
        with self.assertRaises(ValueError):contrast([0.,.4,3.])
    def test_fixed_position_comparison_and_moving_probe_rejection(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);exe=root/'stub';exe.write_text(STUB);exe.chmod(0o700)
            config=root/'input';config.write_text('fixture')
            args=dict(exe=exe,config=config,directory=root/'fixed',sites=[3,7],length=400.,alpha=.2,energy=0.,eta=1e-4,timeout=5.,probes=['1/4','1/2','3/4'])
            run_next(**args);run_next(**args)
            report=compare_jobs([root/'fixed'])
            self.assertEqual(report['positions_A'],[100.,200.,300.])
            self.assertEqual(report['samples'][1]['relative_change'],0.)
            self.assertFalse(report['Majorana_acceptance'])
            args.update(directory=root/'moving',probes=None)
            run_next(**args);run_next(**args)
            with self.assertRaisesRegex(ValueError,'positions differ'):compare_jobs([root/'moving'])

if __name__=='__main__':unittest.main()
