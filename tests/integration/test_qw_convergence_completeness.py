"""Convergence runners reject absent evidence instead of vacuous success."""
import contextlib
import io
import json
from pathlib import Path
import sys
import tempfile
import tomllib
import unittest
from unittest.mock import patch

import test_qw_grid_convergence as grid
import test_qw_order_convergence as order


class Completeness(unittest.TestCase):
    def run_main(self, module, mocks):
        with tempfile.TemporaryDirectory() as tmp, contextlib.ExitStack() as stack:
            stack.enter_context(patch.object(sys, 'argv', ['runner', 'unused-build', tmp]))
            stack.enter_context(contextlib.redirect_stdout(io.StringIO()))
            for name, value in mocks.items():
                stack.enter_context(patch.object(module, name, value))
            with self.assertRaises(SystemExit) as exit:
                module.main()
            name='qw_grid_convergence.json' if module is grid else 'qw_order_convergence.json'
            data=json.loads((Path(tmp)/'tests/integration/convergence_results'/name).read_text())
            return exit.exception.code, data

    def test_order_all_executables_fail(self):
        code, data=self.run_main(order, {'run_exe':lambda *a, **k:(1, 'unused')})
        self.assertEqual(code, 1)
        self.assertEqual(set(data), set(order.SYSTEMS))
        self.assertTrue(all(not r['passed'] for r in data.values()))

    def test_order_partial_and_nonfinite_evidence_fail(self):
        for values in ([.8, .8001, None, None, None], [.8, .8, .8, .8, float('nan')]):
            iterator=iter(values*len(order.SYSTEMS))
            code, _=self.run_main(order, {'run_exe':lambda *a, **k:(0, 'unused'),
                'extract_cb1_energy':lambda *a:next(iterator)})
            self.assertEqual(code, 1)

    def test_order_complete_fixed_grid_spread_passes(self):
        code, data=self.run_main(order, {'run_exe':lambda *a, **k:(0, 'unused'),
            'extract_cb1_energy':lambda *a:.8})
        self.assertEqual(code, 0)
        for report in data.values():
            self.assertEqual(report['scope'], 'fixed_grid_order_spread')
            self.assertFalse(report['continuum_certified'])
            self.assertFalse(report['common_boundary_certified'])
            self.assertFalse(report['formal_fd_order_certified'])
            self.assertEqual(report['endpoint_closures']['2'], 'edge_penalty_half_coefficient_over_h_squared')
            self.assertEqual(report['endpoint_closures']['4'], 'edge_penalty_half_coefficient_over_h_squared')

    def grid_reports(self, key):
        return {obs:{'passed':True,'failures':[], 'grid_data':[{'h':1.,'value':.8}]*len(grid.SYSTEMS[key]['fdsteps'])}
                for obs in grid.SYSTEMS[key]['observables']}

    def test_grid_missing_or_partial_observables_fail(self):
        def partial(*args):
            reports=self.grid_reports(args[-1])
            reports['CB1_energy']['grid_data'].pop()
            return reports
        for fake in (lambda *a:{}, partial):
            code,data=self.run_main(grid, {'run_system_convergence':fake})
            self.assertEqual(code, 1)
            self.assertTrue(any(not r['passed'] for reports in data.values() for r in reports.values()))

    def test_grid_complete_declared_evidence_passes(self):
        code,_=self.run_main(grid, {'run_system_convergence':lambda *a:self.grid_reports(a[-1])})
        self.assertEqual(code, 0)

    def test_grid_collector_reports_declared_second_cb(self):
        info=dict(grid.SYSTEMS['S4'],fdsteps=[51,101,201],
                  observables=['CB1_energy','CB2_energy','subband_spacing'])
        current={}
        def fake_run(build, name, config, work, **kwargs):
            cfg=tomllib.loads(Path(config).read_text())
            current['h']=info['domain_width']/(cfg['fd_step']-1)
            return 0, 'unused'
        with patch.dict(grid.SYSTEMS, {'S4':info}), patch.object(grid,'run_exe',fake_run), \
             patch.object(grid,'extract_cb1_energy',lambda *a:.8+.00001*current['h']**2), \
             patch.object(grid,'extract_cb2_energy',lambda *a:1.+.00002*current['h']**2), \
             contextlib.redirect_stdout(io.StringIO()):
            reports=grid.run_system_convergence('unused','unused','S4')
        self.assertEqual(set(reports),set(info['observables']))
        self.assertTrue(all(r['passed'] for r in reports.values()))


if __name__=='__main__':unittest.main()
