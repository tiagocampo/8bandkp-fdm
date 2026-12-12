"""New job-controller contracts using a cheap stub; no physical coverage claim."""
from pathlib import Path
import json
import tempfile
import unittest
from run_full_wire_ldos_job import run_next

STUB = '''#!/usr/bin/env python3
from pathlib import Path
import sys
n=int(sys.argv[1]); L=float(sys.argv[2]); alpha,E,eta=map(float,sys.argv[3:6])
rows=list(map(int,sys.argv[6:9])); root=Path.cwd().parent
counter=root/'calls'; counter.write_text(str(int(counter.read_text())+1) if counter.exists() else '1')
Path('point.dat').write_text(f'{n} {L} {L/(n+1)} {alpha} {E} {eta}\\n'+''.join(f'{j} {v}\\n' for j,v in zip(rows,[.1,.2,.3]))+'1e-14\\n')
'''

class JobTests(unittest.TestCase):
    def test_resume_geometry_and_input_guard(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory); exe=root/'stub';exe.write_text(STUB);exe.chmod(0o700)
            config=root/'input';config.write_text('fixture')
            args=dict(exe=exe,config=config,directory=root/'job',sites=[3,7],length=400.,alpha=.2,energy=0.,eta=1e-4,timeout=5.)
            first=run_next(**args)
            self.assertEqual(len(first['points']),1)
            self.assertEqual(first['points'][0]['result']['positions_A'],[100.,200.,300.])
            second=run_next(**args)
            self.assertEqual(second['points'][1]['result']['positions_A'],[50.,200.,350.])
            run_next(**args)
            self.assertEqual((root/'job/calls').read_text(),'2')
            config.write_text('changed')
            with self.assertRaisesRegex(ValueError,'inputs changed'):run_next(**args)
            self.assertFalse((root/'job/running.lock').exists())
            config.write_text('fixture')
            point=root/'job'/second['points'][0]['directory']/'point.dat';point.write_text('tampered')
            with self.assertRaisesRegex(ValueError,'saved point changed'):run_next(**args)
    def test_failed_point_is_not_published(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);exe=root/'fail';exe.write_text('#!/bin/sh\nexit 3\n');exe.chmod(0o700)
            config=root/'input';config.write_text('fixture')
            with self.assertRaises(RuntimeError):
                run_next(exe,config,root/'job',[3],400.,.2,0.,1e-4,5.)
            self.assertEqual(json.loads((root/'job/job.json').read_text())['points'],[])
            self.assertFalse((root/'job/running.lock').exists())

    def test_timeout_is_not_published(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);exe=root/'slow'
            exe.write_text('#!/usr/bin/env python3\nimport time\ntime.sleep(1)\n');exe.chmod(0o700)
            config=root/'input';config.write_text('fixture')
            with self.assertRaisesRegex(RuntimeError,'timed out'):
                run_next(exe,config,root/'job',[3],400.,.2,0.,1e-4,.05)
            self.assertEqual(json.loads((root/'job/job.json').read_text())['points'],[])
            self.assertIn('point timeout',next((root/'job').glob('n3-*/native.log')).read_text())
            self.assertFalse((root/'job/running.lock').exists())

    def test_fixed_physical_probes(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);exe=root/'stub';exe.write_text(STUB);exe.chmod(0o700)
            config=root/'input';config.write_text('fixture')
            args=dict(exe=exe,config=config,directory=root/'job',sites=[3,7],length=400.,alpha=.2,energy=0.,eta=1e-4,timeout=5.,probes=['1/4','1/2','3/4'])
            first=run_next(**args);second=run_next(**args)
            self.assertEqual(first['points'][0]['result']['contacts'],[1,2,3])
            self.assertEqual(second['points'][1]['result']['contacts'],[2,4,6])
            self.assertEqual(first['points'][0]['result']['positions_A'],[100.,200.,300.])
            self.assertEqual(second['points'][1]['result']['positions_A'],[100.,200.,300.])
            args.update(directory=root/'bad',sites=[5])
            with self.assertRaisesRegex(ValueError,'align'):run_next(**args)
            self.assertFalse((root/'bad').exists())

if __name__=='__main__':unittest.main()
