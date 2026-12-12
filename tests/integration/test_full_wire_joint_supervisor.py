"""Joint supervisor preflight: no producer or physical calculation is run."""
import unittest
import json
from unittest.mock import patch
from pathlib import Path
from tempfile import TemporaryDirectory

from tests.integration.full_wire_gap_global_supervisor import _validate_global_arguments, _validate_joint_record, _stage_joint_record, _stage_verified_joint, _publish_joint_bundle, _inspect_joint_cgroup, global_run_context, supervise_cached_global
from tests.integration.full_wire_gap_provenance import context_identity, _digest


class JointArguments(unittest.TestCase):
    def setUp(self):
        self.args = ['100', '0.2', '--joint-gap=3', '10', '2', '1', '1', '2', '2', '1', '2', '0', '0.1']

    def test_explicit_arguments_and_legacy(self):
        self.assertEqual(_validate_global_arguments(self.args), 'joint')
        self.assertEqual(_validate_global_arguments(['100', '0.2', '--global-gap=3', '10']), 'global')

    def test_invalid_values_rejected(self):
        for index, value in [(0, '0'), (1, '-1'), (2, '--joint-gap=2'), (3, '0'),
                             (4, '0'), (5, '3'), (6, '0'), (11, 'nan'), (12, '0')]:
            with self.subTest(index=index, value=value):
                args = self.args.copy()
                args[index] = value
                with self.assertRaises(ValueError):
                    _validate_global_arguments(args)
        with self.assertRaises(ValueError):
            _validate_global_arguments(self.args[:-1])

    def test_joint_is_not_launched_before_output_verification_exists(self):
        with TemporaryDirectory(prefix='joint-preflight-') as tmp:
            work = Path(tmp) / 'attempt'
            with self.assertRaisesRegex(ValueError, 'verification not yet enabled'):
                supervise_cached_global('missing', 'missing', {'arguments': self.args}, {}, {}, work, 5)
            self.assertFalse(work.exists())

    def test_cgroup_probe_is_diagnostic_and_rejects_unbounded_or_wrong_member(self):
        with TemporaryDirectory(prefix='joint-cgroup-') as tmp:
            root = Path(tmp); mount = root / 'cg'; group = mount / 'group'
            group.mkdir(parents=True)
            proc = root / 'cgroup'; proc.write_text('0::/group\n')
            mounts = root / 'mountinfo'
            mounts.write_text(f'1 0 0:1 / {mount} ro - cgroup2 cgroup rw\n')
            (group / 'cgroup.procs').write_text('123\n')
            (group / 'memory.max').write_text('500000000\n')
            result = _inspect_joint_cgroup(proc, mounts, mount, 123)
            self.assertTrue(result['within_budget'])
            (group / 'memory.max').write_text('max\n')
            self.assertFalse(_inspect_joint_cgroup(proc, mounts, mount, 123)['within_budget'])
            (group / 'memory.max').write_text('500000000\n')
            self.assertFalse(_inspect_joint_cgroup(proc, mounts, mount, 124)['within_budget'])
            proc.write_text('0::/../outside\n')
            with self.assertRaises(ValueError):
                _inspect_joint_cgroup(proc, mounts, mount, 123)

    def test_joint_record_rejects_tampering_and_incomplete_status(self):
        with TemporaryDirectory(prefix='joint-record-') as tmp:
            path = Path(tmp)
            config = path / 'input.toml'
            config.write_text('[bdg]\nmu=0.5\ndelta_0=0.2\nB_vec=[0.1,0.0,0.0]\ng_factor=15.0\n')
            (path / 'producer').write_text('producer sentinel')
            (path / 'cache.bin').write_text('cache sentinel')
            context = {'arguments': self.args, 'config_sha256': _digest(config), 'executable_sha256': _digest(path / 'producer')}
            record = path / 'joint.dat'
            valid = ('# scope: periodic FD2 gap and finite open-chain Nambu LDOS cell means; not a Majorana certificate\n'
                     '# sites 2\n# region index first last 1 1 1\n# region index first last 2 2 2\n'
                     '# region index first last 3 1 2\n# gap_eV 0.1 0.2\n# eta_eV inverse_residual 0.1 1e-12\n'
                     '# energy_eV region_1 region_2 region_3\n0.0 1.0 2.0 3.0\n'
                     f'# claimed_context_sha256 {context_identity(context)}\n# pitch_A alpha_eVA 100.0 0.2\n'
                     '# mu_eV delta_eV Bx_T By_T Bz_T g_factor 0.5 0.2 0.1 0.0 0.0 15.0\n')
            report = ('# joint_gap_status=0 combined_status=0\n# status=0 evaluations=3\n'
                      '# certified finite-difference gap interval_eV: 0.1 0.2\n')
            record.write_text(valid)
            self.assertEqual(_validate_joint_record(record, context, config, report), _digest(record))
            staged = path / 'verified.dat'
            self.assertEqual(_stage_joint_record(record, staged, context, config, report), _digest(staged))
            self.assertEqual(staged.read_text(), valid)
            with self.assertRaises(FileExistsError):
                _stage_joint_record(record, staged, context, config, report)
            self.assertEqual(staged.read_text(), valid)
            link = path / 'link.dat'
            link.symlink_to(record)
            with self.assertRaises(OSError):
                _stage_joint_record(link, path / 'link-copy.dat', context, config, report)
            self.assertFalse((path / 'link-copy.dat').exists())
            record.write_bytes(b'x' * 65537)
            with self.assertRaises(ValueError):
                _stage_joint_record(record, path / 'large-copy.dat', context, config, report)
            self.assertFalse((path / 'large-copy.dat').exists())
            for bad in (valid.replace('last 3 1 2', 'last 3 2 2'),
                        valid.replace('0.0 1.0 2.0 3.0', '0.0 1.0 nan 3.0'),
                        valid.replace('gap_eV 0.1', 'gap_eV 0.0'),
                        valid.replace(context_identity(context), 'b'*64),
                        valid.replace('0.5 0.2 0.1', '0.6 0.2 0.1'), valid + '# extra\n'):
                record.write_text(bad)
                with self.assertRaises(ValueError):
                    _validate_joint_record(record, context, config, report)
                rejected = path / 'rejected.dat'
                with self.assertRaises(ValueError):
                    _stage_joint_record(record, rejected, context, config, report)
                self.assertFalse(rejected.exists())
            record.write_text(valid)
            with self.assertRaises(ValueError):
                _validate_joint_record(record, context, config, report.replace('# status=0', '# status=3'))
            with self.assertRaises(ValueError):
                _validate_joint_record(record, context, config, report.replace('interval_eV: 0.1 0.2', 'interval_eV: 0.3 0.4'))
            native = path / 'full_wire_joint_gap_ldos.dat'
            native.write_text(valid)
            (path / 'full_wire_global_gap.dat').write_text(report)
            refs = {'cache.bin': _digest(path / 'cache.bin')}
            destination = path / 'bundle.json'
            with self.assertRaises(ValueError):
                _publish_joint_bundle(path, context, report, refs, destination, returncode=1, timed_out=False)
            with self.assertRaises(ValueError):
                _publish_joint_bundle(path, context, report, refs, destination, returncode=0, timed_out=True)
            self.assertFalse(destination.exists())
            _publish_joint_bundle(path, context, report, refs, destination, returncode=0, timed_out=False)
            bundle = json.loads(destination.read_text())
            self.assertEqual(bundle['joint_record'], valid)
            self.assertEqual(bundle['joint_sha256'], _digest(native))
            self.assertFalse(bundle['physical_acceptance'])
            with self.assertRaises(FileExistsError):
                _publish_joint_bundle(path, context, report, refs, destination, returncode=0, timed_out=False)
            self.assertEqual(json.loads(destination.read_text()), bundle)
            (path / 'verified-joint.dat').unlink()
            (path / 'producer').write_text('modified')
            with self.assertRaises(ValueError):
                _publish_joint_bundle(path, context, report, refs, path / 'tampered.json', returncode=0, timed_out=False)
            self.assertFalse((path / 'tampered.json').exists())
            (path / 'producer').write_text('producer sentinel')
            result = _stage_verified_joint(path, context, report, refs)
            verified = path / 'verified-joint.dat'
            self.assertEqual(result, _digest(verified))
            verified.unlink()
            def stage_then_modify(*arguments):
                digest = _stage_joint_record(*arguments)
                (path / 'cache.bin').write_text('modified during staging')
                return digest
            with patch('tests.integration.full_wire_gap_global_supervisor._stage_joint_record', side_effect=stage_then_modify):
                with self.assertRaises(ValueError):
                    _stage_verified_joint(path, context, report, refs)
            self.assertFalse(verified.exists())
            (path / 'cache.bin').write_text('cache sentinel')
            (path / 'cache.bin').write_text('modified')
            with self.assertRaises(ValueError):
                _stage_verified_joint(path, context, report, refs)
            self.assertFalse(verified.exists())
            (path / 'cache.bin').write_text('cache sentinel')
            unresolved = '# joint_gap_status=3 combined_status=1\n# status=3 evaluations=3\n'
            with self.assertRaises(ValueError):
                _stage_verified_joint(path, context, unresolved, refs)
            native.unlink()
            self.assertIsNone(_stage_verified_joint(path, context, unresolved, refs))
            with self.assertRaises(ValueError):
                _stage_verified_joint(path, context, unresolved + '# certified finite-difference gap interval_eV: 0.1 0.2\n', refs)

    def test_synthetic_producer_through_supervisor(self):
        with TemporaryDirectory(prefix='joint-e2e-') as tmp:
            path = Path(tmp)
            config = path / 'source.toml'
            config.write_text('[bdg]\nmu=0.5\ndelta_0=0.2\nB_vec=[0.1,0.0,0.0]\ng_factor=15.0\n')
            producer = path / 'fake-producer'
            producer.write_text('''#!/usr/bin/python3
import os, pathlib, sys, mmap
p=pathlib.Path('.')
if 'LD_PRELOAD' in os.environ:
    raise SystemExit(71)
if sys.argv[2] == '0.5':
    mmap.mmap(-1, 600*1024*1024)
p.joinpath('full_wire_global_gap.dat').write_text('# joint_gap_status=0 combined_status=0\\n# total_new_point_attempts=0\\n# total_physical_point_attempts_including_anchor=0\\n# anchor_reuse_status=0\\n# total_cell_cache_hits=0\\n# status=0 evaluations=3\\n# certified finite-difference gap interval_eV: 0.1 0.2\\n')
p.joinpath('full_wire_joint_gap_ldos.dat').write_text('# scope: periodic FD2 gap and finite open-chain Nambu LDOS cell means; not a Majorana certificate\\n# sites 2\\n# region index first last 1 1 1\\n# region index first last 2 2 2\\n# region index first last 3 1 2\\n# gap_eV 0.1 0.2\\n# eta_eV inverse_residual 0.1 1e-12\\n# energy_eV region_1 region_2 region_3\\n0 1 2 3\\n# claimed_context_sha256 '+os.environ['FULL_WIRE_GAP_PROVENANCE']+'\\n# pitch_A alpha_eVA 100 0.2\\n# mu_eV delta_eV Bx_T By_T Bz_T g_factor 0.5 0.2 0.1 0 0 15\\n')
if sys.argv[2] in ('0.3', '0.4'):
    p.joinpath('full_wire_joint_gap_ldos.dat').unlink()
if sys.argv[2] == '0.4':
    q=p.joinpath('full_wire_global_gap.dat')
    q.write_text(q.read_text().replace('joint_gap_status=0 combined_status=0','joint_gap_status=3 combined_status=1').replace('# status=0 ', '# status=3 ').replace('# certified finite-difference gap interval_eV: 0.1 0.2\\n',''))
''')
            producer.chmod(0o700)
            points = {'trusted_manifest_sha256': 'a'*64, 'expected_context': {}}
            anchor = {'trusted_manifest_sha256': 'b'*64}
            context = global_run_context(producer, config, self.args, points, anchor)
            def stage_points(**kwargs):
                kwargs['staged_path'].write_bytes(b'points')
                return {'FULL_WIRE_GAP_RESUME_ID': 'c'*64}
            def stage_anchor(**kwargs):
                kwargs['staged_path'].write_bytes(b'anchor')
                return 'd'*64
            work, output = path / 'attempt', path / 'bundle.json'
            module = 'tests.integration.full_wire_gap_global_supervisor.'
            with patch.dict('os.environ', {'LD_PRELOAD': '/untrusted/injected.so'}), patch(module + '_joint_resource_policy'), patch(module + 'verified_resume_environment', side_effect=stage_points), \
                 patch(module + 'verify_and_stage', side_effect=stage_anchor), patch(module + 'seal_cell_cache_snapshot', return_value={'fixture': True}):
                result = supervise_cached_global(producer, config, context, points, anchor, work, 5, joint_destination=output)
            self.assertTrue(result['sealed'])
            self.assertEqual(result['joint_bundle_sha256'], _digest(output))
            self.assertFalse(json.loads(output.read_text())['physical_acceptance'])
            for alpha, should_seal in [('0.3', False), ('0.4', True)]:
                args = self.args.copy(); args[1] = alpha
                context = global_run_context(producer, config, args, points, anchor)
                work, output = path / ('attempt-' + alpha), path / ('bundle-' + alpha + '.json')
                with patch(module + '_joint_resource_policy'), patch(module + 'verified_resume_environment', side_effect=stage_points), \
                     patch(module + 'verify_and_stage', side_effect=stage_anchor), patch(module + 'seal_cell_cache_snapshot', return_value={'fixture': True}):
                    result = supervise_cached_global(producer, config, context, points, anchor, work, 5, joint_destination=output)
                self.assertEqual(result['sealed'], should_seal)
                self.assertFalse(output.exists())
            args = self.args.copy(); args[1] = '0.5'
            context = global_run_context(producer, config, args, points, anchor)
            work, output = path / 'attempt-memory', path / 'bundle-memory.json'
            with patch(module + '_joint_resource_policy'), patch(module + 'verified_resume_environment', side_effect=stage_points), \
                 patch(module + 'verify_and_stage', side_effect=stage_anchor), patch(module + 'seal_cell_cache_snapshot', return_value={'fixture': True}):
                result = supervise_cached_global(producer, config, context, points, anchor, work, 5, joint_destination=output)
            self.assertNotEqual(result['returncode'], 0)
            self.assertFalse(output.exists())


if __name__ == '__main__':
    unittest.main()
