"""Preflight of an owned cgroup; tests use a synthetic filesystem, never sysfs."""
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from unittest.mock import patch
import unittest

from tests.integration.full_wire_joint_cgroup import prepare_joint_group, _enter_and_exec, run_joint_worker


class JointCgroup(unittest.TestCase):
    def test_refuses_ordinary_directory_before_creation(self):
        with TemporaryDirectory(prefix='joint-group-') as tmp:
            with self.assertRaises(ValueError):
                prepare_joint_group(Path(tmp))
            self.assertEqual(list(Path(tmp).iterdir()), [])

    def test_configures_new_owned_group_only(self):
        with TemporaryDirectory(prefix='joint-group-') as tmp:
            parent = Path(tmp)
            (parent / 'cgroup.subtree_control').write_text('memory\n')
            def make_group(*, prefix, dir):
                group = Path(dir) / (prefix + 'fixture')
                group.mkdir()
                for name, value in [('cgroup.procs', ''), ('memory.max', 'max'),
                                    ('memory.swap.max', 'max'), ('memory.oom.group', '0')]:
                    (group / name).write_text(value)
                return str(group)
            module = 'tests.integration.full_wire_joint_cgroup.'
            with patch(module + '_filesystem_type', return_value='cgroup2fs'), \
                 patch(module + 'tempfile.mkdtemp', side_effect=make_group):
                group = prepare_joint_group(parent)
            self.assertEqual((group / 'memory.max').read_text(), '500000000')
            self.assertEqual((group / 'memory.swap.max').read_text(), '0')
            self.assertEqual((group / 'memory.oom.group').read_text(), '1')
            self.assertEqual((group / 'cgroup.procs').read_text(), '')

    def test_missing_memory_controller_fails_before_group_creation(self):
        with TemporaryDirectory(prefix='joint-group-') as tmp:
            parent = Path(tmp)
            control = parent / 'cgroup.subtree_control'
            control.write_text('cpu\n')
            with patch('tests.integration.full_wire_joint_cgroup._filesystem_type', return_value='cgroup2fs'):
                with self.assertRaises(ValueError):
                    prepare_joint_group(parent)
            self.assertEqual(list(parent.iterdir()), [control])

    def test_worker_enters_valid_group_before_exec_and_rejects_bad_limit(self):
        with TemporaryDirectory(prefix='joint-worker-') as tmp:
            group = Path(tmp) / '8bandkp-joint-fixture'
            group.mkdir()
            for name, value in [('cgroup.procs', ''), ('memory.max', '500000000'),
                                ('memory.swap.max', '0'), ('memory.oom.group', '1')]:
                (group / name).write_text(value)
            module = 'tests.integration.full_wire_joint_cgroup.'
            def check_exec(path, args, env):
                self.assertEqual((group / 'cgroup.procs').read_text(), '123')
                self.assertEqual(path, '/bin/true')
                self.assertNotIn('LD_PRELOAD', env)
                raise RuntimeError('exec reached')
            with patch(module + '_filesystem_type', return_value='cgroup2fs'), \
                 patch(module + 'os.getpid', return_value=123), \
                 patch(module + 'os.execve', side_effect=check_exec):
                with self.assertRaisesRegex(RuntimeError, 'exec reached'):
                    _enter_and_exec(group, ['/bin/true'])
                (group / 'cgroup.procs').write_text('')
                (group / 'memory.max').write_text('max')
                with self.assertRaises(ValueError):
                    _enter_and_exec(group, ['/bin/true'])
                self.assertEqual((group / 'cgroup.procs').read_text(), '')

    def test_launcher_uses_separate_worker_and_kills_owned_group_on_timeout(self):
        with TemporaryDirectory(prefix='joint-launch-') as tmp:
            group = Path(tmp) / '8bandkp-joint-fixture'; group.mkdir()
            (group / 'cgroup.events').write_text('populated 0\nfrozen 0\n')
            (group / 'cgroup.kill').write_text('')
            module = 'tests.integration.full_wire_joint_cgroup.'
            class FakeWorker:
                def __init__(self, timeout):
                    self.timeout = timeout; self.killed = False; self.calls = 0
                def wait(self, timeout):
                    self.calls += 1
                    if self.timeout and self.calls == 1:
                        raise subprocess.TimeoutExpired('fixture', timeout)
                    return -9 if self.timeout else 0
                def poll(self):
                    return None if self.calls == 1 and self.timeout else 0
                def kill(self):
                    self.killed = True
            for expires in (False, True):
                worker = FakeWorker(expires)
                with patch(module + 'prepare_joint_group', return_value=group), \
                     patch(module + 'subprocess.Popen', return_value=worker) as popen, \
                     patch.object(Path, 'rmdir') as rmdir:
                    result = run_joint_worker(Path(tmp), ['/bin/true'], timeout=1, cwd=Path(tmp))
                self.assertEqual(result['timed_out'], expires)
                self.assertEqual(result['returncode'], -9 if expires else 0)
                self.assertEqual(rmdir.call_count, 1)
                args, kwargs = popen.call_args
                self.assertEqual(args[0][2:5], ['--enter', str(group), '/bin/true'])
                self.assertTrue(kwargs['start_new_session'])
                self.assertNotIn('LD_PRELOAD', kwargs['env'])
                if expires:
                    self.assertEqual((group / 'cgroup.kill').read_text(), '1')
                    self.assertTrue(worker.killed)
            (group / 'cgroup.kill').write_text('')
            class EscapingWorker:
                def wait(self, timeout):
                    (group / 'cgroup.events').write_text('populated 1\n')
                    return 0
                def poll(self):
                    return 0
            with patch(module + 'prepare_joint_group', return_value=group), \
                 patch(module + 'subprocess.Popen', return_value=EscapingWorker()), \
                 patch.object(Path, 'rmdir') as rmdir:
                with self.assertRaisesRegex(RuntimeError, 'descendants'):
                    run_joint_worker(Path(tmp), ['/bin/true'], timeout=1, cwd=Path(tmp))
            self.assertEqual((group / 'cgroup.kill').read_text(), '1')
            rmdir.assert_not_called()

    def test_timeout_handles_worker_exit_between_poll_and_kill(self):
        with TemporaryDirectory(prefix='joint-race-') as tmp:
            group = Path(tmp) / '8bandkp-joint-fixture'; group.mkdir()
            (group / 'cgroup.events').write_text('populated 0\n')
            (group / 'cgroup.kill').write_text('')
            class RacingWorker:
                finished = False
                calls = 0
                def wait(self, timeout):
                    self.calls += 1
                    if self.calls == 1:
                        raise subprocess.TimeoutExpired('fixture', timeout)
                    return 0
                def poll(self):
                    return 0 if self.finished else None
                def kill(self):
                    self.finished = True
                    raise ProcessLookupError('already exited')
            module = 'tests.integration.full_wire_joint_cgroup.'
            with patch(module + 'prepare_joint_group', return_value=group), \
                 patch(module + 'subprocess.Popen', return_value=RacingWorker()), \
                 patch.object(Path, 'rmdir') as rmdir:
                result = run_joint_worker(Path(tmp), ['/bin/true'], timeout=1, cwd=Path(tmp))
            self.assertTrue(result['timed_out'])
            self.assertEqual((group / 'cgroup.kill').read_text(), '1')
            self.assertEqual(rmdir.call_count, 1)


if __name__ == '__main__':
    unittest.main()
