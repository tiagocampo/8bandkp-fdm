"""The shared real-executable runner preserves textual output on timeout."""
from pathlib import Path
import sys
import tempfile
import unittest
from star_helpers import run_executable_capture


class TimeoutCapture(unittest.TestCase):
    def test_real_timeout_retains_both_text_streams(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            exe = root / 'fixture'
            exe.write_text('#!' + sys.executable + '\nimport sys,time\n'
                           'print("stdout-marker",flush=True)\n'
                           'print("stderr-marker",file=sys.stderr,flush=True)\n'
                           'time.sleep(3)\n')
            exe.chmod(0o700)
            config = root / 'fixture.toml'
            config.write_text('confinement="bulk"\n')
            result, output = run_executable_capture(str(exe), str(config), str(root), timeout=.3)
            self.assertEqual(result.returncode, -1)
            self.assertIsInstance(result.stdout, str)
            self.assertIsInstance(result.stderr, str)
            self.assertIn('stdout-marker', result.stdout)
            self.assertIn('stderr-marker', result.stderr)
            self.assertTrue(Path(output).is_dir())
            self.assertEqual((root / 'input.toml').read_text(), config.read_text())

    def test_success_still_returns_text(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            exe = root / 'fixture'
            exe.write_text('#!' + sys.executable + '\nprint("done")\n')
            exe.chmod(0o700)
            config = root / 'fixture.toml'
            config.write_text('confinement="bulk"\n')
            result, _ = run_executable_capture(str(exe), str(config), str(root))
            self.assertEqual(result.returncode, 0)
            self.assertEqual(result.stdout, 'done\n')
            self.assertEqual(result.stderr, '')


if __name__ == '__main__':
    unittest.main()
