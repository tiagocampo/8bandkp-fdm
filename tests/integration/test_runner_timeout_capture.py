"""The shared real-executable runner preserves textual output on timeout."""
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from subprocess import CompletedProcess
from unittest.mock import patch
import sys
import tempfile
import unittest
from star_helpers import run_executable_capture


class TimeoutCapture(unittest.TestCase):
    def test_sc_trace_preserves_failure_only(self):
        import test_sc_convergence as sc
        config = sc.render_config(sc=sc.sc_section())
        rows = [f"  iter: {i}  |dPhi|: 6.8036E-07  mu: 0.8581  max|rho|: 5.9875E-22"
                for i in range(1, 101)]
        for rc, converged in ((0, True), (0, False), (-1, False)):
            result = CompletedProcess([], rc, "\n".join(["private", *rows]), "private")
            case = {"summary": {"converged": converged, "dphi": 1e-9}}
            with patch.object(sc, "run_executable_capture", return_value=(result, "output")), \
                    patch.object(sc, "parse_case", return_value=case), redirect_stdout(StringIO()) as log:
                actual = sc.run_case(".", config)
            self.assertEqual(actual, case if not rc else {"error": "bandStructure returned -1"})
            if converged:
                self.assertEqual(log.getvalue(), "")
            else:
                self.assertEqual(log.getvalue().splitlines()[1:-1], rows)
                self.assertIn("fd_step=101", log.getvalue())
                self.assertNotIn("private", log.getvalue())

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

    @patch.object(sys, "argv", ["test", "build", "src"])
    def test_sc_benchmark_shares_deadline_with_flat_band(self):
        import verify_sc_benchmark as benchmark

        def check_budget(elapsed, expected):
            with patch("time.monotonic", side_effect=[100, 100 + elapsed]), \
                    patch.object(benchmark, "parse_eigenvalues_k0", return_value=[0.0] * 9), \
                    patch.object(benchmark, "run_band_structure",
                                 side_effect=["output", SystemExit("SC started")]) as run, \
                    redirect_stdout(StringIO()), self.assertRaises(SystemExit) as stop:
                benchmark.main()
            self.assertEqual(run.call_args_list[0].kwargs["timeout"], 300)
            if expected is None:
                self.assertEqual(run.call_count, 1)
                self.assertIn("budget exhausted", str(stop.exception))
            else:
                self.assertEqual(str(stop.exception), "SC started")
                self.assertEqual(run.call_args.kwargs["timeout"], expected)

        for elapsed, expected in [(0.5, 884.5), (300, 585), (885, None), (900, None)]:
            with self.subTest(elapsed=elapsed):
                check_budget(elapsed, expected)

    def test_sc_benchmark_reports_last_iteration_on_timeout(self):
        import verify_sc_benchmark as benchmark

        output = StringIO()
        result = CompletedProcess(["bandStructure"], -1, "iter: 38 |dPhi|: 1e-6", "solver diagnostic")
        with patch.object(benchmark, "run_executable_capture", return_value=(result, "output")):
            with redirect_stdout(output), self.assertRaises(SystemExit) as failure:
                benchmark.run_band_structure("build", "input.toml", "work", timeout=600)
        self.assertEqual(failure.exception.code, 1)
        self.assertIn("timed out after 600s", output.getvalue())
        self.assertIn("iter: 38", output.getvalue())
        self.assertIn("solver diagnostic", output.getvalue())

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
