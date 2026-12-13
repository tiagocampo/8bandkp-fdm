"""The diagnostic must not overwrite user input or trust previous outputs."""
from contextlib import redirect_stdout
from io import StringIO
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest import TestCase, main, mock

import verify_majorana_polarization as verifier


class IsolationTest(TestCase):
    def test_one_profile_never_fabricates_an_accidental_reference(self):
        with TemporaryDirectory() as tmp:
            artifact = Path(tmp) / 'polarization.dat'
            artifact.write_text('# index P_M tau_z half_wire_integral\n1 0.2 0.0 0.4\n2 0.3 0.0 0.4\n')
            out = StringIO()
            with mock.patch.object(sys, 'argv', ['verifier', str(artifact)]), \
                 mock.patch.object(verifier, 'run_topological_analysis') as run, redirect_stdout(out):
                self.assertEqual(verifier.main(), 2)
            run.assert_not_called()
            self.assertIn('INCONCLUSIVE', out.getvalue())
            self.assertNotIn('PASS', out.getvalue())

    def test_no_profile_does_not_launch_a_field_scan(self):
        with mock.patch.object(sys, 'argv', ['verifier']), \
             mock.patch.object(verifier, 'run_topological_analysis') as run, redirect_stdout(StringIO()):
            self.assertEqual(verifier.main(), 2)
        run.assert_not_called()

    def test_execution_stages_input_without_touching_repository_files(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            repo, work = root / 'repo', root / 'work'
            repo.mkdir(); work.mkdir()
            user_input = repo / 'input.toml'
            user_input.write_text('user input must survive\n')
            config = repo / 'fixture.toml'
            config.write_text('B_vec = [0.0, 0.0, 0.0]\n')
            exe = repo / 'topologicalAnalysis'
            exe.touch()
            def fake_run(args, **kwargs):
                self.assertEqual(kwargs['cwd'], str(work))
                self.assertIn('B_vec = [3.0, 0.0, 0.0]', (work / 'input.toml').read_text())
                return SimpleNamespace(returncode=0, stderr='')
            with mock.patch.object(verifier, 'REPO', repo), mock.patch.object(verifier, 'CONFIG', config), \
                 mock.patch.object(verifier, 'EXECUTABLE', exe), mock.patch.object(verifier.subprocess, 'run', fake_run):
                verifier.run_topological_analysis(work)
            self.assertEqual(user_input.read_text(), 'user input must survive\n')
            self.assertTrue((work / 'input.toml').is_file())

    def test_missing_fresh_output_cannot_use_previous_gate(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            repo, work = root / 'repo', root / 'work'
            (repo / 'output').mkdir(parents=True); (work / 'output').mkdir(parents=True)
            (repo / 'output' / 'z2_phase_diagram.dat').write_text('0.0 0.6601 -1 1.0\n')
            with mock.patch.object(verifier, 'REPO', repo), redirect_stdout(StringIO()), self.assertRaises(SystemExit) as exc:
                verifier.parse_polarization(work / 'output' / 'majorana_polarization.dat')
            self.assertEqual(exc.exception.code, 1)

    def test_pfaffian_row_does_not_replace_missing_polarization(self):
        with TemporaryDirectory() as tmp:
            output = Path(tmp) / 'output'
            output.mkdir()
            for header in ("", "# B(T) mu(eV) projected_sign gap(eV)\n"):
                with self.subTest(header=header):
                    (output / 'z2_phase_diagram.dat').write_text(header + '0.0 0.6601 -1 1.0\n')
                    with redirect_stdout(StringIO()), self.assertRaises(SystemExit) as exc:
                        verifier.parse_polarization(output / 'majorana_polarization.dat')
                    self.assertEqual(exc.exception.code, 1)


if __name__ == '__main__':
    main()
