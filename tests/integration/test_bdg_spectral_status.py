"""The plotting verifier must not promote unverified numerical artifacts."""
import contextlib
import importlib.util
import io
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch, Mock

path = Path(__file__).with_name('verify_bdg_spectral_topological.py')
with patch.object(sys, 'argv', [str(path), '/unused/executable', '/unused/config']):
    spec = importlib.util.spec_from_file_location('bdg_spectral_status_target', path)
    target = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(target)

path_basic = Path(__file__).with_name('verify_bdg_spectral.py')
with patch.object(sys, 'argv', [str(path_basic), '/unused/executable', '/unused/config']):
    spec_basic = importlib.util.spec_from_file_location('bdg_spectral_basic_target', path_basic)
    basic = importlib.util.module_from_spec(spec_basic)
    spec_basic.loader.exec_module(basic)


class MultiKSpectralStatusTest(unittest.TestCase):
    def test_main_consumes_only_fresh_multik_run(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            cfg = root / 'input.toml'
            cfg.write_text('')
            out = root / 'output' / 'bdg_run_example'
            out.mkdir(parents=True)
            (out / 'bdg_spectral_status.dat').write_text('complete\nnk = 2\n1 -0.01\n2 0.01\n')
            for i, k in ((1, -0.01), (2, 0.01)):
                (out / f'bdg_ldos_k{i}.dat').write_text('1 -0.001 1\n2 0 2\n3 0.001 1\n')
                (out / f'bdg_ldos_nambu_k{i}.dat').write_text('1 1 0\n2 1 0\n3 0 1\n')
                (out / f'bdg_spectral_k{i}.dat').write_text(''.join(f'1 {k} {j} {e} 1\n' for j, e in enumerate((-0.001,0,0.001), 1)))
            with patch.object(basic, 'CONFIG', cfg), patch.object(basic, 'run', return_value=root):
                self.assertEqual(basic.main(), 2)
                (root / 'output' / 'bdg_run_other').mkdir()
                self.assertEqual(basic.main(), 1)

    def test_complete_multik_is_inconclusive_and_validated(self):
        with tempfile.TemporaryDirectory() as td:
            out = Path(td)
            (out / 'bdg_spectral_status.dat').write_text('complete\nnk = 2\n1 -0.01\n2 0.01\n')
            for i, k in ((1, -0.01), (2, 0.01)):
                (out / f'bdg_ldos_k{i}.dat').write_text('1 -0.001 1\n2 0 2\n3 0.001 1\n')
                (out / f'bdg_ldos_nambu_k{i}.dat').write_text('1 1 0\n2 1 0\n3 0 1\n')
                (out / f'bdg_spectral_k{i}.dat').write_text(''.join(f'1 {k} {j} {e} 1\n' for j, e in enumerate((-0.001,0,0.001), 1)))
            self.assertEqual(basic.read_multik_output(out), 2)
            status_path = out / 'bdg_spectral_status.dat'
            complete = status_path.read_text()
            status_path.write_text('in_progress\n')
            with self.assertRaises(ValueError):
                basic.read_multik_output(out)
            status_path.write_text(complete)
            missing = out / 'bdg_ldos_k2.dat'
            saved = missing.read_text()
            missing.unlink()
            with self.assertRaises(OSError):
                basic.read_multik_output(out)
            missing.write_text(saved)
            (out / 'bdg_spectral_k2.dat').write_text('1 0.5 1 0 1\n')
            with self.assertRaises(ValueError):
                basic.read_multik_output(out)

class SpectralStatusTest(unittest.TestCase):
    def test_basic_verifier_accepts_serialized_kz_rounding(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            cfg = root / 'input.toml'
            cfg.write_text('')
            out = root / 'output'
            out.mkdir()
            (out / 'bdg_spectral_status.dat').write_text('complete\nnk = 1\n1 0.01234567895\n')
            (out / 'bdg_ldos.dat').write_text('1 -0.001 1\n1 0 1\n1 0.001 1\n')
            (out / 'bdg_ldos_nambu.dat').write_text('1 1 0\n2 1 0\n3 0 1\n4 0 1\n')
            (out / 'bdg_spectral.dat').write_text('1 0.0123456790 1 -0.001 1\n1 0.0123456790 2 0 1\n1 0.0123456790 3 0.001 1\n')
            with patch.object(basic, 'CONFIG', cfg), patch.object(basic, 'run', return_value=root):
                self.assertEqual(basic.main(), 2)
    def test_basic_verifier_does_not_certify_flat_samples(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            cfg = root / 'input.toml'
            cfg.write_text('')
            out = root / 'output'
            out.mkdir()
            (out / 'bdg_ldos.dat').write_text('1 -0.001 1\n1 0 1\n1 0.001 1\n')
            (out / 'bdg_ldos_nambu.dat').write_text('1 1 0\n2 1 0\n3 0 1\n4 0 1\n')
            (out / 'bdg_spectral.dat').write_text('1 0 1 -0.001 1\n1 0 2 0 1\n1 0 3 0.001 1\n')
            (out / 'bdg_spectral_status.dat').write_text('complete\nnk = 1\n1 0.0\n')
            output = io.StringIO()
            with patch.object(basic, 'CONFIG', cfg), patch.object(basic, 'run', return_value=root), \
                 patch.object(basic, 'plot_bdg_ldos'), patch.object(basic, 'plot_bdg_ldos_nambu'), \
                 patch.object(basic, 'plot_bdg_spectral'), contextlib.redirect_stdout(output):
                status = basic.main()
            self.assertEqual(status, 2)
            self.assertIn('INCONCLUSIVE', output.getvalue())
            self.assertNotIn('PASS:', output.getvalue())

    def test_basic_verifier_rejects_corrupt_spectral_rows(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            cfg = root / 'input.toml'
            cfg.write_text('')
            out = root / 'output'
            out.mkdir()
            (out / 'bdg_spectral_status.dat').write_text('complete\nnk = 1\n1 0.0\n')
            (out / 'bdg_ldos.dat').write_text('1 -0.001 1\n1 0 1\n1 0.001 1\n')
            (out / 'bdg_ldos_nambu.dat').write_text('1 1 0\n2 1 0\n3 0 1\n4 0 1\n')
            with patch.object(basic, 'CONFIG', cfg), patch.object(basic, 'run', return_value=root):
                for rows in ('1 0 1 -0.001 1\n1 0 2 0 nan\n1 0 3 0.001 1\n',
                             '1 0 1 -0.001 1\n1 0 2 0 1\n1 0 3 0.001 1\nbad row\n',
                             '1 0 1 -0.001 1\n1 0 2 0.0001 1\n1 0 3 0.001 1\n',
                             '1 0.1 1 -0.001 1\n1 0.1 2 0 1\n1 0.1 3 0.001 1\n'):
                    (out / 'bdg_spectral.dat').write_text(rows)
                    self.assertEqual(basic.main(), 1)
    def test_spectral_overrides_are_confined_to_topology(self):
        text = ('[bdg]\nB_vec = [0, 0, 0]\n[other]\nspectral_eta = 9.0\n'
                '[topology]\nmode = "x"\nspectral_eta = 0.75\n'
                '[[material]]\nname = "GaAs"\n')
        result = target.override_toml(text, 5.6)
        other = result.split('[other]\n', 1)[1].split('[topology]', 1)[0]
        topology = result.split('[topology]\n', 1)[1].split('[[material]]', 1)[0]
        self.assertIn('spectral_eta = 9.0', other)
        self.assertIn('spectral_eta = 1.000000e-04', topology)
        self.assertIn('spectral_nE = 11', topology)
        self.assertIn('[[material]]\nname = "GaAs"', result)

    def test_duplicate_spectral_field_is_rejected(self):
        text = ('[bdg]\nB_vec = [0, 0, 0]\n[topology]\nmode = "x"\n'
                'spectral_eta = 1\nspectral_eta = 2\n')
        with self.assertRaises(ValueError):
            target.override_toml(text, 5.6)

    def test_missing_required_overrides_are_rejected(self):
        with self.assertRaises(ValueError):
            target.override_toml('[topology]\nmode = "x"\n', 5.6)
        with self.assertRaises(ValueError):
            target.override_toml('[bdg]\nB_vec = [0, 0, 0]\n', 5.6)

    def test_run_does_not_reuse_preexisting_artifacts(self):
        with tempfile.TemporaryDirectory() as td:
            old = Path(td) / 'run_case' / 'output'
            old.mkdir(parents=True)
            (old / 'bdg_ldos.dat').write_text('old data\n')
            previous = Path.cwd()
            try:
                os.chdir(td)
                with patch.object(target.subprocess, 'run', return_value=Mock(returncode=0, stdout='', stderr='')):
                    fresh = target.run('config', 'case', timeout=1)
                    self.assertFalse((fresh / 'output' / 'bdg_ldos.dat').exists())
                    self.assertEqual((old / 'bdg_ldos.dat').read_text(), 'old data\n')
            finally:
                os.chdir(previous)

    def test_nambu_difference_pairs_electron_and_hole_blocks(self):
        rows = [(1, 3, 0), (2, 5, 0), (3, 0, 2), (4, 0, 7)]
        self.assertEqual(target.nambu_block_difference(rows).tolist(), [1.0, -2.0])

    def test_invalid_samples_are_rejected_before_plotting(self):
        good_ldos = [(1, -0.001, 1), (1, 0, 1), (1, 0.001, 1)]
        good_nambu = [(1, 1, 0), (2, 1, 0), (3, 0, 1), (4, 0, 1)]
        good_spectral = [(1, 0, i, e, 1) for i, e in enumerate((-0.001, 0, 0.001), 1)]
        target.validate_artifacts(good_ldos, good_nambu, good_spectral)
        for ldos, nambu, spectral in (
            ([(1, -0.001, 1), (1, 0, float('nan')), (1, 0.001, 1)], good_nambu, good_spectral),
            ([(1, -0.001, 1), (1, 0.0001, 1), (1, 0.001, 1)], good_nambu, good_spectral),
            (good_ldos, [(1, 0, 0)] * 4, good_spectral),
            (good_ldos, good_nambu, [(1, 0, 1, 0, float('inf'))] * 3),
            (good_ldos, good_nambu, [(1, 0, 1, -0.001, 1), (1, 0, 2, 0.0001, 1), (1, 0, 3, 0.001, 1)]),
            (good_ldos, good_nambu, [(1, 0, 1, -0.001, 1), (1, 0, 2, 0, 1)]),
            (good_ldos, good_nambu, [(1, 0, i, e, 0) for i, e in enumerate((-0.001, 0, 0.001), 1)]),
        ):
            with self.subTest(ldos=ldos, nambu=nambu, spectral=spectral), self.assertRaises(ValueError):
                target.validate_artifacts(ldos, nambu, spectral)

    def test_malformed_rows_are_not_silently_skipped(self):
        with tempfile.TemporaryDirectory() as td:
            path = Path(td) / 'data'
            path.write_text('1 0 1\ninvalid row\n1 1 1\n')
            with self.assertRaises(ValueError):
                target.read_3col(path)

    def test_plottable_data_without_physical_certificate_is_inconclusive(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            cfg = root / 'input.toml'
            cfg.write_text('[bdg]\nB_vec = [0, 0, 0]\nmu = 0.25\n[topology]\nmode = "bdq_spectral"\n')
            out = root / 'output'
            out.mkdir()
            (out / 'bdg_ldos.dat').write_text('1 -0.001 1\n1 0 1\n1 0.001 1\n')
            (out / 'bdg_ldos_nambu.dat').write_text('1 1 0\n2 1 0\n3 0 1\n4 0 1\n')
            (out / 'bdg_spectral.dat').write_text('1 0 1 -0.001 1\n1 0 2 0 1\n1 0 3 0.001 1\n')
            (out / 'bdg_spectral_status.dat').write_text('complete\nnk = 1\n1 0.0\n')
            output = io.StringIO()
            with patch.object(target, 'CONFIG', cfg), patch.object(target, 'run', return_value=root), \
                 patch.object(target, 'plot_bdg_ldos_topo'), patch.object(target, 'plot_bdg_ldos_nambu_topo'), \
                 patch.object(target, 'plot_bdg_spectral_topo'), contextlib.redirect_stdout(output):
                status = target.main()
            self.assertNotEqual(status, 0)
            self.assertIn('INCONCLUSIVE', output.getvalue())
            self.assertNotIn('0.6601', output.getvalue())
            self.assertNotIn('PASS:', output.getvalue())

    def test_incomplete_execution_is_not_plotted(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            cfg = root / 'input.toml'
            cfg.write_text('[bdg]\nB_vec = [0, 0, 0]\n[topology]\nmode = "x"\n')
            out = root / 'output'
            out.mkdir()
            (out / 'bdg_spectral_status.dat').write_text('in_progress\n')
            (out / 'bdg_ldos.dat').write_text('1 -0.001 1\n1 0 1\n1 0.001 1\n')
            (out / 'bdg_ldos_nambu.dat').write_text('1 1 0\n2 1 0\n3 0 1\n4 0 1\n')
            (out / 'bdg_spectral.dat').write_text('1 0 1 -0.001 1\n1 0 2 0 1\n1 0 3 0.001 1\n')
            with patch.object(target, 'CONFIG', cfg), patch.object(target, 'run', return_value=root), \
                 patch.object(target, 'plot_bdg_ldos_topo') as plot:
                for status in ('in_progress\n', 'complete\nnk = 1\n1 0.01\n'):
                    (out / 'bdg_spectral_status.dat').write_text(status)
                    self.assertEqual(target.main(), 1)
                plot.assert_not_called()

    def test_main_rejects_mismatched_grid_before_plotting(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            cfg = root / 'input.toml'
            cfg.write_text('[bdg]\nB_vec = [0, 0, 0]\n[topology]\nmode = "x"\n')
            out = root / 'output'
            out.mkdir()
            (out / 'bdg_ldos.dat').write_text('1 -0.001 1\n1 0 1\n1 0.001 1\n')
            (out / 'bdg_ldos_nambu.dat').write_text('1 1 0\n2 1 0\n3 0 1\n4 0 1\n')
            (out / 'bdg_spectral.dat').write_text('1 0 1 -0.001 1\n1 0 2 0.0001 1\n1 0 3 0.001 1\n')
            (out / 'bdg_spectral_status.dat').write_text('complete\nnk = 1\n1 0.0\n')
            with patch.object(target, 'CONFIG', cfg), patch.object(target, 'run', return_value=root), \
                 patch.object(target, 'plot_bdg_ldos_topo') as plot:
                self.assertEqual(target.main(), 1)
                plot.assert_not_called()
                self.assertFalse((root / 'plots').exists())


if __name__ == '__main__':
    unittest.main()
