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
with patch.object(sys, 'path', [str(path.parent), *sys.path]), patch.object(sys, 'argv', [str(path), '/unused/executable', '/unused/config']):
    spec = importlib.util.spec_from_file_location('bdg_spectral_status_target', path)
    target = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(target)

path_basic = Path(__file__).with_name('verify_bdg_spectral.py')
with patch.object(sys, 'argv', [str(path_basic), '/unused/executable', '/unused/config']):
    spec_basic = importlib.util.spec_from_file_location('bdg_spectral_basic_target', path_basic)
    basic = importlib.util.module_from_spec(spec_basic)
    spec_basic.loader.exec_module(basic)


class SpectralStatusTest(unittest.TestCase):
    def stage(self, momenta=(0.0,)):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.cfg = self.root / 'input.toml'
        self.out = self.root / 'output'
        self.out.mkdir()
        self.cfg.write_text(f"""[wire]
nx = 1
ny = 1
[bdg]
kz = {momenta[0]}
[topology]
spectral_nk = {len(momenta)}
spectral_k_min = {momenta[0]}
spectral_k_max = {momenta[-1]}
spectral_nE = 3
spectral_E_min = -0.001
spectral_E_max = 0.001
""")
        multi = len(momenta) > 1
        out = self.out / 'bdg_run_example' if multi else self.out
        out.mkdir(exist_ok=True)
        status = ['complete', f'nk = {len(momenta)}']
        for index, kz in enumerate(momenta, 1):
            status.append(f'{index} {kz}')
            suffix = f'_k{index}' if multi else ''
            (out / f'bdg_ldos{suffix}.dat').write_text('1 -0.001 1\n1 0 1\n1 0.001 1\n')
            (out / f'bdg_ldos_nambu{suffix}.dat').write_text(''.join(
                f'{i} 0.0625 0\n' if i <= 8 else f'{i} 0 0.0625\n' for i in range(1, 17)))
            (out / f'bdg_spectral{suffix}.dat').write_text(''.join(
                f'1 {kz:.8e} {j} {e} 1\n' for j, e in enumerate((-0.001, 0, 0.001), 1)))
        (out / 'bdg_spectral_status.dat').write_text('\n'.join(status) + '\n')
        return out

    def check_status(self, expected, *, artifacts_only=True):
        output = io.StringIO()
        with patch.object(basic, 'CONFIG', self.cfg), patch.object(basic, 'run', return_value=self.root), \
             contextlib.redirect_stdout(output):
            self.assertEqual(basic.main(artifacts_only=artifacts_only), expected, output.getvalue())
        if expected != 1:
            self.assertIn('INCONCLUSIVE', output.getvalue())
            self.assertNotIn('PASS:', output.getvalue())

    def test_flat_samples_and_serialized_kz_rounding_remain_inconclusive(self):
        for momenta in ((0.0,), (0.01234567895,), (-0.01, 0.01)):
            with self.subTest(momenta=momenta):
                self.stage(momenta)
                self.check_status(2, artifacts_only=False)
                self.check_status(0)

    def test_incomplete_or_ambiguous_multik_run(self):
        out = self.stage((-0.01, 0.01))
        status = out / 'bdg_spectral_status.dat'
        complete = status.read_text()
        for text in ('in_progress\n', 'complete\nnk = 1\n1 -0.01\n', complete.replace('2 0.01', '2 0.02')):
            status.write_text(text)
            self.check_status(1)
        status.write_text(complete)
        missing = out / 'bdg_ldos_k2.dat'
        saved = missing.read_text()
        missing.unlink()
        self.check_status(1)
        missing.write_text(saved)
        (self.out / 'bdg_run_other').mkdir()
        self.check_status(1)

    def test_configuration_controls_slice_and_sample_counts(self):
        self.stage()
        text = self.cfg.read_text()
        for changed in (text.replace('nE = 3', 'nE = 5'), text.replace('ny = 1', 'ny = 2'),
                        text.replace('kz = 0.0', 'kz = 0.1'), text.replace('E_max = 0.001', 'E_max = 0.002')):
            self.cfg.write_text(changed)
            self.check_status(1)

    def test_corrupt_slices_fail_even_in_artifact_mode(self):
        for momenta, suffix in (((0.0,), ''), ((-0.01, 0.01), '_k2')):
            out = self.stage(momenta)
            for name, before, after in (
                ('spectral', ' 2 0 1', ' 2 0 nan'),
                ('spectral', ' 2 0 1', ' 2 0 1\nbad row'),
                ('spectral', ' 2 0 1', ' 2 0.0001 1'),
                ('spectral', ' 2 0 1', ' 3 0 1'),
                ('spectral', ' 2 0 1', ' 2 0 2'),
                ('spectral', ' 2 0 1', ' 2 0 -1'),
                ('spectral', f'{momenta[-1]:.8e}', '0.5'),
                ('ldos', '1 0 1', '1 0 -1'),
                ('ldos_nambu', '1 0.0625 0', '1 -0.0625 0'),
                ('ldos_nambu', '1 0.0625 0', '1 0 0.0625'),
                ('ldos_nambu', '1 0.0625 0', '1 0.125 0'),
                ('ldos_nambu', '1 0.0625 0', '2 0.0625 0'),
            ):
                path = out / f'bdg_{name}{suffix}.dat'
                original = path.read_text()
                with self.subTest(path=path.name, replacement=after):
                    self.assertIn(before, original)
                    path.write_text(original.replace(before, after, 1))
                    self.check_status(1)
                path.write_text(original)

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
        out = self.stage()
        self.cfg.write_text(self.cfg.read_text().replace('[bdg]', '[bdg]\nB_vec = [0, 0, 0]')
                            .replace('[topology]', '[topology]\nmode = "bdq_spectral"'))
        output = io.StringIO()
        with patch.object(target, 'CONFIG', self.cfg), patch.object(target, 'run', return_value=self.root), \
             patch.object(target, 'plot_bdg_ldos_topo') as plot, patch.object(target, 'plot_bdg_ldos_nambu_topo'), \
             patch.object(target, 'plot_bdg_spectral_topo'), contextlib.redirect_stdout(output):
            # Three consistent rows are incomplete for the eleven-point override.
            self.assertEqual(target.main(), 1)
            plot.assert_not_called()
            with patch.object(target, 'SPECTRAL_NE', 3):
                self.assertEqual(target.main(), 2)
                plot.assert_called_once()
                self.assertIn("η = 100 µeV", plot.call_args.args[-1])
                self.assertIn("Energy step = 1000 µeV", plot.call_args.args[-1])
                plot.reset_mock()
                nambu = out / 'bdg_ldos_nambu.dat'
                nambu.write_text('\n'.join(nambu.read_text().splitlines()[:-2]))
                self.assertEqual(target.main(), 1)
                plot.assert_not_called()
        self.assertIn('INCONCLUSIVE', output.getvalue())
        self.assertNotIn('0.6601', output.getvalue())
        self.assertNotIn('PASS:', output.getvalue())

    def test_incomplete_execution_is_not_plotted(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            cfg = root / 'input.toml'
            cfg.write_text('[wire]\nnx = 1\nny = 1\n[bdg]\nB_vec = [0, 0, 0]\n[topology]\nmode = "x"\n')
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
        out = self.stage()
        self.cfg.write_text(self.cfg.read_text().replace('[bdg]', '[bdg]\nB_vec = [0, 0, 0]')
                            .replace('[topology]', '[topology]\nmode = "bdq_spectral"'))
        spectral = out / 'bdg_spectral.dat'
        spectral.write_text(spectral.read_text().replace(' 2 0 1', ' 2 0.0001 1'))
        with patch.object(target, 'CONFIG', self.cfg), patch.object(target, 'run', return_value=self.root), \
             patch.object(target, 'SPECTRAL_NE', 3), patch.object(target, 'plot_bdg_ldos_topo') as plot:
            self.assertEqual(target.main(), 1)
            plot.assert_not_called()
            self.assertFalse((self.root / 'plots').exists())


if __name__ == '__main__':
    unittest.main()
