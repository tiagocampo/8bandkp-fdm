#!/usr/bin/env python3
"""Population evidence must reject changed units, populations and scope."""
import math
import tempfile
import unittest
from pathlib import Path

from verify_qw_gain_populations import verify_population_sweep


def valid_evidence():
    step = 0.025
    weights = [0., 4 * step / 3 * step / (2 * math.pi), step / 3 * (2 * step) / (2 * math.pi)]
    target = sum(weights) * 0.5 * 1e16
    lines = ['# scope = retained_radial_QW_sweep', '# continuum_density_certified = F',
             '# temperature_K = 300', f'# target_cm2 = {target:.17g}',
             '# mu_e_eV = 1', '# mu_h_eV = 0', '# num_vb = 1', '# num_cb = 1']
    lines += [f'{point + 1} {point * step:.17g} {weight:.17g} 0 1' for point, weight in enumerate(weights)]
    return '\n'.join(lines) + '\n'


class PopulationContract(unittest.TestCase):
    def test_valid_population_reconstruction(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'populations.dat'
            path.write_text(valid_evidence())
            evidence = verify_population_sweep(path)
            self.assertLess(max(evidence['relative_residuals']), 1e-14)
            self.assertFalse(evidence['continuum_density_certified'])

    def test_population_and_scope_mutations_are_rejected(self):
        original = valid_evidence()
        mutants = [original.replace('mu_e_eV = 1', 'mu_e_eV = 1.2'),
                   original.replace('continuum_density_certified = F', 'continuum_density_certified = T'),
                   original.replace('# num_cb = 1', '# num_cb = 2'),
                   original.replace('temperature_K = 300', 'temperature_K = nan'),
                   original.replace('1 0 0 0 1', '1 0 nan 0 1'),
                   original + '# num_cb = 1\n']
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'populations.dat'
            for mutant in mutants:
                with self.subTest(mutant=mutant):
                    path.write_text(mutant)
                    with self.assertRaises(ValueError):
                        verify_population_sweep(path)

    def test_wire_signed_grid_reconstruction_and_rejections(self):
        step = .02
        weights = [step/(6*math.pi), 4*step/(6*math.pi), step/(6*math.pi)]
        target = .5*sum(weights)*1e8
        lines = ['# scope = retained_signed_wire_sweep', '# continuum_density_certified = F',
                 '# temperature_K = 300', f'# target_cm1 = {target:.17g}',
                 '# mu_e_eV = 1', '# mu_h_eV = 0', '# num_vb = 1', '# num_cb = 1']
        lines += [f'{i+1} {(i-1)*step:.17g} {w:.17g} 0 1' for i,w in enumerate(weights)]
        original = '\n'.join(lines)+'\n'
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/'wire.dat'
            path.write_text(original)
            evidence=verify_population_sweep(path,geometry='wire')
            self.assertLess(max(evidence['relative_residuals']),1e-14)
            self.assertEqual(evidence['target_cm1'],target)
            with self.assertRaises(ValueError): verify_population_sweep(path)
            mutants=[original.replace('mu_h_eV = 0','mu_h_eV = .2'),
                     original.replace('target_cm1','target_cm2'),
                     original.replace('1 -0.02','1 0'),
                     original.replace('continuum_density_certified = F','continuum_density_certified = T')]
            for mutant in mutants:
                path.write_text(mutant)
                with self.subTest(mutant=mutant), self.assertRaises((ValueError,KeyError)):
                    verify_population_sweep(path,geometry='wire')

    def test_changed_phase_space_weights_are_rejected(self):
        lines = valid_evidence().splitlines()
        fields = lines[-1].split()
        fields[2] = str(float(fields[2]) * 2)
        lines[-1] = ' '.join(fields)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'populations.dat'
            path.write_text('\n'.join(lines))
            with self.assertRaisesRegex(ValueError, 'phase-space weights'):
                verify_population_sweep(path)


if __name__ == '__main__':
    unittest.main()
