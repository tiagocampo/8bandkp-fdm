"""Ground-band identity and integration measure of convergence fixtures."""
from pathlib import Path
import tempfile
import tomllib
import unittest
import test_qw_grid_convergence as grid
from star_helpers import HBAR2_OVER_2M0


class ObservableContracts(unittest.TestCase):
    def test_ground_conduction_mass_not_second_subband(self):
        with tempfile.TemporaryDirectory() as tmp:
            rows = []
            for k in (0., .0025, .005, .0075, .01):
                states = [-1.] * 8 + [.8 + 40 * k*k] * 2 + [1. + 10 * k*k] * 2
                rows.append(' '.join(map(str, [k, *states])))
            (Path(tmp) / 'eigenvalues.dat').write_text('\n'.join(rows) + '\n')
            self.assertAlmostEqual(grid.extract_effective_mass_fixed(tmp), HBAR2_OVER_2M0 / 40, places=12)

    def test_low_quality_mass_fit_is_not_an_observable(self):
        with tempfile.TemporaryDirectory() as tmp:
            rows = []
            for k in (0., .005, .01):
                states = [-1.] * 8 + [.8 + k] * 2 + [1. + k*k] * 2
                rows.append(' '.join(map(str, [k, *states])))
            (Path(tmp) / 'eigenvalues.dat').write_text('\n'.join(rows) + '\n')
            self.assertIsNone(grid.extract_effective_mass_fixed(tmp))

    def test_absorption_sweep_has_positive_measure(self):
        cfg = tomllib.loads(grid.S4_OPTICS_TEMPLATE.format(fdstep=51, fdorder=2))
        self.assertGreater(cfg['wave_vector']['max'], 0.)
        self.assertGreaterEqual(cfg['wave_vector']['nsteps'], 3)
        self.assertEqual(cfg['wave_vector']['nsteps'] % 2, 1)
        self.assertEqual(cfg['wave_vector']['mode'], 'kx')

    def test_absorption_energy_grid_resolves_the_observed_peak(self):
        cfg = tomllib.loads(grid.S4_OPTICS_TEMPLATE.format(fdstep=51, fdorder=2))
        optics = cfg['optics']
        # Same-eigenpair 300/1201/4801-point audit: 300 missed the n401 peak.
        # 4801 gives <=0.146 meV steps, without changing the edge/gate definition.
        self.assertLessEqual((optics['E_max']-optics['E_min'])/(optics['num_energy_points']-1), 0.000146)

    def test_gfactor_target_is_explicit_at_top_level(self):
        cfg = tomllib.loads(grid.S4_GF_TEMPLATE.format(fdstep=51, fdorder=2))
        self.assertEqual(cfg['which_band'], 0)
        self.assertEqual(cfg['band_idx'], 1)
        self.assertNotIn('which_band', cfg['material'][-1])


if __name__ == '__main__':
    unittest.main()
