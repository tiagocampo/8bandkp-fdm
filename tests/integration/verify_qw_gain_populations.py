#!/usr/bin/env python3
"""Reconstruct the retained radial QW carrier densities from saved eigenvalues.

This checks state counting and occupations, not angular/cutoff convergence or
absolute optical normalization.
"""
import math
import sys
from pathlib import Path

import numpy as np


KB_EV = 8.617333262e-5


def verify_population_sweep(path, geometry="qw"):
    path = Path(path)
    metadata = {}
    for line in path.read_text().splitlines():
        if line.startswith('# ') and '=' in line:
            key, value = line[2:].split('=', 1)
            if key.strip() in metadata:
                raise ValueError('duplicate population metadata')
            metadata[key.strip()] = value.strip()
    scopes = {'qw': 'retained_radial_QW_sweep', 'wire': 'retained_signed_wire_sweep'}
    if geometry not in scopes or metadata.get('scope') != scopes[geometry] or metadata.get('continuum_density_certified') != 'F':
        raise ValueError('population scope must remain the retained radial sweep')
    nvb, ncb = int(metadata['num_vb']), int(metadata['num_cb'])
    temperature = float(metadata['temperature_K'])
    density_unit = 'cm2' if geometry == 'qw' else 'cm1'
    conversion = 1e-16 if geometry == 'qw' else 1e-8
    target_key = 'target_' + density_unit
    target = float(metadata[target_key]) * conversion
    mu_e, mu_h = float(metadata['mu_e_eV']), float(metadata['mu_h_eV'])
    if min(nvb, ncb) < 1 or min(temperature, target) <= 0 or not all(map(math.isfinite, (temperature, target, mu_e, mu_h))):
        raise ValueError('invalid population metadata')
    rows = np.loadtxt(path, ndmin=2)
    if rows.shape[1] != 3 + nvb + ncb or rows.shape[0] < 3 or rows.shape[0] % 2 != 1 or not np.isfinite(rows).all():
        raise ValueError('invalid population row dimensions or values')
    if not np.array_equal(rows[:, 0], np.arange(1, len(rows) + 1)):
        raise ValueError('missing population k-point')
    k, weights = rows[:, 1], rows[:, 2]
    if not np.all(np.diff(k) > 0) or (geometry == 'qw' and k[0] != 0.0) or (geometry == 'wire' and (k[0] >= 0 or abs(k[0]+k[-1]) > 1e-12*k[-1])):
        raise ValueError('invalid radial population grid')
    step = (k[-1]-k[0]) / (len(k) - 1)
    if np.max(np.abs(k - (k[0] + np.arange(len(k)) * step))) > 1e-12 * k[-1]:
        raise ValueError('nonuniform population grid')
    factors = np.full(len(k), 2.0)
    factors[1::2] = 4.0
    factors[0] = factors[-1] = 1.0
    expected_weights = factors * step / 3 / (2 * math.pi)
    if geometry == 'qw': expected_weights = expected_weights*k
    if np.max(np.abs(weights - expected_weights)) > 1e-12 * max(expected_weights):
        raise ValueError('population phase-space weights differ from declared geometry')

    def occupation(energies, mu):
        x = (energies - mu) / (KB_EV * temperature)
        tail = np.exp(-np.abs(x))
        return np.where(x >= 0, tail / (1 + tail), 1 / (1 + tail))

    conduction = rows[:, 3 + nvb:]
    valence = rows[:, 3:3 + nvb]
    electron = float(np.sum(weights[:, None] * occupation(conduction, mu_e)))
    hole = float(np.sum(weights[:, None] * occupation(-valence, -mu_h)))
    residuals = [abs(electron / target - 1), abs(hole / target - 1)]
    if max(residuals) > 2e-10:
        raise ValueError(f'reconstructed electron/hole carrier density residuals {residuals}')
    return {'electron_'+density_unit: electron / conversion, 'hole_'+density_unit: hole / conversion,
            'relative_residuals': residuals, 'mu_e_eV': mu_e, 'mu_h_eV': mu_h,
            'k_points': len(k), 'kmax_Angstrom_inv': float(k[-1]),
            'scope': metadata['scope'], 'continuum_density_certified': False,
            target_key: float(metadata[target_key]), 'temperature_K': temperature, 'num_vb': nvb, 'num_cb': ncb}


if __name__ == '__main__':
    print(verify_population_sweep(sys.argv[1]))
