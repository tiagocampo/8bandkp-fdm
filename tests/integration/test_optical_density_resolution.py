#!/usr/bin/env python3
"""Unresolved or unsupported QW sheet populations fail before spectra."""
import sys
import tempfile
from pathlib import Path

from star_helpers import run_executable_capture
from verify_qw_optics_dense_feast import QW_DENSE, SPECTRA_FILES


def main():
    build = Path(sys.argv[1]).resolve()
    base = QW_DENSE.replace('nsteps = 21', 'nsteps = 3').replace('max = 0.1', 'max = 0.02')
    cases = [
        ('resolution', base.replace('temperature = 300.0', 'temperature = 1.0e-20')
                          .replace('gain_carrier_density = 3.0e12', 'gain_carrier_density = 3.6e-10'),
         'floating-point energy resolution'),
        ('capacity', base, 'retained k-space state capacity'),
        ('zero_measure', base.replace('max = 0.02', 'max = 0.0'), 'positive k-space measure'),
    ]
    for label, config, diagnostic in cases:
        with tempfile.TemporaryDirectory(prefix='optical_density_' + label + '_') as directory:
            work = Path(directory)
            source = work / 'input.toml'
            source.write_text(config)
            result, output = run_executable_capture(str(build / 'src/opticalProperties'), str(source), str(work), timeout=30)
            assert result.returncode != 0, label + ': unsupported density was accepted'
            assert diagnostic in result.stderr + result.stdout, result.stderr
            assert not any((Path(output) / name).exists() for name in SPECTRA_FILES), 'failed inversion published spectra'
        print('PASS: ' + label + ' rejected before publishing spectra')



if __name__ == '__main__':
    main()
