#!/usr/bin/env python3
"""Exercise public sweep-population input failures in isolated processes."""
import subprocess
import sys
import tempfile
from pathlib import Path


def main():
    driver = str(Path(sys.argv[1]).resolve())
    cases = {
        'negative': 'nonnegative weights',
        'nonfinite': 'non-finite sweep',
        'shape': 'inconsistent retained sweep dimensions',
        'capacity': 'retained k-space state capacity',
        'temperature': 'positive finite temperature',
        'geometry': 'enabled QW gain configuration',
    }
    with tempfile.TemporaryDirectory(prefix='optical_population_guards_') as directory:
        for prefix in ('', 'wire_'):
            valid = subprocess.run([driver, prefix+'valid'], cwd=directory, capture_output=True, text=True, timeout=10)
            assert valid.returncode == 0 and 'population accepted' in valid.stdout, valid.stderr
            current = dict(cases)
            if prefix:
                current['geometry'] = 'enabled wire gain configuration'
                current.update(missing='positive finite temperature', nan_density='positive finite temperature')
            for mode, diagnostic in current.items():
                result = subprocess.run([driver, prefix+mode], cwd=directory, capture_output=True, text=True, timeout=10)
                assert result.returncode != 0, prefix+mode + ': invalid population accepted'
                assert diagnostic in result.stdout + result.stderr, result.stderr
                assert 'population accepted' not in result.stdout, 'failure marked population accepted'
    print('PASS: valid sweep accepted and fourteen invalid QW/wire population inputs rejected')


if __name__ == '__main__':
    main()
