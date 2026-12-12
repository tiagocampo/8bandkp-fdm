"""Preflight joint producer inputs without constructing any physical operator."""
from pathlib import Path
import os
import subprocess
import sys
import tempfile

exe = str(Path(sys.argv[1]).resolve())
base = ['100', '0.2', '--joint-gap=3', '10', '2', '1', '1', '2', '2', '1', '2', '0', '0.1']
cases = [
    (base[:3], 'joint mode requires 13 arguments', False),
    (base[:2] + ['--joint-gap=x'] + base[3:], 'global-gap budget', False),
    (base[:5] + ['2', '1'] + base[7:], 'invalid joint regions', False),
    (base[:-1] + ['0'], 'invalid joint eta', False),
    (base, 'joint mode requires provenance', False),
    (base, 'joint output already exists', True),
]
with tempfile.TemporaryDirectory(prefix='joint-cli-') as tmp:
    path = Path(tmp)
    for args, expected, existing in cases:
        env = {k: v for k, v in os.environ.items() if not k.startswith('FULL_WIRE_GAP_')}
        if existing:
            env['FULL_WIRE_GAP_PROVENANCE'] = 'a' * 64
            (path / 'full_wire_joint_gap_ldos.dat').write_text('sentinel\n')
        run = subprocess.run([exe, *args], cwd=path, env=env, capture_output=True, text=True, timeout=10)
        if run.returncode == 0 or expected not in run.stdout + run.stderr:
            raise AssertionError(f'{args}: {run.stdout}{run.stderr}')
        if existing and (path / 'full_wire_joint_gap_ldos.dat').read_text() != 'sentinel\n':
            raise AssertionError('existing output modified')
        if (path / 'full_wire_global_gap.dat').exists():
            raise AssertionError('preflight wrote a journal')
print('PASS joint CLI rejects invalid inputs before building or writing')
