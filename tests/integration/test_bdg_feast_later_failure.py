"""A failed later FEAST slice must not publish a partial BdG phase map."""
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

executable, compiler, interceptor, fixture = (Path(x).resolve() for x in sys.argv[1:])
with tempfile.TemporaryDirectory(prefix='bdg-feast-later-failure-') as tmp:
    root = Path(tmp)
    library = root / 'inject.so'
    subprocess.run([str(compiler), '-fPIC', '-shared', str(interceptor), '-ldl', '-o', str(library)], check=True)
    (root / 'input.toml').write_bytes(fixture.read_bytes())
    output = root / 'output'
    output.mkdir()
    phase_map = output / 'z2_phase_diagram.dat'
    sentinel = b'previous map must remain untouched\n'
    phase_map.write_bytes(sentinel)
    env = dict(os.environ, OMP_NUM_THREADS='1', MKL_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
               LD_PRELOAD=str(library))
    run = subprocess.run([str(executable)], cwd=root, env=env, capture_output=True, text=True, timeout=30)
    first = re.search(r'FIRST_FEAST info=0 states=(\d+)', run.stderr)
    if first is None or int(first.group(1)) < 1:
        raise AssertionError('first FEAST solve did not produce states:\n' + run.stdout + run.stderr)
    if 'INJECTED_FEAST_SECOND n=144' not in run.stderr:
        raise AssertionError('second-slice injection was not reached:\n' + run.stdout + run.stderr)
    if run.returncode == 0 or not re.search(r'incomplete FEAST result at k index\s+2', run.stdout):
        raise AssertionError('missing second-slice rejection:\n' + run.stdout + run.stderr)
    if phase_map.read_bytes() != sentinel:
        raise AssertionError('existing phase map was replaced')
    new_data = [p for p in output.glob('*.dat') if p != phase_map]
    if new_data:
        raise AssertionError(f'unexpected data published: {new_data}')
    print('PASS: second FEAST failure rejects sweep and preserves prior phase map')
