#!/usr/bin/env python3
"""Compare two bounded synthetic LDOS runs; report time, RSS, and error."""
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

exe = str(Path(sys.argv[1]).resolve())
env = dict(os.environ, OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
results = []
for batch in (1, 16):
    with tempfile.TemporaryFile(mode='w+') as out, tempfile.TemporaryFile(mode='w+') as err:
        proc = subprocess.Popen(['timeout', '30s', exe, str(batch)], env=env, stdout=out, stderr=err, text=True)
        _, status, usage = os.wait4(proc.pid, 0)
        if os.waitstatus_to_exitcode(status) != 0:
            err.seek(0)
            raise RuntimeError(err.read())
        out.seek(0)
        lines = out.read().splitlines()
    values = [float(value) for value in lines[1:]]
    if len(values) != 1024 or not all(map(math.isfinite, values)):
        raise ValueError('invalid benchmark output')
    print(f'batch={batch} {lines[0]} rss_kib={usage.ru_maxrss}')
    results.append(values)
error = max(abs(a-b) for a, b in zip(*results))
print(f'max_absolute_difference={error:.17g}')
if error > 1e-10:
    raise SystemExit('batched and unbatched results differ')
