"""One new fixed-length FD2 point per invocation; no convergence/Majorana certificate."""
from pathlib import Path
import argparse
from fractions import Fraction
import hashlib
import json
import math
import os
import subprocess
import tempfile
import time


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def atomic_json(path, value):
    temporary = path.with_suffix(path.suffix + '.tmp')
    temporary.write_text(json.dumps(value, indent=2) + '\n')
    temporary.replace(path)


def probe_contacts(n, probes):
    if probes is None:
        return [1, (n+1)//2, n]
    fractions = [Fraction(value) for value in probes]
    if len(fractions) != 3 or fractions != sorted(set(fractions)) or any(not 0 < x < 1 for x in fractions):
        raise ValueError('three increasing distinct probe fractions inside (0,1) required')
    nodes = [value*(n+1) for value in fractions]
    if any(value.denominator != 1 for value in nodes):
        raise ValueError('probe fractions must align exactly with every mesh node')
    return [int(value) for value in nodes]


def parse_point(path, n, length, alpha, energy, eta, contacts=None):
    lines = [line.split() for line in path.read_text().splitlines() if not line.startswith('#')]
    if len(lines) != 5 or len(lines[0]) != 6:
        raise ValueError('invalid point payload')
    parameters = list(map(float, lines[0]))
    expected = [n, length, length/(n+1), alpha, energy, eta]
    if not all(math.isfinite(x) and math.isclose(x, y, rel_tol=1e-13, abs_tol=1e-14)
               for x, y in zip(parameters, expected)):
        raise ValueError('point geometry/parameters mismatch')
    contacts = contacts if contacts is not None else [1, (n+1)//2, n]
    if any(len(line) != 2 for line in lines[1:4]) or [int(line[0]) for line in lines[1:4]] != contacts:
        raise ValueError('point contact mismatch')
    traces = [float(line[1]) for line in lines[1:4]]
    if len(lines[4]) != 1:
        raise ValueError('invalid residual payload')
    residual = float(lines[4][0])
    if not all(math.isfinite(x) and x >= 0 for x in traces) or not math.isfinite(residual) or not 0 <= residual <= 1e-10:
        raise ValueError('invalid numerical result')
    return dict(sites=n, pitch_A=expected[2], contacts=contacts,
                positions_A=[j*expected[2] for j in contacts], electron_trace_per_eV=traces,
                normalization='per cell, no length/volume division', local_inverse_residual=residual)


def run_next(exe, config, directory, sites, length, alpha, energy, eta, timeout, probes=None):
    exe, config, root = Path(exe).resolve(), Path(config).resolve(), Path(directory).resolve()
    if not sites or sites != sorted(set(sites)) or any(n < 3 or n % 2 == 0 for n in sites):
        raise ValueError('sites must be increasing unique odd integers >=3 (fixed midpoint)')
    if not all(math.isfinite(x) for x in (length, alpha, energy, eta, timeout)) or length <= 0 or alpha < 0 or eta <= 0 or timeout <= 0:
        raise ValueError('invalid job parameters')
    for n in sites:
        probe_contacts(n, probes)
    plan = dict(schema=1, executable_sha256=digest(exe), config_sha256=digest(config), sites=sites,
                length_A=length, alpha_eVA=alpha, energy_eV=energy, eta_eV=eta,
                boundary='nodal Dirichlet FD2', threads=1)
    if probes is not None:
        plan['probe_fractions'] = [str(Fraction(value)) for value in probes]
    root.mkdir(parents=True, exist_ok=True)
    lock = root / 'running.lock'
    descriptor = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o600)
    os.close(descriptor)
    try:
        manifest = root / 'job.json'
        state = json.loads(manifest.read_text()) if manifest.exists() else dict(plan=plan, points=[])
        if state['plan'] != plan:
            raise ValueError('job inputs changed; preserve this job and use a new directory')
        for point in state['points']:
            payload = root / point['directory'] / 'point.dat'
            if digest(payload) != point['payload_sha256']:
                raise ValueError('saved point changed')
            parsed = parse_point(payload, point['result']['sites'], length, alpha, energy, eta,
                                 probe_contacts(point['result']['sites'], probes))
            if parsed != point['result']:
                raise ValueError('saved point metadata changed')
        completed = [point['result']['sites'] for point in state['points']]
        if completed != sites[:len(completed)]:
            raise ValueError('saved point sequence is inconsistent')
        if len(completed) == len(sites):
            return state
        atomic_json(manifest, state)
        n = sites[len(completed)]
        work = Path(tempfile.mkdtemp(prefix=f'n{n}-', dir=root))
        (work/'input.toml').write_bytes(config.read_bytes())
        if digest(work/'input.toml') != plan['config_sha256']:
            raise ValueError('configuration changed while staging')
        args = [str(n), str(length), str(alpha), str(energy), str(eta), *map(str, probe_contacts(n, probes))]
        started = time.monotonic()
        try:
            run = subprocess.run([str(exe), *args], cwd=work, capture_output=True, text=True, timeout=timeout,
                                 env=dict(os.environ, OMP_NUM_THREADS='1', MKL_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1'))
        except subprocess.TimeoutExpired as exc:
            output = ''.join(x.decode(errors='replace') if isinstance(x, bytes) else x or ''
                             for x in (exc.stdout, exc.stderr))
            (work/'native.log').write_text(output + '\npoint timeout\n')
            raise RuntimeError(f'point timed out: {work}') from exc
        elapsed = time.monotonic() - started
        if digest(exe) != plan['executable_sha256']:
            raise ValueError('executable changed during point execution')
        (work/'native.log').write_text(run.stdout + run.stderr)
        if run.returncode:
            raise RuntimeError(f'point failed: {work}')
        result = parse_point(work/'point.dat', n, length, alpha, energy, eta, probe_contacts(n, probes))
        state['points'].append(dict(directory=work.name, payload_sha256=digest(work/'point.dat'),
                                    elapsed_seconds=elapsed, result=result))
        atomic_json(manifest, state)
        return state
    finally:
        lock.unlink()


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('exe', 'config', 'directory'):
        p.add_argument('--'+name, required=True)
    p.add_argument('--probes', nargs=3, help='exact fractions of L, e.g. 1/4 1/2 3/4; all meshes must align')
    p.add_argument('--sites', type=int, nargs='+', required=True)
    for name in ('length', 'alpha', 'energy', 'eta', 'timeout'):
        p.add_argument('--'+name, type=float, required=True)
    print(json.dumps(run_next(**vars(p.parse_args())), indent=2))
