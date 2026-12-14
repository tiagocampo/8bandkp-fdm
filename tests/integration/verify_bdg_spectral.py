#!/usr/bin/env python3
# COVERAGE: observable=bdg_ldos geometry=wire material=InAsW ctest=regression_bdq_spectral_wire_inasw
# COVERAGE: observable=bdg_spectral_function geometry=wire material=InAsW ctest=regression_bdq_spectral_wire_inasw
"""Check BdG spectral artifacts on the configured wire grid.

The GaAs fixture samples one momentum and the InAsW fixture samples three.
Default exit 2 denotes inconclusive physical evidence. With --artifacts-only
exit 0 means that all artifact checks succeeded.
"""
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import tomllib

EXE = str(Path(sys.argv[1]).resolve())
CONFIG = Path(sys.argv[2])


def run(text, directory):
    (directory / "input.toml").write_text(text)
    result = subprocess.run([EXE], cwd=directory, env=dict(os.environ, OMP_NUM_THREADS="4"),
                            capture_output=True, text=True, timeout=600)
    if result.returncode:
        raise ValueError(f"topologicalAnalysis exited {result.returncode}\n{result.stdout}\n{result.stderr}")
    return directory


def read_columns(path, count):
    rows = []
    for line_no, line in enumerate(path.read_text().splitlines(), 1):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) != count:
            raise ValueError(f'{path.name}:{line_no}: expected {count} columns')
        try:
            row = tuple(map(float, parts))
        except ValueError as exc:
            raise ValueError(f'{path.name}:{line_no}: invalid number') from exc
        if not all(map(math.isfinite, row)):
            raise ValueError(f'{path.name}:{line_no}: nonfinite value')
        rows.append(row)
    return rows


def configured_grids(cfg):
    """Mirror the spectral sampling order in main_topology.f90."""
    topo, bdg = cfg['topology'], cfg['bdg']
    kmin, kmax = topo.get('spectral_k_min', -0.1), topo.get('spectral_k_max', 0.1)
    nk = topo.get('spectral_nk', 100)
    if kmin < kmax:
        momenta = [kmin + i * (kmax - kmin) / max(nk - 1, 1) for i in range(nk)]
    else:
        momenta = [bdg.get('kz', 0.0)]
    emin, emax = topo.get('spectral_E_min', -0.05), topo.get('spectral_E_max', 0.05)
    ne = topo.get('spectral_nE', 200)
    if emin >= emax or ne <= 1:
        emax = max(50 * bdg.get('delta_0', 0.0), 0.01)
        emin, ne = -emax, 51
    de = (emax - emin) / (ne - 1)
    return momenta, [emin + i * de for i in range(ne)]


def matches_printed(actual, expected):
    # ES16.8 rounds to nine significant digits. Allow half a last place
    # plus binary rounding, including ties.
    if expected == 0:
        return actual == 0
    tolerance = 0.5 * 10.0 ** (math.floor(math.log10(abs(expected))) - 8)
    return abs(actual - expected) <= tolerance + 2 * math.ulp(expected)


def check_slice(output, suffix, kz, energies, dimension):
    ldos = read_columns(output / f'bdg_ldos{suffix}.dat', 3)
    nambu = read_columns(output / f'bdg_ldos_nambu{suffix}.dat', 3)
    spectral = read_columns(output / f'bdg_spectral{suffix}.dat', 5)
    if len(ldos) != len(energies) or len(spectral) != len(energies) or len(nambu) != dimension:
        raise ValueError(f'kz={kz}: expected {len(energies)} energies and {dimension} Nambu rows')
    for i, (index, electron, hole) in enumerate(nambu, 1):
        outside = hole if i <= dimension // 2 else electron
        if index != i or min(electron, hole) < 0 or outside != 0:
            raise ValueError(f'kz={kz}: invalid Nambu row {i}')
    total_zero = math.fsum(e + h for _, e, h in nambu)
    if total_zero <= 0:
        raise ValueError(f'kz={kz}: no Nambu weight')
    for i, (energy, local, spec) in enumerate(zip(energies, ldos, spectral, strict=True), 1):
        # Each file contains a single k slice. The LDOS is integrated over r.
        if (local[0] != 1 or spec[0] != 1 or spec[2] != i or local[1] != spec[3]
                or not matches_printed(spec[1], kz) or not matches_printed(spec[3], energy)):
            raise ValueError(f'kz={kz}: grid mismatch at energy index {i}')
        # The resolvent trace and Lorentzian eigenvalue sum represent the same
        # spectral density. Two ES16.8 values can each round by 5e-9 relative.
        if min(local[2], spec[4]) <= 0 or not math.isclose(local[2], spec[4], rel_tol=1e-8):
            raise ValueError(f'kz={kz}: invalid LDOS or spectral density at energy index {i}')
        if energy == 0 and not math.isclose(total_zero, local[2], rel_tol=1e-8):
            raise ValueError(f'kz={kz}: Nambu sum differs from zero-energy LDOS')


def check_output(output, cfg):
    momenta, energies = configured_grids(cfg)
    dimension = 16 * cfg['wire']['nx'] * cfg['wire']['ny']
    nk = len(momenta)
    runs = [path for path in output.glob('bdg_run_*') if path.is_dir()]
    if nk > 1:
        if len(runs) != 1 or (output / 'bdg_spectral_status.dat').exists():
            raise ValueError('missing or ambiguous BdG multi-k output')
        output = runs[0]
    elif runs:
        raise ValueError('unexpected BdG multi-k output')
    status = (output / 'bdg_spectral_status.dat').read_text().splitlines()
    if len(status) != nk + 2 or status[:2] != ['complete', f'nk = {nk}']:
        raise ValueError(f'expected a complete run with {nk} slices')
    for i, (line, expected) in enumerate(zip(status[2:], momenta, strict=True), 1):
        index, token = line.split()
        kz = float(token)
        # Status uses ES24.16, preserving all binary64 digits.
        if index != str(i) or not math.isfinite(kz) or kz != expected:
            raise ValueError(f'invalid momentum at slice {i}')
        check_slice(output, f'_k{i}' if nk > 1 else '', kz, energies, dimension)
    print(f'Checked {nk} slices, {len(energies)} energies and {dimension} Nambu rows per slice')


def main(*, artifacts_only=False):
    try:
        text = CONFIG.read_text()
        with tempfile.TemporaryDirectory(prefix='bdg-spectral-') as directory:
            workdir = run(text, Path(directory))
            check_output(workdir / 'output', tomllib.loads(text))
    except (OSError, ValueError, KeyError, subprocess.TimeoutExpired) as exc:
        print(f'FAIL: {exc}')
        return 1
    print('INCONCLUSIVE: BdG spectral samples do not establish a Majorana certificate')
    return 0 if artifacts_only else 2


if __name__ == "__main__":
    if sys.argv[3:] not in ([], ["--artifacts-only"]):
        sys.exit("Expected executable, configuration and optional --artifacts-only")
    sys.exit(main(artifacts_only=bool(sys.argv[3:])))
