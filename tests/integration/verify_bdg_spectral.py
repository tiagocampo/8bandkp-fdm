#!/usr/bin/env python3
# COVERAGE: observable=bdg_ldos geometry=wire material=InAsW
# COVERAGE: observable=bdg_spectral_function geometry=wire material=InAsW
"""Issue 06 / Unit U9: BdG LDOS + A(k,E) + Nambu-resolved LDOS verifier.

Runs `topologicalAnalysis` with `mode = bdq_spectral` and asserts that:
  1. All three output files exist (bdg_ldos.dat, bdg_ldos_nambu.dat,
     bdg_spectral.dat) and have non-empty content.
  2. bdg_spectral.dat shows non-negative A(k,E) (the spectral
     function is non-negative by construction).

These numerical samples do not establish a Majorana certificate; the
result remains inconclusive pending the complete physical verification.

Args: <topologicalAnalysis_exe> <config_file>
"""
import os
import math
import re
import sys
import subprocess
import tempfile
from pathlib import Path

# --- Plot generation (Issue 11) -------------------------------------------
import matplotlib
matplotlib.use('Agg')  # headless; no display required
import matplotlib.pyplot as plt
import numpy as np

EXE = str(Path(sys.argv[1]).resolve())
CONFIG = Path(sys.argv[2])
OMP = "4"


def run(text, tag, timeout=600):
    d = Path(tempfile.mkdtemp(prefix=f"run_{tag}_", dir=Path.cwd()))
    (d / "input.toml").write_text(text)
    env = dict(os.environ, OMP_NUM_THREADS=OMP)
    p = subprocess.run([EXE], cwd=d, env=env, capture_output=True,
                       text=True, timeout=timeout)
    (d / "run.log").write_text(p.stdout + "\n--STDERR--\n" + p.stderr)
    if p.returncode != 0:
        print(f"FAIL: topologicalAnalysis exited {p.returncode} for {tag}")
        print(p.stdout)
        print(p.stderr)
        sys.exit(1)
    return d


def read_2col(path):
    rows = []
    for line in path.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) >= 2:
            try:
                rows.append((float(parts[0]), float(parts[1])))
            except ValueError:
                pass
    return rows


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
        if not np.isfinite(row).all():
            raise ValueError(f'{path.name}:{line_no}: nonfinite value')
        rows.append(row)
    return rows


def read_multik_output(output_dir):
    """Validate an explicitly selected multi-k run; samples are not a certificate."""
    output_dir = Path(output_dir)
    status = (output_dir / 'bdg_spectral_status.dat').read_text().splitlines()
    if len(status) < 2 or status[0] != 'complete':
        raise ValueError('expected completed multi-k status')
    match = re.fullmatch(r'nk = ([0-9]+)', status[1])
    if not match:
        raise ValueError('invalid k count')
    nk = int(match.group(1))
    if nk < 2 or len(status) != nk + 2:
        raise ValueError('invalid multi-k status length')
    energy_grid = None
    for i, line in enumerate(status[2:], 1):
        parts = line.split()
        if len(parts) != 2 or parts[0] != str(i):
            raise ValueError('invalid k index')
        kz = float(parts[1])
        if not math.isfinite(kz):
            raise ValueError('nonfinite k')
        tolerance = 0.0 if kz == 0.0 else 0.5 * 10.0 ** (math.floor(math.log10(abs(kz))) - 8) + 2 * math.ulp(kz)
        ldos = read_columns(output_dir / f'bdg_ldos_k{i}.dat', 3)
        nambu = read_columns(output_dir / f'bdg_ldos_nambu_k{i}.dat', 3)
        spectral = read_columns(output_dir / f'bdg_spectral_k{i}.dat', 5)
        if len(ldos) < 3 or len(nambu) < 3 or len(ldos) != len(spectral):
            raise ValueError('missing or incomplete slice')
        if any(a[1] != b[3] or abs(b[1] - kz) > tolerance or b[4] < 0 for a, b in zip(ldos, spectral)):
            raise ValueError('slice energy, k or spectral values invalid')
        energies = tuple(row[1] for row in ldos)
        if energy_grid is not None and energies != energy_grid:
            raise ValueError('energy grids differ between slices')
        energy_grid = energies
    return nk


def main():
    config_text = CONFIG.read_text()
    workdir = run(config_text, "bdq_spectral")

    # run() starts in a new private directory and rejects a failed process.
    output = workdir / 'output'
    multi_runs = [path for path in output.glob('bdg_run_*') if path.is_dir()]
    if multi_runs:
        if len(multi_runs) != 1 or (output / 'bdg_spectral_status.dat').exists():
            print('FAIL: ambiguous BdG multi-k output')
            return 1
        try:
            count = read_multik_output(multi_runs[0])
        except (OSError, ValueError) as exc:
            print(f'FAIL: invalid BdG multi-k output: {exc}')
            return 1
        print(f'INCONCLUSIVE: {count} BdG spectral slices do not establish a Majorana certificate')
        return 2

    try:
        status = (workdir / 'output' / 'bdg_spectral_status.dat').read_text().splitlines()
        if len(status) != 3 or status[0] != 'complete' or status[1] != 'nk = 1':
            raise ValueError('expected a completed single-k run')
        index, kz = status[2].split()
        if index != '1' or not np.isfinite(float(kz)):
            raise ValueError('invalid k provenance')
    except (OSError, ValueError) as exc:
        print(f'FAIL: invalid BdG execution status: {exc}')
        return 1

    # 1. All three output files exist and have valid content
    ldos_path = workdir / "output" / "bdg_ldos.dat"
    nambu_path = workdir / "output" / "bdg_ldos_nambu.dat"
    spectral_path = workdir / "output" / "bdg_spectral.dat"

    for p in (ldos_path, nambu_path, spectral_path):
        if not p.exists() or p.stat().st_size == 0:
            print(f"FAIL: {p.name} missing or empty")
            sys.exit(1)

    try:
        ldos_rows = read_columns(ldos_path, 3)
        nambu_rows = read_columns(nambu_path, 3)
        spectral_rows = read_columns(spectral_path, 5)
        # ES16.8 rounds to nine significant digits; allow half its last
        # decimal place plus binary rounding, including ties.
        kz_value = float(kz)
        kz_tolerance = 0.0 if kz_value == 0.0 else (
            0.5 * 10.0 ** (math.floor(math.log10(abs(kz_value))) - 8)
            + 2 * math.ulp(kz_value)
        )
        if len(ldos_rows) != len(spectral_rows) or any(
            ldos[1] != spectral[3] or abs(spectral[1] - kz_value) > kz_tolerance
            for ldos, spectral in zip(ldos_rows, spectral_rows)
        ):
            raise ValueError('LDOS/spectral energy or kz grid mismatch')
    except (OSError, ValueError) as exc:
        print(f'FAIL: invalid spectral artifacts: {exc}')
        return 1
    if len(ldos_rows) < 3:
        print(f"FAIL: bdg_ldos.dat has too few rows ({len(ldos_rows)})")
        sys.exit(1)

    if len(nambu_rows) < 3:
        print(f"FAIL: bdg_ldos_nambu.dat has too few rows ({len(nambu_rows)})")
        sys.exit(1)

    if len(spectral_rows) < 3:
        print(f"FAIL: bdg_spectral.dat has too few rows ({len(spectral_rows)})")
        sys.exit(1)

    # Diagnostic only: rows are (index, energy, integrated LDOS).
    peak_zero = 0.0
    ldos_at_zero = [v for (_, e, v) in ldos_rows if abs(e) < 0.01]
    if ldos_at_zero:
        peak_zero = max(ldos_at_zero)
    # 3. bdg_spectral.dat: A(k,E) must be non-negative everywhere.
    for r in spectral_rows:
        if r[4] < 0.0:
            print(f"FAIL: A(k,E) < 0 at row {r}")
            sys.exit(1)

    print('INCONCLUSIVE: BdG spectral samples do not establish a Majorana certificate')
    print(f"  bdg_ldos.dat:        {len(ldos_rows)} rows, max LDOS for |E| < 0.01 eV = {peak_zero:.4e}")
    print(f"  bdg_ldos_nambu.dat:  {len(nambu_rows)} rows")
    print(f"  bdg_spectral.dat:    {len(spectral_rows)} rows, max A={max(r[4] for r in spectral_rows):.4e}")

    # Legacy plots make unverified Majorana/topological claims and use a
    # shared fixed path, so they are not emitted by this diagnostic.
    return 2


def plot_bdg_ldos(ldos_rows, peak_zero, out_path):
    """Plot 2: BdG LDOS zero-bias peak (topological regime)."""
    # Re-read the LDOS file directly: format is (r, E, LDOS). The
    # verifier's read_2col strips the LDOS column, so we re-parse the
    # 3-column source for the plot.
    # Use the file path reconstructed from out_path's parent + filename
    ldos_path = Path("run_bdq_spectral/output/bdg_ldos.dat")
    E = []
    ldos = []
    if ldos_path.exists():
        for line in open(ldos_path):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) >= 3:
                try:
                    E.append(float(parts[1]))
                    ldos.append(float(parts[2]))
                except ValueError:
                    pass
    E = np.array(E)
    ldos = np.array(ldos)
    if E.size == 0:
        # Fall back to verifier's (incomplete) rows
        E = np.array([r[0] for r in ldos_rows])
        ldos = np.array([r[1] for r in ldos_rows])
    # Convert to meV
    E_mev = E * 1000.0
    peak_zero_actual = float(ldos[np.argmin(np.abs(E))]) if ldos.size else 0.0
    peak_far_actual = float(np.max(ldos[np.abs(E_mev) > 5.0])) if (np.abs(E_mev) > 5.0).any() else 0.0
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(E_mev, ldos, '-', color='#d62728',
            label='BdG LDOS at wire end (topological regime)')
    ax.axvline(0.0, color='black', linestyle=':', alpha=0.5)
    label = 'zero-bias peak' if peak_zero_actual > peak_far_actual else 'flat at E=0 (no MZM)'
    color = '#d62728' if peak_zero_actual > peak_far_actual else 'gray'
    ax.annotate(f'{label}\nLDOS(E=0) = {peak_zero_actual:.3e}',
                xy=(0.0, peak_zero_actual),
                xytext=(15.0, peak_zero_actual * 1.05),
                fontsize=9, color=color,
                arrowprops=dict(arrowstyle='->', color=color, alpha=0.6))
    ax.set_xlabel('E (meV)')
    ax.set_ylabel('LDOS (1/eV)')
    ax.set_title('BdG LDOS at wire end (Issue 06, bdq_spectral)')
    ax.legend(loc='upper right')
    ax.grid(True, alpha=0.3)
    fig.savefig(out_path, dpi=120, bbox_inches='tight')
    plt.close(fig)
    print(f"  wrote {out_path}")


def plot_bdg_ldos_nambu(nambu_rows, out_path):
    """Plot 3: Nambu-resolved BdG LDOS (electron vs hole sector)."""
    r = np.array([row[0] for row in nambu_rows])
    ldos_e = np.array([row[1] for row in nambu_rows])
    ldos_h = np.array([row[2] for row in nambu_rows])
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(r, ldos_e, '-', color='#1f77b4', label='LDOS_electron (Nambu row)')
    ax.plot(r, ldos_h, '--', color='#ff7f0e', label='LDOS_hole (Nambu row)')
    # Annotation: MZM at the edge has equal electron/hole weight
    if len(r) > 0:
        idx_max = int(np.argmax(ldos_e + ldos_h))
        ax.annotate('MZM: electron = hole weight',
                    xy=(r[idx_max], ldos_e[idx_max]),
                    xytext=(r[idx_max] + 0.4, max(ldos_e.max(), ldos_h.max()) * 0.85),
                    fontsize=9,
                    arrowprops=dict(arrowstyle='->', color='gray', alpha=0.5))
    ax.set_xlabel('site index r')
    ax.set_ylabel('LDOS at E=0 (1/eV)')
    ax.set_title('Nambu-resolved BdG LDOS at E=0 (Issue 06, bdq_spectral)')
    ax.legend(loc='upper right')
    ax.grid(True, alpha=0.3)
    fig.savefig(out_path, dpi=120, bbox_inches='tight')
    plt.close(fig)
    print(f"  wrote {out_path}")


def plot_bdg_spectral(spectral_rows, out_path):
    """Plot 4: BdG spectral function A(kz, E) — 2D heatmap."""
    # Format: ik, k, iE, E, A
    ik_arr = np.array([int(r[0]) for r in spectral_rows])
    k_arr = np.array([r[1] for r in spectral_rows])
    iE_arr = np.array([int(r[2]) for r in spectral_rows])
    E_arr = np.array([r[3] for r in spectral_rows])
    A_arr = np.array([r[4] for r in spectral_rows])
    nk = int(ik_arr.max())
    nE = int(iE_arr.max())
    A = A_arr.reshape(nk, nE)
    K = k_arr.reshape(nk, nE)[:, 0]   # kz unique
    E = E_arr.reshape(nk, nE)[0, :]   # E unique
    fig, ax = plt.subplots(figsize=(8, 5))
    im = ax.pcolormesh(K, E * 1000.0, A.T, shading='auto', cmap='viridis')
    ax.set_xlabel('kz (1/Å)')
    ax.set_ylabel('E (meV)')
    ax.set_title('BdG spectral function A(kz, E) (Issue 06, bdq_spectral)')
    ax.axhline(0.0, color='red', linestyle='--', alpha=0.4, label='E=0')
    fig.colorbar(im, ax=ax, label='A(kz, E) (1/eV)')
    ax.legend(loc='upper right')
    fig.savefig(out_path, dpi=120, bbox_inches='tight')
    plt.close(fig)
    print(f"  wrote {out_path}")


if __name__ == "__main__":
    sys.exit(main())
