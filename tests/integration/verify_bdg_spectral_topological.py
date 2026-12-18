#!/usr/bin/env python3
# COVERAGE: observable=bdg_ldos_topological geometry=wire material=InAs ctest=verification_bdg_spectral_topological
# COVERAGE: observable=bdg_spectral_function_topological geometry=wire material=InAs ctest=verification_bdg_spectral_topological
# COVERAGE: observable=bdg_nambu_ldos_topological geometry=wire material=InAs ctest=verification_bdg_spectral_topological
"""Generate diagnostic BdG LDOS, Nambu, and spectral plots.

The historical InAs/GaAs fixture and field are retained as numerical inputs.
These sampled artifacts do not establish a topological phase or Majorana mode;
without the complete physical evidence this verifier returns INCONCLUSIVE.

Args: <topologicalAnalysis_exe> <topological_wire_config>
"""
import os
import re
import sys
import subprocess
import tempfile
import tomllib
from pathlib import Path

# --- Plot generation (Issue 11 fix1) ---------------------------------------
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from verify_bdg_spectral import check_output

EXE = str(Path(sys.argv[1]).resolve())
CONFIG = Path(sys.argv[2])
OMP = "4"

# Physics knobs for the topological-regime regen (override at runtime
# so we do not modify any TOML on disk -- ADR 0002).
B_TOPO_TESLA = 5.6          # historical diagnostic field (T)
DELTA_0_EV = 0.0002         # matches wire_inas_gaas_bdg_topological.toml [bdg]
E_HALF_WINDOW_FACTORS = 5.0 # +/- 5*delta_0 around E=0 captures the in-gap mode
SPECTRAL_NE = 11            # E grid for the LDOS curve. Each E point runs
                            # a fresh PARDISO solve on the 16*N_bd BdG CSR
                            # (N_bd=169 sites -> 2704x2704); 11 points is the
                            # minimum that still resolves the MZM peak shape
                            # while keeping wall time manageable (~3 min).
# A(k,E) colormap is computed at a single kz=0 because
# `write_bdg_spectral` uses 'replace' status, so a multi-kz sweep
# would clobber earlier files (single-kz per kz_idx pass). The
# spectral plot is therefore A(kz=0, E) only; the k-axis is degenerate.
SPECTRAL_NK = 1


def run(text, tag, timeout=1800):
    # Keep prior artifacts intact and never treat them as a new execution.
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


def override_toml(text, B_T):
    """Apply Issue 11 fix1 runtime overrides (no new fields, ADR 0002)."""
    # Override [bdg] B_vec with a transverse B = 2*B_crit.
    text, count = re.subn(
        r"(\[bdg\][^\[]*?B_vec\s*=\s*)\[[^\]]*\]",
        lambda m: m.group(1) + f"[{B_T}, 0.0, 0.0]",
        text, count=1, flags=re.S,
    )
    if count != 1:
        raise ValueError('required [bdg] B_vec override not found')
    # Override [topology] mode = "bdq_spectral" (the spectral-mode
    # branch in main_topology that emits LDOS/Nambu/A(k,E)).
    text, count = re.subn(
        r'^(\[topology\][^\[]*?mode\s*=\s*)"[^\"]+"',
        lambda m: m.group(1) + '"bdq_spectral"',
        text, count=1, flags=re.M | re.S,
    )
    if count != 1:
        raise ValueError('required [topology] mode override not found')
    # Tight spectral window around E=0 (captures MZM peak + gap edges).
    half = E_HALF_WINDOW_FACTORS * DELTA_0_EV
    eta = DELTA_0_EV * 0.5

    spectral_overrides = [
        ("spectral_E_min", f"{-half:.6e}"),
        ("spectral_E_max", f"{half:.6e}"),
        ("spectral_nE",   f"{SPECTRAL_NE}"),
        ("spectral_eta",  f"{eta:.6e}"),
        ("spectral_k_min", "0.0"),
        ("spectral_k_max", "0.0"),
        ("spectral_nk",    f"{SPECTRAL_NK}"),
    ]
    header = re.search(r"^[ \t]*\[topology\][ \t]*(?:\#.*)?$", text, re.M)
    if not header:
        raise ValueError('required [topology] section not found')
    tail = text[header.end():]
    end = re.search(r"^[ \t]*\[", tail, re.M)
    boundary = header.end() + (end.start() if end else len(tail))
    body = text[header.end():boundary]
    for key, val in spectral_overrides:
        pattern = re.compile(rf"^[ \t]*{re.escape(key)}[ \t]*=[^\n]*", re.M)
        matches = list(pattern.finditer(body))
        if len(matches) > 1:
            raise ValueError(f'duplicate [topology] {key}')
        if matches:
            body = pattern.sub(f"{key} = {val}", body, count=1)
        else:
            body = body.rstrip('\n') + f"\n{key} = {val}\n"
    return text[:header.end()] + body + text[boundary:]


def _read_columns(path, count):
    rows = []
    with open(path) as stream:
        for line_no, line in enumerate(stream, 1):
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            parts = line.split()
            if len(parts) != count:
                raise ValueError(f'{path.name}:{line_no}: expected {count} columns')
            try:
                rows.append(tuple(float(x) for x in parts))
            except ValueError as exc:
                raise ValueError(f'{path.name}:{line_no}: invalid numeric value') from exc
    return rows


def read_3col(path):
    return _read_columns(path, 3)


def read_5col(path):
    return _read_columns(path, 5)


def validate_artifacts(ldos_rows, nambu_rows, spectral_rows):
    if min(len(ldos_rows), len(nambu_rows), len(spectral_rows)) < 3:
        raise ValueError('too few LDOS, Nambu or spectral rows')
    if not all(np.isfinite(np.asarray(rows)).all() for rows in (ldos_rows, nambu_rows, spectral_rows)):
        raise ValueError('LDOS, Nambu and spectral values must be finite')
    if not any(row[1] == 0.0 for row in ldos_rows):
        raise ValueError('LDOS grid must contain E=0')
    # Both writers serialize the same E_values array for the single-k slice.
    if len(ldos_rows) != len(spectral_rows) or any(
        ldos[1] != spectral[3] for ldos, spectral in zip(ldos_rows, spectral_rows)
    ):
        raise ValueError('LDOS and spectral energy grids must agree')
    if not any(row[2] != 0.0 for row in ldos_rows):
        raise ValueError('LDOS data are identically zero')
    if len(nambu_rows) % 2:
        raise ValueError('Nambu row count must be even')
    half = len(nambu_rows) // 2
    if not any(row[1] != 0.0 for row in nambu_rows[:half]) or not any(
        row[2] != 0.0 for row in nambu_rows[half:]
    ):
        raise ValueError('Nambu electron and hole weights must be nonzero')
    if any(row[4] < 0.0 for row in spectral_rows):
        raise ValueError('spectral function must be nonnegative')
    if not any(row[4] > 0.0 for row in spectral_rows):
        raise ValueError('spectral function is identically zero')


def nambu_block_difference(rows):
    values = np.asarray(rows, dtype=float)
    half = len(values) // 2
    return values[:half, 1] - values[half:, 2]


def main():
    config_text = CONFIG.read_text()
    text = override_toml(config_text, B_TOPO_TESLA)
    workdir = run(text, "bdq_spectral_topo")

    try:
        # Validate against the exact overrides sent to the solver.
        cfg = tomllib.loads(text)
        check_output(workdir / "output", cfg)
    except (OSError, ValueError, KeyError) as exc:
        print(f"FAIL: invalid spectral artifacts: {exc}")
        return 1

    ldos_path = workdir / "output" / "bdg_ldos.dat"
    nambu_path = workdir / "output" / "bdg_ldos_nambu.dat"
    spectral_path = workdir / "output" / "bdg_spectral.dat"

    for p in (ldos_path, nambu_path, spectral_path):
        if not p.exists() or p.stat().st_size == 0:
            print(f"FAIL: {p.name} missing or empty")
            sys.exit(1)

    try:
        ldos_rows = read_3col(ldos_path)
        nambu_rows = read_3col(nambu_path)
        spectral_rows = read_5col(spectral_path)
        validate_artifacts(ldos_rows, nambu_rows, spectral_rows)
        if any(row[1] != 0.0 for row in spectral_rows):
            raise ValueError('spectral rows do not match kz=0')
    except ValueError as exc:
        print(f"FAIL: invalid spectral artifacts: {exc}")
        return 1

    # --- Plots ----------------------------------------------------------
    out_dir = workdir / "plots"
    out_dir.mkdir(parents=True, exist_ok=True)
    eta = cfg["topology"]["spectral_eta"]
    step = ldos_rows[1][1] - ldos_rows[0][1]
    resolution = (f"Lorentzian η = {eta * 1e6:g} µeV   ·   Energy step = {step * 1e6:g} µeV"
                  "\nBroadening can merge two finite-energy peaks at zero.")
    plot_bdg_ldos_topo(ldos_rows, out_dir / "bdg_ldos_wire_topological.png", resolution)
    plot_bdg_ldos_nambu_topo(nambu_rows, out_dir / "bdg_ldos_nambu_wire_topological.png", resolution)
    plot_bdg_spectral_topo(spectral_rows, out_dir / "bdg_spectral_AkE_wire_topological.png", resolution)

    # Diagnostic values only: these samples do not establish a Majorana gate.
    E = np.array([r[1] for r in ldos_rows])
    L = np.array([r[2] for r in ldos_rows])
    idx_zero = int(np.argmin(np.abs(E)))
    peak_zero = float(L[idx_zero])
    far_mask = np.abs(E) > 0.0005  # 0.5 meV away from E=0
    peak_far = float(L[far_mask].max()) if far_mask.any() else 0.0
    # Nambu symmetry at the wire end (electron vs hole LDOS in their
    # respective halves -- the BdG CSR is Nambu-doubled so the file has
    # 16N rows total; rows 1..N/2 hold electron-block LDOS, rows
    # N/2+1..N hold hole-block LDOS, with zeros in the "wrong" half).
    r_arr = np.array([row[0] for row in nambu_rows])
    le_arr = np.array([row[1] for row in nambu_rows])
    lh_arr = np.array([row[2] for row in nambu_rows])
    Nhalf = len(r_arr) // 2
    le_e = le_arr[:Nhalf]   # electron block
    lh_h = lh_arr[Nhalf:]   # hole block
    symmetry_err = float(np.linalg.norm(le_e - lh_h) /
                         max(np.linalg.norm(le_e), 1e-30))
    print('INCONCLUSIVE: BdG spectral artifacts do not establish a Majorana certificate')
    print(f"  B = {B_TOPO_TESLA:.2f} T, grid reference = {DELTA_0_EV*1000:.2f} meV")
    print(f"  LDOS at E=0:       {peak_zero:.4e} (off-peak max: {peak_far:.4e})")
    print(f"  Nambu symmetry ||e - h||/||e|| = {symmetry_err:.3e}")
    return 2


def save_diagnostic(fig, out_path, resolution):
    fig.text(0.5, -0.02, resolution, ha="center", va="top", fontsize=9, color="#374151")
    fig.savefig(out_path, dpi=120, bbox_inches='tight')
    plt.close(fig)
    print(f"  wrote {out_path}")


def plot_bdg_ldos_topo(ldos_rows, out_path, resolution):
    """Plot sampled BdG LDOS without asserting a physical phase."""
    E = np.array([r[1] for r in ldos_rows])
    L = np.array([r[2] for r in ldos_rows])
    E_mev = E * 1000.0
    idx_zero = int(np.argmin(np.abs(E)))
    peak_zero = float(L[idx_zero])
    far_mask = np.abs(E_mev) > 0.2
    peak_far = float(L[far_mask].max()) if far_mask.any() else 0.0

    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(E_mev, L, 'o-', color='#d62728', linewidth=2,
            label='BdG LDOS (integrated over wire sites)')
    ax.axvline(0.0, color='black', linestyle=':', alpha=0.5)
    ax.axvspan(-float(DELTA_0_EV * 1000.0), float(DELTA_0_EV * 1000.0),
               color='gray', alpha=0.10, label=f'grid reference +/- {DELTA_0_EV*1000:.2f} meV')
    label_color = '#d62728' if peak_zero > peak_far else 'gray'
    ax.annotate(f'LDOS(E=0) = {peak_zero:.3e}\nOff-peak max = {peak_far:.3e}',
                xy=(0.0, peak_zero),
                xytext=(0.62, 0.68), textcoords="axes fraction",
                fontsize=9, color=label_color,
                arrowprops=dict(arrowstyle='->', color=label_color, alpha=0.6))
    ax.set_xlabel('E (meV)')
    ax.set_ylabel('LDOS (1/eV)')
    ax.set_title(
        'BdG LDOS -- InAs/GaAs core/shell, '
        f'B = {B_TOPO_TESLA:.1f} T'
    )
    ax.legend(loc='upper right', fontsize=8)
    ax.grid(True, alpha=0.3)
    save_diagnostic(fig, out_path, resolution)


def plot_bdg_ldos_nambu_topo(nambu_rows, out_path, resolution):
    """Plot Nambu-resolved LDOS and the aligned block difference."""
    r = np.array([row[0] for row in nambu_rows])
    le = np.array([row[1] for row in nambu_rows])
    lh = np.array([row[2] for row in nambu_rows])
    Nhalf = len(r) // 2  # BdG Nambu: rows 1..N are electron block

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8, 7),
                                    gridspec_kw={'height_ratios': [2, 1]})
    # Top: electron vs hole LDOS along the full wire (rows 1..N + N+1..2N).
    ax1.plot(r, le, '-', color='#1f77b4',
             label='LDOS_electron (Nambu rows 1..N)')
    ax1.plot(r, lh, '--', color='#ff7f0e',
             label='LDOS_hole (Nambu rows N+1..2N)')
    if Nhalf > 1:
        ax1.axvline(Nhalf + 0.5, color='black', linestyle=':', alpha=0.5,
                    label='electron/hole block boundary')
    if len(r) > 0:
        idx_max = int(np.argmax(le + lh))
        ax1.annotate(
            f'maximum sampled weight at row {r[idx_max]:.0f}',
            xy=(r[idx_max], le[idx_max]),
            xytext=(r[idx_max] + 0.05 * len(r),
                    max(le.max(), lh.max()) * 0.7),
            fontsize=9,
            arrowprops=dict(arrowstyle='->', color='gray', alpha=0.5))
    ax1.set_xlabel('row index r (BdG CSR row)')
    ax1.set_ylabel('LDOS at E=0 (1/eV)')
    ax1.set_title(
        'Nambu-resolved BdG LDOS at E=0 -- '
        f'InAs/GaAs wire, B = {B_TOPO_TESLA:.1f} T'
    )
    ax1.legend(loc='upper right', fontsize=8)
    ax1.grid(True, alpha=0.3)

    # Pair corresponding rows in the electron and hole Nambu blocks.
    res = nambu_block_difference(nambu_rows)
    ax2.plot(np.arange(1, Nhalf + 1), res, '-', color='#2ca02c', label='LDOS_e - LDOS_h')
    ax2.axhline(0.0, color='black', linestyle=':', alpha=0.5)
    ax2.set_xlabel('index within Nambu block')
    ax2.set_ylabel('e - h residual')
    ax2.set_title('electron - hole block difference (diagnostic)')
    ax2.legend(loc='upper right', fontsize=8)
    ax2.grid(True, alpha=0.3)

    fig.tight_layout()
    save_diagnostic(fig, out_path, resolution)


def plot_bdg_spectral_topo(spectral_rows, out_path, resolution):
    """Plot: BdG spectral function A(kz=0, E) on the topological wire.

    Single-kz slice (nK=1) so the k-axis is degenerate; we render a
    line plot of A vs E with the +/- delta_0 SC gap shaded.

    Columns: ik, k, iE, E, A(k,E)."""
    iE_arr = np.array([int(r[2]) for r in spectral_rows])
    E_arr = np.array([r[3] for r in spectral_rows])
    A_arr = np.array([r[4] for r in spectral_rows])
    E_mev = E_arr * 1000.0
    idx_zero = int(np.argmin(np.abs(E_arr)))
    a_zero = float(A_arr[idx_zero])
    far_mask = np.abs(E_mev) > 0.2
    a_edge = float(A_arr[far_mask].max()) if far_mask.any() else 0.0

    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(E_mev, A_arr, 'o-', color='#2ca02c', linewidth=2,
            label='A(kz=0, E)')
    ax.axvline(0.0, color='black', linestyle=':', alpha=0.5)
    ax.axvspan(-float(DELTA_0_EV * 1000.0), float(DELTA_0_EV * 1000.0),
               color='gray', alpha=0.10, label=f'grid reference +/- {DELTA_0_EV*1000:.2f} meV')
    ax.annotate(f'A(E=0) = {a_zero:.3e}\nOff-peak max = {a_edge:.3e}',
                xy=(0.0, a_zero),
                xytext=(0.62, 0.68), textcoords="axes fraction",
                fontsize=9, color='#2ca02c',
                arrowprops=dict(arrowstyle='->', color='#2ca02c', alpha=0.6))
    ax.set_xlabel('E (meV)')
    ax.set_ylabel('A(kz=0, E) (1/eV)')
    ax.set_title(
        'BdG spectral function A(kz=0, E) -- '
        f'InAs/GaAs wire, B = {B_TOPO_TESLA:.1f} T'
    )
    ax.legend(loc='upper right', fontsize=8)
    ax.grid(True, alpha=0.3)
    save_diagnostic(fig, out_path, resolution)


if __name__ == "__main__":
    sys.exit(main())
