#!/usr/bin/env python3
# COVERAGE: observable=minigap geometry=wire material=InAs ref=topological_transition
"""Wire BdG sampled gap regression and rejection of auto-window fallback.

At the configured chemical potential, the historical shape check requires
gap(2.8 T) < 0.5 * gap(0 T) and gap(5 T) > gap(2.8 T). These three samples
cannot establish a critical field or a topological invariant.

Part 2 (fallback removal, U8): a mu-in-gap run (mu=0.0) must NOT use the
Gershgorin auto-window retry (run_bdg_wire no longer falls back).

OMP thread cap: the OMP=4 setting is enforced via the OMP_NUM_THREADS
env override in run(). For ctest -jN runs, set
OMP_NUM_THREADS=$(( $(nproc)/N )) at the ctest invocation level
per CLAUDE.md ctest gotcha. Without this, ctest -jN spawns N parallel
FEAST solvers each using 4 threads = 4N total, which can exceed nproc
and cause spurious timeouts.

Args: <topologicalAnalysis_exe> <config_file>
"""
import os
import re
import sys
import subprocess
import tomllib
from pathlib import Path

# --- Plot generation (Issue 11) -------------------------------------------
import matplotlib
matplotlib.use('Agg')  # headless; no display required
import matplotlib.pyplot as plt


EXE = str(Path(sys.argv[1]).resolve())
CONFIG = Path(sys.argv[2])
OMP = "4"
RE_GAP = re.compile(r"Min gap:\s+([-\d.eE+]+)")


def run(text, tag, timeout=900):
    d = Path(f"run_{tag}")
    d.mkdir(parents=True, exist_ok=True)
    (d / "input.toml").write_text(text)
    env = dict(os.environ, OMP_NUM_THREADS=OMP)
    p = subprocess.run([EXE], cwd=d, env=env, capture_output=True,
                       text=True, timeout=timeout)
    (d / "run.log").write_text(p.stdout + "\n--STDERR--\n" + p.stderr)
    return p


def minigap(stdout):
    m = RE_GAP.search(stdout)
    return float(m.group(1)) if m else None


def cfg_with(bx, mu=None):
    t = CONFIG.read_text()
    t = re.sub(r"B_vec\s*=\s*\[[-\d.,\s]+\]",
               f"B_vec = [{bx}, 0.0, 0.0]", t, count=1)
    if mu is not None:
        t = re.sub(r"^mu\s*=\s*[-\d.eE+]+\s*$",
                   f"mu = {mu}", t, count=1, flags=re.MULTILINE)
    return t


def check_sampled_gap():
    mu = tomllib.loads(CONFIG.read_text())["bdg"]["mu"]
    gaps = {}
    for bx in (0.0, 2.8, 5.0):
        p = run(cfg_with(bx), f"bx{bx}")
        if p.returncode != 0:
            print(f"FAIL: Bx={bx} exited {p.returncode}")
            return 1
        g = minigap(p.stdout)
        if g is None or g < 0:
            print(f"FAIL: no minigap at Bx={bx} (got {g})")
            return 1
        gaps[bx] = g
    print("minigap(meV): " + "  ".join(
        f"Bx={b}:{gaps[b]*1000:.3f}" for b in sorted(gaps)))
    out_dir = Path("output")
    out_dir.mkdir(parents=True, exist_ok=True)
    plot_wire_minigap(gaps, mu, out_dir / "wire_bdg_minigap_curve.png")
    g0, gc, g5 = gaps[0.0], gaps[2.8], gaps[5.0]
    if not (gc < 0.5 * g0 and g5 > gc):
        print(f"FAIL: sampled gap fails the suppression and recovery check "
              f"(g0={g0*1000:.3f} gc={gc*1000:.3f} g5={g5*1000:.3f} meV)")
        return 1
    print(f"PASS: sampled gap suppression and recovery "
          f"(g0={g0*1000:.3f} >= gc={gc*1000:.3f} <= g5={g5*1000:.3f} meV)")
    return 0


def check_empty_window():
    p = run(cfg_with(0.0, mu=0.0), "mu_gap")
    if p.returncode <= 0 or not re.search(
        r"run_bdg_wire: incomplete FEAST spectrum; nev_found=\s*0\s+m0=\s*\d+\s+info=\s*1\b",
        p.stdout,
    ):
        print(f"FAIL: expected empty FEAST window rejection at mu=0 (rc={p.returncode})")
        print(p.stdout, p.stderr)
        return 1
    print("PASS: mu=0 rejected with zero FEAST eigenvalues")
    return 0


def main():
    # Both results matter even when the sampled gap does not reopen.
    gap_status = check_sampled_gap()
    window_status = check_empty_window()
    return gap_status or window_status


def plot_wire_minigap(gaps, mu, out_path):
    """Plot only the computed field samples."""
    Bs = sorted(gaps.keys())
    G_mev = [gaps[B] * 1000.0 for B in Bs]
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(Bs, G_mev, 'o-', color='#2ca02c', markersize=8,
            label='minigap (wire BdG)')
    for B, g in zip(Bs, G_mev):
        ax.annotate(f'{g:.3f} meV', xy=(B, g), xytext=(0, 8),
                    textcoords='offset points', fontsize=8, ha='center',
                    color='#2ca02c')
    ax.set_xlabel('Transverse field Bx (T)')
    ax.set_ylabel('minigap (meV)')
    ax.set_title(f'InAs/GaAs wire BdG minigap at μ = {mu:g} eV')
    ax.set_ylim(0, max(G_mev) * 1.2 or 1.0)
    ax.legend(loc='upper right')
    ax.grid(True, alpha=0.3)
    fig.savefig(out_path, dpi=120, bbox_inches='tight')
    plt.close(fig)
    print(f"  wrote {out_path}")


if __name__ == "__main__":
    sys.exit(main())
