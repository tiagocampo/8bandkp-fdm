#!/usr/bin/env python3
# COVERAGE: observable=particle_hole_pairing geometry=QW material=InAsW tier=required
"""Dense-QW BdG finite-field spectral regression.

Checks eigenvalue particle-hole pairing and a decrease/closure/reopening
pattern within a fixed field interval. These spectral checks do not compute
or certify a Majorana invariant or polarization. Those physical requirements
remain separate; reopening alone is not a topological certificate.

Keep all nine historical samples. For g=6, the full gap changes by
approximately g*mu_B = 0.347 meV/T. The zero-field gap of 1.352 meV
predicts a minimum near 3.9 T and half-gap recovery near 5.84 T.
The independent Zeeman-scale regression checks that slope.

Args: <topologicalAnalysis_exe> <config_file>
"""
import math
import os
import tempfile
import re
import subprocess
import sys
from pathlib import Path

# --- Plot generation (Issue 11) -------------------------------------------
import matplotlib
matplotlib.use('Agg')  # headless; no display required
import matplotlib.pyplot as plt

EXE = str(Path(sys.argv[1]).resolve())
CONFIG = Path(sys.argv[2])
OMP = "4"

B_VALUES = (0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 3.9, 4.0, 4.5, 5.0, 5.5, 6.0)

# Tolerance tiers
TOL_PAIRING = 1.0e-8    # absolute bound on |E_i + E_j| in eV
TOL_CLOSURE = 0.1       # minigap must collapse by >= 10x at B_crit
TOL_GAP_OPEN = 0.5      # minigap must remain >= 0.5 * gap(0) at endpoints


def cfg_with(B):
    """Return a config string with B_vec = [B, 0, 0] (transverse;
    required by validate_semantic for the BdG Peierls path)."""
    text = CONFIG.read_text()
    return re.sub(r"B_vec\s*=\s*\[[-\d.,\s]+\]",
                  f"B_vec = [{B}, 0.0, 0.0]", text, count=1)


def run(text, tag, root, timeout=300):
    d = Path(root) / f"run_B{tag}"
    d.mkdir()
    (d / "input.toml").write_text(text)
    env = dict(os.environ, OMP_NUM_THREADS=OMP)
    p = subprocess.run([EXE], cwd=d, env=env, capture_output=True,
                       text=True, timeout=timeout)
    return p, d


def parse_topology_result(path):
    """Parse topology_result.dat into a dict of key -> value (string)."""
    out = {}
    if not path.exists():
        return out
    for line in path.read_text().splitlines():
        line = line.strip()
        if not line.startswith("#"):
            continue
        content = line[1:].strip()
        if ":" not in content:
            continue
        key, val = content.split(":", 1)
        if key.strip() == "Min gap (eV)" and key.strip() in out:
            raise ValueError(f"duplicate gap in {path}")
        out[key.strip()] = val.strip()
    return out


def parse_bdg_eigenvalues(path):
    """Parse bdg_eigenvalues.dat; return list of energies (eV)."""
    energies = []
    if not path.exists():
        return energies
    for line in path.read_text().splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        index, value = line.split()
        energy = float(value)
        if int(index) != len(energies) + 1 or not math.isfinite(energy):
            raise ValueError(f"invalid eigenvalue row: {line}")
        energies.append(energy)
    return energies


def pairing_residual(eigs):
    """Max residual |E_i + E_j| over sorted-pairing for a ±E symmetric
    BdG spectrum. Sorting ascending and pairing (first, last), (second,
    second-last), ... gives pairs that should sum to 0 for an exact
    particle-hole symmetric BdG. """
    if len(eigs) < 2 or len(eigs) % 2 != 0:
        return float("inf")
    s = sorted(eigs)
    n = len(s) // 2
    return max(abs(s[i] + s[-1 - i]) for i in range(n))


def main(root):
    results = []

    # Sweep B
    for B in B_VALUES:
        p, d = run(cfg_with(B), f"{B:.1f}", root)
        if p.returncode != 0:
            print(f"FAIL: topologicalAnalysis B={B} rc={p.returncode}")
            print(p.stdout[-800:], p.stderr[-800:])
            return 1
        topo = parse_topology_result(d / "output" / "topology_result.dat")
        eigs = parse_bdg_eigenvalues(d / "output" / "bdg_eigenvalues.dat")
        if "Min gap (eV)" not in topo or len(eigs) != 128:
            print(f"FAIL: missing output at B={B} "
                  f"(topo keys={list(topo)}, neigs={len(eigs)})")
            return 1
        gap = 2 * min(map(abs, eigs))
        # The summary is rounded to six decimal places in eV.
        if not math.isclose(float(topo["Min gap (eV)"]), gap, abs_tol=5e-7):
            print(f"FAIL: inconsistent summary and spectrum at B={B}")
            return 1
        results.append({
            "B": B,
            "min_gap": gap,
            "n_majorana": int(topo.get("Majorana count", "0")),
            "edge_xi_min": float(topo.get("Edge localization length min (AA)", "0")),
            "pairing_res": pairing_residual(eigs),
            "n_eigs": len(eigs),
        })

    # Report
    print("B(T)    minigap(meV)  n_MZM  xi_min(AA)  PHS_res(eV)")
    for r in results:
        print(f" {r['B']:.1f}    {r['min_gap']*1000:9.4f}    {r['n_majorana']:3d}    "
              f"{r['edge_xi_min']:8.3f}    {r['pairing_res']:.2e}")

    # Assertion 1: PHS pairing for every B (AE4: covers Issue 00/03 witness)
    max_res = max(r["pairing_res"] for r in results)
    for r in results:
        if r["pairing_res"] > TOL_PAIRING:
            print(f"FAIL: PHS pairing violated at B={r['B']}: residual={r['pairing_res']:.3e}")
            return 1
    print(f"PASS: PHS pairing (max residual={max_res:.2e} eV over {len(results)} B values)")

    # Locate B_crit: the B at which min_gap is minimal (transition signature)
    min_gaps = [r["min_gap"] for r in results]
    i_min = min(range(len(results)), key=lambda i: min_gaps[i])
    B_crit = results[i_min]["B"]
    gap_min = min_gaps[i_min]
    gap_at_0 = results[0]["min_gap"]
    gap_at_max = results[-1]["min_gap"]
    if i_min in (0, len(results) - 1):
        print(f"FAIL: minimum gap lies at sweep boundary B={B_crit} T; "
              "an interior closure and subsequent reopening are not resolved. "
              "No Majorana or topological certification follows.")
        return 1
    print(f"B_crit(approx) = {B_crit:.1f} T  "
          f"(minigap={gap_min*1000:.4f} meV; "
          f"gap(0)={gap_at_0*1000:.4f} meV, gap({B_VALUES[-1]:g}T)={gap_at_max*1000:.4f} meV)")

    # Assertion 2: gap closure at B_crit -- minigap at B_crit must be
    # at least 10x smaller than gap(0). The transition band.
    if gap_min > TOL_CLOSURE * gap_at_0:
        print(f"FAIL: gap did not close at B_crit={B_crit}: "
              f"min={gap_min*1000:.4f} meV, "
              f"ratio to gap(0) = {gap_min/gap_at_0:.3f} (need < {TOL_CLOSURE})")
        return 1
    print(f"PASS: gap closure at B_crit={B_crit} T "
          f"(gap_min/gap_0 = {gap_min/gap_at_0:.3f})")

    # Require recovery to at least half the zero-field gap.
    if gap_at_max < TOL_GAP_OPEN * gap_at_0:
        print(f"FAIL: gap did not reopen at B={results[-1]['B']}: "
              f"{gap_at_max*1000:.4f} meV "
              f"(need >= {TOL_GAP_OPEN * gap_at_0 * 1000:.3f} meV)")
        return 1
    print(f"PASS: gap reopening (gap({B_VALUES[-1]:g}T)={gap_at_max*1000:.4f} meV "
          f">= {TOL_GAP_OPEN * gap_at_0 * 1000:.3f} meV)")

    # Include both edges adjacent to the minimum to reject plateaus.
    left, right = results[:i_min + 1], results[i_min:]
    for a, b in zip(left, left[1:]):
        if a["min_gap"] <= b["min_gap"]:
            print(f"FAIL: low-field branch not monotonically decreasing "
                  f"(B={a['B']}: {a['min_gap']*1000:.4f} -> "
                  f"B={b['B']}: {b['min_gap']*1000:.4f})")
            return 1
    for a, b in zip(right, right[1:]):
        if a["min_gap"] >= b["min_gap"]:
            print(f"FAIL: high-field branch not monotonically increasing "
                  f"(B={a['B']}: {a['min_gap']*1000:.4f} -> "
                  f"B={b['B']}: {b['min_gap']*1000:.4f})")
            return 1
    print(f"PASS: gap-structure signature "
          f"(open @ B=0 -> close @ B_crit={B_crit} -> reopen @ B={B_VALUES[-1]:g}T)")

    print()
    print(f"PASS: dense-QW BdG spectral rung (no Majorana certification)")
    print(f"  B_crit ~ {B_crit:.1f} T (gap minimum)")
    print(f"  gap(0)  = {gap_at_0*1000:.4f} meV")
    print(f"  gap(B_crit) = {gap_min*1000:.4f} meV (sampled minimum)")
    print(f"  gap({B_VALUES[-1]:g}T) = {gap_at_max*1000:.4f} meV")
    print(f"  PHS residual <= {max_res:.2e} eV (machine precision)")

    # --- Issue 11: emit Plot 1 (B-sweep minigap curve) ---
    out_dir = Path("output")
    out_dir.mkdir(parents=True, exist_ok=True)
    plot_B_sweep(results, B_crit, gap_at_0, gap_at_max,
                 out_dir / "dense_qw_bdg_B_sweep.png")

    return 0


def plot_B_sweep(results, B_crit, gap_at_0, gap_at_max, out_path):
    """Plot 1: Dense-QW BdG minigap vs B (open->close->reopen)."""
    Bs = [r["B"] for r in results]
    gaps_mev = [r["min_gap"] * 1000.0 for r in results]
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(Bs, gaps_mev, 'o-', color='#1f77b4',
            label='minigap (dense-QW BdG)')
    ax.axvline(B_crit, color='red', linestyle='--', alpha=0.7,
               label=f'B_crit = {B_crit:.1f} T')
    # Annotate gap at endpoints
    ax.annotate(f'gap(0) = {gap_at_0*1000:.3f} meV',
                xy=(0.0, gaps_mev[0]),
                xytext=(0.5, gaps_mev[0] * 0.85),
                fontsize=9, color='#1f77b4')
    ax.annotate(f'gap({B_VALUES[-1]:g}T) = {gap_at_max*1000:.3f} meV',
                xy=(Bs[-1], gaps_mev[-1]),
                xytext=(Bs[-1] - 1.4, gaps_mev[-1] * 0.85),
                fontsize=9, color='#1f77b4')
    ax.set_xlabel('B (T)')
    ax.set_ylabel('minigap (meV)')
    ax.set_title('Dense-QW BdG minigap vs B '
                 '(InAsW, μ at CB edge, Δ=0.5 meV)')
    ax.set_ylim(bottom=0.0)
    ax.legend(loc='upper right')
    ax.grid(True, alpha=0.3)
    fig.savefig(out_path, dpi=120, bbox_inches='tight')
    plt.close(fig)
    print(f"  wrote {out_path}")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="dense-qw-") as root:
        sys.exit(main(root))
