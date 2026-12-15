#!/usr/bin/env python3
"""Issue 11 / Plot 6: Wire BdG 2D minigap colormap.

Reads `output/z2_phase_diagram.dat` (produced by the 2D regression test
`tests/regression/test_wire_bdg_topological_2d.sh`) and plots the
(B, mu) minigap as a 2D colormap. The projected sign alone cannot
identify a phase or a critical field.

Args (optional): <z2_phase_diagram_path> <output_png>
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')  # headless
import matplotlib.pyplot as plt
import numpy as np


def read_phase(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            parts = line.split()
            if len(parts) >= 4:
                rows.append([float(x) for x in parts[:4]])
    return rows


def main():
    phase_path = Path(sys.argv[1] if len(sys.argv) > 1 else "output/z2_phase_diagram.dat")
    out_path = Path(sys.argv[2] if len(sys.argv) > 2 else "output/wire_bdg_2d_colormap.png")

    rows = read_phase(phase_path)
    if not rows:
        print(f"FAIL: no rows in {phase_path}")
        sys.exit(1)
    rows = np.array(rows)
    Bs = np.unique(rows[:, 0])
    mus = np.unique(rows[:, 1])
    # Build gap grid (B along rows, mu along columns)
    gap_grid = np.full((len(Bs), len(mus)), np.nan)
    for field, mu, _, gap in rows:
        index = np.searchsorted(Bs, field), np.searchsorted(mus, mu)
        if not np.isnan(gap_grid[index]) or not np.isfinite(gap) or gap < 0:
            raise ValueError(f"Duplicate or invalid gap at B={field}, mu={mu}")
        gap_grid[index] = gap
    if np.isnan(gap_grid).any():
        raise ValueError("Incomplete grid of sampled gaps")

    fig, ax = plt.subplots(figsize=(8, 5))
    # Plot minigap in meV
    im = ax.pcolormesh(mus, Bs, gap_grid * 1000.0, shading='auto', cmap='viridis')
    ax.set_xlabel('μ (eV)')
    ax.set_ylabel('B (T)')
    ax.set_title('Wire BdG minigap at $k_z$ = 0 (phase undetermined)')
    ax.ticklabel_format(axis='x', useOffset=False)
    fig.colorbar(im, ax=ax, label='minigap (meV)')
    fig.savefig(out_path, dpi=120, bbox_inches='tight')
    plt.close(fig)
    print(f"wrote {out_path}")
    print(f"  {len(Bs)} B-points x {len(mus)} mu-points; "
          f"gap range [{gap_grid.min()*1000:.3f}, {gap_grid.max()*1000:.3f}] meV")


if __name__ == "__main__":
    main()
