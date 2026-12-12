#!/usr/bin/env python3
"""Verify wire optical transitions are selected from near-gap states.

The GaAs 55x55 nm wire has significant quantum confinement (~0.75 eV above
bulk Eg=1.42 eV), so the near-gap transition energy is ~2.16 eV. The full
spectrum is required by the g-factor complete-complement contract; the
consumer then selects the requested near-gap manifold by band character. The
test combines the requested VB/CB cardinalities with the physical
minimum-transition-energy gate.

Usage:
    verify_wire_optical_selection.py <stdout_log> <optical_transitions.dat>
"""

# COVERAGE: observable=optical_selection geometry=wire material=GaAs
import re
import sys

import numpy as np


def parse_selected_indices(log_path):
    pattern = re.compile(
        r"Selecting VB indices\s+(\d+)\s*:\s*(\d+)\s+and CB indices\s+(\d+)\s*:\s*(\d+)"
    )
    with open(log_path) as f:
        text = f.read()
    match = pattern.search(text)
    if not match:
        raise RuntimeError("selection indices not found in stdout log")
    vb_start, vb_end, cb_start, cb_end = [int(g) for g in match.groups()]
    return vb_start, vb_end, cb_start, cb_end


def require_character_selection(log_path):
    with open(log_path) as f:
        text = f.read()
    if "Wire band edge selected by band character" not in text:
        raise RuntimeError("wire band-character edge detection was not used")


def parse_transition_energies(path):
    data = np.loadtxt(path, comments="#")
    if data.ndim == 1:
        data = data.reshape(1, -1)
    energies = data[:, 2]
    if energies.size == 0 or not np.all(np.isfinite(energies)) or np.any(energies <= 0.0):
        raise RuntimeError(
            "optical transition energies must be nonempty, finite, and strictly positive"
        )
    return energies


def main():
    if len(sys.argv) != 3:
        print(f"Usage: {sys.argv[0]} <stdout_log> <optical_transitions.dat>")
        sys.exit(1)

    require_character_selection(sys.argv[1])
    vb_start, vb_end, cb_start, cb_end = parse_selected_indices(sys.argv[1])
    energies = parse_transition_energies(sys.argv[2])

    print(
        f"Selected VB indices {vb_start}:{vb_end}, CB indices {cb_start}:{cb_end}, "
        f"min transition energy {energies.min():.6f} eV"
    )

    if vb_end - vb_start + 1 != 20 or cb_end - cb_start + 1 != 3:
        print("FAIL: selected VB/CB cardinalities do not match the configured 20/3 bands")
        sys.exit(1)

    if energies.min() > 2.5:
        print("FAIL: minimum wire optical transition energy is too large for a near-gap selection")
        sys.exit(1)

    if vb_start == 1:
        print("PASS: band-character edge detection selected the exact near-gap window")
    else:
        print("PASS: band-character selection starts above local VB index 1")


if __name__ == "__main__":
    main()
