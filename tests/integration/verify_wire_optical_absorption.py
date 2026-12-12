#!/usr/bin/env python3
"""Require nonzero finite TE/TM absorption in the near-gap wire window."""

# COVERAGE: observable=optical_selection geometry=wire material=GaAs
import math
import sys


def read_spectrum(path):
    rows = []
    with open(path, encoding="utf-8") as stream:
        for line in stream:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            fields = line.split()
            if len(fields) < 2:
                raise ValueError(f"{path}: malformed data row: {line}")
            energy, absorption = map(float, fields[:2])
            if not math.isfinite(energy) or not math.isfinite(absorption):
                raise ValueError(f"{path}: non-finite spectrum value")
            rows.append((energy, absorption))
    if len(rows) != 151:
        raise ValueError(f"{path}: expected 151 energy samples, found {len(rows)}")
    if rows[0][0] != 1.5 or abs(rows[-1][0] - 3.0) > 1.0e-8:
        raise ValueError(f"{path}: energy grid does not cover the configured near-gap window")
    positive = [(energy, value) for energy, value in rows if value > 0.0]
    if not positive:
        raise ValueError(f"{path}: expected positive near-gap absorption")
    return positive


def main():
    if len(sys.argv) != 3:
        raise SystemExit(f"Usage: {sys.argv[0]} <absorption_TE.dat> <absorption_TM.dat>")
    for path in sys.argv[1:]:
        positive = read_spectrum(path)
        peak_energy, peak_absorption = max(positive, key=lambda item: item[1])
        print(
            f"PASS: {path} has {len(positive)} positive finite samples; "
            f"peak {peak_absorption:.6e} cm^-1 at {peak_energy:.6f} eV"
        )


if __name__ == "__main__":
    main()
