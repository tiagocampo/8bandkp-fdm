"""Check zero-field direct-gap wire fixtures independently of the golden data."""

import math
from pathlib import Path
import sys

from compare_output import parse_numeric_lines


def check(output, n_valence, n_conduction):
    count = n_valence + n_conduction
    rows = parse_numeric_lines(output / "eigenvalues.dat")
    if len(rows) != 1 or len(rows[0]) != count + 1 or rows[0][0] != 0:
        raise ValueError(f"Expected one Γ row with {count} states")
    energies = rows[0][1:]
    if not all(map(math.isfinite, energies)) or energies != sorted(energies):
        raise ValueError("Expected ordered finite energies")
    # These windows include complete Kramers pairs at printed precision.
    if energies[::2] != energies[1::2]:
        raise ValueError("Split or incomplete zero-field Γ doublet")
    if not energies[n_valence - 1] < energies[n_valence]:
        raise ValueError("Expected a positive band gap")

    parts = parse_numeric_lines(output / "parts.dat")
    if len(parts) != count:
        raise ValueError(f"Expected {count} rows in parts.dat")
    for index, weights in enumerate(parts):
        # Eight G14.6 probabilities each have at most 0.5e-6 rounding error.
        if (len(weights) != 8 or not all(0 <= w <= 1 for w in weights)
                or abs(sum(weights) - 1) > 4e-6):
            raise ValueError(f"Invalid band weights for state {index + 1}")
        cb = sum(weights[6:])
        if cb == 0.5 or (cb > 0.5) != (index >= n_valence):
            raise ValueError(f"Wrong band character for state {index + 1}: CB weight {cb}")


if __name__ == "__main__":
    check(Path(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]))
