#!/usr/bin/env python3
"""Verify the U13 strict wire-BdG phase-diagram contract."""

from pathlib import Path
import math
import re
import sys
import tomllib


def _read_rows(path):
    rows = []
    lines = path.read_text().splitlines()
    legends = [line for line in lines if line.startswith("# z2 semantics:")]
    if len(legends) != 1 or "0 = indeterminate" not in legends[0]:
        raise AssertionError(f"{path}: zero must be labeled indeterminate")
    for line in lines:
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        parts = line.split()
        if len(parts) != 4:
            raise AssertionError(f"{path}: expected 4 columns, got {len(parts)}: {line}")
        field, mu, z2, gap = map(float, parts)
        if not all(map(math.isfinite, (field, mu, z2, gap))):
            raise ValueError(f"{path}: nonfinite phase row: {line}")
        if z2 not in (-1, 0, 1):
            raise ValueError(f"{path}: invalid Z2 value: {parts[2]}")
        if gap < 0:
            raise ValueError(f"{path}: negative gap: {parts[3]}")
        rows.append((field, mu, int(z2), gap))
    return rows


def _read_witness(path):
    pattern = re.compile(r"B=([\d.eE+-]+)\s+\|Pf\|=([\d.eE+-]+)\s+reason=([0-3])")
    rows = []
    for number, line in enumerate(path.read_text().splitlines(), 1):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        match = pattern.fullmatch(line)
        if not match:
            raise ValueError(f"{path}:{number}: malformed witness row: {line}")
        try:
            field, magnitude = map(float, match.group(1, 2))
        except ValueError as exc:
            raise ValueError(f"{path}:{number}: malformed witness number: {line}") from exc
        if not math.isfinite(field) or not math.isfinite(magnitude) or magnitude < 0:
            raise ValueError(f"{path}:{number}: invalid field or Pfaffian magnitude: {line}")
        rows.append((field, magnitude, int(match[3])))
    if not rows:
        raise ValueError(f"{path}: no witness rows")
    return rows


def _check_grid(cfg, rows, witnesses):
    nb = cfg.get("gap_sweep_nB", 20)
    nmu = cfg.get("gap_sweep_nMu", 20)
    if any(type(n) is not int or n < 1 for n in (nb, nmu)):
        raise ValueError("invalid sweep dimensions")
    if len(rows) != nb * nmu or len(witnesses) != nb:
        raise ValueError(f"expected {nb * nmu} map rows and {nb} witnesses, "
                         f"got {len(rows)} and {len(witnesses)}")

    b0 = cfg.get("gap_sweep_B_min", 0.0)
    db = cfg.get("gap_sweep_B_max", 1.0) - b0
    mu0 = cfg.get("gap_sweep_mu_min", 0.0)
    dmu = cfg.get("gap_sweep_mu_max", 0.01) - mu0
    # Match the two Fortran writers' arithmetic order and ES16.8 precision.
    step = db / max(1, nb - 1)
    for i, (field, _, _) in enumerate(witnesses):
        if field != float(f"{b0 + i * step:.8e}"):
            raise ValueError(f"wrong witness field at index {i + 1}: {field}")
        expected_b = float(f"{b0 + i * db / max(1, nb - 1):.8e}")
        for j in range(nmu):
            expected_mu = float(f"{mu0 + j * dmu / max(1, nmu - 1):.8e}")
            index = i * nmu + j
            if rows[index][:2] != (expected_b, expected_mu):
                raise ValueError(f"wrong (B, mu) at map row {index + 1}: {rows[index][:2]}")


def main():
    if len(sys.argv) != 4:
        print("usage: verify_bdg_u13_strict_phase.py PHASE CONFIG WITNESS")
        return 2

    phase_path, config_path, witness_path = map(Path, sys.argv[1:])
    try:
        config = tomllib.loads(config_path.read_text())
        if config["bdg"].get("nk_par", 1) <= 1:
            raise ValueError("U13 phase fixture must configure nk_par > 1")
        rows = _read_rows(phase_path)
        witness_rows = _read_witness(witness_path)
        _check_grid(config["topology"], rows, witness_rows)
    except (OSError, ValueError, AssertionError, KeyError, TypeError) as exc:
        print(f"FAIL: {exc}")
        return 1
    if not rows:
        print(f"FAIL: {phase_path} has no data rows")
        return 1

    z2_values = {row[2] for row in rows}
    if len(rows) > 1 and (-1 not in z2_values or not ({0, 1} & z2_values)):
        print(f"WARN: strict z2 column has values: {sorted(z2_values)}")

    reasons = {reason for _, _, reason in witness_rows}
    print(
        f"PASS: strict U13 phase rows={len(rows)} z2={sorted(z2_values)} "
        f"witness_rows={len(witness_rows)} reasons={sorted(reasons)}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
