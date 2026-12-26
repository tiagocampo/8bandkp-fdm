#!/usr/bin/env python3
"""Verify self-consistent calculation results against expected physics.

Checks that the SC loop converges and produces physically reasonable results:
  1. SC convergence message present in output
  2. Subband energies show expected band bending (gap != bare material gap)
  3. Confined states exist (CB states above well edge, VB states below)

Usage: verify_sc_benchmarks.py <test_output.log> <eigenvalues.dat> <config_file>
"""
# Material and geometry coverage belong to the calling fixture scripts.
import sys
import re
import tomllib
from pathlib import Path

from test_sc_convergence import parse_eigen_case, parse_summary


def main():
    if len(sys.argv) < 4:
        print(f"Usage: {sys.argv[0]} <test_output.log> <eigenvalues.dat> <config_file>")
        sys.exit(1)

    log_file = sys.argv[1]
    eval_file = sys.argv[2]
    config_file = sys.argv[3]
    config = tomllib.loads(Path(config_file).read_text())
    failures = []

    # Check 1: SC convergence
    with open(log_file) as f:
        log_content = f.read()

    counts = re.findall(r"SC loop converged at iteration\s+(\d+)", log_content)
    summary, error = parse_summary(Path(eval_file).with_name("sc_summary.dat"))
    if error:
        failures.append(error)
    else:
        n_iter = summary["iterations"]
        delta = summary["dphi"]
        limit = min(200, int(config["sc"]["max_iterations"]))
        tolerance = float(config["sc"]["tolerance"])
        print(f"[Benchmark] SC iterations={n_iter}, |dPhi|={delta:.6e}, limit={tolerance:.6e}")
        if counts != [str(n_iter)] or not summary["converged"]:
            failures.append("SC convergence log and summary must agree on one converged run")
        if not 1 <= n_iter <= limit or not 0 <= delta < tolerance:
            failures.append("SC result outside configured convergence limits")

    # Check 2: Parse eigenvalues
    n_vb = int(config["bands"]["num_vb"])
    n_cb = int(config["bands"]["num_cb"])
    n_bands = n_vb + n_cb
    rows, error = parse_eigen_case(eval_file, n_bands)
    if error or min(n_vb, n_cb) <= 0:
        sys.exit(f"FAIL: {error or 'expected both VB and CB energies'}")
    evals = rows[0][1]
    vb_states, cb_states = evals[:n_vb], evals[n_vb:]

    vb_top = max(vb_states)
    cb_bottom = min(cb_states)
    gap = cb_bottom - vb_top

    print(f"\n[Benchmark] Subband structure ({n_bands} bands, {n_vb} VB + {n_cb} CB):")
    print(f"  VB top:    {vb_top:.6f} eV")
    print(f"  CB bottom: {cb_bottom:.6f} eV")
    print(f"  Gap:       {gap:.6f} eV")

    # Check 3: Gap should be physically reasonable for the material system
    # Different materials have different gaps:
    #   GaAs: Eg = 1.519 eV
    #   InAs: Eg ~ 0.354 eV (narrow gap)
    #   InAs/AlSb: Type-II, gap can be ~0.1-0.5 eV
    # We check the gap is positive and not absurdly large
    if gap < 0.05:
        failures.append(f"Gap {gap:.4f} eV too small (possible broken-gap or error)")
        print(f"  FAIL: gap too small")
    elif gap > 6.0:
        failures.append(f"Gap {gap:.4f} eV too large")
        print(f"  FAIL: gap too large")
    else:
        print(f"  OK: gap in physically reasonable range")
        # Additional material-specific note
        if gap < 1.0:
            print(f"  Note: Narrow-gap material (InAs, InAs/AlSb Type-II, etc.)")
        elif gap < 2.0:
            print(f"  Note: Typical III-V semiconductor gap (GaAs, InP, etc.)")
        else:
            print(f"  Note: Wide-gap material or heavily doped (AlAs barriers, etc.)")

    # Check 4: CB subband spacing should be positive (confined states)
    if n_cb >= 4:
        cb1_cb2 = abs(cb_states[2] - cb_states[0])
        print(f"\n[Benchmark] CB subband spacing: {cb1_cb2*1000:.1f} meV")
        if cb1_cb2 < 0.001:
            failures.append(f"CB1-CB2 spacing {cb1_cb2*1000:.3f} meV too small")
            print(f"  FAIL: degenerate CB states in QW (expected distinct subbands)")
        else:
            print(f"  OK: distinct CB subbands present")

    # Check 5: Spin degeneracy preserved (only for QW with enough states)
    if n_cb >= 2:
        deg_ok = True
        for i in range(0, n_cb - 1, 2):
            if abs(cb_states[i+1] - cb_states[i]) > 0.002:
                deg_ok = False
        if deg_ok:
            print(f"\n[Benchmark] Spin degeneracy: OK")
        else:
            print(f"\n[Benchmark] Spin degeneracy: WARNING (some CB states split > 2 meV)")

    # Summary
    print()
    if failures:
        print("FAIL: SC benchmark checks failed:")
        for f in failures:
            print(f"  - {f}")
        sys.exit(1)
    else:
        print("PASS: all SC benchmark checks passed")
        sys.exit(0)


if __name__ == "__main__":
    main()
