#!/usr/bin/env python3
"""Lecture 13: Topological Superconductivity (5 sections + reconciliation table).

Replaces the ad-hoc 7-section layout (chern, z2, majorana, landau,
spectral, phase_diagram, conductance) with the BdG-focused 5-section
structure from the U11/U12 contract:

  13.1 Theory              -- Kitaev chain, Majorana condition, P_M, PHS
  13.2 Kitaev harness      -- AE1: spinless p-wave M=+/-1, gap closure
  13.3 Dense-QW rung       -- AE2 QW side: sampled gap closure and recovery
  13.4 Wire rung           -- AE3: 1D minigap curve, 2D colormap,
                              local projected Pfaffian diagnostic
  13.5 Observables         -- GaAs spectral consistency at kz=0,
                              Nambu-resolved LDOS

The script calls the existing verifiers from Issues 01, 04, 05, 06, 07
and aggregates their results. It emits four machine-readable lines:

  BCRIT wire_curve    <value_T>
  BCRIT wire_2d       <value_T>
  BCRIT wire_pfaffian unavailable
  BCRIT qw_dense      <value_T>

These lines are consumed by the acceptance gate
(tests/integration/test_lecture_13_acceptance_gate.sh, U12) to assert
that the 3 active B_crit witnesses (wire_curve, wire_2d, qw_dense)
agree within tolerance (4-witness design; slim Pfaffian row reserved
for U13 and excluded from the numeric range until that lands) -- and
that no value is hand-baked into the lecture markdown.

Build topologicalAnalysis and test_kitaev_majorana in the same CMake tree.
Use --build-dir to select that tree (default: repository build/).

Output:
  output/lecture_13_reconciliation_table.png -- embedded image of the
    3-witness B_crit table (4-witness design; slim Pfaffian row reserved
    for U13 and excluded from numeric range); consumed by
    docs/lecture/13-topological-superconductivity.md
"""
import os
import argparse
import re
import math
import subprocess
import sys
import tempfile
from pathlib import Path

# U10 T6: relative-variance threshold below which the slim Pfaffian per-B
# profile is considered numerically degenerate (cannot distinguish B_crit
# from FEST precision-floor noise). Below this, argmin(|Pf|_min) returns
# the first occurrence of the floor value rather than a phase boundary —
# fall back to the 'approximation' label. Loose enough to tolerate
# float-rounding noise; tight enough to reject any physically meaningful
# per-B variation. Dimensionless so the threshold survives any future
# change to bdg_default_pfaffian_floor (Fortran SSOT, 1.0e-12_dp).
_PFAFFIAN_DEGENERACY_TOL = 1e-6

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO = Path(__file__).resolve().parent.parent
BUILD_DIR = REPO / "build"
TESTS_DIR = REPO / "tests" / "integration"
CONFIGS_DIR = REPO / "tests" / "regression" / "configs"
OUTPUT_DIR = REPO / "output"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
FIG_PATH = OUTPUT_DIR / "lecture_13_reconciliation_table.png"


# ---------------------------------------------------------------------------
# Section functions: each returns (passed: bool, data) where data is either
# None, a single value, or a tuple of values consumed by main().
# ---------------------------------------------------------------------------
def section_theory():
    """13.1 Theory -- prose only (Kitaev chain, |u|=|v|, P_M, class-D PHS).

    No executable here; the assertions are the prose constraints documented
    in docs/lecture/13-topological-superconductivity.md and in
    src/math/pfaffian.f90 + src/physics/topological_analysis.f90.
    """
    print("\n" + "=" * 64)
    print("  Section 13.1: Theory (prose only)")
    print("=" * 64)
    print("  Kitaev chain: M = -1 for |mu| < 2t, +1 for |mu| > 2t.")
    print("  Majorana condition: |u| = |v| in Nambu spinor (u, v*).")
    print("  Site polarization P_M = 2 |sum_b s_b u_b conj(v_b)| / (||u||^2 + ||v||^2).")
    print("  s_b is the band pairing sign. Equal weights and constructive alignment give P_M = 1.")
    print("  Class-D PHS: C H(k) C^-1 = -H(-k), C^2 = +1.")
    return True, None


def section_kitaev_harness(build_dir):
    """Run the pFUnit Kitaev suite from the selected build in isolation."""
    harness = build_dir / "tests" / "test_kitaev_majorana"
    print(f"  Section 13.2: Kitaev harness ({harness})")
    try:
        with tempfile.TemporaryDirectory(prefix="lecture13-kitaev-") as work:
            result = subprocess.run(
                [str(harness)], cwd=work, capture_output=True, text=True, timeout=60
            )
    except (OSError, subprocess.TimeoutExpired) as exc:
        print(f"FAIL: cannot run Kitaev harness: {exc}")
        return False, None

    report = result.stdout + "\n" + result.stderr
    print(report.strip())
    if result.returncode or not re.search(r"(?m)^\s*OK\s+\([1-9]\d* tests?\)", report):
        print(f"FAIL: Kitaev harness did not report a passing suite (rc={result.returncode})")
        return False, None
    return True, None


def _run_verifier(verifier_name, exe, config):
    """Run an integration verifier Python script; capture stdout.

    Returns: (rc, stdout).
    """
    verifier = TESTS_DIR / verifier_name
    if not verifier.exists():
        return 1, ""
    cmd = ["python3", str(verifier), str(exe), str(config)]
    p = subprocess.run(cmd, capture_output=True, text=True, timeout=900)
    return p.returncode, p.stdout + "\n--STDERR--\n" + p.stderr


def _extract_bcrit_curve(stdout):
    """Accept only a unique interior minimum from the signed-Zeeman wire scan."""
    prefix = "minigap(meV):"
    scans = [line[len(prefix):].split() for line in stdout.splitlines()
             if line.startswith(prefix)]
    fields = (0.0, 2.8, 5.0, 5.5, 6.0)
    if len(scans) != 1 or len(scans[0]) != len(fields):
        return None
    gaps = []
    for field, token in zip(fields, scans[0]):
        label, _, value = token.partition(":")
        if label != f"Bx={field}":
            return None
        try:
            gap = float(value)
        except ValueError:
            return None
        if not math.isfinite(gap) or gap < 0:
            return None
        gaps.append(gap)
    low = min(gaps)
    if low in (gaps[0], gaps[-1]) or gaps.count(low) != 1:
        return None
    return fields[gaps.index(low)]


def section_dense_qw_rung(exe):
    """13.3 Dense-QW rung -- verify Issue 05's verifier; emit B_crit line.

    Returns: (passed, bcrit_qw).
    """
    print("\n" + "=" * 64)
    print("  Section 13.3: Dense-QW BdG rung (Issue 05 / U7)")
    print("=" * 64)
    cfg = CONFIGS_DIR / "topology_dense_qw_bdg.toml"
    rc, stdout = _run_verifier("verify_dense_qw_bdg_rung.py", exe, cfg)
    print(stdout[-1500:])
    if rc != 0:
        return False, None
    # Parse 'B_crit(approx) = X.X T' line
    m = re.search(r"B_crit\(approx\)\s*=\s*([\d.+-]+)\s*T", stdout)
    bcrit = float(m.group(1)) if m else None
    if bcrit is not None:
        print(f"  BCRIT qw_dense      {bcrit:.3f}")
    return True, bcrit


def _wire_reference_minimum(path, fields=(0.0, 1.25, 2.5, 3.75, 5.0)):
    """Require a shared, unique interior minimum at both chemical potentials."""
    potentials = (0.6491, 0.6493)
    gaps = {}
    for line in path.read_text().splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        field, mu, sign, gap = map(float, line.split())
        if (field not in fields or mu not in potentials or (field, mu) in gaps
                or sign not in (-1, 0, 1) or not math.isfinite(gap) or gap < 0):
            raise ValueError(f"unexpected wire reference row: {line}")
        gaps[field, mu] = gap
    if len(gaps) != len(fields) * len(potentials):
        raise ValueError("incomplete wire reference grid")
    minima = set()
    for mu in potentials:
        curve = [gaps[field, mu] for field in fields]
        low = min(curve)
        if low in (curve[0], curve[-1]) or curve.count(low) != 1:
            raise ValueError(f"no unique interior gap minimum at mu={mu}")
        minima.add(fields[curve.index(low)])
    if len(minima) != 1:
        raise ValueError("wire gap minima occur at different fields")
    return minima.pop()


def section_wire_rung(exe):
    """13.4 Wire rung -- verify Issue 07's 1D curve + 2D colormap + slim
    Pfaffian witness.

    Returns: (passed, (bcrit_curve, bcrit_2d, bcrit_pfaffian)).
    """
    print("\n" + "=" * 64)
    print("  Section 13.4: Wire rung (Issue 07 / U8 + U10)")
    print("=" * 64)
    cfg1d = CONFIGS_DIR / "wire_inas_gaas_bdg_topological.toml"
    rc, stdout1d = _run_verifier("verify_wire_bdg_topological.py", exe, cfg1d)
    print(stdout1d[-1200:])
    if rc != 0:
        return False, (None, None, None)
    bcrit_curve = _extract_bcrit_curve(stdout1d)
    if bcrit_curve is None:
        print("FAIL: missing or unbracketed 1D wire minimum")
        return False, (None, None, None)

    with tempfile.TemporaryDirectory(prefix="lecture13-map-") as work:
        output = Path(work) / "output"
        output.mkdir()
        try:
            bcrit_2d = _wire_map(exe, output)
        except (OSError, ValueError, subprocess.SubprocessError) as exc:
            print(f"FAIL: invalid 2D wire sweep: {exc}")
            bcrit_2d = None
        bcrit_pfaffian = _projected_minimum(output / "wire_slim_pfaffian_witness.dat")

    print(f"  BCRIT wire_curve    {bcrit_curve:.3f}")
    if bcrit_2d is not None:
        print(f"  BCRIT wire_2d       {bcrit_2d:.3f}")
    print("  BCRIT wire_pfaffian unavailable (local projection only)")
    return bcrit_2d is not None, (bcrit_curve, bcrit_2d, bcrit_pfaffian)


def _wire_map(exe, output):
    """Extend the independently tested 0–5 T map around the wire minimum."""
    cfg = CONFIGS_DIR / "wire_inas_gaas_bdg_topological_2d.toml"
    text = cfg.read_text()
    # Both chemical potentials bracket the 1D fixture. The measured low-field
    # slopes predict minima near 5.26 and 5.72 T on these two slices.
    for key, value in (("B_min", 5.0), ("B_max", 6.0), ("nB", 3)):
        text, count = re.subn(rf"^gap_sweep_{key}\s*=.*$", f"gap_sweep_{key} = {value}",
                              text, flags=re.MULTILINE)
        if count != 1:
            raise ValueError(f"expected one gap_sweep_{key}")
    (output.parent / "input.toml").write_text(text)
    subprocess.run([str(exe)], cwd=output.parent, check=True, timeout=600,
                   stdout=subprocess.DEVNULL)
    return _wire_reference_minimum(output / "z2_phase_diagram.dat", (5.0, 5.5, 6.0))


def _projected_minimum(pf_output):
    # Per ADR 0008 §4 + spec §5.3: invoke topologicalAnalysis with slim Pfaffian mode
    # over a B-grid, parse output, emit B_crit = argmin |Pf(kz, B)|. The argmin
    # is meaningful only when the per-B profile is non-degenerate; four degenerate
    # regimes must fall back to approximation (not return a meaningless
    # first-occurrence pick):
    #   * file absent                                (file not found)
    #   * file present, no matched lines             (truncated/empty producer)
    #   * file saturated at FEST precision floor     (T6: pmax > 0 but
    #                                                 (pmax-pmin)/pmax < tol;
    #                                                 e.g. all 4.0E-08)
    #   * file all-zero entries                      (P2: every s2_sign=0 so
    #                                                 best_pf_abs=0; pmax == 0
    #                                                 short-circuits the
    #                                                 relative-variance check,
    #                                                 so min() would return the
    #                                                 first B key by insertion
    #                                                 order — meaningless)
    if pf_output.exists():
        pf_mags = {}
        # Character class allows uppercase E (Fortran ES16.8) as well as e.
        for m in re.finditer(r"B=([\d.eE+-]+)\s+\|Pf\|=([\d.eE+-]+)", pf_output.read_text()):
            pf_mags[float(m.group(1))] = float(m.group(2))
        if pf_mags:
            pmax = max(pf_mags.values())
            pmin = min(pf_mags.values())
            if pmax == 0:
                # All-closure regime: every |Pf|=0 (s2_sign=0 across the B-grid).
                # The relative-variance guard `pmax > 0 and ...` short-circuits
                # to False, so min() would return the first B key (dict insertion
                # order) — a meaningless first-occurrence pick, not a phase
                # boundary. Mark identically to the saturated case.
                bcrit_pfaffian = None
                print(f"WARN: |Pf|_min numerically degenerate "
                      f"(all-zero closure regime; max={pmax:.3e}, "
                      f"min={pmin:.3e}); bcrit_pfaffian marked "
                      f"'approximation (open-chain projected; full Bloch-Pfaffian "
                      f"deferred U13)'")
            elif pmax > 0 and (pmax - pmin) / pmax < _PFAFFIAN_DEGENERACY_TOL:
                # Per-B |Pf|_min is numerically degenerate (relative variance
                # below the FEST precision floor). argmin would return the
                # first occurrence of the floor value, not a phase boundary.
                # Treat identically to file-absent/empty: approximation.
                bcrit_pfaffian = None
                print(f"WARN: |Pf|_min numerically degenerate "
                      f"(max={pmax:.3e}, min={pmin:.3e}, "
                      f"rel_var={(pmax-pmin)/pmax:.1e}); bcrit_pfaffian marked "
                      f"'approximation (open-chain projected; full Bloch-Pfaffian "
                      f"deferred U13)'")
            else:
                bcrit_pfaffian = min(pf_mags, key=lambda B: pf_mags[B])
        else:
            # File present but empty/unmatched — treat identically to the
            # file-absent case (approximation) rather than silently aliasing
            # to bcrit_curve. A truncated/whitespace-only producer file must
            # not inject the wire_curve value as the Pfaffian witness (the
            # gate would then compare wire_curve to itself and pass trivially).
            bcrit_pfaffian = None
            print(f"WARN: {pf_output} present but matched no Pfaffian lines; "
                  f"bcrit_pfaffian marked 'approximation (open-chain projected; "
                  f"full Bloch-Pfaffian deferred U13)'")
    else:
        # Per spec §3.3 / D5: wire_pfaffian witness is the per-B min-|Pf|
        # proxy emitted by T1b (open-chain projection; approximation). The
        # full Bloch-Pfaffian at PHS-invariant momenta is deferred to U13.
        # If the producer is missing/truncated, mark the 4th witness row as
        # 'approximation (open-chain projected; ...)' rather than silently
        # aliasing to bcrit_curve.
        bcrit_pfaffian = None
        print(f"WARN: {pf_output} not found; bcrit_pfaffian marked "
              f"'approximation (open-chain projected; full Bloch-Pfaffian "
              f"deferred U13)'")

    return bcrit_pfaffian


def section_observables(exe):
    """13.5 Observables -- verify Issue 06's bdq_spectral verifier.

    Returns: (passed, None).
    """
    print("\n" + "=" * 64)
    print("  Section 13.5: BdG LDOS + A(k,E) + Nambu LDOS (Issue 06 / U9)")
    print("=" * 64)
    cfg = CONFIGS_DIR / "topology_bdq_spectral_wire.toml"
    rc, stdout = _run_verifier("verify_bdg_spectral.py", exe, cfg)
    print(stdout[-800:])
    if rc == 2:
        print("INCONCLUSIVE: section 13.5 requires physical evidence beyond spectral consistency")
    elif rc != 0:
        print(f"FAIL: section 13.5 spectral verification failed (rc={rc})")
    return rc == 0, None


# ---------------------------------------------------------------------------
# Reconciliation table image generation
# ---------------------------------------------------------------------------
# The agreement check requires the 1D wire, 2D wire and dense QW estimates.
# A local projected sign cannot establish a critical field (see wire_bdg_gap_reference.md).
TOLERANCE_BCRIT_RANGE = 1.0  # T (3-witness gate; matches acceptance gate)


def render_reconciliation_table(qw_bcrit, wire_bcrits, out_path):
    """Require all three gap/transition estimates. The local projection is diagnostic only."""
    bcrit_curve, bcrit_2d, _ = wire_bcrits
    values = (bcrit_curve, bcrit_2d, qw_bcrit)
    complete = all(v is not None and math.isfinite(v) for v in values)
    bcrit_range = max(values) - min(values) if complete else None
    range_label = f"{bcrit_range:.3f} T" if complete else "incomplete"
    in_bounds = complete and all(0.5 <= field <= 6.0 for field in values)
    tolerance_status = "PASS" if in_bounds and bcrit_range <= TOLERANCE_BCRIT_RANGE else "FAIL"
    rows = [
        ("Wire (1D curve)",     bcrit_curve,    "minigap closing",       "AE3 / Issue 07"),
        ("Wire (2D colormap)",  bcrit_2d,       "minigap colormap",      "Issue 07 / U10"),
        ("Wire (slim Pfaffian)", None, "projected Pfaffian",    "Issue 07 / U10"),
        ("Dense QW",            qw_bcrit,       "sampled gap minimum", "Issue 05 / U7"),
    ]
    fig, ax = plt.subplots(figsize=(11, 3.5))
    ax.axis("off")
    cell_text = []
    for r in rows:
        if r[0] == "Wire (slim Pfaffian)":
            bc = "diagnostic only"
        elif r[1] is not None:
            bc = f"{r[1]:.3f}"
        else:
            bc = "N/A"
        cell_text.append([r[0], bc, r[2], r[3]])
    cell_text.append(["", "", "", ""])
    cell_text.append(["3-witness range", range_label,
                      f"0.5–6 T, spread ≤ {TOLERANCE_BCRIT_RANGE} T", tolerance_status])
    table = ax.table(
        cellText=cell_text,
        colLabels=["Rung", "B_crit (T)", "Method", "Witness"],
        loc="center",
        cellLoc="center",
    )
    table.auto_set_font_size(False)
    table.set_fontsize(11)
    table.scale(1, 1.6)

    # Header styling
    for i in range(4):
        cell = table[(0, i)]
        cell.set_facecolor("#404040")
        cell.set_text_props(color="white", weight="bold")

    # Last row styling (3-witness summary)
    for i in range(4):
        cell = table[(len(cell_text), i)]
        cell.set_facecolor("#e0e0e0" if tolerance_status == "PASS" else "#ffcccc")
        cell.set_text_props(weight="bold")

    plt.title("BdG/Majorana Reconciliation Table -- Issue 08 / U11 + U12",
              fontsize=13, pad=12)
    plt.tight_layout()
    fig.savefig(out_path, dpi=120, bbox_inches="tight")
    plt.close(fig)
    print(f"\nReconciliation table image: {out_path}")
    print(f"3-witness B_crit range: {range_label} (fields 0.5–6 T, spread ≤ {TOLERANCE_BCRIT_RANGE} T) -> {tolerance_status}")
    return bcrit_range, tolerance_status


# ---------------------------------------------------------------------------
# Main aggregator
# ---------------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(description="Run the Lecture 13 checks")
    parser.add_argument("--build-dir", type=Path, default=BUILD_DIR)
    build_dir = parser.parse_args().build_dir.resolve()
    exe = build_dir / "src" / "topologicalAnalysis"
    for target in (exe, build_dir / "tests" / "test_kitaev_majorana"):
        if not target.is_file() or not os.access(target, os.X_OK):
            print(f"FAIL: missing executable {target}. Build with "
                  f"cmake --build {build_dir} --target {target.name}")
            return 1

    sections = [
        section_theory(),
        section_kitaev_harness(build_dir),
        section_dense_qw_rung(exe),
        section_wire_rung(exe),
        section_observables(exe),
    ]
    all_passed = all(s[0] for s in sections)

    # Pull B_crit values for the reconciliation table
    _, qw_bcrit = sections[2]
    _, wire_bcrits = sections[3]

    print("\n" + "=" * 64)
    print("  Reconciliation table")
    print("=" * 64)
    if qw_bcrit is not None and wire_bcrits[0] is not None:
        bcrit_range, status = render_reconciliation_table(
            qw_bcrit, wire_bcrits, FIG_PATH)
        if status == "FAIL":
            print("FAIL: missing or inconsistent critical-field estimates")
            all_passed = False
    else:
        print("FAIL: missing B_crit values for reconciliation table")
        all_passed = False

    print()
    print("=" * 64)
    if all_passed:
        print("  Lecture 13: ALL SECTIONS PASS")
        print("=" * 64)
        return 0
    else:
        print("  Lecture 13: HAD FAILURES")
        print("=" * 64)
        return 1


if __name__ == "__main__":
    sys.exit(main())
