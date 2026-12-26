"""Check the QW field scale separately from the historical sweep."""
import math
import tempfile

from verify_dense_qw_bdg_rung import (
    TOL_CLOSURE, TOL_GAP_OPEN, TOL_PAIRING, cfg_with,
    pairing_residual, parse_bdg_eigenvalues, run,
)


def check_zeeman_scale(root):
    """Independent spectral control for the g=6 fixture, without a phase claim."""
    gaps = {}
    for field in (0.0, 3.9, 6.0):
        proc, directory = run(cfg_with(field), f"zeeman_{field}", root)
        if proc.returncode:
            raise RuntimeError(f"{field} T: {proc.stdout[-800:]} {proc.stderr[-800:]}")
        levels = parse_bdg_eigenvalues(directory / "output" / "bdg_eigenvalues.dat")
        if len(levels) != 128 or not all(map(math.isfinite, levels)):
            raise ValueError(f"{field} T: expected 128 finite levels")
        if pairing_residual(levels) > TOL_PAIRING:
            raise ValueError(f"{field} T: particle-hole pairing failed")
        gaps[field] = 2 * min(map(abs, levels))

    # Full gap doubles the single-level Zeeman shift. Allow 1% in slope
    # for band mixing, well below a factor-of-two normalization error.
    slope = (gaps[0.0] + gaps[6.0]) / 6.0
    if not math.isclose(slope, 6 * 5.7883818012e-5, rel_tol=0.01):
        raise ValueError(f"Unexpected full-gap slope {slope} eV/T")
    if gaps[3.9] > TOL_CLOSURE * gaps[0.0] or gaps[6.0] < TOL_GAP_OPEN * gaps[0.0]:
        raise ValueError(f"Expected suppression at 3.9 T and recovery at 6 T: {gaps}")
    print(f"PASS: dense QW Zeeman scale {slope} eV/T, gaps (eV): {gaps}")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="qw-zeeman-") as root:
        check_zeeman_scale(root)
