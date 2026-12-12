"""Shared utilities for Richardson extrapolation convergence tests.

Provides core functions for Richardson extrapolation, Grid Convergence Index
(GCI) computation, convergence rate extraction, and JSON diagnostics output.

Used by convergence test scripts (test_qw_grid_convergence.py, etc.).
Complements star_helpers.py (which provides Fortran I/O and parsers).
"""

import json
import math
import os
import tempfile

import numpy as np


def _sorted_samples(h_vals, obs_vals, order):
    """Reject unusable samples before any convergence arithmetic."""
    h = np.asarray(h_vals, dtype=float)
    E = np.asarray(obs_vals, dtype=float)
    if (h.ndim != 1 or E.ndim != 1 or len(h) != len(E) or len(h) < 2
            or not np.isfinite(h).all() or not np.isfinite(E).all()
            or np.any(h <= 0) or not np.isfinite(order) or order <= 0):
        raise ValueError('Need matching finite samples, positive spacings and order')
    idx = np.argsort(h)
    h, E = h[idx], E[idx]
    if np.any(np.diff(h) <= 0):
        raise ValueError('Grid spacings must be distinct')
    return h, E


# ---------------------------------------------------------------------------
# Richardson extrapolation
# ---------------------------------------------------------------------------

def richardson_extrapolate(h_vals, obs_vals, order=2):
    """Richardson extrapolation to h=0 using two-finest-grid formula.

    For a method of order p:
        E_exact = E(h1) + (E(h1) - E(h2)) / ((h2/h1)^p - 1)

    Args:
        h_vals: grid spacing values (any order)
        obs_vals: observable values at each grid spacing
        order: expected convergence order p (e.g. 2 for FD order 2)

    Returns:
        Extrapolated value at h=0

    Raises:
        ValueError: if fewer than 2 data points provided
    """
    h, E = _sorted_samples(h_vals, obs_vals, order)

    # Use the two finest grids
    h1, h2 = h[0], h[1]
    E1, E2 = E[0], E[1]

    p = order
    ratio = np.expm1(p * (np.log(h2) - np.log(h1)))

    return E1 + (E1 - E2) / ratio


# ---------------------------------------------------------------------------
# Three-grid Richardson extrapolation (higher accuracy)
# ---------------------------------------------------------------------------

def richardson_extrapolate_3grid(h_vals, obs_vals, order=2):
    """Three-grid Richardson extrapolation using Romberg-like refinement.

    Applies two rounds of Richardson: first eliminates O(h^p), then O(h^{2p}).
    Requires at least 3 data points sorted by h ascending.

    Args:
        h_vals: grid spacing values
        obs_vals: observable values
        order: convergence order p

    Returns:
        Extrapolated value using three finest grids
    """
    h, E = _sorted_samples(h_vals, obs_vals, order)

    if len(h) < 3:
        return richardson_extrapolate(h, E, order)

    # First Richardson: eliminate O(h^p) from pairs
    r1 = richardson_extrapolate(h[:2], E[:2], order)
    r2 = richardson_extrapolate(h[1:3], E[1:3], order)

    # For E=E0+a*x+b*x^2, x=h^p, pair intercepts are
    # r1=E0-b*x0*x1 and r2=E0-b*x1*x2. Eliminate b using
    # x2/x0, which equals (x1/x0)^2 only on geometric grids.
    denom = np.expm1(order * (np.log(h[2]) - np.log(h[0])))
    return r1 + (r1 - r2) / denom


# ---------------------------------------------------------------------------
# Grid Convergence Index (GCI)
# ---------------------------------------------------------------------------

def compute_gci(h_vals, obs_vals, order=2, safety_factor=1.25):
    """Compute Grid Convergence Index (Roache 1998).

    GCI = Fs * |E1 - E2| / (E1 * (r^p - 1))

    where r = h_coarse/h_fine, p = convergence order, Fs = safety factor.
    For two-grid Richardson: Fs=3. For three-grid: Fs=1.25.

    Returns GCI as a fraction (e.g. 0.01 = 1%).

    Args:
        h_vals: grid spacing values
        obs_vals: observable values
        order: convergence order p
        safety_factor: Roache safety factor (1.25 for 3-grid, 3 for 2-grid)

    Returns:
        GCI as a fraction, or None if computation fails
    """
    h, E = _sorted_samples(h_vals, obs_vals, order)

    h1, h2 = h[0], h[1]
    E1, E2 = E[0], E[1]

    r = h2 / h1
    if r <= 1.0:
        return None

    p = order
    denominator = E1 * np.expm1(p * (np.log(h2) - np.log(h1)))
    if abs(denominator) < 1e-30:
        return None

    return abs(safety_factor * (E1 - E2) / denominator)


# ---------------------------------------------------------------------------
# Convergence rate extraction
# ---------------------------------------------------------------------------

def extract_convergence_rates(h_vals, obs_vals, order=2):
    """Extract power-law orders from consecutive grid triples.

    Fit E(h)=E0+c*h^p to each consecutive triple, allowing unequal
    spacing ratios. Triples without a positive monotone power-law fit
    have no estimated rate; a missing rate cannot satisfy a rate assertion.

    Args:
        h_vals: grid spacing values
        obs_vals: observable values
        order: expected order (unused, for API consistency)

    Returns:
        list of (h_mid, rate) tuples for each consecutive triple,
        or empty list if fewer than 3 points
    """
    h, E = _sorted_samples(h_vals, obs_vals, order)

    if len(h) < 3:
        return []

    rates = []
    for i in range(len(h) - 2):
        e21 = E[i+1] - E[i]
        e32 = E[i+2] - E[i+1]
        if e21 == 0 or e32 == 0 or np.sign(e21) != np.sign(e32):
            continue
        a = math.log(h[i+1]) - math.log(h[i])
        b = math.log(h[i+2]) - math.log(h[i+1])
        target = math.log(abs(e32)) - math.log(abs(e21))
        # (h2^p-h1^p)/(h1^p-h0^p) = exp(p*a)*expm1(p*b)/expm1(p*a).
        # Its positive-p range starts at b/a and is strictly increasing.
        if target <= math.log(b/a):
            continue

        def log_ratio(p):
            def log_expm1(x):
                return math.log(math.expm1(x)) if x < 50 else x + math.log1p(-math.exp(-x))
            return p*a + log_expm1(p*b) - log_expm1(p*a)

        low, high = 0.0, 1.0
        while log_ratio(high) < target:
            high *= 2
        for _ in range(80):
            mid = (low + high)/2
            if log_ratio(mid) < target:
                low = mid
            else:
                high = mid
        rates.append((h[i+1], (low+high)/2))

    return rates


def max_convergence_rate(h_vals, obs_vals, order=2):
    """Maximum observed convergence rate across all consecutive grid pairs.

    This is a descriptive maximum, not an asymptotic-order certificate.
    Roundoff, cancellation and changing boundaries can increase or decrease it.

    Args:
        h_vals: grid spacing values
        obs_vals: observable values
        order: expected order

    Returns:
        (max_rate, all_rates) tuple, or (0.0, []) if insufficient data
    """
    rates = extract_convergence_rates(h_vals, obs_vals, order)
    if not rates:
        return 0.0, []
    rate_values = [r[1] for r in rates]
    return max(rate_values), rate_values


# ---------------------------------------------------------------------------
# Monotonicity check
# ---------------------------------------------------------------------------

def check_monotonic(obs_vals, direction='both'):
    """Check if observable values converge monotonically.

    Args:
        obs_vals: values ordered from finest to coarsest grid
        direction: 'increasing', 'decreasing', or 'both' (either direction)

    Returns:
        (is_monotonic, direction_found) tuple
    """
    E = np.asarray(obs_vals, dtype=float)
    if len(E) < 2:
        return True, 'flat'

    diffs = np.diff(E)
    if np.all(diffs >= -1e-14):
        return True, 'increasing'
    if np.all(diffs <= 1e-14):
        return True, 'decreasing'
    return False, 'non-monotonic'


# ---------------------------------------------------------------------------
# Absorption edge extraction
# ---------------------------------------------------------------------------

def extract_absorption_edge(spectrum, fraction=0.1):
    """Extract absorption edge from spectrum data.

    The edge is defined as the energy where absorption crosses a fixed
    fraction of the peak value, using linear interpolation.

    Args:
        spectrum: list of (energy, absorption) tuples
        fraction: fraction of peak value defining the edge (default 0.1)

    Returns:
        edge energy in same units as spectrum, or None on failure
    """
    if not spectrum:
        return None

    energies = np.array([s[0] for s in spectrum])
    absorption = np.array([s[1] for s in spectrum])

    # Only consider positive absorption
    mask = absorption > 0
    if not np.any(mask):
        return None

    peak = np.max(absorption[mask])
    threshold = fraction * peak

    # Find first crossing above threshold
    for i in range(len(absorption) - 1):
        if absorption[i] < threshold <= absorption[i + 1]:
            # Linear interpolation
            e0, e1 = energies[i], energies[i + 1]
            a0, a1 = absorption[i], absorption[i + 1]
            if abs(a1 - a0) < 1e-30:
                return e0
            return e0 + (threshold - a0) * (e1 - e0) / (a1 - a0)

    return None


# ---------------------------------------------------------------------------
# Exciton output parsing
# ---------------------------------------------------------------------------

def parse_exciton_file(filepath):
    """Parse output/exciton.dat file.

    Returns dict with lambda_opt_AA, E_binding_meV, mu_over_m0, eps_r.
    """
    try:
        data = np.loadtxt(filepath, comments='#')
        if data.ndim == 1:
            data = data.reshape(1, -1)
        if data.shape[1] >= 2:
            return {
                'lambda_opt_AA': float(data[0, 0]),
                'E_binding_meV': float(data[0, 1]),
                'mu_over_m0': float(data[0, 2]) if data.shape[1] > 2 else None,
                'eps_r': float(data[0, 3]) if data.shape[1] > 3 else None,
            }
    except (ValueError, OSError, IndexError):
        pass
    return None


# ---------------------------------------------------------------------------
# JSON diagnostics output
# ---------------------------------------------------------------------------

def write_convergence_json(results, output_path):
    """Write convergence results to JSON file.

    Args:
        results: dict with convergence data
        output_path: path to output JSON file
    """
    directory = os.path.dirname(output_path) or '.'
    os.makedirs(directory, exist_ok=True)
    temporary_path = None
    try:
        with tempfile.NamedTemporaryFile(
            mode='w',
            encoding='utf-8',
            dir=directory,
            prefix=f'.{os.path.basename(output_path)}.',
            suffix='.tmp',
            delete=False,
        ) as handle:
            temporary_path = handle.name
            json.dump(results, handle, indent=2, allow_nan=False)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary_path, output_path)
    finally:
        if temporary_path is not None and os.path.exists(temporary_path):
            os.unlink(temporary_path)


def make_convergence_report(system, observable, h_vals, obs_vals, order=2,
                            theoretical_rate=None, rate_tolerance=None,
                            gci_threshold=0.1):
    """Build a complete convergence report dict for one observable.

    Args:
        system: system name (e.g. 'S4_GaAs_AlGaAs_QW')
        observable: observable name (e.g. 'CB1_energy')
        h_vals: grid spacings
        obs_vals: observed values at each spacing
        order: FD order used
        theoretical_rate: expected theoretical rate (e.g. 2.0)
        rate_tolerance: allowed deviation from theoretical rate

    Returns:
        dict with all convergence diagnostics
    """
    h, E = _sorted_samples(h_vals, obs_vals, order)

    report = {
        'system': system,
        'observable': observable,
        'fd_order': order,
        'rate_model': 'E(h)=E0+c*h^p on each monotone triple; unequal ratios allowed',
        'asymptotic_order_certified': False,
        'grid_data': [
            {'h': float(h[i]), 'value': float(E[i])}
            for i in range(len(h))
        ],
    }

    # Richardson extrapolation
    try:
        rich_val = richardson_extrapolate(h, E, order)
        report['richardson_extrapolated'] = float(rich_val)
    except (ValueError, IndexError) as e:
        report['richardson_extrapolated'] = None
        report['richardson_error'] = str(e)

    # Three-grid Richardson if enough data
    if len(h) >= 3:
        try:
            rich3 = richardson_extrapolate_3grid(h, E, order)
            report['richardson_3grid'] = float(rich3)
        except (ValueError, IndexError):
            pass

    # GCI
    gci = compute_gci(h, E, order)
    report['gci_fraction'] = float(gci) if gci is not None else None
    report['gci_percent'] = float(gci * 100) if gci is not None else None

    # Convergence rates
    max_rate, all_rates = max_convergence_rate(h, E, order)
    report['observed_rates'] = [float(r) for r in all_rates]
    report['max_observed_rate'] = float(max_rate)

    # Rate assertion
    if theoretical_rate is not None:
        if rate_tolerance is not None:
            rate_pass = bool(all_rates and abs(max_rate - theoretical_rate) <= rate_tolerance)
            report['rate_assertion'] = {
                'theoretical': float(theoretical_rate),
                'observed_max': float(max_rate),
                'tolerance': float(rate_tolerance),
                'passed': rate_pass,
            }

    # Monotonicity
    mono, direction = check_monotonic(E)
    report['monotonic'] = bool(mono)
    report['monotonic_direction'] = direction

    # Overall pass/fail
    failures = []
    if not mono:
        failures.append('non-monotonic convergence')
    if theoretical_rate is not None and rate_tolerance is not None:
        if not all_rates:
            failures.append('no positive monotone power-law rate could be estimated')
        elif abs(max_rate - theoretical_rate) > rate_tolerance:
            failures.append(f'rate {max_rate:.2f} outside tolerance of {theoretical_rate} +/- {rate_tolerance}')
    if gci is not None and gci > gci_threshold:
        failures.append(f'GCI {gci*100:.1f}% exceeds {gci_threshold*100:.0f}%')
    report['passed'] = bool(len(failures) == 0)
    report['failures'] = failures

    return report
