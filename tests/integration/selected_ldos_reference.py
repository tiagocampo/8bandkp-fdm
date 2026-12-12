"""Independent floating-point resolvent sanity checks, never certification."""
import math
from pathlib import Path
import numpy as np


def read_blocks(path):
    header = {}
    entries = {}
    for line in Path(path).read_text().splitlines():
        if " = " in line:
            key, value = line.split(" = ", 1)
            assert key not in header, ("duplicate header", key)
            header[key] = value
        else:
            label, i, j, re, im = line.split()
            assert label in ("A", "T"), label
            key = label, int(i), int(j)
            assert key not in entries, ("duplicate coefficient", key)
            value = complex(float(re), float(im))
            assert math.isfinite(value.real) and math.isfinite(value.imag), key
            entries[key] = value
    assert set(header) == {"schema", "block_dimension", "sites", "selected_field_T", "pitch_A", "eta_eV"}
    assert header["schema"] == "selected-ldos-blocks-v1"
    d = int(header["block_dimension"])
    assert d == 8 and int(header["sites"]) == 400
    assert float(header["selected_field_T"]) == .631
    assert float(header["pitch_A"]) == 200 and float(header["eta_eV"]) == 1e-6
    assert set(entries) == {(label, i, j) for label in ("A", "T")
                            for i in range(1, d + 1) for j in range(1, d + 1)}
    a, t = (np.array([[entries[label, i, j] for j in range(1, d + 1)]
                     for i in range(1, d + 1)]) for label in ("A", "T"))
    assert np.max(np.abs(a - a.conj().T)) <= 1e-12, "non-Hermitian onsite"
    return header, a, t


def diagonal_resolvent(a, t, sites, energy=0., eta=1e-6):
    """G_jj = (z-A-T† g_left T-T g_right T†)^-1, open ends."""
    assert sites > 0 and math.isfinite(eta) and eta > 0
    a, t = np.asarray(a), np.asarray(t)
    assert a.shape == t.shape and a.ndim == 2 and a.shape[0] == a.shape[1]
    assert np.isfinite(a).all() and np.isfinite(t).all()
    z = (energy + 1j * eta) * np.eye(len(a)) - a
    th = t.conj().T
    left = np.empty((sites, *a.shape), complex)
    right = np.empty_like(left)
    left[0] = np.linalg.inv(z)
    right[-1] = np.linalg.inv(z)
    for j in range(1, sites):
        left[j] = np.linalg.inv(z - th @ left[j - 1] @ t)
        right[sites - 1 - j] = np.linalg.inv(z - t @ right[sites - j] @ th)
    diagonal = np.empty_like(left)
    for j in range(sites):
        local = z.copy()
        if j:
            local -= th @ left[j - 1] @ t
        if j + 1 < sites:
            local -= t @ right[j + 1] @ th
        diagonal[j] = np.linalg.inv(local)
    assert np.isfinite(diagonal).all()
    return diagonal


def contact_reference(a, t):
    rho = -np.trace(diagonal_resolvent(a, t, 400), axis1=1, axis2=2).imag / np.pi
    assert np.isfinite(rho).all() and np.min(rho) >= 0
    # Match the physical diagnostic: all Nambu modes, mean per site.
    return {name: float(np.mean(rho[region])) for name, region in
            (("left_zero", slice(0, 20)), ("center_zero", slice(194, 204)),
             ("right_zero", slice(380, 400)))}


def check_contact_reference(intervals, a, t):
    ref = contact_reference(a, t)
    ref["center_left_ratio"] = ref["center_zero"] / ref["left_zero"]
    ref["center_min_end_ratio"] = ref["center_zero"] / min(ref["left_zero"], ref["right_zero"])
    for name, value in ref.items():
        lo, hi = intervals[name]
        assert lo < value < hi, ("same-block reference outside enclosure", name, lo, value, hi)
    return ref


def exact_reference_endpoints(a, t):
    """Fraction matrix product W† H W; independent of scalar endpoint formulas."""
    from fractions import Fraction as F
    n = len(a)
    m = n // 2
    zero = F(0), F(0)
    def add(x, y): return x[0] + y[0], x[1] + y[1]
    def conj(x): return x[0], -x[1]
    def mul(x, y): return x[0]*y[0] - x[1]*y[1], x[0]*y[1] + x[1]*y[0]
    def total(xs):
        result = zero
        for x in xs: result = add(result, x)
        return result
    def mm(x, y):
        return [[total(mul(x[i][k], y[k][j]) for k in range(n))
                 for j in range(n)] for i in range(n)]
    def adj(x): return [[conj(x[j][i]) for j in range(n)] for i in range(n)]
    def pf(s, idx):
        if not idx: return F(1)
        return sum((1 if j % 2 else -1) * s[idx[0]][idx[j]] * pf(s, idx[1:j]+idx[j+1:])
                   for j in range(1, len(idx)))
    a, t = ([[ (F(float(v.real)), F(float(v.imag))) for v in row] for row in mat]
            for mat in (a, t))
    w = [[zero for j in range(n)] for i in range(n)]
    for i in range(m):
        w[i][i] = w[i+m][i] = F(1), F(0)
        w[i][i+m] = F(0), F(1)
        w[i+m][i+m] = F(0), F(-1)
    assert all(a[i][j] == conj(a[j][i]) for i in range(n) for j in range(n))
    endpoints = []
    td = adj(t)
    for sign in (1, -1):
        h = [[add(a[i][j], mul((F(sign), F(0)), add(t[i][j], td[i][j])))
              for j in range(n)] for i in range(n)]
        k = mm(adj(w), mm(h, w))
        s = [[v[1] for v in row] for row in k]
        assert all(s[i][j] == -s[j][i] for i in range(n) for j in range(n))
        endpoints.append(pf(s, list(range(n))))
    def defect(mat):
        return max(abs(v[0])+abs(v[1]) for i in range(n) for j in range(n)
                   for v in [add(mat[i][j], conj(mat[(i+m)%n][(j+m)%n]))])
    return endpoints, F(n, 2) * (defect(a) + 2 * defect(t))


def check_lattice_reference(path, a, t, window):
    from fractions import Fraction as F
    values = {}
    for line in Path(path).read_text().splitlines():
        key, value = line.split(" = ", 1)
        assert key not in values, ("duplicate lattice field", key)
        values[key] = value.strip()
    assert float(values["selected_field_T"]) == .631 and float(values["pitch_A"]) == 200
    assert values["reference_scope"] == "canonical_reference"
    assert values["reference_physical_certificate"] == "F"
    assert values["gap_status"] == values["reference_status"] == "0"
    assert all(values[key] == "T" for key in
               ("gap_valid", "reference_enclosures_valid", "reference_gap_valid", "reference_resolved"))
    endpoints, defect = exact_reference_endpoints(a, t)
    assert defect <= F(float(values["reference_phs_defect_upper_eV"]))
    for key, exact in zip(("reference_pf_zero", "reference_pf_pi"), endpoints):
        lo, hi = (F(float(values[key+suffix])) for suffix in ("_lower", "_upper"))
        assert lo <= exact <= hi, (key, lo, exact, hi)
        assert lo * hi > 0, "unresolved endpoint sign"
    signs = [(v > 0) - (v < 0) for v in endpoints]
    assert int(values["reference_sign_product"]) == signs[0] * signs[1]
    lo, hi = (float(values["gap_"+s+"_eV"]) for s in ("lower", "upper"))
    delta = float(values["reference_phs_defect_upper_eV"])
    assert 0 <= delta < lo <= hi and all(map(math.isfinite, (delta, lo, hi)))
    assert 0 < F(float(values["reference_gap_lower_eV"])) <= F(lo) - F(delta)
    assert F(float(values["reference_gap_upper_eV"])) >= F(hi) + F(delta)
    # The diagnostic uses the same raw global gap to set its capped half-gap window.
    half = .5 * hi
    assert min(5e-4, half) <= window <= min(5e-4, np.nextafter(half, math.inf))
    return {"scope": "canonical_reference", "physical_certificate": False,
            "exact_endpoint_signs": signs, "exact_phs_defect_bound_eV": float(defect),
            "raw_global_gap_eV": [lo, hi], "original_phs_exact": defect == 0}
