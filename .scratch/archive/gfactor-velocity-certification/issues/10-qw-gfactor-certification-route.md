# 10 — QW G-Factor Certification Route

Status: resolved
Blocked by: 08

**What to build:** The QW g-factor route certifies CB and VB subband doublets
for dense and sparse/FEAST representations. All three g-factor axes use the
canonical Kane k-derivative; the optical ISBT consumer has an explicit,
separate QW commutator route.

- [x] Existing CB, VB, and strained QW fixtures produce certified all-axis results with target identity and pair metadata.
- [x] `band_idx = 1` and a non-default confined doublet ordinal are selected by physical ranking, not raw eigenvector position.
- [x] Dense and FEAST/CSR cases agree only when both provide complete certified spectra; incomplete windows fail before Löwdin evaluation.
- [x] Conditional [001] in-plane isotropy is checked on the appropriate symmetric fixture, without imposing a universal confinement trend.
- [x] QW g-factor diagnostics report k-derivative provenance on all axes,
  units, and matrix representation.
- [x] QW optical spectra retain an explicit z commutator route without
  changing the g-factor operator.

## Answer

The QW production route now uses the shared certified target selector and
Löwdin core. It lifts the canonical spin operators into the band-major QW
layout with the QW spin phase adapter, uses the explicit QW Kramers map, and
retains native velocity representations during Löwdin assembly (CSR SpMV for
QW operators, dense apply where appropriate). The QW certificate records the
target pair, physical identity, complement count, Kramers/covariance residuals,
all-axis g components, and per-axis operator provenance.

The issue-10 verifier now checks finite pair/g metadata, distinct physical
ordinal selection, exact k-derivative provenance on all QW g-factor axes, full
8N coverage, exact repository CB/VB/strained fixtures, conditional [001]
isotropy, and a diagnostic-specific incomplete-window rejection. The legacy
rung-7 universal `|g_z| < |g_x|` assertion was removed.

The previous QW z commutator was rejected as a g-factor operator: on the
finite-difference grid, `-i[z,D_fd]` is not the identity and produced a
spurious homogeneous-GaAs result of about `+4.11`, while the canonical
derivative route gives the expected small negative bulk-like value. The
commutator remains available only through
`setup_build_velocity_matrices(..., optical_route=.true.)` for QW ISBT
spectra, whose existing regression is preserved.

The physical QW row now uses the resolved 161-point GaAs/AlGaAs fixture
(approximately 80 points across the 20 nm well): `g_x = g_y = -0.2041` and
`g_z = -0.2404`. It passes two independent literature checks: the in-plane
20-nm value from Snelling et al. (`-0.44 +/- 0.35`) and the published
growth-axis fit evaluated at the independently computed optical transition
energy (`E_opt = 1.540933 eV`, predicted `g_z = -0.3719`, residual `0.1315`
with the documented 0.15 model/experiment tolerance). The earlier 41-point
value remains in the convergence sweep and is not the physical anchor.

A separate homogeneous-GaAs QW bulk-limit sweep reaches
`g_x = g_y = -0.3042`, `g_z = -0.3084` at 161 points, against the certified
bulk value `-0.3150`. This checks the sign, isotropy, and expected bulk limit
without treating the confined value as a hardcoded oracle.

Evidence:

- `ctest --test-dir build -R '^(test_gfactor_certification|regression_gfactor_cb|regression_gfactor_qw_vb|regression_gfactor_no_optics|verification_bulk_gfactor_certification|verification_qw_gfactor_dense_feast)$' --output-on-failure` — 6/6 passed.
- `OMP_NUM_THREADS=6 ctest --test-dir build -L unit --output-on-failure` — 56/56 passed.
- `python3 tests/integration/verify_qw_gfactor_dense_feast.py build /data/8bandkp-fdm` — passed, including the exact repository fixtures and incomplete-spectrum rejection.
- `ctest --test-dir build -R '^verification_cross_geometry_certification_matrix$' --output-on-failure` — passed with the resolved QW mesh, external x/y + growth-axis checks, and homogeneous-QW bulk-limit sweep.
