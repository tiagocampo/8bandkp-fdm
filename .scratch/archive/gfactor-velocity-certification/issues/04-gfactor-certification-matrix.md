Type: grilling
Status: resolved
Parent: ../map.md
Blocked by: 01, 02, 03

## Question

What evidence is sufficient to certify the bulk, QW, and wire g-factor routes?

Choose the acceptance matrix across CB and VB targets, all supported magnetic
directions, material standard stars, bulk Roth comparisons, QW dense/FEAST
parity, wire CSR/FEAST behavior, grid/convergence studies, Kramers and symmetry
checks, and the shared velocity identities. Require certified eigenpairs and
physical state identity before any observable is accepted.

Audit and reuse the existing rung-7, QW dense/FEAST, wire, standard-star, and
TRK evidence; add only the missing gates needed to prove the contract. Decide
which results belong in CTest, which are verification/benchmark evidence, what
tolerances are physics-based, and how failures identify geometry, target pair,
operator adapter, and intermediate-state coverage. The answer must also define
the exact evidence that can be safely cited by the lecture chapters.

## Answer

The certification matrix accepts a g-factor result only after the shared
operator, certified eigenpair, physical target-pair, and complete-complement
Löwdin gates have all passed. A golden output or a plausible g-value by itself
is benchmark evidence, not certification.

### Required observable coverage

- Every confinement route must cover CB-leading and VB-leading targets where a
  valid two-dimensional Kramers doublet exists, with `g_x`, `g_y`, and `g_z`.
- The matrix includes `band_idx=1` and one non-default ordinal on a confined
  fixture, so ordinal selection is tested rather than inferred from a prefix.
- Symmetry gates are conditional: cubic bulk isotropy, ideal [001] QW in-plane
  isotropy, and circular-wire in-plane isotropy are tested only on fixtures
  whose Hamiltonian and structure possess that symmetry. No universal trend
  such as `|g_z| < |g_x|` is an acceptance rule.
- Bulk CB Roth rows use GaAs, InAsW, InSb, and GaSb, with all three axes.
- Bulk VB uses a strained GaAs fixture so the HH/LH degeneracy is resolved.
  The unstrained bulk-VB Gamma-point fixture is an expected rejection because
  its unresolved HH/LH cluster violates the two-state target contract.
- QW rows reuse `gfactor_qw_cb.toml`, `gfactor_qw_vb.toml`, and
  `gfactor_qw_inas_gaas_strained.toml`.
- Existing InAs and InSb wire standard stars remain useful benchmark rows. A
  small wire fixture with a complete spectrum is the certifying DENSE/FEAST
  parity row; large partial-FEAST wire runs are benchmark-only until they
  provide an explicit completeness certificate.

### Operator and backend gates

Hard gates cover finite values, dimensions, band-major spatial indexing,
Hermiticity, adapter metadata, and the commutator/k-derivative identities
where both constructions represent the same direction. Existing TRK tests are
reused as operator evidence, but TRK does not replace target identity or
Löwdin certification. Small QW and wire fixtures compare DENSE and FEAST
results only after both have returned a complete certified spectrum; all three
g-components and target metadata must agree.

### Evidence tiers

- **CTest:** operator invariants, Kramers/identity checks, expected rejection
  cases, Löwdin completeness/covariance checks, and small QW/wire backend
  parity.
- **Verification:** bulk Roth rows, QW CB/VB rows, and wire standard-star
  benchmarks.
- **Convergence:** all three g-components for QW and wire, with target identity
  stable across grids.

Each row is explicitly classified as `certified`, `benchmark-only`, or
`expected-rejection`. The certification report is machine-readable and records
the configuration, confinement, k-point, solver backend, matrix format, target
identity and pair spread, completeness counts, operator adapter and units per
axis, numerical residuals, g-values, reference, tolerance, and status. Failure
diagnostics additionally report intermediate-state coverage, the failed gate,
and the configured threshold.

### Tolerance policy

- structural/operator exactness: `1e-12`;
- eigensolver residual/normalization/orthogonality quality: the existing
  `1e-10` solver gate;
- DENSE/FEAST parity: `1e-6` relative with an absolute floor;
- bulk Roth agreement: `2%`;
- ordinary numerical comparisons: `5%`;
- wire convergence: the existing `20%` GCI quality threshold, not a physical
  confinement-trend claim.

Near-zero Löwdin denominators, incomplete complements, ambiguous target
identity, unresolved degeneracy, non-Hermitian response, adapter mismatch, and
basis-covariance failure are hard errors. No warning-and-skip, zero
replacement, positional fallback, or lecture citation is allowed.

The existing reusable evidence includes [`verify_8band_rung7_gfactor.py`](../../tests/integration/verify_8band_rung7_gfactor.py), [`verify_qw_gfactor_dense_feast.py`](../../tests/integration/verify_qw_gfactor_dense_feast.py), [`test_trk_sum_rule.pf`](../../tests/unit/test_trk_sum_rule.pf), [`test_wire_certified_consumers.sh`](../../tests/integration/test_wire_certified_consumers.sh), and the standard-star/convergence scripts. Their current gaps—especially positional bulk/QW slicing, the wire fallback, incomplete wire spectra, and `g_z`-only convergence—are implementation work for the handoff, not accepted evidence.
