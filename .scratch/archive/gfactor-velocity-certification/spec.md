# Shared velocity and g-factor certification

Status: complete — archived 2026-08-23; follow-ups are tracked separately

## Problem Statement

Users cannot currently tell whether a reported g-factor is attached to the
physical band-edge doublet they requested, to a complete set of intermediate
states, or to a consistently normalized operator. The bulk and QW routes use
k-derivative perturbations while the wire route uses CSR commutators, and the
two paths are described with overlapping but inconsistent momentum/velocity
terminology.

The existing g-factor implementation also selects target states by positional
pairs, duplicates the Löwdin algebra between geometry routes, and warns and
skips near-zero denominators. A plausible numerical value can therefore be
written even when the target identity is ambiguous, the eigenspectrum is
incomplete, the response is non-Hermitian, or an important intermediate state
was omitted. Existing benchmark and regression results demonstrate useful
physics, but do not certify those contracts.

## Solution

Introduce one shared velocity-observable seam and one shared certified
g-factor core. Geometry-specific adapters provide a canonical raw operator,
`M_alpha = hbar v_alpha = dH/dk_alpha`, in eV Angstrom. The g-factor core
selects a physical two-dimensional Kramers target, requires a complete
complement of certified eigenpairs, performs Hermitian second-order Löwdin
partitioning, and projects the signed response in fixed laboratory axes.

Bulk, QW, and wire routes then consume the same contracts while retaining
their existing Hamiltonian construction and matrix-format choices. Every
accepted result carries enough provenance to distinguish certification from a
benchmark or illustrative output. Every missing, ambiguous, incomplete, or
non-Hermitian case fails explicitly with context-rich diagnostics.

The handoff also synchronizes the lecture material. Chapter 05 is the primary
g-factor teaching surface; shared operator and evidence claims in dependent
chapters are updated from the accepted certification matrix. Raw
band-structure claims are audited separately, and unsupported figures or
tables are labelled illustrative or removed rather than presented as proof.

## User Stories

1. As a bulk semiconductor user, I want the CB-leading g-factor to be computed for the physical Gamma-point doublet, so that the result is not tied to an accidental eigenvector position.
2. As a bulk semiconductor user, I want all three signed g-components, so that cubic isotropy can be tested without discarding tensor information.
3. As a bulk VB user, I want an unresolved HH/LH cluster to be rejected, so that a g-factor is not assigned to an arbitrarily split multiplet.
4. As a strained-material user, I want a valid strained VB doublet to be selectable by physical identity, so that strain-resolved band edges can be certified.
5. As a QW user, I want CB-leading and VB-leading targets ranked independently, so that broken-gap alignment does not require a global spectral gap.
6. As a confined-structure user, I want `band_idx` to mean a physical doublet ordinal, so that changing eigensolver ordering cannot change the requested subband.
7. As a user of a mixed-character structure, I want the CB/VB character weights and dominance decision recorded, so that I can understand why a target was accepted or rejected.
8. As a user at zero magnetic field, I want the target represented as a two-dimensional Kramers eigensubspace, so that arbitrary rotations of degenerate eigenvectors do not change the observable.
9. As a user facing a degeneracy larger than two states, I want a hard failure, so that the implementation never splits a multiplet by convention.
10. As a bulk user, I want the k-derivative adapter to expose a raw eV-Angstrom operator, so that unit conversion is explicit and auditable.
11. As a QW user, I want the g-factor route to use canonical k-derivatives on all three axes, while optical ISBT retains an explicit confined-direction commutator route, so that the two observables are not conflated.
12. As a wire user, I want transverse commutators and the free propagation-direction `g3` derivative to share one contract, so that the wire is treated as 2D-confined with free propagation in z.
13. As a developer, I want matrix representation to remain independent of the adapter and eigensolver backend, so that dense and CSR consumers can be certified without duplicating physics formulas.
14. As a downstream consumer, I want non-finite, dimensionally inconsistent, non-Hermitian, or adapter-mismatched operators to fail, so that silent zero or positional repair cannot contaminate an observable.
15. As a g-factor user, I want the complete orthogonal complement of the target doublet included in Löwdin partitioning, so that CB, VB, SO, and mixed-character intermediate states are not silently truncated.
16. As a g-factor user, I want near-zero Löwdin denominators to fail with context, so that a warning-and-skip result is never mistaken for a certified response.
17. As a g-factor user, I want the Hermitian symmetrized denominator used for a target subspace, so that the effective response remains physically consistent for degenerate states.
18. As a g-factor user, I want the signed response projected in fixed laboratory axes, so that anisotropy and sign are preserved without absolute-value or principal-axis repair.
19. As a developer, I want the effective response and spin projection to be covariant under unitary rotations inside the target pair, so that eigensolver basis choices cannot affect the reported tensor.
20. As a validation maintainer, I want bulk CB results compared with Roth for GaAs, InAsW, InSb, and GaSb, so that the analytical reference limit remains covered.
21. As a validation maintainer, I want QW and wire tests to cover all three axes and valid CB/VB targets, so that certification is not inferred from a single default component.
22. As a backend maintainer, I want small complete QW and wire cases compared across dense and FEAST/CSR routes, so that backend parity is evidence rather than assumption.
23. As a convergence maintainer, I want all three g-components and target identity checked across grids, so that convergence cannot be claimed from `g_z` alone.
24. As a test author, I want expected-rejection fixtures for ambiguous identity, unresolved degeneracy, incomplete spectra, and near-zero denominators, so that hard-failure behavior remains intentional.
25. As a user reading a report, I want each result labelled certified, benchmark-only, or expected-rejection, so that a golden output cannot be confused with a contract proof.
26. As a user debugging a failure, I want geometry, k-point, target request, backend, matrix format, adapter, units, completeness, and failed threshold in the diagnostic, so that I can correct the input without guessing.
27. As a student, I want Chapter 05 to distinguish raw k-derivative matrices, momentum matrices, and physical velocity, so that the units and normalization are not conflated.
28. As a student, I want the lecture to teach Kramers pairs as degenerate subspaces rather than stable spin-up/spin-down vectors, so that the explanation matches the certified calculation.
29. As a lecture maintainer, I want quantitative figures and tables tied to stable test/configuration provenance, so that unsupported output is not presented as reproducible evidence.
30. As a documentation maintainer, I want raw band-structure claims audited independently from physical validation, so that numerical certification and Hamiltonian/material correctness are not conflated.

## Implementation Decisions

- The shared deep seam is a `velocity_observables` module with a
  `velocity_operator` result that records axis, source adapter, units, matrix
  representation, dimensions, Hermiticity diagnostics, and equivalence
  residuals.
- The canonical shared quantity is the raw operator
  `M_alpha = hbar v_alpha = dH/dk_alpha` in eV Angstrom. The shared builder
  never silently divides by hbar. Physical velocity is an explicitly named
  consumer conversion, and momentum terminology is reserved for an explicit
  `m0 v_alpha` rescaling.
- Bulk and QW g-factor routes use the k-derivative construction for x, y,
  and z. Wire uses CSR commutators for confined x/y and the `g3` k-derivative
  for free z. The supported perturbation names remain `g` and `g3`; `g1` and
  `g2` are not introduced.
- QW optical ISBT may request the explicit z CSR commutator through the
  `optical_route` setup path. This alternate observable route is metadata-
  labelled `commutator` and is never silently substituted into g-factor.
- Wherever two adapters represent the same direction, certification compares
  dimensions, finiteness, band-major spatial indexing, Hermiticity, and a
  normalized matrix residual. An unavailable coordinate is represented by an
  explicit zero operator only when the geometry contract says that coordinate
  does not exist; unexpected absence is a hard failure.
- The g-factor consumer owns the `hbar^2/(2m0)` normalization and the
  free-electron term. The shared operator seam owns neither g-factor nor
  optical prefactors. Later optical work may explicitly convert the same raw
  operator to physical velocity without receiving a pre-divided matrix.
- The target is a two-dimensional Kramers eigensubspace at a
  time-reversal-invariant k-point. `which_band = 0` selects CB-leading
  doublets and `which_band = 1` selects VB-leading doublets. Identity is based
  on strict dominance of projection weight onto the CB basis manifold (bands
  7–8) versus the VB/SO manifold (bands 1–6), with mixedness retained in the
  provenance.
- `band_idx` is a one-based physical doublet ordinal. CB-leading doublets are
  ranked upward from the CB edge; VB-leading doublets are ranked downward from
  the VB edge. Broken-gap structures use independent CB and VB edge searches;
  no global-gap or largest-gap heuristic is permitted.
- Pair certification requires energy degeneracy within the configured
  numerical tolerance and closure under the fixed basis time-reversal map.
  Individual eigenvectors may rotate within the pair, but a cluster larger
  than two states is rejected.
- The shared `lowdin_gfactor` depth consumes the certified target projector
  and the complete orthogonal complement. The complement includes every
  certified CB, VB, SO, and mixed-character state outside the target. A
  partial spectrum is accepted only with an explicit completeness certificate.
- Löwdin denominators use the Hermitian symmetrized form
  one-half times the sum of the two target-state reciprocal energy
  differences. For a certified degenerate target this reduces to the common
  target energy denominator. Near-zero terms are hard errors; they are not
  skipped, regularized, or replaced.
- The shared core assembles the antisymmetric cross-direction response, owns
  target-subspace projection and `hbar^2/(2m0)` normalization, and checks
  Hermiticity, nonzero spin-projection norm, and basis-covariance residual.
  Existing Zeeman and basis conventions remain unchanged.
- Downstream consumers receive either a certified result or an explicit
  failure. Failure diagnostics include confinement, k-point, requested target,
  candidate energies and spreads, identity weights, backend, matrix format,
  operator adapter and units, intermediate-state counts, completeness, failed
  gate, and threshold.
- Evidence is separated into `certified`, `benchmark-only`, and
  `expected-rejection`. The machine-readable report records configuration,
  confinement, target identity, pair spread, completeness, adapter and units
  per axis, solver quality, g-components, reference, tolerance, and status.
- Existing `which_band` and `band_idx` inputs retain their names but acquire
  the strict physical semantics above. No new configuration switch is added
  merely to preserve a legacy fallback.
- Lecture terminology follows the same boundary: “raw k-derivative matrix”
  for `M_alpha`, “physical velocity” only after explicit conversion, and
  “momentum matrix” only for explicit momentum rescaling. Roth is an
  analytical bulk reference, not an exact claim for every full 8-band route.

## Testing Decisions

- Tests assert externally observable behavior: accepted target identity,
  operator units and dimensions, signed g-components, provenance, failure
  status, and diagnostic context. They do not assert private allocations,
  cache layout, or duplicated implementation details.
- The operator seam receives focused unit coverage for commutator Hermiticity,
  band-major spatial indexing, finite values, unavailable coordinates,
  k-derivative/commutator equivalence, and metadata. The existing TRK/sum-rule
  tests remain supporting evidence rather than a substitute for the new
  contract.
- The target and Löwdin core receives synthetic unit coverage for strict
  CB/VB dominance, mixed-character ties, Kramers closure, clusters larger than
  two, complete-complement counting, denominator rejection, Hermiticity, and
  unitary basis covariance.
- Integration tests exercise the public g-factor route for bulk, QW, and wire
  configurations. They verify all three axes, target metadata, complete
  intermediate coverage, and context-rich expected failures.
- Bulk verification reuses the Roth benchmark pattern for GaAs, InAsW, InSb,
  and GaSb, with a 2% analytical tolerance and conditional cubic isotropy.
  Strained GaAs supplies the valid VB case; unresolved unstrained bulk VB is
  an expected rejection.
- QW verification covers CB, VB, strained QW, non-default confined ordinals,
  dense/CSR or FEAST parity, and conditional [001] in-plane isotropy. It does
  not make a universal confinement-trend claim.
- Wire verification covers InAs and InSb standard-star evidence, a small
  complete-spectrum backend-parity fixture, transverse commutators, free-z
  `g3`, and rejection of incomplete energy windows. Large partial spectra are
  benchmark-only until completeness is proven.
- The certification matrix is split across CTest, verification, and
  convergence labels. CTest owns structural invariants and rejection cases;
  verification owns Roth, QW, and standard-star physics; convergence owns all
  three components and stable target identity across grids.
- The tolerance policy is structural/operator `1e-12`, existing solver
  quality `1e-10`, dense/FEAST parity `1e-6` relative with an absolute floor,
  Roth `2%`, ordinary numerical comparisons `5%`, and the existing wire GCI
  quality threshold of `20%`. These are evidence labels, not silent repair
  thresholds.
- Lecture checks use stable test/configuration provenance and require both
  numerical certification and applicable physical validation for quantitative
  claims. Unsupported outputs remain illustrative or are removed.

## Out of Scope

- Certifying optical absorption, gain, spontaneous emission, ISBT, excitonic
  optical corrections, or spin-resolved optical accumulation beyond defining a
  reusable raw-operator contract and synchronizing shared terminology.
- Reworking strain, external-field application, topology/BdG, Pfaffian,
  Majorana, or other observables not required by the g-factor route.
- Changing the fixed eight-band basis ordering, k.p block table, Bir–Pikus
  formulas or table, Zeeman table, material parameters, finite-difference
  stencils, or the completed diagonalization result contract.
- Supporting generalized multiplets larger than a Kramers doublet.
- Preserving positional target selection, largest-gap fallback, warning-and-
  skip denominators, zero replacement, or incomplete-spectrum consumption.
- Treating old plots, copied output, or a passing lecture script as
  certification without current machine-readable provenance.

## Further Notes

The six resolved wayfinder decisions in this feature directory are the design
authority for this spec. Implementation tickets are numbered from 07 onward
so those closed decision files and their map links remain stable.

The intended execution order is shared operator, certified target/Löwdin core,
parallel bulk/QW/wire route integration, cross-geometry evidence, then lecture
handoff and the broader raw-band audit. The current dirty and untracked
worktree state is unrelated to this spec and must be preserved by implementers.
