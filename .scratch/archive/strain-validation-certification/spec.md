# Deep strain and self-consistent validation certification

Status: substantially complete — archived 2026-08-23; blocked leftovers are tracked separately

## Problem Statement

Users need an evidence-backed answer to a narrower question than “does the
solver run?”: whether Bir–Pikus strain and the self-consistent
Schrödinger–Poisson (SP) loop produce physically identified, numerically
reproducible results that are safe for later optical consumers.

The existing evidence is uneven. Homogeneous bulk strain has strong analytical
and cross-code support, QW strain has useful but incomplete subband identity
and convergence evidence, and wire strain has operational output without a
boundary-matched elasticity reference. SP output can look converged while
charge conservation, the electrostatic residual, raw profiles, or Fermi-level
reproducibility remain unproven. A passing executable, plot, or iteration
count must not promote an ambiguous or incomplete result to physical
validation.

The certification must also preserve the repository’s fixed basis ordering,
Bir–Pikus scalar contract, strain insertion table, material parameters, and
representation distinctions. It must distinguish physical validation from
numerical certification, benchmark evidence, and expected rejection.

## Solution

Publish one machine-readable strain/SP evidence contract at the highest shared
seam between route-specific verifiers and downstream documentation. Each row
records its fixture, confinement, material system, mismatch sign, physical
target identity, backend, matrix representation, reference, tolerance,
convergence status, artifacts, and separate numerical and physical statuses.

Certify homogeneous bulk for both mismatch signs, certify the first QW strain
route with physical character tracking and reduced backend parity, and retain
current wire strain as benchmark-only or expected-rejection until a
boundary-matched elasticity fixture is implemented and audited. Certify the
existing GaAs/AlAs QW SP baseline through charge neutrality, independently
recomputed Poisson residuals, raw electrostatic profiles, fixed-Fermi control,
and grid/k_parallel refinement.

Expose a strict downstream boundary: a strain-only QW is the first eligible
optical candidate; SP requires its own provenance handoff; combined strain+SP,
strained wire, and bulk SP remain benchmark-only or rejected in this effort.
The certification does not claim that optical accumulation itself is correct.

## User Stories

1. As a bulk semiconductor user, I want compressive InAs/GaAs strain checked,
   so that the common production case has a physical reference.
2. As a bulk semiconductor user, I want tensile GaAs/InP strain checked, so
   that the certification does not infer the opposite mismatch sign.
3. As a bulk user, I want matched strained and unstrained runs, so that
   strain-induced shifts are separated from an energy-reference offset.
4. As a bulk user, I want analytical Bir–Pikus shifts reported for CB, HH,
   LH/SO-mixed branches, and SO response where resolved, so that each claim
   has an explicit physical reference.
5. As a bulk user, I want kdotpy comparison for both signs, so that formula
   agreement is independently checked.
6. As a bulk user, I want Kramers pairing and HH/LH ordering checked, so that
   a sorted spectrum is not mistaken for a physical identity proof.
7. As a QW user, I want the VB/CB manifold boundary taken from the configured
   band count, so that CB-leading and VB-leading targets are selected from
   the intended manifolds.
8. As a QW user, I want HH, CB, and LH/SO identity derived from normalized
   basis-character weights, so that subband crossings do not silently change
   the meaning of a row.
9. As a QW user, I want ambiguous mixed-character clusters rejected, so that
   no arbitrary positional label becomes a physical claim.
10. As a QW user, I want a matched InAs/GaAs compressive fixture and an
    unstrained control, so that confined response is compared against a known
    baseline.
11. As a QW user, I want the homogeneous Bir–Pikus limit reported beside the
    confined response, so that confinement and strain effects are not
    conflated.
12. As a convergence maintainer, I want QW grid refinement at multiple point
    counts, so that a single stable-looking subband is insufficient evidence.
13. As a numerical maintainer, I want a zero-mismatch QW control, so that
    additive strain insertion is verified without an external material claim.
14. As a backend maintainer, I want one reduced strained QW fixture compared
    between dense and FEAST/CSR representations, so that representation parity
    is tested without duplicating every expensive row.
15. As a wire user, I want current wire strain output labelled benchmark-only
    when no matching elasticity reference exists, so that plausible signs are
    not presented as validation.
16. As a wire user, I want incomplete spectra, non-finite output, and
    ambiguous band character to fail closed, so that an operational run cannot
    become a physical edge claim.
17. As a wire maintainer, I want the future physical reference to match the
    wire’s geometry, interfaces, axial prescription, and free-sidewall
    boundaries, so that the comparison is physically meaningful.
18. As a wire maintainer, I want the reference axis permutation recorded, so
    that the [100] reference is not compared to the repository’s wire axes by
    assumption.
19. As a wire maintainer, I want component-wise strain, invariant, edge-shift,
    and equilibrium-residual artifacts, so that tensor and PDE claims can be
    independently audited.
20. As a validation maintainer, I want the selected De Caro–Tapfer [100]
    rectangular fixed-axial fixture documented, so that future wire work has a
    concrete destination.
21. As a physics maintainer, I want `compute_bp_scalar` and the strain table
    to remain the only sources of Bir–Pikus shifts and insertion topology, so
    that validators cannot drift from production physics.
22. As a physics maintainer, I want Hermiticity and finiteness checked in
    dense QW and CSR wire insertion, so that representation defects fail
    before downstream observables consume them.
23. As a representation maintainer, I want dense and CSR QW operators
    compared element-wise at Gamma, finite in-plane k, and after cache reuse,
    so that parity covers both static and updated values.
24. As a validation maintainer, I want eigenpair residual, normalization,
    orthogonality, and projector checks for selected QW subspaces, so that
    agreement of energies alone is insufficient.
25. As a test author, I want missing eigenvalues, character rows, Kramers
    partners, and required artifacts to produce explicit rejection, so that
    evidence fails closed.
26. As an SP user, I want a bounded, reproducible GaAs/AlAs QW baseline, so
    that the first self-consistent certificate has a fixed physical scope.
27. As an SP user, I want the baseline to specify doping, temperature,
    k_parallel sampling, Fermi policy, grid, and Poisson boundaries, so that a
    “converged” result is reproducible.
28. As an SP user, I want charge-neutrality mode to compare integrated carrier
    charge with integrated doping, so that occupation is part of the fixed
    point.
29. As an SP user, I want fixed-Fermi mode as a secondary repeatability
    control, so that imposed chemical potential behavior is tested separately
    from neutrality.
30. As an SP user, I want the raw electrostatic potential and charge profiles
    preserved, so that the Poisson result can be independently recomputed.
31. As an SP user, I want Dirichlet boundary values checked directly, so that
    boundary behavior is not inferred from a convergence log.
32. As an SP user, I want a zero-doping flat-band control, so that zero charge
    and zero potential are verified in the simplest limit.
33. As an SP user, I want the Fermi level and CB-edge response recorded, so
    that occupation and spectral response are both visible.
34. As a convergence maintainer, I want spatial-grid and k_parallel ladders,
    so that numerical stability is measured rather than assumed.
35. As a convergence maintainer, I want non-monotonic Fermi, charge, and
    subband observables reported as uncertainty, so that monotonicity is not
    invented as a universal physical law.
36. As an SP maintainer, I want non-convergence, incomplete spectra, missing
    profiles, and non-finite values to fail explicitly, so that iteration count
    cannot mask an invalid fixed point.
37. As a lecture maintainer, I want quantitative strain and SP claims to point
    to accepted evidence rows, so that teaching material does not promote
    illustrative output.
38. As a downstream optics maintainer, I want fixture provenance, state
    identity, profiles, Fermi policy, and solver representation carried into
    the handoff, so that a valid upstream row cannot be detached from its
    inputs.
39. As a downstream optics maintainer, I want velocity operators rebuilt from
    the final profile at each optical k-point, so that stale operators are not
    treated as certified data.
40. As a downstream optics maintainer, I want combined strain+SP and strained
    wire routes clearly excluded, so that certificates are not composed without
    a matched reference.
41. As a user reading a report, I want every row labelled physically validated,
    numerically certified, benchmark-only, or expected-rejection, so that the
    strength of a claim is visible.
42. As a user debugging a failed certificate, I want the fixture, target,
    representation, reference, failed gate, and threshold in the diagnostic,
    so that the failure is actionable.

## Implementation Decisions

- The shared seam is the evidence ledger and its publication validator. Route
  verifiers own physics-specific extraction; the matrix gate owns schema,
  provenance, status vocabulary, duplicate identifiers, and fail-closed
  promotion rules.
- Evidence tiers are distinct: `physically_validated` requires an independent
  reference or accepted convergence/control contract; `numerically_certified`
  proves complete finite reproducible computation and numerical gates;
  `benchmark_only` records useful output without a physical oracle;
  `expected_rejection` records an intentional invalid or unsupported case.
- Absolute strained energy eigenvalues remain provenance. Matched
  strained-minus-unstrained shifts are the primary strain observable, with
  common energy-reference offsets reported separately.
- The fixed eight-band basis remains bands 1–4 VB, 5–6 SO, and 7–8 CB.
  Physical targets are Kramers subspaces or character-defined manifolds, not
  unqualified sorted positions.
- Bulk certification uses matched InAs/GaAs compressive and GaAs/InP tensile
  fixtures, analytical [001] Bir–Pikus shifts, kdotpy parity, Kramers checks,
  sign/order checks, and explicit offset reporting.
- QW certification uses the InAs/GaAs compressive fixture, a matched
  unstrained run, a GaAs/GaAs zero-mismatch control, FD refinement at the
  accepted grid ladder, `parts.dat` character identity, Kramers pairing, and a
  reduced dense-versus-FEAST/CSR parity fixture. A tensile QW is not required
  until it has an independent reference.
- QW manifold selection uses the configured `num_vb` boundary. Normalized
  character weights identify CB, HH, and LH/SO targets; crossings,
  unresolved clusters, missing partners, and incomplete evidence reject the
  row.
- Dense QW insertion and CSR wire insertion must be finite and Hermitian.
  Dense-QW/CSR-QW operator parity is checked only where both production
  representations implement the same fixture. No dense/CSR wire parity claim
  is invented.
- The wire route is not physically validated by the homogeneous [001]
  biaxial limit. Current wire rows remain benchmark-only or expected-rejection
  because the active PDE’s axis mapping and total-traction treatment are not
  boundary-matched to that oracle.
- The first future physical wire fixture is the De Caro–Tapfer [100]
  rectangular fixed-axial Fourier reference, with symmetric core-shell
  regions, coherent interfaces, free transverse sidewalls, explicit axis
  permutation, and preserved displacement/stress data sufficient to recompute
  equilibrium and boundary-traction residuals.
- The first SP certificate is a 100 Angstrom GaAs QW with AlAs barriers,
  uniform well donor doping of 5e18 cm^-3, 300 K, 41 odd k_parallel samples
  through 0.2 Angstrom^-1, second-order finite differences, 101 grid points,
  and zero-valued Dirichlet boundaries.
- Charge-neutrality is the primary SP mode. Fixed-Fermi mode at the configured
  value is a secondary control. The charged row requires integrated
  electron-minus-hole charge to match integrated donor-minus-acceptor doping
  within 1%; the zero-doping control uses an absolute residual.
- SP acceptance requires an explicit converged flag, potential-update
  convergence, finite complete eigenpairs, finite charge and potential
  profiles, exact boundary values, an independently recomputed discrete
  Poisson residual, and reproducible Fermi-level evidence.
- Grid refinement uses the accepted 51/81/101 spatial controls and the
  21/41/81 k_parallel controls. Fermi, charge, and subband variation is
  retained as diagnostic uncertainty; monotonicity is not an acceptance rule.
- The SP evidence payload includes the final profile, Fermi level, convergence
  summary, raw potential, charge profile, and independently recomputed
  residual. A log or iteration count alone is insufficient.
- The downstream boundary permits a physically validated strain-only QW
  optical candidate when its full fixture matches an accepted row. An SP
  optical candidate requires a separate certified SP handoff. Combined
  strain+SP, strained wire, and bulk SP remain benchmark-only or rejected.
- Optical accumulation, gain, spontaneous emission, ISBT, spin-resolved
  spectra, and new strain or SP physics are not part of this certification.

## Testing Decisions

- Tests assert external evidence behavior: physical target identity, shifts,
  conservation, residuals, convergence metadata, artifact completeness,
  status promotion, and explicit rejection. They do not assert private cache
  layout or duplicate production formulas.
- Existing Bir–Pikus unit tests remain the formula and QW strain-control
  prior art. Existing dense-QW and CSR-wire Hamiltonian tests provide the
  Hermiticity gates.
- Bulk integration validation remains the analytical and kdotpy cross-code
  prior art, with separate compressive and tensile rows and persisted result
  metadata.
- QW integration validation remains the character-aware `parts.dat` prior
  art, extended by matched shifts, zero-mismatch control, FD refinement, and
  reduced dense/FEAST parity.
- The SP convergence verifier is the prior art for public executable runs. It
  must parse raw potential and charge artifacts, recompute charge balance and
  Poisson residuals, check DD boundaries, and require complete finite spectra.
- The evidence-matrix publication test is the final schema gate. It must
  reject duplicate or incomplete rows, missing source artifacts, invalid
  statuses, physically validated rows without references, current wire
  physical promotion, and combined strain+SP promotion.
- CTest labels separate strain validation, regression, verification, unit,
  coverage, and convergence evidence. A passing CTest label is not itself a
  physical reference; the row’s evidence tier remains authoritative.
- Expected-rejection tests cover missing outputs, incomplete spectra,
  non-finite values, ambiguous identity, failed Kramers/Hermiticity/additivity
  checks, non-converged SP, missing raw profiles, unsupported geometry, and
  absent external references.
- Lecture evidence checks consume the machine-readable ledger and preserve
  the distinction between physically validated, numerically certified,
  benchmark-only, and expected-rejection claims.

## Out of Scope

- Changing Bir–Pikus scalar formulas, the strain table, material parameters,
  elastic constants, fixed basis ordering, finite-difference stencils, or
  Zeeman/k·p single sources of truth.
- Re-deriving, repairing, or replacing the wire Navier–Cauchy PDE, including
  its axis mapping, traction treatment, cut-cell discretization, or residual
  export. Those are a separate future wire-certification effort.
- Promoting current wire output to physical validation without the selected
  boundary-matched reference fixture.
- Certifying a tensile QW row without an independent reference model.
- Full multi-geometry SP certification, wire SP, DIIS redesign, or changes to
  the charge-density model.
- Certifying optical absorption, gain, spontaneous emission, ISBT, excitonic
  corrections, or spin-resolved optical accumulation.
- Making a combined strain+SP certificate by composing two independent rows.
- Treating a plot, golden output, iteration count, non-empty spectrum, or
  successful executable as physical validation without the ledger contract.

## Further Notes

The eleven resolved Wayfinder decisions in this effort are the design
authority for this spec. The map has no open frontier; this document is the
handoff artifact, not a new implementation ticket.

The accepted route order is bulk strain, QW strain, shared insertion and
representation gates, QW SP, then downstream readiness and lecture evidence.
The selected De Caro–Tapfer wire fixture is a future target, not an accepted
current result.

The worktree was already dirty when this spec was prepared. Existing user
changes and generated evidence must be preserved; this spec does not authorize
cleanup or source-code mutation beyond the explicitly scoped certification
work.
