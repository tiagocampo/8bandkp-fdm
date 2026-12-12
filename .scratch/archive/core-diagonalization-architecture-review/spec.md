# Core diagonalization correctness certification

**Status:** complete — archived 2026-08-23

## Problem Statement

Users need confidence that bulk, quantum-well (QW), and wire calculations
return the physically requested eigenpairs for every documented-valid dense or
sparse solver route. The current implementation has good evidence for default
paths and backend eigenvalue agreement, but the returned solver spectrum is
not yet governed by one explicit provenance contract.

This permits a solver to return mathematically valid eigenpairs for the wrong
global band indices, silently zero-fill missing results, accept incomplete or
warning-quality FEAST results, or fail later with a non-finite wave vector.
Existing verification emphasizes eigenvalue files and physics benchmarks; it
does not consistently verify residuals, normalization, orthogonality, exact
window identity, or degenerate eigenspaces for physical Hamiltonians.

## Solution

Introduce one result-provenance and band-selection contract at the highest
shared seam between eigensolver adapters and geometry-specific sweep/output
consumers. Every documented-valid geometry/backend/mode cell must either
return exactly the requested eigenpairs or fail explicitly with a diagnostic
that identifies the geometry, backend, matrix format, selection mode, window,
and k-point.

The contract must preserve the independent axes:

- matrix format held by the caller: dense or CSR;
- backend selected by the solver object: DENSE-LAPACK or FEAST;
- selection mode: FULL, INDEX, or ENERGY;
- requested band window: global `il:iu` and exact target count;
- returned spectrum: count, provenance, convergence status, and numerical
  quality.

The certification gate accepts an eigenpair only when its scaled residual is
within `1e-10`, the vector is normalized, the returned set is orthogonal, the
exact requested count and band/energy identity are established, and
near-degenerate states are validated as a subspace rather than by
phase-sensitive vector comparison. Physical benchmark and convergence tests
remain required in addition to numerical eigenpair checks.

## User Stories

1. As a bulk band-structure user, I want DENSE FULL to return all eight bulk
   eigenpairs, so that the complete 8-band spectrum is available.
2. As a bulk band-structure user, I want DENSE INDEX to return the exact
   requested global indices, so that changing the selection mode cannot change
   band identity.
3. As a bulk band-structure user, I want DENSE ENERGY to either return a
   proven energy-window result or fail clearly, so that missing states are not
   represented by zeros.
4. As a QW user, I want DENSE INDEX to return the requested highest-valence
   through lowest-conduction window, so that the gap and subband labels are
   physically meaningful.
5. As a QW user, I want DENSE FULL to select the same requested window from a
   complete spectrum, so that FULL is not interpreted as “copy the first
   states”.
6. As a QW user, I want DENSE ENERGY to prove that its returned states match
   the requested band window or reject an incompatible window, so that an
   energy contour cannot silently substitute unrelated states.
7. As a QW user, I want CSR/FEAST ENERGY to return the same requested subbands
   as dense LAPACK, so that sparse acceleration preserves physics.
8. As a QW user, I want CSR/FEAST FULL to provide a complete, validated result
   before global-index extraction, so that a too-small FEAST subspace cannot
   corrupt the band structure.
9. As a wire user, I want the CSR Hamiltonian solved through DENSE-LAPACK and
   FEAST to produce equivalent requested eigenpairs, so that the two solver
   backends are interchangeable for validation.
10. As a wire user, I want branch tracking to reorder only validated eigenpairs,
    so that overlap-based tracking cannot hide an incomplete or nonconverged
    result.
11. As any geometry user, I want the output count to equal the requested count
    at every k-point, so that downstream optics, occupations, and band labels
    never consume implicit zero-fill.
12. As any geometry user, I want every returned vector checked against its
    Hamiltonian residual, so that a solver “success” flag is not the only
    evidence of correctness.
13. As any geometry user, I want eigenvectors normalized and mutually
    orthogonal, so that matrix elements and state projections are numerically
    meaningful.
14. As a user working near a degeneracy, I want validation to compare the
    degenerate subspace/projector rather than raw vector phases, so that valid
    basis rotations are accepted.
15. As a FEAST user, I want incomplete subspaces and warning-quality results
    to fail fast unless the contract explicitly proves completeness and
    residual quality, so that inaccurate states cannot enter physics results.
16. As a sweep user, I want invalid one-point non-`k0` sweeps rejected before
    wave-vector construction, so that `nsteps - 1` cannot produce NaN.
17. As an OpenMP QW user, I want results independent of thread count, so that
    parallel k-point execution does not introduce races or nondeterministic
    physics.
18. As an OpenMP/MKL integrator, I want the threading policy to prevent nested
    oversubscription for both sequential and threaded MKL builds, so that
    performance tuning does not change correctness or exhaust memory.
19. As a performance user, I want dense QW memory costs and wire dense-adapter
    costs to be visible in diagnostics, so that I can choose FEAST for large
    matrices knowingly.
20. As a validation maintainer, I want one matrix covering every documented
    valid cell and every intentionally rejected cell, so that future solver
    changes cannot silently reopen a correctness gap.
21. As a developer, I want solver result provenance to be represented once,
    so that bulk, QW, wire, optics, and future consumers do not duplicate
    offset/count heuristics.
22. As a developer, I want dense and CSR Hamiltonian equivalence tested at the
    operator seam where appropriate, so that matching eigenvalues do not hide
    an assembly discrepancy.
23. As a developer, I want residual and selection failures to identify the
    exact geometry, k-point, mode, backend, and requested window, so that a
    failing physics run is diagnosable without reproducing the entire sweep.

## Implementation Decisions

- The primary seam is a shared result-selection/provenance operation between
  the polymorphic eigensolver interface and geometry-specific sweep consumers.
  It is preferred over separate fixes in each application branch.
- The solver result contract records enough information to distinguish a
  pre-sliced INDEX result, a complete FULL result, and an ENERGY-window
  result. It also exposes exact count, convergence/status quality, and
  numerical diagnostics needed by consumers.
- DENSE FULL results are selected by global index. DENSE INDEX results are
  accepted only when their provenance exactly matches the requested range.
  DENSE ENERGY results must establish exact requested-state identity or fail;
  they may not be copied by positional coincidence.
- FEAST ENERGY and FULL results must establish that the returned spectrum is
  complete enough for the consumer's requested global window. FEAST INDEX
  remains rejected because the backend has no native index-range contract.
- The band-structure output contract is exact: every k-point emits the
  requested number of states, in ascending energy/global-window order, with
  no silent truncation or zero-fill.
- Bulk remains dense-only by design. QW supports dense and CSR paths. Wire
  remains a CSR Hamiltonian path; DENSE-LAPACK is an adapter over CSR, not a
  second wire Hamiltonian builder.
- The Hamiltonian SSOT tables and fixed basis ordering remain unchanged. This
  work validates and adapts their outputs rather than re-deriving physics
  formulas.
- FEAST completion policy is strict: incomplete, warning-quality, or
  residual-failing results do not enter band tracking or downstream physics.
- Non-`k0` sweeps with fewer than two points are rejected before constructing
  a wave-vector grid. `k0` remains a valid one-point mode.
- OpenMP owns independent k-point work. Each worker owns mutable Hamiltonian,
  solver workspace, and result state; shared configuration, material profiles,
  and prewarmed SSOT caches are read-only. MKL threading must be explicitly
  controlled per worker or kept sequential to avoid nested parallelism.
- Near-degenerate backend comparisons use eigenvalue clusters and projectors
  or subspace residuals; individual complex-vector phases are not compared.

## Testing Decisions

- Tests verify externally observable behavior: exact returned state identity,
  count, residual, normalization, orthogonality, failure diagnostics, and
  physics observables. They do not assert private allocation or cache details
  except where those details affect the public result.
- Add direct dense-solver tests that call the dense interface, not only the
  CSR-to-dense adapter. Cover FULL, INDEX, ENERGY, complete results, partial
  results, and invalid provenance.
- Add sparse FEAST tests for complete energy windows, incomplete subspaces,
  warning statuses, residual thresholds, and exact returned counts.
- Add physical Hamiltonian residual tests for bulk, QW dense, QW CSR, wire
  CSR/DENSE-LAPACK, and wire CSR/FEAST. Use CSR SpMV for sparse residuals and
  the dense operator for dense residuals.
- Extend dense/CSR QW tests beyond eigenvalue equality to element-wise
  operator equality for fixed profiles, including finite k, strain, Zeeman,
  and warmed/reused cache states.
- Add a certification matrix for all documented-valid cells:
  bulk DENSE FULL/INDEX/ENERGY; QW DENSE FULL/INDEX/ENERGY and FEAST
  FULL/ENERGY; wire DENSE FULL/INDEX/ENERGY and FEAST FULL/ENERGY. Explicitly
  test FEAST INDEX and bulk FEAST rejection.
- Add integration checks at every k-point for exact count, requested-window
  identity, residual, normalization, and backend agreement. For degenerate
  clusters, compare invariant subspaces/projectors.
- Retain physics checks for bulk band edges and dispersion, QW subband
  spacing/order/Kramers degeneracy, wire size convergence, and dense/FEAST
  agreement.
- Add OpenMP determinism runs at one, two, and four threads and compare all
  eigenvalues and certification diagnostics. Record timings without making a
  machine-specific speedup a correctness gate.
- Add a validation rejection test for non-`k0` `nsteps=1` and a regression
  ensuring no NaN wave vector reaches a Hamiltonian builder.
- Verification commands include the focused unit tests, the geometry
  verification ladder, the all-geometry dispatch comparison, and the
  dedicated wire dense/FEAST regression with `OMP_NUM_THREADS` capped to the
  ctest parallelism.

## Out of Scope

- Changing material parameters, finite-difference coefficients, basis
  ordering, or Hamiltonian SSOT tables.
- Rewriting the dense or CSR Hamiltonian builders when the existing operators
  satisfy the operator/residual contract.
- Adding FEAST support to bulk or changing the intentional bulk dense-only
  policy.
- Parallelizing wire k-points across the branch-tracking dependency.
- Reworking optics, topology, BdG, g-factor, or self-consistent physics
  consumers beyond the shared eigensolver contract they depend on.
- Optimizing for a particular CPU or changing the default MKL threading mode
  without correctness and oversubscription evidence.

## Further Notes

The current default-path evidence is strong at the eigenvalue level: bulk,
QW, wire, and dispatch verification tests pass, and the QW dense sweep is
thread-deterministic in the current sequential-MKL build. That evidence is
not sufficient for certification because explicit QW FULL/ENERGY and narrow
bulk ENERGY runs can return wrong or zero-filled output while exiting
successfully. The implementation should therefore land the shared result
contract and its tests before treating the existing green physics ladder as
certification.
