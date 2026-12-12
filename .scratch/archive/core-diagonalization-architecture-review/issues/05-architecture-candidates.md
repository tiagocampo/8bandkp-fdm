Type: grilling
Status: resolved
Parent: map.md
Blocked by: 01, 02, 03, 04

## Question

After the four evidence tickets are resolved, decide which architectural
deepening opportunity should be explored first. The decision must compare
locality, leverage, depth, seam placement, adapter count, and testability, and
must state whether the issue is a correctness defect, a missing verification
contract, or merely architectural friction.

## Answer

Explore the requested-band result provenance and selection seam first. This is
a correctness defect, not merely architectural friction: the QW dense sweep
copies the first returned eigenpairs without reconciling DENSE FULL/ENERGY
results to the requested global band window, and the same consumer policy can
silently zero-fill under-delivered bulk results. The review scope is every
documented-valid solver combination, not only AUTO/default routes.

- **Locality:** Keep the seam between the eigensolver adapter and the
  geometry-specific sweep/output consumers. Hamiltonian builders remain
  responsible only for constructing dense or CSR operators; solver backends
  remain responsible only for returning their result shape and convergence
  status.
- **Leverage:** A single result-selection/provenance contract covers bulk,
  QW, and wire consumers and prevents each branch from inventing its own
  interpretation of `nev_found`, `il:iu`, and energy-window results.
- **Depth:** The seam should be deep enough to expose returned-spectrum
  provenance (global index range or energy-window membership), exact
  cardinality, convergence quality, and residual/normalization diagnostics,
  while keeping backend and matrix-format axes independent.
- **Adapters:** Use one shared selector for pre-sliced, full-spectrum, and
  energy-window result shapes, with thin adapters for DENSE-LAPACK and FEAST.
  Do not add per-geometry copies of the policy.
- **Testability:** Unit-test each result shape and mode, then integration-test
  every valid geometry/backend/mode cell for exact requested-state identity,
  count, eigenpair residual, normalization, and near-degenerate subspace
  handling. Compare backend eigenvectors by residual/projector or subspace
  agreement, not raw phase-sensitive columns.

The current dense/CSR QW spectrum agreement and wire dense-adapter/FEAST
agreement are useful evidence, but they do not close this contract because
they mostly compare serialized eigenvalues and omit physical eigenpair
residual checks. Threading and wire `nsteps=1` validation remain separate
correctness/performance follow-ups after this seam is specified.

## Decision confirmation

Certification covers all documented-valid geometry/backend/mode cells. An
eigenpair is accepted only when the scaled residual, normalization,
orthogonality, exact requested count/window identity, and degenerate-subspace
handling pass; incomplete or nonconverged FEAST results fail fast. Physics
benchmarks and grid/backend convergence remain required evidence in addition
to these numerical gates.
