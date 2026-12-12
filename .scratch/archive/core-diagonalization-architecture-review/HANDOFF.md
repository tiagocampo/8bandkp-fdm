# Handoff — diagonalization certification to downstream physics certification

> Read this before starting the next physics-certification effort. The current
> effort closes the shared diagonalization contract first; downstream physics
> consumers must be certified in dependency order after that contract and its
> physics gates are green.

## Current destination

Close the implementation plan in
[`docs/superpowers/plans/archive/2026-08-15-core-diagonalization-certification.md`](../../../docs/superpowers/plans/archive/2026-08-15-core-diagonalization-certification.md):
bulk, QW, and wire diagonalization routes must either return the exact
requested, numerically certified eigenpairs or fail with context-rich
diagnostics. Completion includes the exact-window fixture/convergence
migration, missing verification reruns, lightweight performance evidence, and
reconciled plan/map/ticket documentation.

## Current-phase boundary

In scope:

- Shared FULL/INDEX/ENERGY result provenance and certification.
- Dense bulk/QW and CSR/FEAST QW/wire consumers.
- Exact cardinality, window identity, residual, normalization, and
  orthogonality gates before downstream consumption.
- Valid exact-window physics fixtures, convergence consumers, verification
  labels, and thread/performance evidence for these routes.

Explicitly deferred to later phases:

- Reworking g-factor physics and Lowdin/velocity observables.
- Reworking strain physics and Bir–Pikus validation.
- Reworking external-field application and its observables.
- Reworking topology/BdG consumers, Nambu-space diagonalization, Pfaffian
  witnesses, and Majorana observables.

Do not weaken the shared certification contract to make an out-of-scope
consumer pass. If a consumer cannot satisfy the contract, record it as a
downstream dependency or create a separate scoped effort.

## Closure status (2026-08-16)

This phase is complete. The stale wire convergence consumer was migrated to
per-grid exact windows; the three historical broad wire sweeps were proven not
to admit stable exact windows across their original k-ranges and are preserved
as diagnostics, while exact k0 physics regressions replace them in CTest.
The focused unit, verification, wire regression, convergence, standard-star,
coverage, and benchmark evidence is recorded in the plan, map, and tickets
06–11. Unrelated dirty and untracked worktree state remains preserved.

## Downstream certification order

The next physics effort starts only after this phase has a clear diagonalization
handoff and green gates for the supported scope.

### 1. g-factor certification

Audit bulk, QW, and wire `gfactorCalculation` routes against certified Gamma
spectra and velocity operators. Prove band identity, Lowdin partitioning,
commutator velocities, degeneracy handling, and analytical/standard-star
g-factor benchmarks without changing the basis or Zeeman SSOT.

### 2. Strain certification

Audit strained bulk, QW, and wire routes against the Bir–Pikus SSOT and the
documented sign convention. Cover compressive and tensile cases, band-edge
ordering, exact certified eigenpairs, and the existing analytical/reference
validation suite.

### 3. External-field certification

Audit electric, magnetic, and related external-field application paths at the
Hamiltonian/consumer seam. Prove profile application, Zeeman/field provenance,
finite-k and Gamma behavior, and the relevant physical observables while
preserving the existing field tables and validation rules.

### 4. BdG/topology certification

Only after the preceding foundations are green, certify Nambu-space assembly,
particle-hole conventions, superconducting/Zeeman/field coupling, spectral
selection, Pfaffian/Z2/Chern observables, and Majorana-mode diagnostics. Keep
the existing U13 Bloch-periodic work as its own scoped effort; do not silently
fold it into this handoff.

## Non-negotiable invariants

- Fixed eight-band basis ordering and Hamiltonian/strain/Zeeman SSOT tables.
- Matrix format remains independent of eigensolver backend.
- No positional prefix, common-count truncation, zero-fill, or silent repair.
- Every downstream consumer receives certified results or an explicit failure.
- Each later physics phase adds its own physical correctness gates; passing the
  diagonalization gate alone is not evidence that the observable is correct.

## Starting references

- [`spec.md`](spec.md) — authoritative diagonalization contract and scope.
- [`map.md`](map.md) — architecture-review map and prior decisions.
- [`2026-08-15-core-diagonalization-certification.md`](../../../docs/superpowers/plans/archive/2026-08-15-core-diagonalization-certification.md)
  — implementation checklist.
- [`src/physics/AGENTS.md`](../../../src/physics/AGENTS.md) — physics SSOTs and
  downstream module invariants.
- [`CONTEXT.md`](../../../CONTEXT.md) and [`UBIQUITOUS_LANGUAGE.md`](../../../UBIQUITOUS_LANGUAGE.md)
  — domain terminology and confinement-mode disambiguation.
