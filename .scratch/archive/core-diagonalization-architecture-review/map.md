# Wayfinder Map — Core diagonalization architecture review

## Destination

Produce an evidence-backed architecture review/spec for the band-structure entry
point and its diagonalization collaborators, then close the resulting
certification plan. The completed destination establishes that bulk, quantum
well (QW), and wire calculations are dispatched and diagonalized correctly
across dense/CSR matrix formats and DENSE-LAPACK/FEAST backends, with every
confirmed gap resolved or explicitly handed off.

## Notes

- Domain: 8-band zinc-blende k·p FDM solver; preserve the vocabulary in
  `CONTEXT.md` and `UBIQUITOUS_LANGUAGE.md`.
- Architecture vocabulary: use module, interface, depth, seam, adapter,
  leverage, and locality from `/codebase-design`.
- Scope: `src/apps/main.f90` and the direct orchestration, Hamiltonian-builder,
  eigensolver, and integration-test collaborators needed to verify its bulk/QW/
  wire diagonalization paths.
- Keep matrix format (dense vs CSR) separate from eigensolver backend
  (DENSE-LAPACK vs FEAST). Treat the requested band window and returned solver
  count as separate contracts.
- Preserve all pre-existing worktree changes, including untracked files and the
  current BdG U13 work.
- Skills for follow-up tickets: `/domain-modeling`, `/codebase-design`,
  `/grilling`, `/verification-before-completion`.

## Decisions so far

<!-- Closed tickets are indexed here; open tickets are discovered in issues/. -->

- [Entrypoint diagonalization dispatch](issues/01-entrypoint-dispatch.md) — Geometry dispatch is safe, but QW dense extraction, wire count/window reuse, and method-coupled format selection leave explicit non-default paths inconsistent.
- [Hamiltonian equivalence](issues/02-hamiltonian-equivalence.md) — Dense and CSR QW builders are source-level equivalent for a fixed setup; bulk and wire are intentionally different operators, with dormant descriptor drift and ignored wire electric-field input.
- [Eigensolver contract](issues/03-eigensolver-contract.md) — Solver adapters and AUTO/mode semantics are coherent, while result provenance, FEAST `info=2`, and consumer window/count policy remain under-specified.
- [Diagonalization verification matrix](issues/04-verification-matrix.md) — Supported production paths have credible coverage, but exact window identity/cardinality, direct dense-call adapters, wire optics, and solver-aware metadata are missing.
- [Architecture candidates](issues/05-architecture-candidates.md) — Explore requested-band result provenance/selection first. It is a correctness defect at the orchestration seam with broad leverage across all documented-valid geometry/backend/mode cells; keep backend and matrix-format adapters separate. Certification uses strict residual, normalization, count/window, orthogonality, and degenerate-subspace gates plus physics/convergence evidence.
- [QW dense correctness and operator equivalence](issues/07-qw-dense-and-operator-equivalence.md) — QW DENSE now consumes exact certified global windows, and dense/CSR builders are element-wise equivalent under warmed caches with strain and Zeeman terms; FEAST behavior remains unchanged.
- [Shared result provenance and bulk dense certification](issues/06-shared-result-provenance-bulk-dense.md) — The shared result contract and bulk DENSE FULL/INDEX/ENERGY consumer gate are implemented with numerical certification and context-rich diagnostics.
- [FEAST completeness and quality gates](issues/08-feast-quality-gates.md) — Warning, incomplete, malformed, and numerically invalid FEAST/CSR results are rejected before QW and wire consumers.
- [Wire CSR sweep correctness](issues/09-wire-csr-sweep-correctness.md) — Wire DENSE-over-CSR and FEAST results are certified before branch tracking, with exact convergence fixtures and an explicit split for legacy broad sweeps.
- [All-geometry diagonalization certification matrix](issues/10-all-geometry-certification-matrix.md) — The executable matrix covers valid and intentional-rejection bulk/QW/wire dispatch cells with exact cardinality and numerical gates.
- [OpenMP/MKL and performance certification](issues/11-openmp-mkl-performance-certification.md) — Thread determinism, capped MKL policy, and reproducible timing/RSS evidence are recorded.

## Closure status

The implementation plan is complete as of 2026-08-16. The historical broad
wire sweep fixtures are preserved unchanged as diagnostics because no stable
exact ENERGY window exists across their original k-ranges; the active physics
regressions use exact k0 fixtures. See
[`HANDOFF.md`](HANDOFF.md) for the downstream certification order.

## Out of scope

- Reworking material parameters, FD stencil coefficients, or the full optics,
  topology, BdG, and g-factor physics surfaces beyond their shared
  diagonalization-consumer seams.
- Changing the fixed basis ordering, Hamiltonian SSOT tables, configuration
  schema, or current user worktree state.
