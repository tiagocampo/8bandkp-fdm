# Wayfinder Map — G-factor certification leftovers

Type: wayfinder:map

## Destination

Close the scoped g-factor certification leftovers through implementation,
verification, and evidence handoff: replace caller-supplied complete-complement
attestation with machine-derived eigensolver provenance; decide, implement,
and validate finite-`k_z` wire dispersion/identity diagnostics with an
explicit expected-rejection contract for finite-`k_z` g-factor requests; and
graduate only Gamma-point wire convergence fixtures that satisfy the remaining
g-factor gates. Preserve the accepted `k_z=0` certificate and fail closed when
physical promotion is not justified.

## Notes

- Execution is in scope for this map. Every exploration, implementation, and
  review pass must use `gpt-5.6-luna` at `xhigh`; the parent orchestrator must
  dispatch only that model for subagent work.
- The authoritative starting point is
  [`remaining-work.md`](remaining-work.md). The original Gamma-point body and
  its resolved decisions remain in the
  [archived g-factor map](../gfactor-velocity-certification/map.md).
- Use the domain vocabulary and contracts in [`CONTEXT.md`](../../../CONTEXT.md)
  and [`UBIQUITOUS_LANGUAGE.md`](../../../UBIQUITOUS_LANGUAGE.md): a wire is
  2D-confined in x–y with free propagation in z; a g-factor target is a
  Kramers doublet; and Löwdin completeness must be derived from provenance.
- The [2026-08-22 review remediation plan](../../../docs/superpowers/plans/2026-08-22-codebase-review-remediation.md)
  and [codebase review dossier](../../../docs/codebase-review-dossier-2026-08-22.md)
  are historical implementation context; their already focused-checked work is
  not reopened here. The dossier's finite-k optical finding is not this wire
  g-factor scope. The [2026-08-23 physics/performance audit](../../../docs/project-physics-performance-audit-2026-08-23.md)
  confirms the remaining g-factor gaps and the absence of a universal wire
  golden number.
- Any user-facing finite-`k_z` simulation claim must follow the
  [real-simulation checklist](../../../docs/reference/real-simulation-checklist.md):
  stage a checked-in configuration outside the repository, run the direct
  executable, inspect the produced artifacts, record the backend/mode and
  physical sanity check, and report warnings or intentional rejection. CTest
  is supporting evidence, not the direct-run completion gate.
- Reuse the existing g-factor certificate schema, verifier, configs, and
  convergence helpers. Use `ponytail` at full intensity: no new framework,
  oracle, or configuration surface unless an existing seam cannot express the
  required evidence.
- For source or test work, follow the applicable guidance in
  [`src/math/AGENTS.md`](../../../src/math/AGENTS.md),
  [`src/physics/AGENTS.md`](../../../src/physics/AGENTS.md), and
  [`tests/integration/AGENTS.md`](../../../tests/integration/AGENTS.md). Preserve
  the fixed basis, k.p/Zeeman tables, material parameters, and finite-
  difference coefficients.

## Decisions so far

<!-- Resolved child tickets are indexed here, one gist and link each. -->

- [Decide typed Löwdin complement provenance and completeness predicate](issues/01-machine-complement-provenance.md): make `eigensolver_result` the sole typed provenance source, require a complete finite `D`-state result for every g-factor selection mode, and derive legacy completeness aliases fail-closed.
- [Implement typed machine-derived Löwdin complement provenance](issues/02-machine-complement-implementation.md): propagate typed eigensolver provenance through the Gamma-point g-factor route, derive the complete complement gate, and verify positive dense/FEAST plus fail-closed rejection/serializer evidence.
- [Decide the finite-`k_z` wire pairing, identity, and field-splitting contract](issues/03-finite-k-wire-contract.md): option 2 keeps certified g-factor response at `k_z=0`; finite-`k_z` is dispersion/identity diagnostics only, with finite-`k_z` g-factor and field claims expected-rejected.
- [Implement finite-`k_z` wire diagnostics and expected rejection](issues/04-finite-k-wire-implementation.md): symmetric odd wire `k_z` diagnostics now emit energy-aware deterministic one-to-one time-reversal rows, preserve unresolved solver failures, and leave finite-`k_z` g-factor requests expected-rejected with `gfactor.dat` absent.
- [Validate finite-`k_z` wire diagnostics and expected rejection](issues/05-finite-k-wire-validation.md): direct DENSE/FULL GaAs wire runs verified the signed 9-point/216-row identity contract and deterministic reciprocal permutations; finite-`k_z` g-factor rejected with its field-model diagnostic, while the Gamma DENSE/FULL control remained certified with a 390-state complement.
- [Assess Gamma-point wire convergence fixtures](issues/06-wire-convergence-fixture-graduation.md): no fixture graduates; the wire convergence list stays empty, partial FEAST windows are expected-rejection, and the complete fixed-140 Angstrom mesh series remains benchmark-only because x/y GCI, boundary-decay, artifact-path, and geometry-matched-oracle gates are missing.

## Not yet specified (Fog)

- The exact downstream publication or lecture-handoff surface, if any, for
  the retained benchmark-only fixed-width rows. Ticket 06 closes the Gamma
  fixture assessment with no physical promotion; a future promotion would
  still need a geometry-matched oracle, explicit boundary-decay artifact, and
  passing all-component Richardson/GCI evidence. The finite-`k_z` evidence is
  closed as diagnostics plus expected rejection; no finite-`k_z` field oracle
  or convergence claim exists.

## Out of scope

- Reopening the archived bulk/QW/wire Gamma-point certification decisions or
  changing the already accepted `k_z=0` route, its target selector, raw
  eV-Angstrom operator seam, or shared Löwdin algebra.
- Repeating the already focused-checked `test_gfactor_certification` evidence,
  or describing the mixed six-check batch as six g-factor certifications.
- The 2026-08-22 code-review remediation closeout; it remains owned by its
  remediation plan.
- Optical absorption, gain, spontaneous emission, ISBT, finite-k optical
  velocity certification, or shared optical accumulation; these are separate
  downstream work.
- BdG/U13 topology, strain/SP certification, material-parameter changes,
  fixed-basis changes, k.p/strain/Zeeman topology changes, and finite-
  difference stencil changes.
- A universal wire g-factor golden number or promotion by analogy to an
  unmatched geometry, boundary condition, or width trend.
- Finite-`k_z` physical g-factor/tensor certification, field-splitting oracle,
  and physical promotion; ticket 03 deliberately selects the expected-
  rejection contract for this map.
- Promoting the fixed-width 140 Angstrom rows, width-ladder rows, or the
  under-resolved 200 Angstrom point to physical convergence/bulk-limit
  evidence; ticket 06 records those rows as benchmark-only and adds no new
  oracle, fixture, ledger, schema, verifier, or CTest surface.

Frontier (open, unblocked, unclaimed, lowest number first): **empty** — ticket
06 is resolved; no open tickets remain in this map. The downstream
publication/lecture-handoff question remains in Fog and is not a pending
fixture-graduation task.
