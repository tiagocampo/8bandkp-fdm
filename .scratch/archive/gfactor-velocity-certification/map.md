# Wayfinder Map — Shared velocity and g-factor certification

## Destination

Produce an evidence-backed implementation handoff that certifies the shared
velocity-observable seam and the bulk, quantum-well (QW), and wire g-factor
routes. The completed destination must establish that certified eigenpairs have
the correct physical band identity, that the momentum/velocity operators are
equivalent and correctly normalized across the supported representations, and
that second-order Löwdin partitioning handles the intended intermediate states,
Kramers pairs, degeneracies, and tensor projection without silent repair.

The destination also includes synchronized, physics-correct updates to the
relevant material in `docs/lecture/`, with Chapter 05 as the primary g-factor
surface and the shared operator claims in Chapters 00, 02, and 06 treated as
downstream correctness consumers. The lecture text must only claim results
backed by the accepted certification evidence; it is not a documentation-only
cleanup.

Optical absorption, gain, spontaneous-emission, and intersubband-spectrum
certification remains the next physics effort after this destination. The
shared operator contract may be designed for later optical reuse, but this map
does not certify the optical accumulation physics.

## Notes

- This effort starts after the closed diagonalization handoff in
  `.scratch/core-diagonalization-architecture-review/HANDOFF.md`.
- The architecture candidate selected for this effort is a deeper shared
  velocity-observable seam, followed by g-factor certification. The exact
  interface and unit ownership are fixed by the resolved "Velocity observable
  contract" ticket.
- Preserve the fixed eight-band ordering, Hamiltonian/strain/Zeeman SSOTs,
  matrix-format independence, and the rule that downstream consumers receive
  certified results or an explicit failure.
- Use the domain vocabulary from `CONTEXT.md` and
  `UBIQUITOUS_LANGUAGE.md`: a wire is 2D-confined with free propagation in
  `z`, not a QW with a different axis; the supported perturbation modes are
  `g` and `g3`, with no `g1` or `g2` modes.
- Existing TRK/sum-rule, standard-star, dense/FEAST, and g-factor verification
  assets are evidence to audit and extend, not a reason to recreate already
  closed diagonalization or operator tests.
- Lecture updates are part of the destination. Claims about raw momentum
  matrices versus physical velocity, Roth/Löwdin scope, Kramers degeneracy,
  wire direction conventions, and confinement trends must follow the accepted
  code contract and gates.
- The current dirty and untracked worktree state is preserved. Charting this
  map makes no source-code or lecture-content changes.

## Decisions so far

- The first downstream physics effort is g-factor certification, beginning at
  the shared velocity-observable seam.
- The destination stops after the g-factor routes and their lecture handoff;
  full optical-property certification is a later effort.
- Relevant `docs/lecture/` material must be updated as part of this effort and
  cannot be treated as an optional documentation follow-up.
- [Velocity observable contract](issues/01-velocity-observable-contract.md) — The shared seam exposes raw `M_alpha = hbar v_alpha = dH/dk_alpha` in eV Angstrom; geometry-specific derivative and commutator adapters are certified against one Hermitian contract, with consumer-owned normalization and hard failures for mismatch.
- [State identity and Kramers pairs](issues/02-state-identity-and-kramers-pairs.md) — Targets are pair-level CB-leading/VB-leading Kramers subspaces ranked by physical edge identity; ambiguous character, unresolved degeneracy, and positional fallback are rejected.
- [Löwdin partitioning policy](issues/03-lowdin-partitioning-policy.md) — The complete complement of a certified target doublet is summed with Hermitian Löwdin denominators; near-zero terms, incomplete spectra, non-Hermitian responses, and basis-covariance failures are hard errors in one shared depth.
- [G-factor certification matrix](issues/04-gfactor-certification-matrix.md) — Certification requires both CB/VB targets where valid, all axes, complete-complement Löwdin evidence, operator and backend parity, explicit evidence tiers, and hard rejection of unresolved or incomplete cases.
- [Lecture physics synchronization](issues/05-lecture-physics-synchronization.md) — Lectures distinguish certified eigenpairs from illustrative output, teach the canonical raw operator and Kramers/target contracts, and hard-stop downstream claims when diagonalization evidence fails; broader band-structure lecture synchronization is separate.
- [Raw band-structure lecture evidence](issues/06-raw-bandstructure-lecture-evidence.md) — Chapters 00–04 and 07–12 receive the raw-band audit; numerical certification and physical validation remain separate labels with stable test/configuration provenance, and diagonalization failures hard-stop lecture claims.
- [07 — Canonical Raw Velocity-Observable Seam](issues/07-canonical-raw-velocity-observable-seam.md) — Added the validated raw eV-Angstrom operator seam with dense/CSR parity and bulk/QW/wire adapter provenance.
- [08 — Certified Kramers Target and Shared Löwdin Core](issues/08-certified-kramers-target-and-lowdin-core.md) — Added the certified physical CB/VB Kramers-target selector and shared basis-covariant Löwdin core with explicit completeness attestation, signed components, and context-rich diagnostics; legacy production-route migration remains blocked on tickets 09–11.
- [09 — Bulk G-Factor Certification Route](issues/09-bulk-gfactor-certification-route.md) — Bulk production route now consumes the shared certified operators/core, covers CB Roth/isotropy plus strained-VB and unresolved-HH/LH evidence, and persists machine-readable certified/expected-rejection reports.
- [10 — QW G-Factor Certification Route](issues/10-qw-gfactor-certification-route.md) — QW production route now uses the shared certified target/Löwdin core, preserves native CSR velocity application, and certifies exact CB/VB/strained fixtures with complete-spectrum and operator-provenance gates.
- [11 — Wire G-Factor Certification Route](issues/11-wire-gfactor-certification-route.md) — Complete-spectrum GaAs wire CB/VB certification now covers both physical targets and all axes; x/y use CSR commutators, z uses `g3`, DENSE/FEAST parity and the finite-field `g_z` oracle pass, and partial InAs windows are explicit expected rejections. The accepted route is certified at `k_z=0`; finite-`k_z` validation remains future work.
- [12 — Cross-Geometry Certification Matrix and Evidence Report](issues/12-cross-geometry-certification-matrix-and-evidence-report.md) — The reproducible matrix emits 24 machine-readable rows (7 certified, 2 expected rejections, 15 benchmarks), separates numerical from physical evidence, checks QW and equal-width wire resolution trends, and uses an OpenMP-safe default plus a validated GNU-threaded MKL standalone build. Wire finite-`k_z` and bulk-limit claims remain explicitly out of scope.
- [13 — Primary G-Factor Lecture Handoff](issues/13-primary-gfactor-lecture-handoff.md) — Chapter 05 and dependent lecture claims now consume the certified raw-operator/Kramers/Löwdin contract; the Lecture 05 runner hard-stops on uncertified fixtures and regenerates figures only from accepted evidence.
- [14 — Foundational Band-Structure Lecture Evidence Audit](issues/14-foundational-bandstructure-lecture-evidence-audit.md) — Added the 19-row Chapters 00–04 evidence ledger, provenance-backed status callouts, stale-link cleanup, script hard-stop metadata, and the `lecture_foundational_evidence_audit` acceptance gate. Authoritative bulk/QW/strain verifiers pass; stale lecture self-check failures remain explicit and are not promoted to certified evidence.
- [15 — Applied Band-Structure Lecture Evidence Audit](issues/15-applied-bandstructure-lecture-evidence-audit.md) — Added the 19-row Chapters 07–12 evidence ledger, provenance-backed status boundaries, stale-claim cleanup, script evidence metadata, and the `lecture_applied_evidence_audit` acceptance gate. Applied claims now distinguish certified solver output, benchmark-only literature/machine-dependent results, illustrative figures, and physically unresolved external comparisons.

## Not yet specified

<!-- No in-scope decisions remain unspecified. -->

## Closure status

The decision map's six planned tickets plus tickets 11–15 (wire route,
cross-geometry matrix, primary g-factor lecture handoff, and both raw
band-structure evidence audits) are resolved as of 2026-08-21.

The route is an execution-ready lecture and g-factor certification
handoff for bulk/QW/wire g-factors; the remaining tickets are the separate
raw band-structure evidence audits.

## Out of scope

- Certifying optical absorption, gain, spontaneous emission, ISBT, excitonic
  optical corrections, or spin-resolved optical accumulation beyond the shared
  operator seam and documentation cross-references.
- Reworking strain, external-field application, topology/BdG, Pfaffian, or
  Majorana observables.
- Changing the fixed basis ordering, k.p/strain/Zeeman tables, material
  parameters, finite-difference stencils, or the completed diagonalization
  result contract.
