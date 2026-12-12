# Foundational Band-Structure Lecture Evidence Audit

Status: implemented — archived 2026-08-23

## Scope

Audit Chapters 00–04 and their lecture scripts so every quantitative spectrum,
table, computed example, verification statement, and figure is explicitly
classified as `numerically certified`, `physically validated`,
`benchmark-only`, `expected-rejection`, or `illustrative`. This ticket does
not reopen the Hamiltonian, material database, diagonalization contract, or
the g-factor/velocity evidence owned by Chapters 05–06.

## Architecture

Add one human-readable evidence ledger at
`docs/lecture/evidence/foundational-bandstructure.md`. Each row identifies the
claim cluster, chapter section, evidence tier, executable/runner, stable
configuration or fixture, confinement/material state, k-point or sweep,
solver backend and matrix representation, and generated artifact. The ledger
is the single audit surface; chapter text links to it rather than duplicating
long provenance tables.

Update only the affected sections of `docs/lecture/00-quickstart.md` through
`04-strain.md` and their scripts. Unsupported or stale numerical claims are
labelled benchmark-only or illustrative, and figures inherit the ledger row's
status. Existing runners remain the hard-stop mechanisms: a failed cardinality,
normalization, orthogonality, window, backend, residual, or convergence gate
cannot be cited as certified evidence. The text will link the failure to the
existing diagonalization, wavefunction, QW, or strain verification effort.

Add `tests/integration/test_foundational_lecture_evidence.py`, a standard-
library-only audit test that parses the ledger, checks its required columns and
allowed tiers, verifies every listed script/config/figure exists, rejects
missing provenance for certified rows, and checks that each chapter 00–04 and
each owned script has at least one ledger row. Register it as a short
`acceptance-gate` CTest test. It validates the audit metadata without rerunning
the expensive physics matrix; the existing physics runners remain authoritative
for numerical results.

## Evidence policy

- `numerically certified` means a repository verifier or regression gate
  proves the stated cardinality/finite-output and relevant numerical contract.
- `physically validated` is an additional label only when an analytical or
  published reference is named and the comparison is actually performed.
- `benchmark-only` records useful output whose window, reference, convergence,
  or backend evidence is insufficient for a certification claim.
- `expected-rejection` records an intentional failing fixture and its gate.
- `illustrative` is used for pedagogy or a plot that has no stable accepted
  provenance; it is never presented as validation.

Optical matrix-element content encountered in Chapter 02 is not recertified
here; it is marked benchmark-only/illustrative and cross-referenced to Chapter
06's optical effort. Chapter 05 and Chapter 06 terminology is linked only for
consistency, leaving their evidence ownership unchanged.

## Testing

The new ledger test runs with Python 3 and no third-party package. Its failure
messages name the chapter, claim id, missing provenance field, or missing
artifact. The final verification runs the focused acceptance gate plus the
existing foundational lecture scripts and the relevant diagonalization/strain
verification tests that are available in the configured build.

## Out of scope

No source-code physics changes, material-parameter changes, new solver modes,
new dependencies, figure-generation framework, or automatic natural-language
claim extraction.
