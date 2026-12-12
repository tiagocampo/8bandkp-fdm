# 15 — Applied Band-Structure Lecture Evidence Audit

Status: resolved
Blocked by: 13

**What to build:** Chapters 07–12 receive the broader raw band-structure
evidence audit without silently reopening self-consistent, strain, external-
field, or other physics contracts outside this effort.

- [x] All quantitative band-structure claims, tables, figures, examples, and output anchors use the agreed numerical/physical evidence labels.
- [x] Certified claims carry stable provenance and distinguish a numerically certified spectrum from a physically validated Hamiltonian, material, geometry, strain, or field result.
- [x] A numerically certified but physically discrepant result is labelled physically unresolved and routed to the correct future physics effort rather than hidden by documentation changes.
- [x] Unsupported, stale, or contradictory figures are relabelled or removed, while useful illustrative material is explicitly marked.
- [x] Chapters 05 and 06 receive only cross-reference consistency updates here; this audit does not duplicate their owned g-factor or optical-operator certification.

## Answer

Added `docs/lecture/evidence/applied-bandstructure.md` as the 19-row ledger
for Chapters 07–12. Every row records its evidence tier, runner/configuration,
confinement/material state, sweep, backend, representation, artifact, physical
reference, and owning lecture script. Numerical claims backed by existing
regression or convergence gates are marked certified; literature-only,
machine-dependent, and run-derived claims are benchmark-only or illustrative.
The InAs/GaAs wire entry is numerically reproducible but explicitly physically
unresolved pending an external nanowire benchmark. Chapter 05 g-factor content
is cross-referenced rather than recertified.

Updated the six applied chapters with evidence-status boundaries, corrected
stale config names and the contradictory Chapter 08 bulk-gap anchor, and
added `EVIDENCE_IDS` metadata to the six lecture scripts. Registered the short
`lecture_applied_evidence_audit` CTest acceptance gate.

Verification evidence:

- `python3 tests/integration/test_applied_lecture_evidence.py`: PASS (19 rows).
- `python3 -m py_compile` for the checker and six lecture scripts: PASS.
- `ctest --test-dir build -R '^lecture_(foundational|applied)_evidence_audit$' --output-on-failure`: 2/2 PASS.
- `git diff --check`: PASS.
