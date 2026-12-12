# 14 — Foundational Band-Structure Lecture Evidence Audit

Status: resolved
Blocked by: 13

**What to build:** Chapters 00–04 receive a raw band-structure evidence audit
that separates numerical certification from physical validation while
preserving the completed diagonalization contract.

- [x] Quantitative prose, tables, figures, computed examples, verification sections, and code-output anchors are classified as numerically certified, physically validated, benchmark-only, expected-rejection, or illustrative.
- [x] Certified claims identify stable test/configuration provenance, executable/runner, confinement/material state, k-point or sweep, requested target/window, backend, representation, and generated artifact.
- [x] Unsupported or stale figures are relabelled or removed; no numerical output is promoted solely because a plot or lecture script runs.
- [x] Residual, normalization, orthogonality, cardinality, window, backend, or convergence failures hard-stop the claim and route to the appropriate certification effort.
- [x] Chapters 05 and 06 are cross-referenced for terminology only; their g-factor and shared-operator evidence remains owned by the primary lecture handoff.

## Answer

Added `docs/lecture/evidence/foundational-bandstructure.md` as the single
19-row ledger for Chapters 00–04. Each row records its evidence tier,
runner/configuration, confinement/material state, k-point or sweep, backend,
representation, physical reference, and artifact. The five retained generated
artifacts are `lecture_00_quickstart.png`, `lecture_01_bulk_dispersion.png`,
`lecture_02_qw_subbands.png`, `lecture_03_wavefunctions.png`, and
`lecture_04_strain_shifts.png`.

Updated Chapters 00–04 with evidence-status callouts, removed unsupported
figure links, marked Chapter 02 optics as illustrative and owned by the later
optical effort, and added ledger IDs plus hard-stop language to the five
lecture scripts. Registered the short `lecture_foundational_evidence_audit`
CTest acceptance gate.

Verification evidence:

- `python3 tests/integration/test_foundational_lecture_evidence.py`: PASS
  (19 rows and assets).
- `python3 -m py_compile ...`: PASS for the five lecture scripts and audit.
- `cmake --build build`: PASS (292 targets).
- `ctest --test-dir build -R '^lecture_foundational_evidence_audit$'`: PASS.
- `verify_8band_rung1_bulk_k0.py`, `verify_8band_rung2_dispersion.py`,
  `verify_8band_rung3_qw.py`, `regression_qw_character_and_output_dir`,
  `verify_strain_rung5_bulk.py`, and `verify_strain_rung6_qw.py`: PASS.
- Lecture 00 and Lecture 03 scripts: PASS.
- Lecture 01, 02, and 04 scripts: nonzero exit due to pre-existing stale
  self-checks (2-band Kane mass comparison, anticrossing threshold, and the
  script's strained-bulk comparison respectively). Those failures remain
  explicit hard stops; no certified ledger row relies on their failed checks.
