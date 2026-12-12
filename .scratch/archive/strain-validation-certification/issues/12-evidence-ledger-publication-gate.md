# 12 — Evidence Ledger and Fail-Closed Publication Gate

Status: resolved

**What to build:** A machine-readable strain/SP evidence contract that lets
route verifiers publish complete, referenced results and prevents incomplete,
ambiguous, or unsupported rows from being presented as physical validation.

**Blocked by:** None — can start immediately

- [x] Define the evidence-row fields for fixture, confinement, material
      system, mismatch sign, target identity, backend, representation,
      reference, tolerance, convergence, artifacts, and separate numerical and
      physical statuses.
- [x] Accept the four status tiers: physically validated, numerically
      certified, benchmark-only, and expected-rejection.
- [x] Reject duplicate identifiers, missing required fields, missing source
      artifacts, invalid statuses, and physically validated rows without a
      named reference.
- [x] Include at least one accepted row and one expected-rejection row in the
      publication check so the gate is demonstrably end-to-end.
- [x] Keep the gate independent of private implementation details and avoid
      duplicating Bir–Pikus or SP formulas.

## Answer

Published the 11-row strain/SP ledger at
`docs/lecture/evidence/strain-validation.json` and registered its focused
publication test. The gate validates the required schema, exact status
vocabulary, duplicate IDs, committed verifier/artifact paths, non-empty
references for physically validated rows, and explicit accepted plus
expected-rejection coverage. It also rejects absolute/path-escaped artifact
paths and synthetic missing-path cases.

Verification: `python3 tests/integration/test_strain_evidence_matrix.py`.
