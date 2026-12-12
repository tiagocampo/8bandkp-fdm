# Applied Band-Structure Lecture Evidence Audit Implementation Plan

> Status: complete — archived 2026-08-23.

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Make Chapters 07–12 cite only classified, provenance-backed applied band-structure evidence and add a fast regression gate for the audit metadata.

**Architecture:** Reuse the existing foundational evidence-ledger contract. Add one applied ledger and a standard-library checker that validates rows, paths, chapter image links, and per-script `EVIDENCE_IDS`; update only the six applied chapters/scripts and register one focused CTest gate. Existing physics verifiers remain numerical authorities, while discrepant or unverified claims are labelled benchmark-only or illustrative.

**Tech Stack:** Markdown, Python 3 standard library, CMake/CTest, existing Fortran executables and integration verifiers.

---

### Task 1: Add the failing applied-ledger checker

**Files:** Create `tests/integration/test_applied_lecture_evidence.py`.

- [x] Copy the foundational checker’s parser and validation contract, changing the chapter/script set to 07–12 and the ledger path to `docs/lecture/evidence/applied-bandstructure.md`.
- [x] Require the existing 16 ledger columns, the five allowed evidence statuses, existing repository paths, at least one row per chapter and script, and an `EVIDENCE_IDS = (...)` declaration in every owned script.
- [x] Run `python3 tests/integration/test_applied_lecture_evidence.py`; confirm the expected missing-ledger failure.

### Task 2: Add the applied evidence ledger

**Files:** Create `docs/lecture/evidence/applied-bandstructure.md`.

- [x] Add rows covering SC convergence/benchmarks, wire subbands and strained core-shell wire, FD-order/grid convergence, QCSE, timing/backend comparisons, and the architecture walkthrough.
- [x] Use certified/validated status only for claims owned by existing verifiers; label literature comparisons without an automated matching gate as benchmark-only, and stale or pedagogical plots as illustrative.
- [x] Record exact executable, runner, config or generated fixture, geometry/material, sweep, backend/representation, artifact, reference, and owning lecture script in every row.
- [x] Run the checker and require all listed paths and artifacts to exist.

### Task 3: Reconcile chapters and scripts

**Files:** Modify `docs/lecture/07-self-consistent-sp.md` through `12-extending-the-code.md` and `scripts/lecture_07_scsp.py` through `lecture_12_extending.py`.

- [x] Add a short evidence-status callout and ledger link to each chapter’s verification/output-anchor section.
- [x] Remove missing image links and retain only existing generated artifacts; explicitly mark run-derived, benchmark-only, or illustrative claims where the evidence is incomplete or physically unresolved.
- [x] Add `EVIDENCE_IDS` tuples and concise provenance/claim-status language to each script’s module metadata without changing its numerical behavior.

### Task 4: Register and verify the acceptance gate

**Files:** Modify `tests/CMakeLists.txt`; close `.scratch/gfactor-velocity-certification/issues/15-applied-bandstructure-lecture-evidence-audit.md` and update its map pointer.

- [x] Register `lecture_applied_evidence_audit` as a dependency-free `acceptance-gate` CTest test.
- [x] Run the checker, focused CTest test, Python compilation for the six scripts/checker, and a diff/path audit.
- [x] Append the verified answer to ticket 15, set it resolved, and add its decision pointer to the Wayfinder map.
