# Cross-Geometry Certification Matrix and Evidence Report — Implementation Plan

> Status: complete — archived 2026-08-23; benchmark-only and empty convergence-fixture limitations remain explicit.

> Closeout note: unchecked boxes below preserve the historical specification and do not denote active implementation work. The matrix/ledger deliverable and its scoped follow-up are archived as complete; finite-`k_z` g-factor requests remain expected rejections, retained wire rows are benchmark-only, and any future reference-grade physical promotion remains outside this scope. See `.scratch/archive/gfactor-certification-leftovers/remaining-work.md`.

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Aggregate the bulk/QW/wire g-factor certification certificates into a single reproducible evidence file that lectures and downstream consumers can cite, with stable provenance, explicit `certified`/`benchmark-only`/`expected-rejection` labels, and convergence evidence across grid changes.

**Architecture:** Pure aggregator pattern. The cert seam (ticket 07/08) and per-route migration (tickets 09/10/11) already emit `output/gfactor_certificate.dat` per case with the full provenance fields. This ticket adds a single Python aggregator (`tests/integration/verify_cross_geometry_gfactor_matrix.py`) that:
1. Runs the three per-route cert verifiers (bulk, QW dense/FEAST, wire) plus the legacy rung7 verifier,
2. Reads every `output/gfactor_certificate.dat` produced,
3. Writes a merged `output/cross_geometry_cert_matrix.dat` and a machine-readable `output/cross_geometry_cert_matrix.json`,
4. Validates each row against the required schema (geometry, target, k-point, backend, representation, adapter, units, residuals, completeness, g-components, reference, tolerance, status),
5. Adds a convergence sweep across the existing grid refinements (`qw_gaas_*.toml`, `wire_gaas_NxN.toml`) and asserts stable target identity across them.

**Tech Stack:** Python 3.8+ stdlib only (no PyYAML dependency for the aggregator itself; the existing `coverage_matrix.py` already pulls PyYAML when needed). Fortran 2018 unchanged. The existing per-route cert verifiers are reused verbatim.

---

## Ticket 12 acceptance criteria (from the issue body)

- [ ] CTest covers operator invariants, Kramers/identity behavior, Löwdin completeness/covariance, backend parity, and intentional rejection cases.
- [ ] Verification covers bulk Roth rows, valid strained-VB evidence, QW CB/VB rows, and wire standard-star rows with explicit coverage annotations.
- [ ] Convergence covers all three g-components and stable target identity across QW and wire grid changes.
- [ ] Every row is labelled `certified`, `benchmark-only`, or `expected-rejection` and records configuration, confinement, target, k-point, backend, representation, adapter, units, residuals, completeness, g-components, reference, tolerance, and status.
- [ ] Failure reports identify the failed gate, intermediate-state coverage, configured threshold, and the geometry/target/operator context.
- [ ] The full matrix runs with the repository's OpenMP/MKL oversubscription safeguards and preserves existing standard-star evidence where it remains valid.

---

### Task 1: Specify the cross-geometry evidence schema

**Files:**
- Create: `tests/integration/cross_geometry_cert_schema.py`

- [ ] **Step 1: Define the canonical row schema.**

  Define a list of required fields (mirroring the cert file contract) plus the `label` column (`certified`/`benchmark-only`/`expected-rejection`) and `numerical_status`/`physical_status` columns. Each row is a dict and can be serialized as either `key=value` lines (like the existing cert file) or JSON.

- [ ] **Step 2: Define the schema validator.**

  A `validate_row(row) -> list[str]` function returns a list of missing/empty fields. The aggregator then collects validation errors per row and reports them in the failure summary.

- [ ] **Step 3: Add a smoke test for the schema.**

  In `__main__` block, build a synthetic certified row, a synthetic benchmark-only row, and a synthetic expected-rejection row, run validation, and print the result. Exit 0 if all valid, 1 if any errors.

---

### Task 2: Implement the cross-geometry aggregator

**Files:**
- Create: `tests/integration/verify_cross_geometry_gfactor_matrix.py`

- [ ] **Step 1: Run the three per-route cert verifiers as subprocesses.**

  Use `subprocess.run` with the existing `verify_bulk_gfactor_certification.py`, `verify_qw_gfactor_dense_feast.py`, `verify_wire_gfactor_certification.py`, and `verify_8band_rung7_gfactor.py` (legacy standard-star). Each runs in its own tempdir and writes `output/gfactor_certificate.dat` with the full provenance.

- [ ] **Step 2: Read each cert file and re-emit a merged row.**

  Parse the existing `key=value` cert format, augment with `label`, `numerical_status`, `physical_status`, and a `source_verifier` column pointing to the verifier that produced it. Merge into `output/cross_geometry_cert_matrix.dat` (key=value lines, blank-line-separated rows) and `output/cross_geometry_cert_matrix.json` (array of dicts).

- [ ] **Step 3: Validate every row against the schema.**

  For each row, run `validate_row`. If any field is missing, append a `failure_reason` field with the failed gate name and the missing field. The aggregator's exit code is 0 only if all rows validate AND all subprocess verifiers exited 0.

- [ ] **Step 4: Run the aggregator and verify it produces a merged file.**

  Run `python3 tests/integration/verify_cross_geometry_gfactor_matrix.py build /data/8bandkp-fdm`. Expected: PASS with all rows validated.

---

### Task 3: Add the convergence sweep

**Files:**
- Modify: `tests/integration/verify_cross_geometry_gfactor_matrix.py`

- [ ] **Step 1: Add a convergence sweep helper.**

  For each (geometry, target) pair, run the cert-equipped gfactorCalculation across the existing grid refinements:
  - QW: `fd_step = 8, 12, 16` (via parametrize on the existing `qw_gaas_algaas.toml` template)
  - Wire: `wire_gaas_7x7`, `wire_gaas_21x21`, `wire_gaas_31x31` (the existing `_k0_complete.toml` plus `tofino_gaas_21x21.toml` and `wire_gaas_31x31.toml`)

  For each grid, capture `g_x`, `g_y`, `g_z`, `target_identity`, `band_idx`, and the `pair_spread` residual.

- [ ] **Step 2: Assert stable target identity across grid changes.**

  All rows for the same (geometry, target) must agree on `target_identity` and `band_idx`. The wire `pair_spread` should be 0.0 (constructed pair) and the QW `complement_count` should grow with `fd_step`.

- [ ] **Step 3: Assert g-component convergence.**

  For three consecutive grid refinements, `|g_fine - g_coarse| / max(|g_fine|, 1e-12) ≤ 0.02` (2% relative tolerance). The wire values are dominated by the FD mesh topology and may converge slower; document the actual residual in the matrix file.

- [ ] **Step 4: Run the sweep and verify GREEN.**

  Run the aggregator+sw and verify the merged matrix contains the convergence rows.

---

### Task 4: Add the ctest registration

**Files:**
- Modify: `tests/CMakeLists.txt`

- [ ] **Step 1: Add `verification_cross_geometry_certification_matrix` ctest entry.**

  Mirror the existing per-route cert entries: `verification` label, 1200s timeout. The aggregator runs all three per-route verifiers plus the convergence sweep, so 1200s is appropriate.

- [ ] **Step 2: Run the new ctest entry and verify it passes.**

  `ctest --test-dir build -R verification_cross_geometry_certification_matrix --output-on-failure`. Expected: green.

---

### Task 5: Update `validation_universe.yml` with the matrix coverage

**Files:**
- Modify: `tests/integration/validation_universe.yml`

- [ ] **Step 1: Add a row for the cross-geometry matrix.**

  `observable=g*_cb geometry=any material=any ref="cross-geometry cert matrix"` with `tier=numerical-certification` so the coverage matrix scanner picks it up.

---

### Task 6: Update bookkeeping

**Files:**
- Modify: `docs/plans/BACKLOG.md`
- Modify: `docs/plans/REVIEW.md`
- Modify: `CONTEXT.md` (only if new terminology is needed)

- [ ] **Step 1: BACKLOG Phase 29.**

  Add a new row summarising the cross-geometry matrix: inputs, outputs, label taxonomy, evidence file location, convergence sweep verdicts.

- [ ] **Step 2: REVIEW row 84.**

  Add the row: `2026-08-18-cross-geometry-certification-matrix | DONE | first-pass all-geometry cert matrix green`.

- [ ] **Step 3: CONTEXT terminology (only if needed).**

  Only add a "cross-geometry evidence label" entry if the existing `Lecture evidence status` terminology is insufficient. Do not duplicate.

---

### Task 7: Commit and verify

- [ ] **Step 1: Run the full ctest suite (`-L unit`) to confirm no regression.**

  `ctest --test-dir build -L unit --output-on-failure`. Expected: 56/56 unit green; the convergence sweep may add more if it lands in `unit` rather than `verification`.

- [ ] **Step 2: Run the new cross-geometry ctest entry.**

  `ctest --test-dir build -R verification_cross_geometry_certification_matrix --output-on-failure`. Expected: green.

- [ ] **Step 3: Run the per-route cert entries to confirm no regression.**

  `ctest --test-dir build -R "verification_(bulk|qw|wire)_gfactor|verification_qw_gfactor_dense_feast" --output-on-failure`. Expected: all green.

- [ ] **Step 4: Commit on the current branch.**

  `feat: aggregate cross-geometry g-factor certification matrix`. No Co-Authored-By trailer (per `feedback_no_coauthor_trailer`).
