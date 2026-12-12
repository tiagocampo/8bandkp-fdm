# Core Diagonalization Correctness Certification Implementation Plan

> Status: complete — archived 2026-08-23. Remaining performance opportunities are prioritized in `docs/project-physics-performance-audit-2026-08-23.md`.

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Make every documented bulk, quantum-well, and wire diagonalization route return exactly the requested, numerically certified eigenpairs or fail with context-rich diagnostics.

**Architecture:** Keep matrix format (dense or CSR) independent from the selected eigensolver backend (DENSE-LAPACK or FEAST). Extend the shared eigensolver result at the solver/consumer seam with explicit selection provenance, status quality, and numerical diagnostics; use one selector/certifier in bulk, QW, and wire consumers. Preserve the existing Hamiltonian builders and fixed basis ordering, and keep wire branch tracking downstream of certification.

**Tech Stack:** Fortran 2018, CMake/Ninja, LAPACK/MKL FEAST, pFUnit, Python integration verifiers, OpenMP.

---

### Task 1: Shared result provenance and bulk dense certification (Wayfinder ticket 06)

**Files:**
- Modify: `src/math/eigensolver.f90` — result metadata, dense/FEAST provenance population, shared selection/certification helpers, strict status policy.
- Modify: `src/apps/main.f90` — bulk sweep consumes the shared contract and rejects under-delivery instead of zero-filling.
- Modify: `tests/unit/test_eigensolver.pf` — direct `solve_dense` coverage for FULL, INDEX, and ENERGY, provenance, residual, normalization, orthogonality, and rejected ranges.
- Modify: `tests/integration/verify_8band_rung1_bulk_k0.py` and `tests/integration/verify_8band_rung2_dispersion.py` — exact bulk count/window assertions where the existing verifier is the authoritative gate.
- Modify: `.scratch/core-diagonalization-architecture-review/issues/06-shared-result-provenance-bulk-dense.md` — record evidence and resolve the ticket only after verification.

- [x] **Step 1: Add failing direct dense-interface tests** for a diagonal/tridiagonal Hermitian matrix. Assert that FULL records `[1,N]`, INDEX records the exact requested `[il,iu]`, ENERGY records an explicitly established global range or is rejected when identity is ambiguous, and all accepted vectors satisfy scaled residual, unit norm, and mutual orthogonality thresholds.

- [x] **Step 2: Run the focused pFUnit test and confirm the new assertions fail for the current result type/consumer behavior**, distinguishing missing provenance or certification from a test typo.

- [x] **Step 3: Implement the minimal shared result contract** in `eigensolver.f90`: record requested mode/window, returned global-index or energy-window identity, exact count, backend status/info, and numerical diagnostics; make dense FULL/INDEX/ENERGY populate it without positional inference; reject incomplete or ambiguous results through a returned diagnostic that the caller promotes to `error stop` with geometry/backend/mode/window/point context.

- [x] **Step 4: Route the bulk sweep through the shared contract** and require exactly eight accepted eigenpairs at every k-point before copying or writing output. Preserve bulk dense-only validation and the existing `FEAST+bulk` rejection.

- [x] **Step 5: Run the direct unit tests and bulk rung tests**, then refactor only while all focused tests remain green.

- [x] **Step 6: Commit** with `feat(eigensolver): certify bulk result provenance and selection`.

### Task 2: QW dense selection and dense/CSR operator equivalence (Wayfinder ticket 07)

**Files:**
- Modify: `src/apps/main.f90` — QW dense and FEAST consumers use the shared selector with exact cardinality at each k-point.
- Modify: `src/math/eigensolver.f90` — expose the selector for complete, pre-sliced, and proven energy-window results without count-only ambiguity.
- Read: `src/physics/hamiltonianConstructor.f90` and `src/physics/hamiltonian_wire.f90` to exercise the existing dense/CSR builders; no Hamiltonian source changes are planned unless a failing element-wise test identifies a concrete assembly defect.
- Modify: `tests/unit/test_eigensolver.pf` — QW-shaped direct dense FULL/INDEX/ENERGY cases, incomplete/ambiguous failures, and degenerate subspace checks.
- Create or modify: `tests/unit/test_qw_operator_equivalence.pf` — element-wise dense/CSR comparisons at k0 and finite k with strain, Zeeman, and warmed caches.
- Modify: `tests/integration/verify_qw_bandstructure_dense_feast.py` and related QW regression wrappers — exact count/window and residual checks.
- Modify: `.scratch/core-diagonalization-architecture-review/issues/07-qw-dense-and-operator-equivalence.md` — evidence and resolution.

- [x] **Step 1: Write failing QW tests** that exercise DENSE FULL, INDEX, and ENERGY through `solve_dense`, assert the requested global `il:iu` identity and exact `num_cb+num_vb` count, and reject a deliberately incomplete or positional-coincidence result.
- [x] **Step 2: Write the failing operator-equivalence test** for the same QW setup represented as dense and CSR, covering k0, finite k, strain, Zeeman, and reused caches.
- [x] **Step 3: Run both tests and confirm the pre-fix failures** are due to positional QW copying and/or an operator mismatch rather than malformed fixtures.
- [x] **Step 4: Replace QW dense positional copying with shared selection/certification**, and make FEAST/DENSE accepted results pass the same residual, normalization, orthogonality, and exact-window gate.
- [x] **Step 5: Make the dense and CSR operator comparison pass** without introducing a second Hamiltonian topology or changing SSOT physics formulas.
- [x] **Step 6: Run direct QW tests, the QW dense/FEAST band-structure verifier, finite-k and strained/Zeeman regressions at one and multiple OpenMP thread counts.**
- [x] **Step 7: Commit** with `fix(qw): certify dense band-window selection and operator equivalence`.

### Task 3: FEAST completeness and quality gates (Wayfinder ticket 08)

**Files:**
- Modify: `src/math/eigensolver.f90` — strict FEAST status/provenance/residual policy, including info/status fields and complete-window checks.
- Modify: `tests/unit/test_eigensolver.pf` — synthetic warning, incomplete-subspace, count, provenance, and residual cases.
- Modify: QW/wire integration verifiers that currently accept minimum counts — require exact accepted result counts and diagnostics.
- Modify: `.scratch/core-diagonalization-architecture-review/issues/08-feast-quality-gates.md` — evidence and resolution.

- [x] **Step 1: Add failing synthetic FEAST-result tests** for warning-quality status, info=3 under-delivery, incomplete energy coverage, residual failure, and exact accepted FULL/ENERGY results.
- [x] **Step 2: Run the focused tests and verify they fail because the current `converged` flag permits warning/incomplete results.**
- [x] **Step 3: Implement strict FEAST result status and completeness metadata**; treat warning/incomplete/residual-failing results as rejected unless the contract proves the requested result complete. Keep FEAST INDEX and bulk FEAST validation failures intact.
- [x] **Step 4: Route QW sparse consumers through the strict gate and add context-rich failure messages** before any band extraction or downstream consumer use.
- [x] **Step 5: Run FEAST unit tests, QW sparse verification, incomplete-window/warning regressions, and all-geometry dispatch checks with capped OpenMP.**
- [x] **Step 6: Commit** with `fix(feast): reject incomplete and warning-quality spectra`.

### Task 4: Wire CSR sweep correctness (Wayfinder ticket 09)

**Files:**
- Modify: `src/apps/main.f90` — wire exact selection/certification before branch tracking and explicit non-k0 one-point validation before wave-vector construction.
- Modify: `src/core/defs.f90` — add the non-k0 one-point sweep rejection to the existing centralized validation path; preserve all existing config invariants and do not change derived-type layout.
- Modify: `src/core/simulation_setup.f90` — expose the CSR/DENSE-adapter contract without a second wire builder.
- Modify: `tests/integration/test_validate_rejects_bad_configs.sh` and wire verification scripts — rejection/no-NaN coverage and exact sweep counts.
- Create or modify: `tests/unit/test_wire_solver_contract.pf` — CSR application versus dense-adapter residual checks.
- Modify: `.scratch/core-diagonalization-architecture-review/issues/09-wire-csr-sweep-correctness.md` — evidence and resolution.

- [x] **Step 1: Add failing wire tests** for exact FULL/INDEX/ENERGY selection, branch-tracking refusal on invalid results, and non-k0 `nsteps=1` rejection while retaining k0 one-point behavior.
- [x] **Step 2: Run the focused tests and confirm current variable-width/minimum-count behavior is caught.**
- [x] **Step 3: Apply shared certification to wire DENSE-LAPACK-over-CSR and FEAST paths**, requiring exact count/window, residual, normalization, and orthogonality before `reorder_wire_branches`.
- [x] **Step 4: Add the centralized pre-grid validation for non-k0 one-point sweeps** and prove no Hamiltonian builder sees a NaN wave vector.
- [x] **Step 5: Run wire dense/FEAST consistency, residual, invalid-sweep, and wire physics-rung tests.**
- [x] **Step 6: Commit** with `fix(wire): certify CSR sweep results before branch tracking`.

### Task 5: All-geometry diagonalization certification matrix (Wayfinder ticket 10)

**Files:**
- Create or modify: `tests/integration/verify_diagonalization_certification.py` — executable matrix for every valid and intentional-rejection geometry/backend/mode cell.
- Modify: `tests/CMakeLists.txt` — register the certification matrix under `verification` with an explicit timeout matching the existing all-geometry verifier.
- Modify: `tests/integration/verify_dense_sparse_all_geometries.py` and related verifiers — remove common-prefix-only assertions where they are used as certification evidence.
- Modify: `.scratch/core-diagonalization-architecture-review/issues/10-all-geometry-certification-matrix.md` — evidence and resolution.

- [x] **Step 1: Write the failing matrix verifier** with exact count/window, residual, normalization, orthogonality, rejection, and degenerate-subspace checks for bulk, QW, and wire.
- [x] **Step 2: Run it against the current tree and record each missing or falsely passing cell.**
- [x] **Step 3: Wire every valid and invalid cell to the shared contract and executable configuration fixtures**, keeping phase-insensitive projector checks for near-degenerate groups.
- [x] **Step 4: Register and run the focused matrix, verification ladder, convergence checks, and relevant ctest labels.**
- [x] **Step 5: Commit** with `test: certify all geometry eigensolver dispatch cells`.

### Task 6: OpenMP/MKL and performance certification (Wayfinder ticket 11)

**Files:**
- Modify: `src/apps/main.f90` and `src/math/eigensolver.f90` only where the certification evidence identifies mutable shared state or thread policy defects.
- Modify: `tests/integration/verify_diagonalization_certification.py` — include serial, 2-thread, and 4-thread result comparison in the same executable certification matrix.
- Modify: `docs/reference/input-reference.md` or a focused developer/testing document — supported OpenMP/MKL policy and capped commands.
- Modify: `.scratch/core-diagonalization-architecture-review/issues/11-openmp-mkl-performance-certification.md` — evidence and resolution.

- [x] **Step 1: Add failing serial/2-thread/4-thread comparison coverage** for exact eigenvalues, counts, provenance, residual diagnostics, and physics observables.
- [x] **Step 2: Run the comparison and inspect resource diagnostics** for dense QW and wire dense-adapter workloads.
- [x] **Step 3: Correct only demonstrated ownership/thread-policy issues**, keeping mutable Hamiltonians, solver workspaces, and result objects worker-local and MKL sequential or explicitly thread-local.
- [x] **Step 4: Record reproducible timing/memory evidence separately from correctness gates** and document the capped ctest command.
- [x] **Step 5: Run the full certification matrix and relevant regression suite under the supported policy.**
- [x] **Step 6: Commit** with `test: certify eigensolver thread determinism and costs`.

### Final verification and handoff

- [x] Re-read `.scratch/core-diagonalization-architecture-review/spec.md` and every ticket acceptance criterion.
- [x] Run the complete focused unit, regression, verification, standard-star, convergence, and coverage commands required by the changed surfaces, with `OMP_NUM_THREADS` capped to ctest parallelism.
- [x] Inspect `git diff`, `git status`, and all test output; preserve unrelated `input.toml`, `run.log`, and dirty `subprojects/toml-f` state.
- [x] Resolve tickets 06–11 with evidence pointers, update the map, and only then mark the goal complete.

## Completion note (2026-08-16)

The shared result contract, QW/wire consumers, exact convergence fixtures,
all-geometry matrix, thread determinism, and lightweight benchmark evidence
are implemented and verified. The three historical broad wire sweeps do not
have stable exact ENERGY windows across their original k-ranges; their
configs/data remain preserved as diagnostics while the physics regressions
use exact k0 fixtures. Downstream g-factor, strain, external-field, and
BdG/topology physics re-certification is handed off separately in
`.scratch/core-diagonalization-architecture-review/HANDOFF.md`.
