# QW G-Factor Certification Route Implementation Plan

> Status: complete — archived 2026-08-23.

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Migrate the QW `gfactorCalculation` route to the shared certified target/Löwdin core for dense and FEAST representations, with explicit operator and target provenance.

**Architecture:** Keep Hamiltonian construction, solver dispatch, and the existing QW velocity adapters in `simulation_setup_mod`. Replace only the QW consumer in `main_gfactor.f90`: use the complete Gamma-point spectrum, shared target selection, lifted band-major spin operators, and shared certified Löwdin evaluation. Reuse the existing machine-readable certificate writer for QW evidence.

**Tech Stack:** Fortran 2018, CMake/Ninja, MKL/LAPACK/FEAST, pFUnit, Python integration verification.

---

### Task 1: Prove the QW certificate contract fails before migration

**Files:**
- Modify: `tests/integration/verify_qw_gfactor_dense_feast.py`

- [ ] **Step 1: Assert both QW backends emit certified metadata.**

  Extend the existing `_run_gfactor` return value with `output/gfactor_certificate.dat`, parse its `key=value` fields, and require for DENSE and FEAST that `status=certified`, `target_identity=CB-leading`, `band_idx=1`, `complete_complement=true`, `solver_complete=true`, `completeness_certificate` starts with `full-spectrum`, and `operator_provenance` includes `adapter=k-derivative`, `adapter=commutator`, `units=eV Angstrom`, and `format=CSR`.

- [ ] **Step 2: Run the verifier and observe the expected RED result.**

  Run `python3 tests/integration/verify_qw_gfactor_dense_feast.py build /data/8bandkp-fdm`. Expected: the existing dense/FEAST comparison may run, but the new certificate assertion fails because the legacy QW branch does not emit a certified QW report.

### Task 2: Add the smallest reusable QW spin operator

**Files:**
- Modify: `src/physics/gfactor_functions.f90`
- Test: `tests/unit/test_gfactor_certification.pf`

- [ ] **Step 1: Add a pFUnit test for band-major spatial lifting.**

  Import `get_spin_operators_qw`, call it for `Ngrid=2`, and assert the result has shape `16x16x3`, each spatial diagonal block equals `get_spin_operators`' 8x8 block, and a cross-site block is zero.

- [ ] **Step 2: Run the focused unit test to verify RED.**

  Run `ctest --test-dir build -R '^test_gfactor_certification$' --output-on-failure`. Expected: compilation fails because `get_spin_operators_qw` does not exist yet.

- [ ] **Step 3: Implement `get_spin_operators_qw`.**

  Add and export `get_spin_operators_qw(spin, ngrid)` beside `get_spin_operators`. Allocate `spin(8*ngrid,8*ngrid,3)`, get the canonical 8-band matrices, and copy each band-pair element into matching band-major spatial indices only when the two spatial indices are equal.

- [ ] **Step 4: Run the focused unit test to verify GREEN.**

  Run the same `ctest` command and expect the test to pass.

### Task 3: Migrate the QW executable consumer

**Files:**
- Modify: `src/apps/main_gfactor.f90`

- [ ] **Step 1: Use an allocatable spin-operator payload.**

  Change the fixed `spin_operators(8,8,3)` declaration to allocatable storage; bulk allocates the existing 8-band payload and QW calls `get_spin_operators_qw` with `cfg%grid%npoints()`.

- [ ] **Step 2: Replace only the QW legacy g-factor call.**

  After `setup_solve_gamma_point`, call `setup_build_velocity_matrices`, select the target with `select_certified_gfactor_target(eig(:,1), HT, whichBand, bandIdx, ...)`, and evaluate `compute_certified_lowdin_gfactor` with `setup%velocity`, the lifted QW spin operators, confinement `qw`, `complete_spectrum=.true.`, and a `full-spectrum; setup_solve_gamma_point; backend=...` certificate. On either failure, write `status=expected-rejection` metadata and `error stop` with the diagnostic. Preserve the existing QW optical-transition arrays and path; they are outside this ticket.

- [ ] **Step 3: Generalize the existing certificate writer name and call it for QW.**

  Rename the bulk-specific local writer/removal helpers to g-factor certificate helpers without changing the file format. Keep stale-report cleanup at startup and write the certified QW result before the common `gfactor.dat` output.

- [ ] **Step 4: Build the changed executable.**

  Run `cmake --build build --target gfactorCalculation -j2`. Expected: the target builds successfully.

### Task 4: Add QW ordinal and rejection evidence

**Files:**
- Modify: `tests/integration/verify_qw_gfactor_dense_feast.py`

- [ ] **Step 1: Run a non-default physical doublet ordinal.**

  Parameterize the existing small QW config by `band_idx`, run a DENSE `band_idx=2` case, and require the certificate records `band_idx=2`, `target_identity=CB-leading`, two target indices, and a finite pair spread.

- [ ] **Step 2: Add the expected incomplete-spectrum rejection check.**

  Run a QW FEAST config with a deliberately narrow non-full window and require a nonzero exit plus a diagnostic containing the complete-spectrum/completeness failure. Do not alter production validation to silently repair the window.

- [ ] **Step 3: Run the focused integration verifier.**

  Run `python3 tests/integration/verify_qw_gfactor_dense_feast.py build /data/8bandkp-fdm`; expect DENSE/FEAST parity, certificate metadata, ordinal selection, and rejection checks to pass.

### Task 5: Verify, review, resolve, and commit

**Files:**
- Modify: `.scratch/gfactor-velocity-certification/issues/10-qw-gfactor-certification-route.md`
- Modify: `.scratch/gfactor-velocity-certification/map.md`

- [ ] **Step 1: Run focused verification.**

  Run `ctest --test-dir build -R '^(test_gfactor_certification|verification_qw_gfactor_dense_feast|regression_gfactor_cb|regression_gfactor_qw_vb)$' --output-on-failure` with `OMP_NUM_THREADS=1`, then run the relevant QW standard-star/strain checks if the focused result requires them.

- [ ] **Step 2: Run the full available test suite once.**

  Run `OMP_NUM_THREADS=$(( $(nproc)/4 )) ctest --test-dir build -j4 --output-on-failure`. Record pre-existing failures separately; do not broaden this ticket to wire or unrelated physics failures.

- [ ] **Step 3: Run the two-axis code review against the pre-ticket commit.**

  Review `git diff <pre-ticket-commit>...HEAD` against `.scratch/gfactor-velocity-certification/issues/10-qw-gfactor-certification-route.md` and the repository `AGENTS.md`/`src/physics/AGENTS.md` standards. Fix only actionable findings in scope.

- [ ] **Step 4: Record the answer and map pointer.**

  Append an `## Answer` section with implemented evidence and limitations, set `Status: resolved`, and append one named decision line to `map.md`. Leave tickets 11–15 unchanged.

- [ ] **Step 5: Commit only this ticket's files.**

  Run `git add` with the implementation, tests, plan, and ticket/map files explicitly, then commit with `feat: certify QW g-factor route`.
