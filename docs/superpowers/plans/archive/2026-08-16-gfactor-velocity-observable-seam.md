# Canonical Raw Velocity-Observable Seam Implementation Plan

> Status: complete — archived 2026-08-23.

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox ( - [ ] ) syntax for tracking.

**Goal:** Add a validated, representation-independent raw velocity-observable seam for the existing bulk, QW, and wire g-factor operator routes.

**Architecture:** A new velocity_observables module wraps either a dense matrix or a deep-copied CSR matrix in one metadata-rich velocity_operator type. Existing Hamiltonian and commutator builders remain the formula owners; simulation_setup records the route-specific adapter metadata alongside its legacy CSR cache.

**Tech Stack:** Fortran 2018, CMake/Ninja, MKL-backed CSR helpers, and pFUnit.

---

## Files and responsibilities

- Create: src/physics/velocity_observables.f90 — raw-operator type, constructors, validation, conversion, application, equivalence, and finalization.
- Modify: src/CMakeLists.txt — compile the new module into 8bandkp_common.
- Modify: src/core/simulation_setup.f90 — retain the legacy vel(3) CSR cache and expose validated velocity_operator values with route-specific adapter metadata.
- Create: tests/unit/test_velocity_observables.pf — public-seam unit tests.
- Modify: tests/CMakeLists.txt — register the pFUnit target.
- Modify: .scratch/gfactor-velocity-certification/issues/07-canonical-raw-velocity-observable-seam.md — claim and resolve the tracker ticket after verification.

## Task 1: Establish the approved seam contract

- [x] Step 1: Claim ticket 07 before source changes.

Set Status: claimed in the local ticket. Preserve all unrelated worktree changes.

- [x] Step 2: Record the approved design.

Keep the design at docs/superpowers/specs/2026-08-16-gfactor-velocity-observable-seam-design.md and this plan as the implementation record.

- [x] Step 3: Commit only the tracker/design files.

~~~sh
git add .scratch/gfactor-velocity-certification/issues/07-canonical-raw-velocity-observable-seam.md \
  docs/superpowers/specs/2026-08-16-gfactor-velocity-observable-seam-design.md \
  docs/superpowers/plans/2026-08-16-gfactor-velocity-observable-seam.md
git commit -m "docs: approve velocity observable seam design"
~~~

Expected result: one commit containing only the claimed ticket and the two design records.

## Task 2: Add the raw observable data contract

Files: create src/physics/velocity_observables.f90; modify src/CMakeLists.txt.

- [x] Step 1: Write the first failing public-seam test.

Add a pFUnit test that constructs a known Hermitian dense matrix through velocity_operator_from_dense, then asserts axis, source_adapter, units, representation, dimensions, and unchanged matrix values through velocity_operator_to_dense.

- [x] Step 2: Run the test and verify the expected RED failure.

~~~sh
cmake --build build --target test_velocity_observables
ctest --test-dir build -R test_velocity_observables --output-on-failure
~~~

Expected result before implementation: the test target cannot compile because velocity_observables and its public constructor do not exist.

- [x] Step 3: Implement the minimal dense contract.

Define the public constants and type below, using private module visibility and explicit public exports:

~~~fortran
integer, parameter, public :: VELOCITY_DENSE = 1
integer, parameter, public :: VELOCITY_CSR = 2

type, public :: velocity_operator
  character(len=1)   :: axis = '?'
  character(len=8)   :: confinement = ''
  character(len=24)  :: source_adapter = ''
  character(len=16)  :: units = 'eV Angstrom'
  integer             :: representation = 0
  integer             :: nrows = 0
  integer             :: ncols = 0
  logical             :: available = .true.
  logical             :: validated = .false.
  real(kind=dp)       :: hermitian_residual = huge(1.0_dp)
  real(kind=dp)       :: max_abs = 0.0_dp
  character(len=256)  :: diagnostic = ''
  complex(kind=dp), allocatable :: dense(:,:)
  type(csr_matrix) :: csr
contains
  final :: velocity_operator_finalize
end type velocity_operator
~~~

Implement velocity_operator_from_dense as a deep copy that records raw eV-Angstrom units and does not divide by hbar. Add velocity_operator_free and an idempotent finalizer that frees both payload forms.

- [x] Step 4: Run the focused test and verify GREEN.

~~~sh
cmake --build build --target test_velocity_observables
ctest --test-dir build -R test_velocity_observables --output-on-failure
~~~

Expected result: the dense metadata/value test passes.

- [x] Step 5: Commit the minimal contract.

~~~sh
git add src/physics/velocity_observables.f90 src/CMakeLists.txt \
  tests/unit/test_velocity_observables.pf tests/unit/CMakeLists.txt
git commit -m "feat: add raw velocity observable contract"
~~~

## Task 3: Add CSR support, validation, and equivalence

Files: modify src/physics/velocity_observables.f90; modify tests/unit/test_velocity_observables.pf.

- [x] Step 1: Add the failing CSR/application test.

Build a small CSR matrix with csr_build_from_coo, construct a CSR velocity_operator, apply both dense and CSR operators to the same vector, and assert identical results. Assert that the source matrix is not mutated.

- [x] Step 2: Run the focused test and confirm RED.

~~~sh
ctest --test-dir build -R test_velocity_observables --output-on-failure
~~~

Expected result: the CSR constructor/application symbols are missing or the new test fails because the CSR payload is not yet implemented.

- [x] Step 3: Implement the CSR and validation seam.

Add these public operations:

~~~fortran
subroutine velocity_operator_from_csr(op, matrix, axis, source_adapter, confinement)
subroutine velocity_operator_to_dense(op, dense)
subroutine velocity_operator_apply(op, vector, result)
subroutine validate_velocity_operator(op, ok, diagnostic, hermitian_tol)
subroutine require_valid_velocity_operator(op, context)
subroutine compare_velocity_operators(lhs, rhs, equivalent, residual, diagnostic, tolerance)
subroutine velocity_operator_zero(op, axis, confinement, reason, nrows)
~~~

velocity_operator_from_csr deep-copies row pointers, column indices, and values. velocity_operator_apply dispatches on representation and uses csr_spmv for CSR. velocity_operator_to_dense is the one diagnostic conversion used by Hermiticity/equivalence checks.

Validation must reject nonsquare or empty payloads, non-finite real or imaginary entries, and normalized Hermiticity residuals above 1.0e-12_dp. compare_velocity_operators must reject axis/unit/dimension/availability mismatches before computing max(abs(lhs-rhs))/max(1,max(abs(lhs)),max(abs(rhs))). No comparison may rescale by hbar. require_valid_velocity_operator converts a failed result into an error stop whose message includes context, axis, adapter, units, representation, dimensions, and the measured residual.

velocity_operator_zero creates an explicitly unavailable, zero-valued operator with source_adapter='zero-unavailable'; it is metadata-visible and is not a substitute for a missing required route.

- [x] Step 4: Add tests for validation and equivalence.

Cover a Hermitian 2x2 dense/CSR pair with zero residual, a changed matrix with nonzero residual, a non-Hermitian matrix with a diagnostic, explicit zero availability metadata, and dense/CSR application parity.

- [x] Step 5: Run the focused test and refactor only after GREEN.

~~~sh
cmake --build build --target test_velocity_observables
ctest --test-dir build -R test_velocity_observables --output-on-failure
~~~

Expected result: all seam tests pass with no warnings or unexpected output.

- [x] Step 6: Commit the CSR and validation slice.

~~~sh
git add src/physics/velocity_observables.f90 tests/unit/test_velocity_observables.pf
git commit -m "feat: validate dense and CSR velocity observables"
~~~

## Task 4: Expose route-specific adapters from simulation setup

Files: modify src/core/simulation_setup.f90; modify tests/unit/test_velocity_observables.pf.

- [x] Step 1: Add the failing route-metadata test.

Extend the test to exercise the existing adapter outputs and assert this mapping without inspecting private implementation details:

| Confinement | x | y | z |
| --- | --- | --- | --- |
| bulk | k-derivative | k-derivative | k-derivative |
| QW | k-derivative | k-derivative | commutator |
| wire | commutator | commutator | k-derivative-g3 |

Use small synthetic CSR matrices for the commutator rows and verify the band-major spatial values through the existing build_velocity_matrices entry point.

- [x] Step 2: Run the test and confirm RED.

~~~sh
ctest --test-dir build -R test_velocity_observables --output-on-failure
~~~

Expected result: simulation_setup has no validated observable array or route-specific metadata.

- [x] Step 3: Add the setup-owned observable array and wrapping.

Import velocity_operator and its constructors into simulation_setup_mod, add type(velocity_operator) :: velocity(3) and a velocity_observables_built flag beside the legacy vel(3) cache, and wrap each existing CSR result at the end of setup_build_velocity_matrices:

~~~fortran
call velocity_operator_from_csr(setup%velocity(1), setup%vel(1), 'x', adapter_x, setup%confinement)
call velocity_operator_from_csr(setup%velocity(2), setup%vel(2), 'y', adapter_y, setup%confinement)
call velocity_operator_from_csr(setup%velocity(3), setup%vel(3), 'z', adapter_z, setup%confinement)
call require_valid_velocity_operator(setup%velocity(i), 'setup_build_velocity_matrices')
~~~

Select only the adapters in the table above. Keep setup%vel unchanged for existing g-factor callers, do not add g1/g2, and make simulation_setup_free release the new observables before releasing the legacy CSR matrices.

- [x] Step 4: Run focused and existing Hamiltonian tests.

~~~sh
cmake --build build --target test_velocity_observables test_hamiltonian
ctest --test-dir build -R 'test_velocity_observables|test_hamiltonian' --output-on-failure
~~~

Expected result: new metadata tests and existing Hamiltonian tests pass.

- [x] Step 5: Commit route exposure.

~~~sh
git add src/core/simulation_setup.f90 tests/unit/test_velocity_observables.pf
git commit -m "feat: expose route-specific velocity adapters"
~~~

## Task 5: Full verification and ticket resolution

- [x] Step 1: Build all executables with tests enabled.

~~~sh
cmake -G Ninja -B build -DMKL_DIR=$MKLROOT/lib/cmake/mkl \
  -DBUILD_TESTING=ON -DPFUNIT_DIR=$HOME/.local/pfunit/PFUNIT-4.16/cmake
cmake --build build
~~~

Expected result: all four executables and the pFUnit targets compile.

- [x] Step 2: Run the focused unit and existing operator evidence.

~~~sh
OMP_NUM_THREADS=1 ctest --test-dir build -R 'test_velocity_observables|test_hamiltonian|test_trk_sum_rule' --output-on-failure
~~~

Expected result: zero failures.

- [x] Step 3: Run the complete suite once.

~~~sh
OMP_NUM_THREADS=$(( $(nproc)/4 )) ctest --test-dir build -j4 --output-on-failure
~~~

Expected result: the full configured suite completes with zero failures. If a pre-existing unrelated test fails, record its exact name/output rather than altering unrelated files.

- [x] Step 4: Inspect the scoped diff and request code review.

~~~sh
git diff --check
git status --short
git log --oneline --decorate -8
~~~

Review the complete ticket 07 diff against the approved design and issue. Fix any critical or important finding before resolution.

- [x] Step 5: Resolve ticket 07.

Append an Answer section to the ticket describing the module, route mapping, validation gates, test commands, and observed results. Set Status: resolved. Append this context pointer to map.md under Decisions so far:

~~~markdown
- [07 — Canonical Raw Velocity-Observable Seam](issues/07-canonical-raw-velocity-observable-seam.md) — Added the validated raw eV-Angstrom operator seam with dense/CSR parity and bulk/QW/wire adapter provenance.
~~~

- [x] Step 6: Commit the resolution metadata.

~~~sh
git add .scratch/gfactor-velocity-certification/issues/07-canonical-raw-velocity-observable-seam.md \
  .scratch/gfactor-velocity-certification/map.md
git commit -m "feat: complete canonical velocity observable seam"
~~~
