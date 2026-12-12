# Codebase Review Remediation Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Fix every actionable F01-F16 finding and Ponytail-ledger item in the 2026-08-22 codebase-review dossier without disturbing unrelated work or protected physics single sources of truth.

**Architecture:** Reuse existing ownership seams. `utils.f90` will own a single endpoint-preserving Simpson grid policy; raw parsed configuration will pass a dependency-free pre-construction validator before grids and geometry are built; `simulation_setup.f90` will build optical velocities from the full Hamiltonian at the current k-point; verification tools will fail closed and connect claims to registered CTest commands. Local defects and confirmed dead code stay local.

**Tech Stack:** Fortran 2018, pFUnit 4, CMake/Ninja/CTest, Python 3 standard library plus existing NumPy/PyYAML, Bash, Intel MKL.

> **Current status (2026-08-24):** F01–F16 Tasks 1–12 are implemented and
> focused-checked. Task 13 remains open for final integration, broad bounded
> verification, finding-by-finding audit, and handoff synchronization. The
> unchecked red-first steps below preserve the execution record; they are not
> permission to repeat already focused-checked implementation work.

---

## Baseline and preservation rules

The work runs in the current dirty checkout by user direction. Before each task,
capture `git diff -- <task files>` and preserve all pre-existing hunks. In
particular, these files were already dirty before remediation:

- `src/apps/main_optics.f90`
- `tests/CMakeLists.txt`
- `scripts/lecture_07_scsp.py`
- `scripts/lecture_08_wire.py`

Do not stage or commit unrelated paths. For a dirty task file, do not create a
commit unless the remediation hunk can be staged independently without staging
the user's existing hunk. The fixed basis ordering and k.p, Bir-Pikus, strain,
and Zeeman tables are out of scope.

### Task 1: Make allocatable workspace guards standard-conforming (F01)

**Owner:** Terra implementer; Luna specification review; Terra quality review.

**Files:**

- Modify: `src/math/eigensolver.f90`
- Modify: `src/apps/main_topology.f90`
- Modify: `src/physics/velocity_observables.f90`
- Test: existing `tests/unit/test_eigensolver.pf`
- Test: existing runtime-check unit label

- [ ] **Step 1: Reproduce RED in a fresh runtime-check build**

```bash
cmake -G Ninja -B build-review-debug \
  -DMKL_DIR="$MKLROOT/lib/cmake/mkl" \
  -DBUILD_TESTING=ON \
  -DPFUNIT_DIR="$HOME/.local/pfunit/PFUNIT-4.16/cmake" \
  -DCMAKE_BUILD_TYPE=Debug
cmake --build build-review-debug -j2
OMP_NUM_THREADS=1 ctest --test-dir build-review-debug -L unit -j2 --output-on-failure
```

Expected RED: the nine solver-consuming targets listed under F01 abort when
`size(self%work)` is evaluated while `self%work` is unallocated.

- [ ] **Step 2: Replace every unsafe compound allocatable guard**

Use a nested block at each of the four dense-workspace sites and audit the
additional allocatable guard near `eigensolver.f90:819`:

```fortran
if (allocated(self%work)) then
  if (size(self%work) < lwork) then
    deallocate(self%work)
    allocate(self%work(lwork))
  end if
else
  allocate(self%work(lwork))
end if
```

Split `A_kE` allocation from its size checks in `main_topology.f90`. Split
`op%csr` allocation from all nested component allocation checks in
`velocity_observables.f90`; never reference a component until its parent is
known allocated.

- [ ] **Step 3: Search for remaining instances**

```bash
rg -n '\.not\. allocated\([^)]*\) \.or\. size|allocated\([^)]*\).*\.or\..*%'
src
```

Expected GREEN: no guard can evaluate `size()` or a nested component of an
unallocated object.

- [ ] **Step 4: Verify the runtime-check unit label**

```bash
cmake --build build-review-debug -j2
OMP_NUM_THREADS=1 ctest --test-dir build-review-debug -L unit -j2 --output-on-failure
```

Expected GREEN: 56/56 unit-labelled targets pass.

### Task 2: Centralize endpoint-preserving Simpson grids (F03, F06, ledger 7)

**Owner:** Terra implementer; Luna specification review; Terra quality review.

**Files:**

- Modify: `src/core/utils.f90`
- Modify: `src/apps/main_optics.f90`
- Modify: `src/physics/sc_loop.f90`
- Modify: `tests/unit/test_utils.pf`
- Modify: `tests/integration/test_validate_rejects_bad_configs.sh`

- [ ] **Step 1: Add RED tests for odd, even, and short requests**

Add pFUnit cases which call a new public routine with `xmax=1.0_dp`:

```fortran
call build_simpson_grid(5, 1.0_dp, x, w)
@assertEqual(5, size(x))
@assertEqual(0.0_dp, x(1), tolerance=1.0e-14_dp)
@assertEqual(1.0_dp, x(size(x)), tolerance=1.0e-14_dp)
@assertEqual(1.0_dp, sum(w), tolerance=1.0e-14_dp)

call build_simpson_grid(4, 1.0_dp, x, w)
@assertEqual(3, size(x))
@assertEqual(1.0_dp, x(size(x)), tolerance=1.0e-14_dp)
@assertEqual(1.0_dp, sum(w), tolerance=1.0e-14_dp)
```

Add invalid-config shell cases proving optical `nsteps=1/2` and SC
`num_kpar=1/2` exit with contextual validation messages before division.

```bash
cmake --build build -j2
ctest --test-dir build -R '^(test_utils|validation_rejects_bad_configs)$' --output-on-failure
```

Expected RED: helper is absent and short counts are accepted too far.

- [ ] **Step 2: Implement the minimum shared helper in `utils.f90`**

```fortran
subroutine build_simpson_grid(requested_n, xmax, points, weights)
  integer, intent(in) :: requested_n
  real(dp), intent(in) :: xmax
  real(dp), allocatable, intent(out) :: points(:), weights(:)
  integer :: i, n
  real(dp) :: dx

  if (requested_n < 3) error stop 'build_simpson_grid: sample count must be >= 3'
  if (xmax < 0.0_dp) error stop 'build_simpson_grid: maximum must be >= 0'
  n = requested_n - merge(1, 0, mod(requested_n, 2) == 0)
  dx = xmax / real(n - 1, dp)
  allocate(points(n))
  points = [(real(i - 1, dp) * dx, i=1,n)]
  weights = simpson_base_weights(dx, n)
end subroutine build_simpson_grid
```

Export the routine beside `simpson_base_weights`. Do not create a new module.

- [ ] **Step 3: Migrate all five duplicated consumers**

Bulk, QW, and wire optics consume `points` and base weights from the helper,
then apply their 3D/2D/1D Jacobians to those exact points. QW and wire SC use
the same returned grid; charge-density integration receives its actual odd
length. Remove every local even-count decrement and every spacing computed from
the original count.

- [ ] **Step 4: Verify focused behavior**

```bash
cmake --build build -j2
OMP_NUM_THREADS=1 ctest --test-dir build -R '^(test_utils|test_sc_loop|test_optical|test_optical_qw|validation_rejects_bad_configs)$' --output-on-failure
```

Expected GREEN: even requests retain both endpoints; requests below three fail
before construction; existing even `num_kpar=30` configs remain supported via
29 points resampled across the full configured interval.

### Task 3: Validate raw configuration before construction (F04, F06, F07)

**Owner:** Terra implementer; Luna specification review; Terra quality review.

**Files:**

- Modify: `src/core/defs.f90`
- Modify: `src/io/input_parser.f90`
- Modify: `src/math/geometry.f90`
- Modify: `tests/integration/test_validate_rejects_bad_configs.sh`
- Modify: `docs/reference/input-reference.md`

- [ ] **Step 1: Add failing invalid-TOML cases**

Extend the rejection driver with cases for:

```text
landau nx = 1 and nx = 2
QW first-layer z_min >= z_max
QW layer bounds outside the first layer
wire nx/dx/dy <= 0
rectangle width/height <= 0
circle/hexagon radius <= 0
polygon nverts < 3 and zero signed area
region inner < 0, inner >= outer, or non-monotone overlap
SC max_iterations < 1, num_kpar < 3, diis_history < 0
SC tolerance <= 0, temperature < 0, kpar_max < 0
invalid SC boundary-condition mode and mixing outside [0,1]
optics num_energy_points < 2, E_min >= E_max
optics refractive_index <= 0, temperature < 0
negative optical linewidths or carrier densities
optical wave_vector nsteps < 3
```

Run:

```bash
ctest --test-dir build -R '^validation_rejects_bad_configs$' --output-on-failure
```

Expected RED: each new case either reaches an unsafe operation or lacks the
required contextual validation error.

- [ ] **Step 2: Separate raw parsing from derived construction**

Make `parse_materials_qw` and `parse_landau` store raw values only. Add a public
non-type-bound `validate_preconstruction(cfg)` in `defs.f90` and call it after
all sections are parsed but before `paramDatabase`, `init_grid_from_config`, or
`init_wire_from_config`. Move QW and Landau derived grid calculations into
`init_grid_from_config` after the pre-construction gate.

The pre-construction validator checks only fields available before allocation;
the existing `cfg%validate()` and `validate_semantic()` remain later
defense-in-depth gates.

- [ ] **Step 3: Centralize semantic numeric domains**

Add SC numeric checks to `validate()` and optics/application checks to
`validate_semantic(cfg, 'opticalProperties')`. Validate polygon area with the
shoelace sum and region ordering before geometry array sections or allocations.
Do not silently clamp or correct any value.

- [ ] **Step 4: Update the input reference and verify**

```bash
cmake --build build -j2
ctest --test-dir build -R '^(test_defs|test_geometry|validation_rejects_bad_configs)$' --output-on-failure
```

Expected GREEN: every invalid fixture exits through a named validation error
before division, allocation, or array slicing.

### Task 4: Build optical velocities at the current k-point (F02)

**Owner:** Terra implementer; Terra specification review; Luna quality review.

**Files:**

- Modify: `src/core/simulation_setup.f90`
- Modify: `src/apps/main_optics.f90`
- Modify: `tests/unit/test_simulation_setup.pf`
- Modify: `tests/unit/test_hamiltonian_2d.pf`
- Modify: `tests/unit/test_optical_qw.pf`

- [ ] **Step 1: Add nonzero-k RED equivalence tests**

For bulk, QW, and wire, choose a nonzero point and compute

```fortran
dH = (H(k + h e_axis) - H(k - h e_axis)) / (2.0_dp * h)
```

with `h=1.0e-6_dp`. Assert the production free-direction velocity differs
from neither `dH` nor its Hermitian transpose by more than `1.0e-8_dp` in max
norm. For QW, also assert the optical z component equals the commutator from
the current `H(k)`. For wire, assert x/y use the current Hamiltonian and z
matches the full nonzero-k derivative including quadratic terms.

```bash
cmake --build build -j2
ctest --test-dir build -R '^(test_simulation_setup|test_hamiltonian_2d|test_optical_qw)$' --output-on-failure
```

Expected RED: finite-k velocities disagree because the Gamma-point operators
are reused.

- [ ] **Step 2: Add a current-point optical velocity seam**

Add `setup_build_optical_velocity_matrices_at_k(setup, cfg, kvec)` to
`simulation_setup.f90`. It must:

- build/retain `H(kvec)`;
- use central differences of the full existing Hamiltonian builders for free
  axes (bulk x/y/z, QW x/y, wire z);
- use `-i[r,H(kvec)]` for confined axes (QW z, wire x/y);
- use `csr_add` for the wire `H(k+h)-H(k-h)` derivative and restore `H(kvec)`;
- replace `setup%vel` and the corresponding validated velocity observables;
- leave k.p tables and `hamiltonianConstructor.f90` unchanged.

Because all current Hamiltonians are at most quadratic in free k, the centered
difference is exact up to floating-point roundoff.

- [ ] **Step 3: Rebuild velocities inside every optical integration point**

Bulk and QW may keep their parallel eigensolve, but the serial accumulation
loop must call the new seam with that point's `smallk(k)` before every
accumulation family. Wire calls it immediately after `setup_build_H` and before
accumulation. Remove the one-time Gamma velocity builds.

- [ ] **Step 4: Verify derivative and optical routes**

```bash
cmake --build build -j2
OMP_NUM_THREADS=1 ctest --test-dir build \
  -R '^(test_simulation_setup|test_hamiltonian_2d|test_optical|test_optical_qw|regression_qw_optics_commutator|regression_wire_optical_selection|verification_rung8_optical)$' \
  --output-on-failure
```

Expected GREEN: all three nonzero-k derivative contracts meet the documented
tolerance and spectra consume point-local operators.

### Task 5: Express concurrent-loop locality legally (F10)

**Owner:** Terra implementer; Luna specification review; Terra quality review.

**Files:**

- Modify: `src/physics/hamiltonian_wire.f90`
- Modify: `src/physics/optical_spectra.f90`
- Test: `tests/unit/test_hamiltonian_2d.pf`
- Test: `tests/unit/test_optical_spectra.pf`

- [ ] **Step 1: Add/confirm deterministic repeated-call checks**

Run the velocity and prefactor tests repeatedly with one and multiple OpenMP
threads and compare checksums/arrays exactly.

```bash
for threads in 1 4; do
  OMP_NUM_THREADS=$threads ctest --test-dir build \
    -R '^(test_hamiltonian_2d|test_optical_spectra)$' --repeat until-fail:20 \
    --output-on-failure
done
```

- [ ] **Step 2: Remove shared scalar assignments from `do concurrent`**

Use an elemental pure prefactor helper in `optical_spectra.f90`, so each array
assignment calls the helper directly. Replace the two CSR commutator
`do concurrent` loops with ordinary `do` loops unless all inner temporaries are
declared in a compiler-supported F2018 locality specification. Prefer ordinary
`do` as the smaller portable correction.

- [ ] **Step 3: Re-run deterministic checks and Debug build**

Expected GREEN: all repetitions and the Debug/F2018 compile pass.

### Task 6: Correct Foreman renormalization units (F15)

**Owner:** Terra implementer; Terra specification review; Luna quality review.

**Files:**

- Modify: `src/core/parameters.f90`
- Modify: `tests/unit/test_parameters.pf`
- Add or update: a short source citation in `docs/reference/` if the verified
  convention is not already documented

- [ ] **Step 1: Verify the convention against a primary published source**

Record the Foreman/Winkler equation showing that stored Luttinger-like gamma
and conduction `A` parameters remain dimensionless and acquire
`hbar^2/(2m0)` exactly once in the Hamiltonian consumer. Do not alter any raw
material database constant.

- [ ] **Step 2: Add a RED enabled-path unit test**

Add an optional `force_renormalization` argument to `paramDatabase`, defaulting
to false, so the dormant existing path can be exercised without a user-facing
configuration knob. Enable it for a controlled fixture and assert stored
gamma/A are the dimensionless formula results. Also assert the constructed
k-squared coefficient contains one, not two, factors of `const`.

```bash
ctest --test-dir build -R '^test_parameters$' --output-on-failure
```

- [ ] **Step 3: Remove the producer-side `const` multiplications only**

Assign `params(i)%A = A` and dimensionless `gamma1/2/3`; retain the existing
consumer scaling. Preserve `P=sqrt(EP*const)` because P has energy-length
units.

- [ ] **Step 4: Verify parameter and Hamiltonian tests**

```bash
ctest --test-dir build -R '^(test_parameters|test_hamiltonian|test_hamiltonian_2d)$' --output-on-failure
```

### Task 7: Make the golden comparator fail closed (F05)

**Owner:** Luna implementer; Terra specification review; Luna quality review.

**Files:**

- Modify: `tests/regression/compare_output.py`
- Create: `tests/regression/test_compare_output.py`
- Modify: `tests/CMakeLists.txt`

- [ ] **Step 1: Add RED standard-library unittest cases**

Cover equal finite data, NaN/Inf in either side, empty/empty, malformed-only
files, mixed text/numeric corruption, row mismatch, and column mismatch.

```bash
python3 -m unittest tests.regression.test_compare_output -v
```

- [ ] **Step 2: Reject invalid datasets and values**

Use `math.isfinite`. `parse_numeric_lines` must report malformed non-comment
content as an error instead of silently dropping it. `compare` must reject two
empty datasets and identify the first non-finite cell.

- [ ] **Step 3: Register and verify the focused test**

Add a CTest named `test_compare_output` labelled `unit;regression-meta`, then
run it plus representative regression consumers.

### Task 8: Fail required verification evidence closed (F08, F09)

**Owner:** Luna implementer; Terra specification review; Luna quality review.

**Files:**

- Modify the seven `tests/integration/verify_*` scripts named in F08
- Modify: `tests/integration/verify_8band_rung1_bulk_k0.py`
- Modify: `scripts/lecture_07_scsp.py`
- Modify: `scripts/lecture_08_wire.py`
- Create: `tests/integration/test_required_evidence_fail_closed.py`
- Modify: `tests/CMakeLists.txt`

- [ ] **Step 1: Add RED subprocess fixtures**

Invoke all seven verifier entry points against an empty build directory and
assert nonzero plus the missing executable name. Add fixtures for missing
bulk config, missing/empty `parts.dat`, missing wire parity configs, a failed
wire executable, and absent QW SC data.

```bash
python3 tests/integration/test_required_evidence_fail_closed.py
```

- [ ] **Step 2: Change required skips to failures**

Replace every F08 `SKIP`/zero exit with `ERROR`/nonzero. In rung 1, missing
material configs and missing `parts.dat` set the overall failure state. In the
lecture scripts, required sections return a failure; genuinely optional
sections retain an explicit `SKIP` state that prevents an `ALL CHECKS PASSED`
summary.

Preserve the pre-existing `EVIDENCE_IDS` additions in both dirty lecture files.

- [ ] **Step 3: Register and run the meta-test and real verifiers**

```bash
python3 tests/integration/test_required_evidence_fail_closed.py
ctest --test-dir build -L verification \
  -R '(solver_defaults|qw_sparse_solver|dense_sparse_all_geometries|qw_gfactor_dense_feast|qw_optics_dense_feast|landau_dense_feast|8band_rung1)' \
  --output-on-failure
```

### Task 9: Harden CMake/test inventory and shell diagnostics (F11, F12, F14, F16; ledger 4-5)

**Owner:** Luna implementer; Terra specification review; Luna quality review.

**Files:**

- Modify: `CMakeLists.txt`
- Modify: `src/CMakeLists.txt`
- Modify: `tests/CMakeLists.txt`
- Modify: `Makefile`
- Modify the four shell scripts named in F16
- Create: `tests/integration/test_build_metadata.py`
- Create: `tests/integration/test_shell_diagnostics.py`

- [ ] **Step 1: Add RED metadata and diagnostic tests**

Assert F2018 in root CMake, absence of `LINALG_BACKEND`, reuse of
`${COMMON_SOURCES}`, a regression label on `regression_stark_shift`, and a
configure failure when tests are enabled without pFUnit. Execute each shell
wrapper with a fake executable that prints a marker and exits 7; assert the
wrapper returns nonzero and preserves both the marker and contextual exit-code
message.

- [ ] **Step 2: Apply the minimal metadata fixes**

- set `CMAKE_Fortran_STANDARD 2018`;
- delete the unused `LINALG_BACKEND` cache entry;
- use `${COMMON_SOURCES}` in `set_source_files_properties`;
- require pFUnit whenever `BUILD_TESTING=ON` and pass the documented PFUNIT path
  from `make test`;
- label `regression_stark_shift` as `regression` and add a small inventory
  meta-test;
- wrap each executable invocation as `if "$EXE" >test_output.log 2>&1; then
  :; else RC=$?; ...; fi` so `set -e` cannot preempt diagnostics.

- [ ] **Step 3: Verify configure, metadata, and shell tests**

```bash
python3 tests/integration/test_build_metadata.py
python3 tests/integration/test_shell_diagnostics.py
cmake -G Ninja -B build-review-cmake \
  -DMKL_DIR="$MKLROOT/lib/cmake/mkl" -DBUILD_TESTING=ON \
  -DPFUNIT_DIR="$HOME/.local/pfunit/PFUNIT-4.16/cmake"
cmake --build build-review-cmake -j2
ctest --test-dir build-review-cmake -L regression \
  -R '^regression_stark_shift$' --output-on-failure
```

### Task 10: Tie coverage claims to runnable CTest metadata (F13)

**Owner:** Luna implementer; Terra specification review; Luna quality review.

**Files:**

- Modify: `tests/integration/coverage_matrix.py`
- Modify: `tests/integration/validation_universe.yml`
- Create: `tests/integration/test_coverage_metadata.py`
- Modify: `tests/CMakeLists.txt`

- [ ] **Step 1: Add RED fixture-repository tests**

Create temporary mini repositories/CTest JSON fixtures covering an annotation
in an unregistered file, unknown vocabulary, required red cell, aspirational
red cell, orphan annotation, disabled test, and registered runnable test.

- [ ] **Step 2: Add explicit metadata inputs and statuses**

Accept `--build-dir` and obtain `ctest --show-only=json-v1`. Resolve direct
test commands plus one level of script delegation to annotated files. Report
separate declared, runnable, disabled, aspirational, red, and orphan counts.
Fail on required red, unknown vocabulary, or orphan annotations. Aspirational
red remains reported but non-fatal.

Reconcile the current 37 orphans by correcting annotation vocabulary or adding
intentional universe cells with the correct tier; do not merely whitelist them.

- [ ] **Step 3: Pass the build directory from CMake and verify**

```bash
python3 tests/integration/test_coverage_metadata.py
ctest --test-dir build -L coverage --output-on-failure
```

Expected GREEN: every green/yellow claim links to a registered runnable CTest;
required gaps and orphans fail.

### Task 11: Remove confirmed dead code and generated artifacts (ledger 1-3)

**Owner:** Luna implementer; Terra specification review; Luna quality review.

**Files:**

- Modify: `src/math/finitedifferences.f90`
- Delete: `tests/fd_sign_compare`
- Delete: `tests/gpu_diag_test`
- Delete: `tests/gpu_diag_test.f90`
- Test: `tests/unit/test_finitedifferences.pf`

- [ ] **Step 1: Prove the targets are unreachable/unregistered**

```bash
rg -n 'FDmatrixDense|FDstencil' --glob '!src/math/finitedifferences.f90' .
rg -n 'gpu_diag_test|fd_sign_compare' CMakeLists.txt src tests docs Makefile
git ls-files tests/fd_sign_compare tests/gpu_diag_test tests/gpu_diag_test.f90
file tests/fd_sign_compare tests/gpu_diag_test
```

Expected: no production caller/registered target; only historical docs or the
manual Make target may mention the FD diagnostic.

- [ ] **Step 2: Delete only confirmed dead targets**

Remove the private `FDmatrixDense` and `FDstencil` routines, both tracked ELF
files, and the unregistered GPU proof of concept. Keep the documented manual
FD compile command only if its source still exists; otherwise remove that stale
Make target too.

- [ ] **Step 3: Verify the public FD API and build**

```bash
cmake --build build -j2
ctest --test-dir build -R '^test_finitedifferences$' --output-on-failure
```

### Task 12: Reuse shared plotting execution/parsing helpers (ledger 6)

**Owner:** Luna implementer; Terra specification review; Luna quality review.

**Files:**

- Modify: `tests/integration/star_helpers.py`
- Modify: `scripts/plotting/generate_all_figures.py`
- Create: `tests/integration/test_plotting_helper_reuse.py`

- [ ] **Step 1: Add characterization tests before changing helpers**

Pin successful and failing executable results, timeout behavior, output-dir
location, eigenvalue array shape, and parts-block shape for both the plotting
adapter and `star_helpers`.

- [ ] **Step 2: Deepen the existing shared runner without breaking callers**

Add a `run_executable_capture` helper returning the `CompletedProcess` and
output directory. Implement the existing `run_executable` in terms of it while
preserving its `(returncode, output_dir)` contract. Replace the plotting
script's subprocess/config-copy implementation with a thin labelled adapter to
the shared capture helper. Wrap shared eigenvalue/parts parsers only where the
characterization proves equivalent; retain plotting-specific shape adapters.

- [ ] **Step 3: Verify representative and complete figure inventories**

```bash
python3 tests/integration/test_plotting_helper_reuse.py
python3 scripts/plotting/generate_all_figures.py --skip-build --only \
  bulk_gaas_bandstructure qw_gaas_bandstructure wire_gaas_bandstructure
```

Run the full generator when environment/runtime permits and compare the output
filename inventory. Do not change figure content or lecture scripts.

> Closeout scope note (2026-08-23): the same worktree also contains the
> separately scoped foundational/applied lecture-evidence audits. Their ledger
> annotations, script documentation, generator consolidation, and regenerated
> PNG evidence are intentionally retained as that deliverable; they are not
> presented as Task 12 remediation output. The helper-reuse and evidence gates
> verify the combined state, while visual-content parity is not claimed.

### Task 13: Final integration, review, and finding-by-finding audit

**Owner:** Terra final specification reviewer; Luna final quality reviewer;
primary agent verification.

**Files:** all remediation files and `docs/codebase-review-dossier-2026-08-22.md` as the checklist.

- [ ] **Step 1: Inspect the complete diff against the dirty baseline**

Confirm no pre-existing user hunk was removed and no protected table or basis
ordering changed. Run `git diff --check` and search for every original defect
pattern.

- [ ] **Step 2: Build normal and Debug/F2018 configurations**

```bash
cmake --build build -j2
cmake --build build-review-debug -j2
```

- [ ] **Step 3: Run focused and label-level verification**

```bash
OMP_NUM_THREADS=1 ctest --test-dir build-review-debug -L unit -j2 --output-on-failure
OMP_NUM_THREADS=1 ctest --test-dir build -L unit -j2 --output-on-failure
ctest --test-dir build -L coverage --output-on-failure
OMP_NUM_THREADS=1 ctest --test-dir build -L verification -j2 --output-on-failure
OMP_NUM_THREADS=1 ctest --test-dir build -L regression -j2 --output-on-failure
```

- [ ] **Step 4: Run the broadest complete suite with bounded OpenMP**

```bash
OMP_NUM_THREADS=6 ctest --test-dir build -j4 --output-on-failure
```

If runtime prevents a single uninterrupted full run, resume exact failed or
unrun tests and report the inventory; do not call a partial run complete.

- [ ] **Step 5: Audit F01-F16 and all seven ledger items**

For every item, record the production diff, the focused regression, and the
fresh command output that proves closure. A reviewer must explicitly approve
any evidence-only closure. Count actual source-line and tracked-binary
reduction from `git diff --stat` rather than repeating dossier estimates.
