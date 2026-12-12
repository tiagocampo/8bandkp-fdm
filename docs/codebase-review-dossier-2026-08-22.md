# Codebase review dossier — 2026-08-22

## Executive summary

This audit reviewed the current worktree on branch `feat/bdg-u13-bloch-pfaffian` at commit `cad0710`. The worktree already contained substantial unrelated and in-progress changes, including edits to `src/apps/main_optics.f90`, lecture material, tests, and untracked architecture work. No production or test code was changed by this review; this dossier is the only intended repository change.

The codebase has strong domain documentation, explicit physics single sources of truth, broad numerical coverage, and a clean normal build. However, the audit found several correctness risks that the normal optimized test configuration does not expose:

- finite-k optical spectra reuse velocity operators built at the Gamma point;
- even-point optical sweeps silently integrate only part of the requested interval;
- standard-conforming evaluation of an eigensolver allocation guard aborts nine runtime-check test targets;
- validation occurs after some unsafe divisions, allocations, and array sections;
- regression and verification helpers contain multiple false-green paths.

Recommended order: fix F01–F05 first, then centralize numeric validation and quadrature (F06–F08), then harden the verification gates (F09–F13). F14–F16 are lower urgency but should be resolved before enabling dormant paths or broadening compiler support.

## Scope and method

The review combined three independent passes:

1. a Terra correctness/architecture audit of production Fortran;
2. a Luna audit of tests, validation coverage, workflow, and simplification opportunities;
3. a primary-agent pass with source tracing, normal and runtime-check builds, unit/regression checks, coverage inspection, and focused reproductions.

The review was repository-wide but prioritized `src/`, `tests/`, `validation/`, `scripts/`, and build metadata. Material constants, basis ordering, and the k.p/Bir–Pikus/Zeeman tables were treated as protected invariants and were not modified.

Severity means:

- **P0:** immediate data corruption, safety issue, or consistently unusable primary path;
- **P1:** wrong scientific result, accepted invalid state, or major false-green verification risk;
- **P2:** meaningful reliability, portability, or maintainability defect;
- **P3:** contained debt or dormant-path defect.

No P0 issue was found.

## Ranked findings

### F01 — P1: dense eigensolver depends on non-guaranteed short-circuit evaluation

**Evidence:** `src/math/eigensolver.f90:2113`, `:2141`, `:2190`, and `:2219` evaluate expressions of the form:

```fortran
if (.not. allocated(self%work) .or. size(self%work) < lwork) then
```

Fortran does not guarantee short-circuit evaluation. A standard-conforming implementation may evaluate `size(self%work)` while `self%work` is unallocated. A separate Debug build with `-fcheck=all` reproduced the defect: 9 of 56 unit-labelled CTest targets aborted at these lines (`test_hamiltonian`, `test_sc_loop`, `test_eigensolver`, `test_wire_solver_contract`, `test_optical`, `test_green_functions`, `test_edge_states`, `test_z2_invariant`, and `test_simulation_setup`). The optimized build passed because the compiler happened to short-circuit.

**Impact:** Debug builds are unusable across many solver consumers, and correctness depends on compiler/optimization behavior that the language does not promise.

**Minimal remediation:** split each guard into nested allocation and size checks, or add one helper that grows the workspace safely. Search for the same pattern in `src/apps/main_topology.f90:1003` and nested allocatable-component checks in `src/physics/velocity_observables.f90:266-268`.

### F02 — P1: finite-k optical spectra reuse Gamma-point velocity operators

**Evidence:** bulk optics builds `setup%vel` once at `src/apps/main_optics.f90:84-86`, diagonalizes finite-k Hamiltonians at `:172-193`, then accumulates every point with the unchanged operator at `:200-218`. QW repeats the pattern at `:252-254`, `:394-416`, and `:426-450`. Wire explicitly builds `H(k=0)` before its velocities at `:519-527`, rebuilds `H(kz)` at `:555-575`, and still accumulates with the original `setup%vel` at `:587-612`.

The Hamiltonians are k-dependent beyond the Kane-P terms. QW contains k-squared Q/T/A terms and k-dependent S/R terms at `src/physics/hamiltonianConstructor.f90:106-123`, but its `g='g'` branch at `:124-135` constructs only Kane-P terms. Bulk zeros gamma/A in `g='g'` mode at `:455-467` although Q/R/S/T/A depend on k at `:481-500`. Wire documents `g3` as `dH/dkz` at `kz=0` at `src/physics/hamiltonian_wire.f90:344-350`, while the normal blocks contain `kz` and `kz**2` terms at `:356-365`.

**Impact:** finite-k oscillator strengths can omit legitimate velocity contributions and confined-direction commutators can come from the wrong Hamiltonian. Absorption, gain, spontaneous emission, and ISBT spectra may therefore have wrong weights even when eigenvalues are certified.

**Minimal remediation:** make velocity construction k-aware. At each integration point, build free-direction derivatives from the full Hamiltonian derivative and confined-direction commutators from the current Hamiltonian. Add nonzero-k finite-difference `dH/dk` equivalence tests for bulk, QW, and wire.

### F03 — P1: even optical sample counts integrate the wrong interval; short counts divide by zero

**Evidence:** bulk, QW, and wire decrement an even `npts` (`src/apps/main_optics.f90:127-131`, `:292-296`, `:540-545`) but retain spacing based on the original count (`:132`, `:297`, `:546`). For `nsteps=4`, the retained points are `0, K/3, 2K/3`; Simpson weights therefore integrate only `[0, 2K/3]`, not `[0, K]`. `nsteps=2` is reduced to one point, while `nsteps=1` divides by zero during k-grid construction at `:106-108` and `:274-276`. No optical sweep-count guard exists in `validate_semantic` (`src/core/defs.f90:923-931`).

**Impact:** all even-point spectra are systematically truncated/mis-normalized, and accepted short configurations can emit NaN/Inf or fail unpredictably.

**Minimal remediation:** centralize integration-grid construction. Require at least three points and either require an odd count, resample the retained odd count over the full interval, or implement a defined Simpson-plus-tail rule. Do not silently drop the endpoint.

### F04 — P1: configuration validation runs after unsafe construction

**Evidence:** `read_config` loads parameters and initializes grids/geometry at `src/io/input_parser.f90:129-138`, then calls `cfg%validate()` only at `:140-141`. Before validation:

- Landau parsing divides by `nx-1` at `src/io/input_parser.f90:400`, before the `nx >= 3` check at `src/core/defs.f90:647-651`.
- QW parsing derives spacing and indices from the first material layer at `src/io/input_parser.f90:230-245`; `init_grid_from_config` then uses those indices as array-section bounds at `src/core/defs.f90:1290-1295`, before layer-bound validation at `:746-760`.
- Wire dimensions and spacings drive allocation and geometry construction at `src/math/geometry.f90:738-784` before the main validator runs. Positive `dx/dy`, positive shape dimensions, and nondegenerate polygons are not centrally checked.

**Impact:** malformed TOML can trigger division by zero, allocation failures, or out-of-bounds array sections before the promised contextual validation error.

**Minimal remediation:** add a parse-safe structural validation phase immediately after geometry fields are parsed and before parameter/grid construction. Retain full `validate()` afterward. Explicitly validate all divisors, section bounds, positive spacings/dimensions, polygon cardinality/area, and region ordering.

### F05 — P1: the golden-output comparator accepts NaN and empty datasets

**Evidence:** `tests/regression/compare_output.py:49-57` never rejects non-finite values. Direct reproduction returned:

```text
compare([[1.0]], [[nan]], 1e-8) -> (True, 0.0, 'All values match within tolerance')
compare([], [], 1e-8)           -> (True, 0.0, 'All values match within tolerance')
```

There are no focused tests for this helper, despite at least 19 CMake registrations invoking it.

**Impact:** a solver regression that emits NaN, or two unexpectedly empty files, can pass the golden regression suite.

**Minimal remediation:** reject non-finite reference and test values, require at least one numeric row, and add unit cases for NaN, Inf, empty files, mixed text/numeric corruption, row mismatch, and column mismatch.

### F06 — P1: self-consistent controls permit division by zero and uninitialized reporting

**Evidence:** QW and wire SC paths decrement even `num_kpar`, then divide by `nk_actual-1` at `src/physics/sc_loop.f90:128-142` and `:645-660`. Values 1 or 2 therefore divide by zero. `max_iterations=0` skips the iteration loop but later prints `delta_phi` at `:293-295` before a defined assignment. Negative `diis_history` reaches allocations at `:151-152` and `:669-670`. `src/core/defs.f90` currently rejects SC with bulk but does not validate the SC numeric domains.

**Impact:** syntactically valid SC configurations can crash or produce undefined/nonsensical convergence output.

**Minimal remediation:** when SC is enabled, require `max_iterations >= 1`, `num_kpar >= 3`, `diis_history >= 0`, `tolerance > 0`, `temperature >= 0`, a defined mixing interval, a valid boundary-condition mode, and a nonnegative k maximum. Use the same centralized odd-grid policy as F03.

### F07 — P1: optical numeric controls are accepted without domain checks

**Evidence:** the parser accepts linewidths, refractive index, temperature, energy count/range, and densities at `src/io/input_parser.f90:785-810`. Semantic validation only checks section presence and confinement (`src/core/defs.f90:923-931`). `optics_init` allocates directly from `num_energy_points` at `src/physics/optical_spectra.f90:385-397`, and the prefactor divides by `refractive_index` at `:867-876` and equivalent later loops.

**Impact:** zero refractive index yields Inf/NaN spectra; negative counts can fail allocation; inverted energy ranges, negative widths/densities, and invalid temperatures produce undefined or unphysical results.

**Minimal remediation:** validate `num_energy_points >= 2`, `E_min < E_max`, `refractive_index > 0`, `temperature >= 0`, nonnegative linewidths/densities, and any stricter broadening requirement before `optics_init`.

### F08 — P1: required CTest verifiers skip missing executables with success

**Evidence:** the following registered verification scripts print `SKIP` and return zero when required binaries are absent:

- `tests/integration/verify_qw_sparse_solver.py:248-251`
- `tests/integration/verify_qw_gfactor_dense_feast.py:494-497`
- `tests/integration/verify_qw_optics_dense_feast.py:333-336`
- `tests/integration/verify_landau_dense_feast.py:285-288`
- `tests/integration/verify_qw_bandstructure_dense_feast.py:284-287`
- `tests/integration/verify_dense_sparse_all_geometries.py:383-386`
- `tests/integration/verify_solver_defaults.py:168-171`

This behavior was reproduced by pointing the scripts at empty temporary paths.

**Impact:** broken build wiring or absent executables can appear as successful solver verification.

**Minimal remediation:** distinguish optional capabilities from required CTest prerequisites. Registered tests should fail when their target is absent; capability-gated tests should use an explicit CTest disabled/skip mechanism and be reported separately.

### F09 — P2: several required observable checks degrade to a passing skip

**Evidence:** `tests/integration/verify_8band_rung1_bulk_k0.py:404-425` skips missing/empty `parts.dat` while the material check still succeeds, and missing material configs at `:454-458` do not make `all_pass` false. `scripts/lecture_08_wire.py:171-210` returns `None` for missing configs, failed runs, missing output, or empty data; `:425-426` maps that to `True`. `scripts/lecture_07_scsp.py:441-443` similarly leaves the overall result successful when its SC data is absent.

**Impact:** basis-ordering, dense/sparse parity, and SC evidence can disappear without breaking their advertised gates.

**Minimal remediation:** fail required evidence. If a section is genuinely pedagogical/optional, report `SKIP` distinctly and do not summarize it as `PASS` or “all validations passed.”

### F10 — P2: runtime-independent `do concurrent` claims omit scalar locality

**Evidence:** `src/physics/optical_spectra.f90:867-920` assigns the shared scalar `prefactor_E` inside four `do concurrent` loops. `src/physics/hamiltonian_wire.f90:533-550` and `:589-601` assign loop temporaries (`k`, `col`, spatial indices, coordinate differences) declared outside their `do concurrent` loops. Only the index variables are inherently iteration-local; ordinary surrounding scalars are not automatically private in the OpenMP sense.

**Impact:** the loops rely on serial compiler behavior despite asserting independence. Future compiler parallelization/offload can race and corrupt velocity matrices or spectra.

**Minimal remediation:** use F2018 locality specifications where supported, move scalar computation into pure elemental helpers, or revert these loops to ordinary `do` until independence is expressed legally and tested under parallel execution.

### F11 — P2: test discovery can silently omit the unit suite

**Evidence:** `tests/CMakeLists.txt:13-16` uses `find_package(PFUNIT QUIET)` and `:393-395` merely prints that unit tests are disabled. The Make wrapper enables testing without supplying `PFUNIT_DIR` at `Makefile:15-18`.

**Impact:** `make test` can complete successfully without the 55 pFUnit targets, giving developers a materially weaker test run with no failure signal.

**Minimal remediation:** make pFUnit required when `BUILD_TESTING=ON`, or introduce an explicit opt-out such as `BUILD_UNIT_TESTS=OFF` whose omission is prominent in the final test summary.

### F12 — P2: build metadata declares Fortran 2008 while the project contract requires F2018

**Evidence:** root `CMakeLists.txt:4-7` sets `CMAKE_Fortran_STANDARD 2008`. GNU builds later happen to receive `-std=f2018` at `:41-43`, but non-GNU compilers rely on the incorrect CMake standard property.

**Impact:** compiler behavior and accepted syntax differ by toolchain; F2018 enforcement is not portable.

**Minimal remediation:** set `CMAKE_Fortran_STANDARD 2018` and let compiler-specific flags handle only compiler-specific concerns.

### F13 — P2: coverage reporting measures annotations, not executed coverage

**Evidence:** `tests/integration/coverage_matrix.py:72-100` and `:118-134` treat an annotation as coverage without checking whether the file is registered in CTest or whether the observable path executes. The current tool exits zero while reporting `47 green, 30 yellow, 6 red, 37 orphan`; orphan annotations are informational only at `:228-258`.

**Impact:** the coverage label can be green while declared cells are red, annotations are unknown, or annotated tests never run.

**Minimal remediation:** validate annotation vocabulary, annotation-to-CTest linkage, and expected runnable status. Decide explicitly which red/orphan counts fail CI.

### F14 — P2: one regression test is omitted from the regression label

**Evidence:** `regression_stark_shift` is registered at `tests/CMakeLists.txt:688-695` but receives no `LABELS "regression"`. `ctest -L regression` therefore omits it; a direct `ctest -R '^regression_stark_shift$'` run passes.

**Impact:** label-scoped CI can miss a real regression test.

**Minimal remediation:** add the regression label and add a meta-test that checks required tests have their expected labels.

### F15 — P3: dormant Foreman renormalization double-scales energy-length coefficients

**Evidence:** the renormalization branch stores gamma values multiplied by `const` at `src/core/parameters.f90:798-800` and stores `A = const*A` at `:814`. Hamiltonian construction multiplies gamma and A by `const` again at `src/physics/hamiltonianConstructor.f90:470-477`. The branch is currently dormant because `renormalization = .False.` at `src/core/defs.f90:59` and no reviewed material triggered the negative-mass fallback.

**Impact:** enabling renormalization gives `const**2` scaling and corrupts band dispersions.

**Minimal remediation:** keep `paramStruct` gamma/A in the same dimensionless convention in all branches and scale only in consumers. Add a renormalization-enabled unit test before exposing the path.

### F16 — P3: some shell tests lose their intended diagnostics under `set -e`

**Evidence:** scripts including `tests/integration/test_bulk_bandstructure.sh:7,23-28`, `test_qw_bandstructure.sh:5,19-24`, `test_gfactor.sh:5,19-25`, and `test_landau_bulk.sh:6,22-27` run an executable and then assign `RC=$?`. With `set -e`, a nonzero executable exits the script before the assignment and diagnostic block.

**Impact:** failures remain failures, but the logs omit the contextual output written specifically to diagnose them.

**Minimal remediation:** wrap the command in `if ...; then ... else ... fi` or temporarily capture status in a context that is exempt from `set -e`.

## Improvement roadmap

### Immediate correctness tranche

1. Fix the allocation guards in F01 and add the runtime-check build to CI.
2. Define a single validated integration-grid policy and migrate optics and SC sampling to it (F03, F06).
3. Rebuild velocity operators at the correct k-point and certify `dH/dk` numerically (F02).
4. Split parse-safe structural validation from post-construction semantic validation (F04, F07).
5. Harden the golden comparator and required verifier prerequisites (F05, F08, F09).

### Verification tranche

1. Add a Debug/F2018 job with `-fcheck=all`, IEEE traps where practical, and bounded OpenMP threads.
2. Make required CTest assets fail closed; reserve skip status for explicit optional capabilities.
3. Add meta-tests for expected CTest labels and for annotation-to-test registration.
4. Make the coverage job report separate counts for declared, runnable, executed, passed, aspirational, and orphan cells.
5. Add invalid-config rejection cases for all numeric domains identified in F03, F04, F06, and F07.

### Architecture tranche

The repository’s single-source-of-truth physics tables are a strength and should remain untouched. The best deepening opportunities are orchestration seams, not new physics abstractions:

- move k-grid construction plus quadrature weights behind one small validated API;
- move pre-construction config checks into a dependency-free validation routine;
- make velocity construction accept the current Hamiltonian/k-vector explicitly;
- split very large modules only along existing concerns (solver backends/workspaces/certification; optics accumulation/prefactors/output; topology models/observables), preserving narrow public interfaces.

## Ponytail simplification ledger

Ranked using the “delete or use the native mechanism” lens:

1. `delete:` remove the private, unreachable `FDmatrixDense`/`FDstencil` implementation at `src/math/finitedifferences.f90:14-147`; current code uses the public modern builders. Replacement: nothing. Estimated **-134 lines**.
2. `delete:` remove tracked ELF artifacts `tests/fd_sign_compare` and `tests/gpu_diag_test`; generated binaries belong under `build/`. Replacement: build targets or documented compile commands. Estimated **-48 KiB tracked binary data**.
3. `yagni:` remove the unregistered GPU eigensolver proof of concept `tests/gpu_diag_test.f90` until a supported backend consumes it. Replacement: archived design documentation. Estimated **-232 lines**.
4. `shrink:` reuse `${COMMON_SOURCES}` in `set_source_files_properties` instead of repeating the same source list at `src/CMakeLists.txt:65-103`. Replacement: `${COMMON_SOURCES}` plus the four app sources. Estimated **-38 lines**.
5. `delete:` remove the unused `LINALG_BACKEND` cache option at `CMakeLists.txt:37-38`; MKL is unconditionally required and linked. Replacement: nothing until a second backend exists. Estimated **-2 lines and one misleading configuration surface**.
6. `shrink:` route figure scripts through `tests/integration/star_helpers.py` instead of maintaining independent runner/parser infrastructure in the 6,815-line `scripts/plotting/generate_all_figures.py`. Replacement: shared helpers; savings need a focused diff before estimation.
7. `shrink:` replace the repeated odd-count/truncation blocks in bulk/QW/wire optics and QW/wire SC with one validated grid-and-weight helper. Replacement: one small native module routine; expected to remove duplication while fixing F03/F06.

Defensible immediate net: **at least -406 source lines, -48 KiB tracked binaries, and one dead configuration knob**, with no dependency removal claimed. The plotting and quadrature consolidations should be measured separately rather than inflating the estimate.

## Verification evidence

Commands executed against the reviewed worktree:

| Check | Result |
|---|---|
| `cmake --build build -j2` | Passed |
| `OMP_NUM_THREADS=1 ctest --test-dir build -L unit -j2 --output-on-failure` | 56/56 passed |
| `ctest --test-dir build -L coverage --output-on-failure` | 1/1 passed, but the tool itself reports 6 red and 37 orphan cells |
| `OMP_NUM_THREADS=1 ctest --test-dir build -L regression -j2 --output-on-failure` | Audit-bounded partial run: 25/59 executed and passed; stopped after the two longest completed SC cases took 326 s and 377 s. This is not a full-suite result. |
| Debug configure/build with F2018, warnings, and `-fcheck=all` | Build passed; warnings observed only in vendored `toml-f`/`test-drive` during this pass |
| Debug `OMP_NUM_THREADS=1 ctest -L unit -j2` | 47/56 passed; 9 failed at the non-short-circuit eigensolver guard (F01) |
| `ctest --test-dir build -R '^regression_stark_shift$'` | Passed; confirms the test exists but is absent from the regression label |
| Python `compileall` for tests/scripts/validation | Passed |
| `bash -n` for integration shell scripts | Passed |
| Direct comparator reproduction | NaN and empty inputs incorrectly passed (F05) |
| `ctest --test-dir build -N` | 168 tests registered; repository guidance that still cites 115 tests is stale |

## What is working well

- The fixed basis ordering and unit conventions are documented consistently.
- k.p topology/formulas, Bir–Pikus terms, strain topology, and Zeeman multipliers have explicit single sources of truth.
- Normal compilation is clean for project-owned sources under a warning-enabled GNU build.
- Dense/CSR and solver-backend distinctions are unusually well documented.
- Resource cleanup and CSR structure handling were coherent in the reviewed paths.
- The test inventory is broad; the main weakness is fail-open orchestration, not lack of numerical intent.

## Exit criteria for the first remediation milestone

The first milestone is complete when:

1. the Debug runtime-check unit label passes 56/56;
2. even and short optical/SC sample counts are rejected or integrated over the full configured interval;
3. nonzero-k velocity operators match finite-difference Hamiltonian derivatives within a documented tolerance;
4. invalid geometry, SC, and optics TOML files fail through contextual validation before construction;
5. NaN/Inf/empty regression fixtures fail;
6. required verifier binaries/configs cannot be skipped with exit zero;
7. `ctest -L regression` includes `regression_stark_shift` and the expected regression inventory is meta-tested.
