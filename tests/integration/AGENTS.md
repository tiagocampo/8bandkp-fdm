# Integration Tests

This directory owns full-executable tests and their shared Python helpers:
shell regression/smoke tests, the verification ladder, standard-star
benchmarks, convergence checks, and coverage-matrix tooling. Unit tests live
under `tests/unit/`; golden files live under `tests/regression/data/`; the
cross-code validation pipeline lives under `validation/`.

Apply the root instructions first. CTest registration in
`tests/CMakeLists.txt` is authoritative for test names, labels, dependencies,
and timeouts; do not copy a cached test count into this file. Labels overlap,
so a test can belong to more than one physics or verification category.

## Entry points

- Regression: `ctest --test-dir build -L regression`
- Verification ladder: `ctest --test-dir build -L verification`
- Standard stars: `ctest --test-dir build -L standard-star`
- Strain checks: `ctest --test-dir build -L strain-validation`
- Convergence: `ctest --test-dir build -L convergence`
- Coverage checks: when validating coverage, follow the post-CTest gate in
  [`README.md`](../../README.md).
- Focused Python check: `python3 tests/integration/verify_8band_rung1_bulk_k0.py`

The verification ladder uses named rung files. The current eight-rung concept
includes bulk, dispersion, QW, wire, strain, g-factor, and optics evidence;
the strain checks are named `verify_strain_rung5_*.py` and
`verify_strain_rung6_*.py`, not `verify_8band_rung5/6_*.py`. Standard-star
scripts use the `verify_star_*.py` convention. Convergence tests are the
U4--U8 family plus the separately registered smoke test; CMake labels are the
source of truth.

## Shared infrastructure

- `star_helpers.py` owns executable runners, output parsers, physical
  constants, standard comparison helpers, and shared tolerance constants.
- `convergence_helpers.py` owns Richardson/GCI calculations and convergence
  reporting.
- `coverage_matrix.py` reads `validation_universe.yml`, scans annotations,
  and cross-checks them against CTest JSON-v1 inventory.
- `aggregate_star_benchmarks.py` combines standard-star result rows.

The coverage scanner currently scans these test-source patterns:
`tests/integration/verify_*.py`, `tests/integration/test_*.sh`, and
`tests/integration/test_*.py`. Its annotation syntax is:

```text
# COVERAGE: observable=Eg geometry=bulk material=GaAs ref=Vurgaftman2001
```

Put an annotation beside the source that owns the observable. A direct shell
test may annotate its own `.sh` file; a shell wrapper that delegates all
physics assertions to a verifier should place the annotation in that verifier
and avoid creating a second, conflicting declaration. Keep field names and
values in the vocabulary declared by `validation_universe.yml`.

## Test construction contracts

- Normal executable runs use a checked-in configuration from
  `tests/regression/configs/`, a temporary work directory, and an explicit
  `input.toml` staged inside that directory. Use `run_exe()` for Python tests
  and the executable path supplied by CTest/the shell wrapper; do not encode a
  machine-specific build path.
- Generated TOML is valid for parameter sweeps, optional-section exercises,
  and validation-rejection tests. Keep it inside a temporary directory and
  clean it up through the test's existing temporary-directory/trap pattern;
  never use a personal repository-root `input.toml` as a fixture.
- Validation-rejection tests are expected to write intentionally invalid
  `input.toml` files and assert a nonzero exit plus the relevant diagnostic.
  This is the explicit exception to the normal checked-in-config workflow.
- Shell tests should use strict error handling, an isolated temporary
  directory, explicit configuration staging, and a bounded executable path.
  Python tests should use `TemporaryDirectory`, `run_exe()`, the shared
  parsers, and an explicit timeout appropriate to the computation.
- A lecture script may exercise the same observable as an integration test,
  but there is no required one-to-one lecture/test filename correspondence.
  Keep the automated assertion in this directory and the pedagogical narrative
  in `scripts/`.

## Tolerance policy

Use the narrowest tolerance justified by the observable and state the reason
in the test when it is not inherited from a shared helper:

- `star_helpers.py` defines `TOL_EXACT = 1e-12`,
  `TOL_ANALYTICAL = 0.01`, and `TOL_NUMERICAL = 0.05` for its comparison
  helpers. These are relative tolerances except near zero, where the helper
  uses its absolute comparison behavior.
- `tests/regression/compare_output.py` defaults golden-file comparisons to
  relative tolerance `1e-8` (with its near-zero absolute floor).
- Some SC shell comparisons explicitly use `1e-5`; that is a test-specific
  convergence-path tolerance, not a universal integration-test default.

Do not loosen a tolerance to hide a failed invariant. Prefer an analytical,
cross-builder, or convergence reference when a numerical result is sensitive.

## Adding or changing a test

1. Choose the owning test form: shell for executable/golden plumbing, Python
   for structured physics assertions, or a standard-star/convergence script
   for a benchmark family.
2. Stage configurations and outputs in a temporary directory. Reuse shared
   runners, parsers, constants, and comparison logic.
3. Add a `# COVERAGE:` annotation to the owning test source when the test
   covers a declared observable. Confirm the annotation is not orphaned and
   uses the universe vocabulary.
4. Register or update the CTest entry in `tests/CMakeLists.txt`, including its
   label, dependencies, timeout, and any required executable/configuration.
5. The change is complete when the relevant CTest target passes, the test
   fails closed on missing executables/configs or failed assertions, temporary
   files are isolated, and the coverage scanner accepts the metadata.

## Positive replacement rules

- Use `tests/regression/configs/` for reusable normal-run inputs and temporary
  generated inputs for deliberate parameterization or rejection cases.
- Put coverage metadata beside the test that owns the observable and let
  `coverage_matrix.py` validate the declaration.
- Use `$1`/CTest-provided paths in shell tests and `run_exe()`/`BUILD_DIR` in
  Python tests.
- Keep numerical expectations tied to a named analytical, golden, or
  convergence reference.

## Context triggers

- When changing an observable or physics route, read
  `src/physics/AGENTS.md` and the relevant regression configuration first.
- When changing a numerical primitive, eigensolver, or sparse contract, read
  `src/math/AGENTS.md` and its focused unit tests.
- When changing a lecture script or figure-backed assertion, read
  `scripts/AGENTS.md`; when changing golden data, inspect
  `tests/regression/compare_output.py` and the data format before editing.
- When changing coverage vocabulary or required cells, update
  `validation_universe.yml` and the scanner/report together.
