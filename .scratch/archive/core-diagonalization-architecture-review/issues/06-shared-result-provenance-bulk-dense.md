Type: task
Status: resolved
Parent: spec.md
Blocked by: none

# Shared result provenance and bulk dense certification

## Outcome

Create the single result-selection contract at the seam between solver
adapters and geometry consumers, and prove it end to end on the bulk dense
path. The contract must distinguish FULL, INDEX, and ENERGY results instead
of inferring provenance from the returned count or copying columns by
position.

## Scope

- Record selection provenance, global index or energy-window identity, exact
  returned count, convergence/status quality, and numerical diagnostics.
- Select DENSE FULL results by global index.
- Accept DENSE INDEX results only when their range is the requested range.
- Accept DENSE ENERGY results only when the requested state identity and
  completeness are established; otherwise fail explicitly.
- Make under-delivery, invalid windows, and missing states hard failures. Do
  not truncate or zero-fill output.
- Keep bulk dense-only and preserve the intentional rejection of bulk FEAST.
- Add direct dense-interface tests; do not rely only on a CSR-to-dense adapter.

## Acceptance criteria

- Bulk FULL, INDEX, and ENERGY produce exactly the requested states at every
  tested point, or return a diagnostic failure.
- Every accepted eigenpair passes the agreed scaled residual, normalization,
  and orthogonality gates.
- A result from the wrong global range cannot be accepted by positional
  coincidence.
- The failure identifies geometry, backend, selection mode, requested window,
  and point when applicable.
- Existing valid default bulk behavior remains green.

## Verification

Run the direct dense solver unit tests, bulk k0 and dispersion verification,
the negative solver-combination tests, and the focused regression suite with
threading capped for the test parallelism.

## Answer

Implemented the shared solver/consumer result contract and routed the bulk
dense sweep through it. `eigensolver_result` now records FULL, INDEX, or ENERGY
provenance, requested and returned windows/counts, backend status/diagnostics,
global indices, and scaled residual, normalization, and orthogonality quality.
`select_certified_dense_eigenpairs` accepts only converged, complete,
numerically certified results and selects by explicit global identity;
under-delivery, invalid windows, missing indices, incomplete provenance, and
numerical-gate failures produce context-rich diagnostics. Dense ENERGY first
computes the complete eigenvalue spectrum without eigenvectors, then computes
vectors only for the selected global index interval. An empty ENERGY window is
a hard failure with a retained diagnostic, never a certified empty result.

The bulk sweep now consumes this selector at every k-point and requires
exactly eight certified states before copying eigenvalues/eigenvectors. It
does not infer offsets from returned counts, truncate, or zero-fill. Bulk
remains dense-only and the existing bulk-FEAST rejection is unchanged.

The corrective review pass now enforces exact provenance semantics at the
selector seam: FULL must describe global `[1,N]`, INDEX must describe exactly
the solver and consumer requested `[il,iu]`, and ENERGY must provide a valid,
consistent global range and energy window. The dense-only selector validates
matrix squareness and the requested range before computing its target count.
Unknown or inconsistent nonzero metadata is rejected. The direct tests mutate
provenance metadata, exercise non-first middle windows for FULL and ENERGY
(including selected values and vectors), reject an empty ENERGY window, check
pre-count shape/range validation, and use a degenerate eigenspace to isolate
the orthogonality gate.
The new executable verifier covers explicit DENSE FULL, INDEX, and ENERGY
bulk paths plus a deliberately narrow ENERGY failure with geometry, backend,
mode, window, and point diagnostics.

## Evidence

- TDD red phase: the initial focused eigensolver build failed at the new
  direct-interface assertions because the result provenance/certification
  fields and selector were not yet implemented.
- `cmake --build build`: PASS (88/88 build steps).
- `OMP_NUM_THREADS=1 ctest --test-dir build -R
  '^(test_eigensolver|verification_rung1_bulk_k0|verification_rung2_dispersion|validation_rejects_bad_configs|validation_rejects_bad_topology)$'
  --output-on-failure`: PASS, 5/5.
- `python3 tests/integration/verify_8band_rung1_bulk_k0.py build .`: PASS,
  5 materials; every result has exactly 8 states.
- `OMP_NUM_THREADS=1 python3
  tests/integration/verify_8band_rung2_dispersion.py build .`: PASS, 4
  materials and 51 k-points per material; every k-point has exactly 8 states.
- `OMP_NUM_THREADS=1 ctest --test-dir build -R
  '^(regression_bulk_gaas|regression_bulk_inas)$' --output-on-failure`: PASS,
  2/2 focused bulk regressions.
- `git diff --check`: PASS.

Corrective review evidence:

- TDD provenance red: after adding metadata-mutation assertions,
  `cmake --build build --target test_eigensolver` compiled, then
  `ctest --test-dir build -R '^test_eigensolver$' --output-on-failure`
  failed 1 test at `test_selector_rejects_inconsistent_provenance_metadata`
  because the pre-fix selector accepted inconsistent metadata. After the
  exact FULL/INDEX/ENERGY validator and consumer-range check, the same
  command passed 1/1.
- TDD numerical-gate red: the corrected degenerate, nonorthogonal eigenpair
  test failed at `test_dense_numerical_certification_rejects_bad_pairs`
  because the pre-fix diagnostic was generic. After gate-specific diagnostic
  reporting, the same direct-interface test command passed 1/1; the result
  had residual and normalization errors within tolerance and reported
  `orthogonality gate failed` specifically.
- TDD executable-verifier red: the first
  `python3 tests/integration/verify_bulk_solver_modes.py build` run passed
  the three explicit success paths but failed the narrow ENERGY assertion
  because the diagnostic used `energy_window=` rather than the required
  `requested energy window=` field. After the diagnostic-context fix, the
  command passed all four checks.
- The direct selector suite includes positive non-first middle global-window
  checks for FULL and ENERGY, asserting selected eigenvalues and eigenvectors,
  plus rejection of an INDEX result whose solver range does not equal the
  consumer range.
- `cmake --build build`: PASS, final incremental build completed all 57/57
  steps after the corrective changes.
- `ctest --test-dir build -R '^test_eigensolver$' --output-on-failure`: PASS,
  1/1 test executable (40 pFUnit cases).
- `python3 tests/integration/verify_bulk_solver_modes.py build`: PASS, all
  four explicit bulk DENSE mode/narrow-window checks.
- `OMP_NUM_THREADS=1 ctest --test-dir build -R
  '^(test_eigensolver|verification_bulk_solver_modes|verification_rung1_bulk_k0|verification_rung2_dispersion|verification_dense_sparse_all_geometries|validation_rejects_bad_configs)$'
  --output-on-failure`: PASS, 6/6 focused tests.
- `git diff --check`: PASS for the corrective diff.
- `cmake --build build -j2`: PASS, all 69 build steps.
- `OMP_NUM_THREADS=1 ctest --test-dir build -R
  '^(test_eigensolver|verification_bulk_solver_modes|verification_rung1_bulk_k0|verification_rung2_dispersion|validation_rejects_bad_configs|validation_rejects_bad_topology)$'
  --output-on-failure`: PASS, 6/6.

The rung1 exact-count review finding was rejected as a false positive: its
exact assertion uses raw `parse_eigenvalues()` rows at lines 75--87 and checks
`len(evals)` at lines 170--174. `parse_parts()` is a separate helper and does
not filter or truncate that gate; the parser was intentionally left unchanged.

FEAST completeness/residual enforcement for QW and wire consumers remains
the intentionally separate follow-up scope of tickets 08 and 09; this ticket
establishes and exercises the dense bulk seam only.
