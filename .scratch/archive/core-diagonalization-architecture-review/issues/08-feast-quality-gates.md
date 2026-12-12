Type: task
Status: resolved
Parent: spec.md
Blocked by: none

# FEAST completeness and quality gates

## Outcome

Make FEAST results carry enough status and provenance for consumers to reject
incomplete, warning-quality, or numerically invalid spectra before band
selection, branch tracking, or downstream physics.

## Scope

- Define the accepted FEAST completion/status policy and expose it through
  the shared result contract.
- Require FULL and ENERGY results to establish sufficient spectral coverage
  for the requested global window and exact output count.
- Reject nonconverged, warning-quality, incomplete, residual-failing, or
  otherwise ambiguous results rather than continuing with a warning.
- Keep FEAST INDEX and bulk FEAST as explicit rejected combinations.
- Add synthetic tests for status/count/provenance cases and physical QW
  sparse tests for residual and window correctness.

## Acceptance criteria

- A FEAST result with insufficient coverage cannot enter a QW or wire
  consumer.
- Nonzero warning or failure statuses are either explicitly proven to satisfy
  the strict quality contract or fail fast; no “may be inaccurate” result is
  accepted silently.
- QW FEAST FULL and ENERGY return exactly the requested states or fail with
  geometry, backend, mode, window, and point diagnostics.
- Sparse eigenpairs pass residual, normalization, and orthogonality gates.
- FEAST INDEX and bulk FEAST continue to fail validation before execution.

## Verification

Run FEAST status/workspace unit tests, QW sparse bandstructure verification,
explicit incomplete-window and warning-status tests, and the all-geometry
dispatch checks with controlled OpenMP settings.

## Answer

Implemented strict CSR result acceptance through the public
`select_certified_sparse_eigenpairs` helper. It rejects nonconverged and
warning/failed statuses, incomplete selection provenance, inconsistent counts
or global-index metadata, incompatible INDEX windows, and partial FEAST ENERGY
results that cannot prove full global coverage. Accepted CSR eigenpairs are
checked against the supplied operator with `csr_spmv` for scaled residual,
normalization, and mutual orthogonality before the exact requested global
window is selected. Failures return context-rich diagnostics and never use
`error stop` inside the helper.

The QW FEAST band-structure path now requests an N-sized FEAST spectrum and
routes every k-point through the sparse selector. The QW sparse Gamma-point
path uses the same selector before passing the complete spectrum to the
g-factor consumer. Wire consumers and FEAST workspace/retry mechanics were
left unchanged; FEAST+INDEX and bulk FEAST validation rejection remain in
place.

## Evidence

- TDD red: after adding
  `test_sparse_selector_rejects_partial_feast_energy_result`, the focused
  eigensolver build succeeded but
  `ctest --test-dir build -R '^test_eigensolver$' --output-on-failure`
  failed with 1 failure in that test because the pre-tightening selector
  accepted a narrow FEAST ENERGY result.
- `cmake --build build -j2`: PASS after the implementation and consumer
  routing.
- `ctest --test-dir build -R '^test_eigensolver$' --output-on-failure`:
  PASS, 50/50 pFUnit cases.
- `OMP_NUM_THREADS=1 ctest --test-dir build -R
  '^verification_qw_(sparse_solver|bandstructure_dense_feast|gfactor_dense_feast|window_envelope)$'
  --output-on-failure`: PASS, 4/4.
- `OMP_NUM_THREADS=1 ctest --test-dir build -R
  '^(verification_bulk_solver_modes|validation_rejects_bad_configs|validation_rejects_bad_topology)$'
  --output-on-failure`: PASS, 3/3.
- `git diff --check`: PASS.

The final diff changes only the QW FEAST branch in `main.f90`, the QW sparse
Gamma branch in `simulation_setup.f90`, the shared eigensolver contract, and
its unit tests. Bulk/non-FEAST paths in those consumers retain their prior
control flow; the new FEAST setup guard is explicitly `conf_direction == 'z'`.

## Corrective pass (2026-08-15)

The review finding on `solve_feast` was fixed in a related commit. When FEAST
returns `info=0` but `M<N`, the backend now marks the result as
`EIGEN_STATUS_FAILED`, clears `nev_found`, and deallocates the eigenpair
arrays before any consumer can inspect `converged` positionally. A complete
`M==N` result still seeds the reusable workspace and receives full global
provenance, preserving the QW auto-envelope path.

Sparse certification now uses `ieee_arithmetic` to reject non-finite CSR
values, row/matrix scales, eigenvalues, complex eigenvector components,
operator actions, residuals, and all derived quality metrics. The dense gate
applies the corresponding finite-data checks. The unit suite includes a
NaN-eigenvalue selector rejection test and a direct `info=0` partial-spectrum
discard test.

Corrective-pass evidence:

- TDD red: before the fix, the two new tests failed (partial FEAST remained
  converged; NaN data bypassed the comparison gates).
- `cmake --build build -j2`: PASS.
- `ctest --test-dir build -R '^test_eigensolver$' --output-on-failure`: PASS,
  52/52 pFUnit cases.
- `OMP_NUM_THREADS=1 ctest --test-dir build -R
  '^verification_qw_(sparse_solver|bandstructure_dense_feast|gfactor_dense_feast|window_envelope)$'
  --output-on-failure`: PASS, 4/4.
- `verification_rung4_wire` was run but is not green: its three existing
  manual-window cases use `[-1.5, 2.0]`, produce an incomplete FEAST spectrum,
  and now fail fast with zero consumable eigenpairs. No wire implementation
  was changed; valid wire-window/selection handling remains Ticket 09 scope.

## Corrective pass (2026-08-15, certification result disposal)

The follow-up review finding is resolved. The final sparse certification gate
now composes all failed-gate text before calling
`mark_result_failure(EIGEN_STATUS_NUMERICAL_FAILURE, diagnostic)`. Residual,
normalization, orthogonality, and solver-status failures therefore clear
`converged`, `nev_found`, `returned_count`, and all eigenpair/provenance arrays,
while preserving the failed `max_*` metric and diagnostic for callers. The
final dense certification gate follows the same invariant. Wire and
self-consistent-loop implementations were not modified.

Corrective-fix evidence:

- TDD red: after adding the disposal/metric/diagnostic assertions,
  `ctest --test-dir build -R '^test_eigensolver$' --output-on-failure` failed
  in the three sparse residual, normalization, and orthogonality tests because
  the pre-fix result still had `nev_found=4`.
- `cmake --build build -j2`: PASS, 69/69 build steps.
- `ctest --test-dir build -R '^test_eigensolver$' --output-on-failure`: PASS,
  52/52 pFUnit cases.
- `git diff --check`: PASS before commit.

## Corrective pass (2026-08-15, malformed certification storage)

All early dense and sparse certification returns for invalid operator/result
storage or inconsistent eigenpair dimensions now call
`mark_result_failure(EIGEN_STATUS_NUMERICAL_FAILURE, diagnostic)`. This keeps
the diagnostic and computed `max_*` metrics while clearing `converged`,
`nev_found`, `returned_count`, `returned_il`, `returned_iu`, and every
eigenpair/provenance array before a consumer can inspect the result.

Malformed-storage unit coverage now exercises dense missing storage, dense
dimension mismatch, sparse missing storage, and sparse dimension mismatch.
No wire implementation was modified.

Corrective-fix evidence:

- TDD red: after adding the four malformed-storage tests, the test executable
  built but `ctest --test-dir build -R '^test_eigensolver$'
  --output-on-failure` failed in all four new tests because the pre-fix guards
  left `nev_found` and arrays populated.
- `cmake --build build -j2`: PASS, 121/121 build steps.
- `ctest --test-dir build -R '^test_eigensolver$' --output-on-failure`:
  PASS, 56/56 pFUnit cases, including the existing NaN, residual,
  normalization, and orthogonality rejection tests.
- `git diff --check`: PASS before commit.

Ticket status: resolved.

## Closure evidence (2026-08-16)

- `cmake --build build -j2`: PASS, 281/281 Ninja steps after the exact wire
  fixture migration.
- `OMP_NUM_THREADS=1 ctest --test-dir build -R
  '^(test_eigensolver|test_wire_solver_contract)$' --output-on-failure`:
  PASS, 2/2.
- The QW sparse, QW dense/FEAST, all-geometry, wire rung, and verification
  matrix cells passed under the capped policy; warning/incomplete results
  remain explicit rejection cases rather than accepted spectra.

## Corrective pass (2026-08-15, selector disposal and FEAST cache certification)

Selector rejection now routes through `reject_selector_result`, which emits
the context-rich diagnostic for every rejection and conditionally disposes a
populated solver result.  Caller-invalid windows/shapes on an untouched result
retain that result while still returning a clear diagnostic.  Disposed results
clear convergence, selection, counts, arrays, and provenance; existing
certification metrics are preserved.  `mark_result_failure` now explicitly
sets `EIGEN_PROVENANCE_UNKNOWN`.  Dense and sparse invalid-provenance and
metadata tests cover the disposal contract.

`feast_workspace%last_successful_m0` is updated only after the complete result
passes sparse numerical certification.  A regression test uses an asymmetric
CSR operator so FEAST's upper-triangle result fails certification and verifies
that the reusable structure remains initialized but the successful-subspace
seed remains zero.  Wire consumers were not modified; Ticket 09 remains out
of scope.

Corrective-fix evidence:

- TDD red: the new selector-disposal assertions failed against the pre-fix
  selectors, and the cache test initially exposed the pre-certification
  `last_successful_m0` update.
- `cmake --build build -j2`: PASS.
- `ctest --test-dir build -R '^test_eigensolver$' --output-on-failure`: PASS,
  62/62 pFUnit cases.
- `git diff --check`: PASS before commit.

Ticket status: resolved.

## Corrective pass (2026-08-15, empty dense results and CSR metadata)

The final certification correction rejects an empty dense result even when the
backend reports convergence.  The failure is routed through
`mark_result_failure`, so the status, convergence/selection flags, counts, and
all eigenpair/provenance arrays are discarded while the diagnostic is retained.

Sparse certification now validates CSR row-pointer bounds, monotonicity, valid
endpoints, and column-index range before any `csr_spmv` call.  Each malformed
structure fails through the same disposal path.  Focused tests cover an empty
dense result, non-monotone row pointers, out-of-bounds row pointers, and an
out-of-bounds column index.  Valid sparse and dense paths remain unchanged; no
wire consumer was modified.

Corrective-fix evidence:

- TDD red: before the fix, all four new regression tests failed—the empty dense
  result was accepted as certified and malformed CSR inputs reached numerical
  certification instead of failing structurally.
- `cmake --build build -j2`: PASS.
- `ctest --test-dir build -R '^test_eigensolver$' --output-on-failure`:
  PASS, 60/60 pFUnit cases.
- `OMP_NUM_THREADS=1 ctest --test-dir build -R
  '^(test_eigensolver|verification_qw_(sparse_solver|bandstructure_dense_feast|gfactor_dense_feast|window_envelope)|verification_bulk_solver_modes|validation_rejects_bad_configs|validation_rejects_bad_topology)$'
  --output-on-failure`: PASS, 8/8 tests.
- `git diff --check`: PASS.

Ticket status: resolved.
