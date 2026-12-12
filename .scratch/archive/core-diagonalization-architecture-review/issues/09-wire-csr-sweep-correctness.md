Type: task
Status: resolved
Parent: spec.md
Blocked by: 06, 08

# Wire CSR sweep correctness

## Outcome

Certify the wire path, which owns a CSR Hamiltonian, through both the
DENSE-LAPACK adapter and FEAST without introducing a second Hamiltonian
builder or allowing branch tracking to mask invalid solver results.

## Scope

- Apply exact FULL, INDEX, and ENERGY selection to the wire DENSE-LAPACK
  adapter and exact FULL/ENERGY selection to wire FEAST.
- Validate exact count, window identity, residual, normalization, and
  orthogonality before branch tracking at every k-point.
- Permit overlap-based branch tracking to reorder only accepted eigenpairs;
  fail before tracking when a result is incomplete or nonconverged.
- Reject non-k0 one-point sweeps before wave-vector construction while
  retaining valid k0 one-point behavior.
- Preserve the CSR wire operator as the sole construction path and test the
  dense adapter against CSR application.

## Acceptance criteria

- Wire DENSE and FEAST produce equivalent requested spectra and valid
  eigenpairs for every documented-valid mode, or fail explicitly.
- Exact output cardinality holds at every wire k-point; no minimum-common-count
  comparison or implicit fill can pass.
- Branch tracking never consumes a failed, incomplete, or residual-failing
  result.
- A non-k0 one-point configuration is rejected without a NaN wave vector or
  Hamiltonian construction attempt.
- k0 one-point mode remains valid.

## Verification

Run the wire dense/FEAST consistency regression across the sweep, wire
residual tests, invalid-sweep validation, and the wire rung of the physics
verification ladder.

## Evidence

- `src/apps/main.f90` now routes every wire CSR result through
  `select_certified_wire_eigenpairs` before branch tracking or output.  The
  output array is exactly `num_cb + num_vb` wide at every k-point; rejected
  status, provenance, count, window, residual, normalization, or
  orthogonality results cannot be reordered or zero-filled.
- DENSE INDEX derives the explicit `[1:nev_wire]` range in
  `simulation_setup_init`; DENSE FULL and FEAST FULL require complete global
  coverage; DENSE/FEAST ENERGY require an exact configured count and window.
  DENSE continues to consume `ZB8bandGeneralized` through its CSR-to-dense
  `solve_sparse` adapter.
- The wire branches of `opticalProperties`, `self_consistent_loop_wire`, and
  `gfactorCalculation` now use the same exact-count selector before consuming
  eigenpairs.  They fail with geometry/consumer/point context rather than
  skipping a point, truncating a prefix, or padding missing states.  The
  g-factor path keeps the certified count after result disposal for its
  band-edge search.
- The centralized `bandStructure` semantic guard rejects every non-k0
  one-point wave-vector sweep before grid construction, while k0 one-point
  mode remains valid.
- Focused verification passed: `ninja -C build -j2`, `test_defs`,
  `test_eigensolver`, `test_wire_solver_contract` (including DENSE CSR
  adapter and FEAST ENERGY exact-count cases),
  `regression_wire_dense_sparse_consistency`,
  `regression_wire_certified_consumers`,
  `regression_wire_insb_gfactor`, `regression_wire_optical_selection`,
  and `regression_sc_wire_gaas`,
  `verification_diagonalization_certification`, and
  `validation_rejects_bad_configs`.
- The remaining broad-window band-structure fixtures are intentionally
  tracked separately: their exact-count migration requires a stable
  near-gap window across the full sweep and is covered by the dedicated
  5x5 exact-count matrix fixture rather than by accepting a common prefix.
- The wire AUTO FEAST path now treats its auto Gershgorin envelope as a
  complete-spectrum request: when no `m0` is supplied it uses `m0=N`, and the
  selector extracts only the explicitly provenance-backed global `[1:nev]`
  states from that complete ENERGY result.  Partial ENERGY results still
  fail; no positional prefix is accepted.

## Closure evidence (2026-08-16)

- `tests/integration/test_wire_convergence.py` now uses per-grid exact
  near-gap ENERGY windows and requires all four grid levels for both energy
  and g-factor convergence; `OMP_NUM_THREADS=1 ctest --test-dir build -R
  '^convergence_wire$' --output-on-failure`: PASS (193.50 s).
- The historical 21/30-point broad-window fixtures were audited and found to
  have no stable exact window across their original k-ranges. They remain
  unchanged as diagnostics; active physics regressions use regenerated exact
  k0 fixtures for rectangle (24 states), hexagon (12), and strained
  InAs/GaAs core-shell (12), each with one-row/exact-count assertions.
- `OMP_NUM_THREADS=1 ctest --test-dir build -R
  '^(regression_wire_gaas_rectangle|regression_wire_inas_gaas_core_shell|regression_wire_gaas_hexagon|regression_wire_parser_optional_sections|regression_wire_dense_sparse_consistency|regression_wire_certified_consumers|regression_wire_insb_gfactor|regression_wire_optical_selection|regression_sc_wire_gaas)$'
  --output-on-failure`: PASS, 9/9 (183.25 s).
- `OMP_NUM_THREADS=1 ctest --test-dir build -R '^verification_rung4_wire$'
  --output-on-failure`: PASS, 1/1; exact wire count and dense/FEAST agreement
  are green.
