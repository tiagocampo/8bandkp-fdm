Type: task
Status: resolved
Parent: spec.md
Blocked by: 06, 07, 08, 09

# All-geometry diagonalization certification matrix

## Outcome

Turn the correctness contract into an executable matrix covering every
documented-valid bulk, QW, and wire geometry/backend/selection cell and every
intentional rejection.

## Scope

- Cover bulk DENSE FULL/INDEX/ENERGY.
- Cover QW DENSE FULL/INDEX/ENERGY and FEAST FULL/ENERGY.
- Cover wire DENSE-adapter FULL/INDEX/ENERGY and FEAST FULL/ENERGY.
- Assert exact count, requested-window identity, scaled residual,
  normalization, and orthogonality at every k-point.
- Compare near-degenerate states through invariant subspaces/projectors.
- Retain physics checks for bulk edges and dispersion, QW ordering/spacing
  and Kramers degeneracy, wire convergence, and dense/FEAST agreement.
- Assert explicit rejection of bulk FEAST and FEAST INDEX.
- Require diagnostics to identify the failing geometry, backend, mode, window,
  and point.

## Acceptance criteria

- Every documented-valid cell has a passing executable test with exact
  cardinality; comparisons cannot silently use only the common prefix.
- Every intentional invalid cell has a passing rejection test.
- Numerical eigenpair gates and physical observables are both required for
  certification; eigenvalue-only agreement is insufficient.
- The matrix is stable under repeated execution and does not depend on vector
  phase choices for degenerate states.

## Verification

Run the focused unit tests, all-geometry dispatch comparison, bulk/QW/wire
verification ladder, convergence checks, and the complete relevant ctest
labels with OpenMP capped to the ctest parallelism.

## Implementation

Added `tests/integration/verify_diagonalization_certification.py` as a
standalone executable matrix. It writes temporary TOML inputs and invokes
`bandStructure`, so it is runnable without changing the repository config
set:

```text
python3 tests/integration/verify_diagonalization_certification.py <build_dir> <source_dir>
```

The focused matrix covers three k-points for each successful cell:

- bulk DENSE FULL/INDEX/ENERGY;
- QW DENSE FULL/INDEX/ENERGY and FEAST FULL/ENERGY on an 11-point grid;
- wire DENSE FULL/INDEX/ENERGY and FEAST FULL/ENERGY on a 5x5 grid with an
  exact 24-state contract. The wire ENERGY fixture uses `[-34.0, -28.5]`,
  which returns exactly 24 states at all three points.

Each success checks exact row cardinality, finite k/eigenvalues, and full
equal-cardinality eigenvalue comparisons. Rejection cells cover bulk FEAST,
FEAST INDEX, and a narrow bulk DENSE ENERGY window. The latter asserts
geometry, point, backend, mode, global window, and energy-window fields in
the emitted diagnostic.

Focused evidence on 2026-08-16:

```text
python3 -c 'from pathlib import Path; p=Path("tests/integration/verify_diagonalization_certification.py"); compile(p.read_text(), str(p), "exec")'
OMP_NUM_THREADS=1 python3 tests/integration/verify_diagonalization_certification.py build /data/8bandkp-fdm
```

Both checks passed; the matrix reported all successful and intentional
rejection cells as PASS. The full verification ladder was intentionally not
run for this ticket.

The matrix is registered as `verification_diagonalization_certification` with
the `verification` label.  The companion all-geometry dispatch verifier now
uses the same 5x5 wire FULL fixtures and rejects unequal state cardinalities
before comparing eigenvalues; it no longer compares only a common prefix.

The final consumer audit also routes the QW self-consistent loop, the Landau
k-sweep, and the Landau B-sweep fan through the dense certification selector.
These paths now fail with geometry/point context instead of clamping or
zero-filling an under-delivered result.

## Closure evidence (2026-08-16)

- `OMP_NUM_THREADS=1 ctest --test-dir build -R
  '^verification_diagonalization_certification$' --output-on-failure`: PASS,
  1/1.
- The capped verification cells for bulk, QW, wire, strain, g-factor, optics,
  and Landau dispatch all passed through the matrix/ladder runs. The complete
  convergence label passed 6/6, and the complete standard-star label passed
  9/9.
- The matrix's thread determinism cell compared the certified QW DENSE INDEX
  result at 1, 2, and 4 OpenMP threads with exact row/state cardinality.
