Type: research
Status: resolved
Parent: map.md

## Question

Audit unit, regression, verification, convergence, and configuration coverage
for the diagonalization matrix. Determine which tests actually exercise bulk,
QW, wire, dense, sparse-QW, FEAST, LAPACK, requested-band windows, and k-point
sweeps, and which combinations are only documented or assumed. Report the
strongest existing correctness evidence and the highest-value missing tests.

## Answer

Evidence report: [Diagonalization verification matrix](../research/04-verification-matrix.md).

The executable suite covers the supported production cells: bulk dense/LAPACK;
QW dense/LAPACK and CSR/FEAST; wire CSR/FEAST and CSR/LAPACK through the
adapter; and Landau dense callers with both LAPACK and FEAST. Bulk FEAST and
FEAST+INDEX are intentionally rejected, not missing cells
(`src/core/defs.f90:839-857`). QW and bulk have real k-point sweeps; wire has
real dense-versus-FEAST sweeps, although some baseline wire checks inspect only
the first point (`src/apps/main.f90:264-361`;
`tests/integration/test_wire_dense_sparse_consistency.sh:1-52`).

The strongest evidence is the all-column wire dense/FEAST comparison, followed
by QW band-structure dense/FEAST, QW optics, Landau dense/FEAST, and the QW
window-envelope verifier. Unit coverage is strong for AUTO resolution, mode
semantics, FEAST workspace behavior, and reconciliation, but numerical unit
cases primarily call `solve_sparse`; they do not replace direct numerical
coverage of the production `solve_dense` seam
(`tests/unit/test_eigensolver.pf:453-767`;
`tests/unit/test_solver_derivation.pf:132-308`).

The matrix is not complete for exact requested-window identity/cardinality.
Several integration comparators use the minimum common column count rather than
requiring the requested count and boundaries
(`tests/integration/verify_dense_sparse_all_geometries.py:317-376`;
`tests/integration/verify_qw_bandstructure_dense_feast.py:173-203`). The
coverage-matrix tool tracks observable/geometry/material/tier, not caller
format, backend, mode, window kind, or sweep cardinality
(`tests/integration/coverage_matrix.py:72-145`), so a green coverage result
cannot establish this architecture matrix. There is also no real
`opticalProperties` wire backend-pair test; the similarly named selection test
invokes gfactor instead (`tests/integration/test_wire_optical_selection.sh:1-31`).

Highest-value verification tickets are: (1) an executable exact-window QW and
wire test asserting count, boundary inclusion, and band identity at every
selected k; (2) direct `solve_dense` and `solve_sparse` numerical adapter tests
for both backends; (3) a wire `opticalProperties` DENSE/FEAST sweep; and (4) a
solver-aware coverage schema. Keep negative tests for bulk FEAST and FEAST+INDEX
as explicit rejected cells. These findings should feed the now-unblocked
architecture-candidates decision rather than be mistaken for source fixes in
this review-only effort.
