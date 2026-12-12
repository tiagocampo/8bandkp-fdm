# Math Layer

This directory owns reusable numerical primitives: finite differences,
linear-algebra interfaces, eigensolver dispatch, sparse matrices, spatial
geometry, and the Pfaffian/Kitaev algorithms. It does not own material
parameters, Hamiltonian physics, configuration parsing, or output files.

Apply the root instructions first. This file adds contracts for code under
`src/math/`; callers in `src/core/`, `src/physics/`, and `src/apps/` are
allowed to `use` these modules directly.

## Stable module boundaries

- `finitedifferences`: FD matrix builders/orders 2–10, staggered operators,
  and Vandermonde derivative/interpolation helpers. It depends only on
  `definitions`.
- `linalg`: the single Fortran interface boundary for BLAS/LAPACK/MKL,
  PARDISO, and optional FEAST calls. External numerical interfaces belong
  here, not in callers.
- `eigensolver`: the polymorphic LAPACK/FEAST solver factory and solver
  results. It uses `sparse_matrices` and `linalg`.
- `sparse_matrices`: CSR/COO types, allocation/freeing, conversion, and
  SpMV/SpBLAS helpers.
- `geometry`: `spatial_grid`, grid construction, `npoints()`, and index
  mapping.
- `pfaffian`: real/complex skew-symmetric Pfaffians and the Kitaev invariant
  helpers. The module uses `linalg` internally for determinant and spectral
  operations in the Kitaev path.

The dependency direction is from these modules toward `definitions`; the
eigensolver depends on sparse matrices and linalg, and the Pfaffian module
depends on linalg internally. Keep the graph acyclic. Direct consumers in
the physics and orchestration layers are expected and are not a layering
violation.

## Numerical contracts

- Pfaffian convention: `Pf([[0,a],[-a,0]]) = +a`.
- `real_pfaffian` and `complex_pfaffian` validate a square input, return `1`
  for the empty matrix, return `0` for odd or nonsquare input, and reduce the
  skew-symmetrized matrix `(A - transpose(A))/2`. The dispatcher uses the
  Laplace implementation for `n <= 12` and Parlett--Reid reduction above
  that threshold.
- `kitaev_majorana_number` currently implements the Lutchyn--Oreg
  sign-of-determinant invariant. It applies the polar-decomposition sign to
  the first and last supplied momentum slices, computes the determinant of
  the odd-sector unitary, and returns `-1`, `+1`, or `0` for a singular/gap
  closing case. `omega_struct` remains an optional compatibility argument;
  the current implementation does not evaluate a Pfaffian of `H*omega`.
- `linalg.f90` is the only declaration site for external BLAS/LAPACK/MKL,
  PARDISO, and FEAST ABIs. Preserve the existing `iso_c_binding` and
  `zdotc` calling conventions.
- Types with allocatable components must retain their idempotent free/finalizer
  behavior. Use the existing `*_free` routines and `was_freed` guards when
  extending a type.

## Adding or changing a primitive

1. Keep a physics-independent primitive in `src/math/`; put material or band
   assumptions in `src/physics/` instead.
2. Add the source to `src/CMakeLists.txt` and add focused pFUnit coverage in
   `tests/unit/` through `tests/CMakeLists.txt`.
3. Reuse the centralized `linalg` interfaces for external numerical calls.
4. Verify the smallest relevant unit-test label, then build the affected
   target. The change is complete when the source is in the build graph, the
   focused test passes, and no new direct external ABI declaration exists.

## Positive replacement rules

- Reuse a math primitive from physics rather than implementing a second
  numerical algorithm in a physics module.
- Keep math APIs free of material names, band indices, and configuration
  semantics.
- Extend `linalg` when a new external routine is needed; do not declare it in
  a caller.
- If stale `.mod` files cause type errors, remove only the stale module files
  named by the root instructions and rebuild; do not change source to work
  around a stale build artifact.

## Context triggers

- When changing a Hamiltonian-facing operator or FD stencil, read
  `src/physics/AGENTS.md` and the relevant `docs/solutions/` entry before
  editing; physics conventions determine how the primitive is consumed.
- When changing a pFUnit test or verification helper, read
  `tests/integration/AGENTS.md` for test ownership and coverage metadata.
- When changing the eigensolver factory or an external ABI, inspect the
  corresponding source and `src/CMakeLists.txt`, then run the affected build
  target before completion.
