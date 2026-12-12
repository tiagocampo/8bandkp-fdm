Type: task
Status: resolved
Parent: spec.md
Blocked by: 06

# QW dense correctness and dense/CSR operator equivalence

## Outcome

Apply the shared result contract to the QW dense sweep and establish that the
dense and CSR QW operators represent the same physical Hamiltonian for the
same setup.

## Scope

- Make QW DENSE FULL, INDEX, and ENERGY select the requested global band
  window explicitly at every k-point.
- Remove positional copying, silent truncation, and zero-fill behavior from
  the dense QW consumer.
- Exercise the direct dense solve interface for QW, including partial and
  complete results.
- Compare dense and CSR operator entries for fixed profiles at k0 and finite
  k, with strain, Zeeman terms, and warmed/reused caches.
- Validate dense and CSR eigenpairs with physical residuals rather than
  eigenvalue agreement alone.

## Acceptance criteria

- The exact requested count and window identity hold at every QW k-point for
  all three dense selection modes.
- A deliberately incompatible or incomplete result fails with context-rich
  diagnostics.
- Dense and CSR operators agree element-wise within a documented numerical
  tolerance for every covered setup.
- Accepted dense and CSR eigenvectors satisfy residual, normalization, and
  orthogonality gates; near-degenerate comparisons use subspaces/projectors.
- Existing QW dense and dense/FEAST physics checks remain green.

## Verification

Run direct dense solver tests, QW Hamiltonian equivalence tests, QW dense
bandstructure verification, finite-k and strained/Zeeman cases, and the
focused QW regression suite at one and multiple OpenMP thread counts.

## Answer

The QW dense k-sweep now sends every DENSE result through
`select_certified_dense_eigenpairs` with the geometry and k-point context.
The consumer selects the exact global `[il, iu]` window by recorded
provenance, requires the requested count, and rejects nonconverged,
incomplete, incompatible, or numerically uncertified results. Positional
copying, clamping, zero-fill, and silent truncation are removed. The existing
QW FEAST/CSR branch is unchanged.

The direct QW-shaped dense tests cover FULL, INDEX, and ENERGY selection plus
well-formed partial and incompatible results. The operator test builds the
same strained and Zeeman-enabled QW through the production dense and CSR
builders at k=0, finite k, and warmed/reused k=0. It checks element-wise
agreement, then applies residual, normalization, orthogonality, and selected
subspace projector gates; no k.p, strain, or Zeeman formulas were duplicated.

The legacy QW FEAST-vs-DENSE verifier was updated so its FEAST AUTO ENERGY
configuration is compared with a separate explicit DENSE INDEX configuration.
It no longer creates a strict DENSE ENERGY request from FEAST's `emin=emax=0`
AUTO sentinel, and it continues to compare the same gap-window bands.

## Evidence

- TDD red: before the QW consumer fix,
  `OMP_NUM_THREADS=1 ctest --test-dir build -R
  '^verification_qw_dense_modes$' --output-on-failure` failed with
  `DENSE FULL differs from certified INDEX window by 3.636e+00 eV`.
- The first strict implementation exposed the legacy verifier configuration:
  `verification_qw_sparse_solver` failed because its DENSE reference was
  created by changing only `method=FEAST`, leaving `mode=ENERGY` and
  `emin=emax=0`. That verifier now uses explicit DENSE INDEX and passes.
- `timeout 120s cmake --build build -j2`: PASS (no work required; exit 0).
- `OMP_NUM_THREADS=1 ctest --test-dir build -R
  '^(test_eigensolver|test_hamiltonian|verification_qw_dense_modes|verification_qw_sparse_solver)$'
  --output-on-failure`: PASS, 4/4.
- The same focused command with `OMP_NUM_THREADS=2`: PASS, 4/4.
- `OMP_NUM_THREADS=1 ctest --test-dir build -R
  '^(verification_dense_sparse_all_geometries|verification_qw_window_envelope|verification_qw_gfactor_dense_feast|verification_qw_optics_dense_feast|verification_qw_bandstructure_dense_feast)$'
  --output-on-failure`: PASS, 5/5.
- `git diff --check`: PASS.
- `OMP_NUM_THREADS=1 ctest --test-dir build -R '^verification_rung3_qw$'
  --output-on-failure`: PASS, 1/1 (302.49 s).
- The complete capped verification pass also reported rung 3, the dense/CSR
  matrix, QW backend, strain-QW, g-factor, optics, and Landau cells green.
