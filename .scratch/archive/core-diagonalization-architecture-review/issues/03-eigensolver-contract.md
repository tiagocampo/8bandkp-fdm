Type: research
Status: resolved
Parent: map.md

## Question

Audit the eigensolver factory and implementations for the full matrix-format ×
backend matrix: dense/CSR callers with DENSE-LAPACK and FEAST backends. Verify
`AUTO` method/mode resolution, FULL/INDEX/ENERGY semantics, `nev` handling,
energy-window behavior, eigenvector layout, convergence/error handling, and
whether the entry point obeys the interface rather than reimplementing backend
policy.

## Answer

Evidence report: [Eigensolver contract](../research/03-eigensolver-contract.md).

The low-level interface keeps caller format and backend separate. The solver
object exposes `solve_dense` and `solve_sparse`; FEAST adapts dense input to
CSR, while DENSE-LAPACK adapts CSR to a dense square buffer
(`src/math/eigensolver.f90:94-133,789-844`). Results are
`eigenvalues(M)` and `eigenvectors(N,M)`, with eigenvector columns permuted
with sorted values (`src/math/eigensolver.f90:425-445,654-687,945-953`). The
entry point obeys this interface and does not call LAPACK or FEAST directly;
its architectural friction is that QW construction chooses format from the
configured method.

Mode semantics are internally coherent: DENSE FULL uses `zheev` and returns
N states, DENSE INDEX uses `zheevx` over `[il,iu]`, and DENSE ENERGY uses
`[emin,emax]`; FEAST ENERGY uses its contour and FEAST FULL derives a
Gershgorin window, while FEAST INDEX is rejected
(`src/math/eigensolver.f90:766-786,887-958`). `nev` is a FEAST subspace seed,
not an output cap; LAPACK returns `nb`, and FEAST may return more than `nev`
(`src/math/eigensolver.f90:269-272,432-443`). AUTO is resolved method-first
and validated centrally: bulk DENSE+FULL, QW DENSE+INDEX, wire FEAST+ENERGY,
and Landau DENSE+INDEX by default (`src/core/defs.f90:1120-1198`;
`src/core/simulation_setup.f90:98-173`).

The important gaps are consumer contracts. `reconcile_band_slice` supports a
global FEAST result (`nev_found >= iu`) or an already-sliced exact-count
result, but infers provenance from count alone (`src/math/eigensolver.f90:713-747`).
An ENERGY window that begins above the global lowest state can therefore be
mis-sliced. FEAST `info=2` is also exposed as `converged=.true.` while warning
that results may be inaccurate (`src/math/eigensolver.f90:398-415`), and wire
callers warn/continue under policies where QW/bulk hard-fail
(`src/apps/main.f90:281-290,330-339`). Wire auto windows are derived at one
`kz=0` point rather than the endpoint envelope used by QW/Landau
(`src/core/simulation_setup.f90:326-343`).

The contract is only partially guarded below the production path: `nev`,
`iu>N`, and nonsquare matrices are not fully rejected by the low-level config,
although normal callers supply valid dimensions. The input reference also
describes stale QW/Landau AUTO behavior compared with current resolver code
(`docs/reference/input-reference.md:589-606`). Highest-value next tests are
explicit QW DENSE FULL/ENERGY extraction, FEAST ENERGY provenance/coverage,
and direct numerical calls through both polymorphic entry points for both
backends.
