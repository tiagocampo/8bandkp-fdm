# Wire Oracle SciPy Design

**Status:** approved design, superseded runtime contract; implementation is
covered by this document.

## Destination and scope

The independent wire Schrödinger–Poisson oracle uses one independently
assembled Hamiltonian with two explicitly separate numerical paths:

- Canonical preflight and reference spot checks use `scipy.linalg.eigh` with
  `subset_by_value` and `driver="evr"`.
- Canonical fixed-point runtime uses an independently assembled sorted CSR
  matrix and `scipy.sparse.linalg.eigsh` in shift-invert mode.
- Bounded diagnostic runs use full `numpy.linalg.eigh` and do not require
  SciPy.

The matrix assembly, fixed GaAs geometry and basis ordering, FD2 operators,
charge integration, dense 2-D Poisson solve, fixed-point controls, candidate
classification, and twelve-state storage remain independent of production
Fortran and unchanged. The canonical CLI retains its explicit
`--allow-expensive-canonical` guard.

This is a narrow eigensolver/dependency decision. It does not alter the
Hamiltonian, settled physics, self-consistency equations, candidate window,
or certificate observables.

## Resource reality and alternatives

For an (n\times n) cross-section, the dense Hamiltonian dimension is
`D = 8*n*n`:

| grid | D | complex128 matrix |
| ---: | ---: | ---: |
| 11² | 968 | 14.3 MiB |
| 21² | 3,528 | 190 MiB |
| 31² | 7,688 | 902 MiB |

The dense preflight eigenvectors and LAPACK workspace make peak memory several
GiB at 31². Runtime CSR storage and sparse shift-invert factors are bounded by
the checked-in capacities and run with one worker/math thread initially.
Without reuse, the three uniform-offset records would require 369 logical
preflight solves. Exact offset reuse reduces that to 123 zero-potential base
solves while retaining all 369 offset records. The runtime upper bound is
12,423 sparse interval solves, so the canonical total upper bound after reuse
is 12,546 eigensolves (123 dense preflight plus 12,423 sparse runtime, rather
than 12,792 total eigensolve calls). Canonical evidence is therefore an explicit
long-running operation, never a short contract test.

| option | decision | reason |
| --- | --- | --- |
| SciPy dense range solve | **Use for preflight/reference only** | It gives authoritative offset coverage and bounded dense spot checks. |
| `scipy.sparse.linalg.eigsh` | **Use for canonical runtime** | Shift-invert with checked-in capacity, finite paired all-k Ritz validation, deterministic stable pair sorting before Rayleigh--Ritz repair, endpoint uncertainty rejection, and `d_k > R + delta` completeness makes the interior interval contract explicit without dense runtime allocation. |
| Full NumPy dense solve | **Use for bounded diagnostics only** | It remains a dependency-free diagnostic path and cannot produce canonical evidence. |

Symmetry or block reduction is not generally valid for all 41 finite-
`kpar` points with an arbitrary self-consistent potential. No separability
shortcut is admitted. Uniform-offset reuse below is exact and is the only
preflight reuse in this design.

## Backend interface and dependency behavior

Keep narrow internal helpers in `tests/integration/wire_sp_oracle.py`, with
backend identity visible in every result and checkpoint:

```text
dense_eigensolve(matrix, window, *, backend) -> (values, vectors)
sparse_eigensolve(csr_matrix, window, *, k, context) -> (values, vectors)
```

The preflight `backend="scipy"` calls `scipy.linalg.eigh(matrix,
driver="evr", subset_by_value=...)`. Runtime calls
`scipy.sparse.linalg.eigsh(csr, k=capacity, sigma=nextafter(midpoint, upper),
which="LM", return_eigenvectors=True)`. `backend="numpy"` calls full
`numpy.linalg.eigh` for diagnostics and then filters the requested window.
`backend="auto"` resolves to SciPy for canonical preflight/runtime and NumPy
for diagnostics. The existing public oracle arguments remain; an optional
`--eigensolver {auto,numpy,scipy}` makes the choice explicit without adding a
general solver abstraction.

The SciPy import is lazy. A canonical SciPy request with no importable SciPy
is a hard, nonzero failure stating that SciPy is required for canonical wire
evidence and that `--diagnostic --eigensolver numpy` is available for bounded
diagnostics. There is no silent canonical fallback to NumPy. A diagnostic
NumPy invocation never imports SciPy. SciPy is an optional Python dependency,
not a CMake, Fortran, or production-runtime dependency.

Provenance changes to implementation identity `wire-sp-oracle-v2` and records
separate `preflight_backend="scipy.linalg.eigh/evr"` and
`runtime_backend="scipy.sparse.linalg.eigsh/shift-invert"` identities, plus
SciPy version, interval-selection method, offset-reuse rule, and
`ritz_order_policy="pre-repair-stable-pair-sort-v1/order-insensitive-subspace"`.
Atomic
iteration/k-point fragments bind the runtime solver identity and potential
hash. The certificate schema remains exactly
`sp-wire-fixed-point-certificate-v1`; this separates artifact shape from
oracle implementation identity.

The fixed-point mixer uses the same residual definition, history length, initial
zero potential, `mixing_alpha`, equations, convergence tolerance, and iteration
cap as the settled contract. Its history-7 Pulay coefficients are computed by
the private `constrained-nullspace-svd-v2` implementation: `c0=1/m`, a
deterministic orthonormal basis for `sum(c)=0`, and truncated SVD with
`rcond=1e-12`. When the unconstrained coefficients exceed `2m`, a
deterministic Tikhonov trust-region solve in null-space coordinates uses
monotone bisection to find a bounded solution. Non-finite inputs, unresolved
rank, non-finite or non-normalized coefficients, or an extrapolated residual
worse than the equal-history baseline use the existing linear-mixing fallback. This
regularizes only numerically unresolved history directions; it does not change
the fixed-point equations or certificate gates. Runtime progress uses schema
`wire-sp-runtime-progress-v3`, runtime fragments use
`wire-sp-runtime-fragment-v3`, and both bind
`diis_algorithm=constrained-nullspace-svd-v2`; all prior v1-mixer/v2-runtime
checkpoints and fragments are stale and rejected. The dense preflight record and its
`sp-wire-preflight-v2` schema are unaffected.

## Interval and eigenpair gates

The requested candidate window remains the inclusive interval
`[−1.75, 5.5]` eV. Because LAPACK range semantics are half-open at a boundary,
query an outward-rounded interval using `numpy.nextafter`, then apply the
exact inclusive filter in the oracle. For the sparse runtime returned set,
require:

1. finite paired raw Ritz values and vectors with shape `(D, k)`; raw ARPACK
   order is intentionally not a contract;
2. deterministic stable pair sorting by `(eigenvalue, returned ordinal)` before
   QR/Rayleigh--Ritz repair;
3. finite, ascending normalized/repaired eigenvalues and eigenvector shape
   `(D, m)` matching the returned count `m`;
4. normalized eigenpair residual
   `||H v_i - lambda_i v_i||inf / max(1, ||H||inf) <= 1e-8`;
5. `VᴴV` identity residual `<= 1e-8`;
6. no value outside the exact inclusive window after filtering; and
7. sparse runtime interval completeness: with `sigma` at the outward-rounded
   midpoint, the kth returned distance satisfies `d_k > R + delta`; reject
   endpoint uncertainty when a Ritz value is within `R + delta` of either
   exact boundary. No partial ARPACK result is accepted.

The existing manifold-weight, ambiguity/separation, candidate-capacity,
exact-four-conduction/eight-valence, degeneracy/projector, charge, Poisson,
convergence, and certificate gates remain in force. A diagnostic result cannot
be promoted to canonical evidence.

## Exact preflight reuse

The assembler adds the uniform potential as a scalar `-V*I`, so for each
fixed grid and `kpar`:

```text
H(V) = H(0) - V*I
E(V) = E(0) - V
```

Solve once at zero potential over the expanded base interval `[-2.25, 6.0]`
eV, the union needed to cover the target window under offsets −0.5, 0, and
+0.5 eV. Shift those eigenvalues for each offset and filter to the exact
`[−1.75, 5.5]` interval. Eigenvectors and manifold weights are unchanged, so
classification and capacity counts are unchanged. This reduces preflight
from 369 to 123 eigensolves while retaining all three offset records and
their coverage claims.

Do not reuse a base solve across different `kpar` values or nonuniform
self-consistent potentials: the finite-`kpar` Hamiltonian changes with `kpar`,
and a nonuniform potential is not a scalar identity shift.

## Tests and delivery sequence

Implementation will update these files in later work, without touching the
concurrent optics changes:

- `tests/integration/wire_sp_oracle.py`: independent CSR assembly, lazy
  dependency, sparse interval checks, provenance, and uniform-offset cache.
- `tests/integration/test_wire_sp_oracle.py`: bounded synthetic tests for
  backend routing, missing-SciPy failure, CSR/dense parity, interval
  boundaries, residuals, orthogonality, completeness, and exact offset reuse.
- `README.md`: SciPy is optional and required only for canonical wire-oracle
  preflight/runtime generation.
- `.scratch/archive/post-foundation-scientific-milestone/spec.md` and issue 04:
  replace the NumPy-only canonical solver wording with this approved contract
  and identify `wire-sp-oracle-v2`.
- Ticket 05 verifier and `tests/CMakeLists.txt`: invoke the canonical backend
  explicitly in a separately timed long-running certificate test; keep the
  short contract test free of canonical solves.

The later verifier must fail closed for absent SciPy, malformed provenance,
non-finite or incomplete interval results, and schema/version mismatches.

## Required decision and non-goals

The approved superseding runtime contract is:

> Canonical preflight/reference checks use independent dense SciPy `evr`.
> Canonical fixed-point runtime uses independent CSR plus SciPy sparse
> shift-invert `eigsh` with the checked-in per-grid capacities 173/273/378,
> exact inclusive filtering, finite paired raw Ritz validation, deterministic
> stable pair sorting (`pre-repair-stable-pair-sort-v1/order-insensitive-subspace`),
> QR/Rayleigh--Ritz repair, ascending normalized output, residual/orthogonality/
> endpoint and completeness gates. NumPy full `eigh` is diagnostic-only;
> missing SciPy or partial/malformed/non-finite ARPACK output is a canonical
> failure; exact uniform-offset preflight reuse is permitted and recorded.

No changes are proposed to the certificate schema, production solver,
Hamiltonian topology, material parameters, finite-difference coefficients,
Poisson semantics, convergence logic, grid ladder, potential bounds, candidate
window, or fixed SC controls. Cross-`kpar` caching, nonuniform-potential
 caching, dense runtime fallback, separate CB/VB solves, warm starts, silent
 window widening, padding/truncation, and performance thresholds are
 explicitly out of scope.
