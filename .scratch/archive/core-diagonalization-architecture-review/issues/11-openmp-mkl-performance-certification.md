Type: task
Status: resolved
Parent: spec.md
Blocked by: 06, 07, 08, 09, 10

# OpenMP/MKL and performance certification

## Outcome

Make the threading policy explicit and demonstrate that parallel QW sweeps
preserve certified eigenpairs without nested oversubscription, while
recording performance and memory evidence for dense versus FEAST choices.

## Scope

- Verify QW results and certification diagnostics at one, two, and four
  OpenMP threads against the serial reference.
- Ensure each worker owns mutable Hamiltonian, solver workspace, and result
  state; shared profiles and immutable caches remain read-only.
- Keep MKL sequential or apply a thread-local policy correctly for every
  worker so threaded MKL cannot create uncontrolled nested parallelism.
- Record timing, allocation/memory, and dense-adapter cost diagnostics without
  making machine-specific speedup a correctness requirement.
- Preserve serial wire branch tracking unless an independent dependency-safe
  parallel design is proven.
- Document the supported threading policy and the capped test-run command.

## Acceptance criteria

- One-, two-, and four-thread QW runs produce identical certified eigenvalues,
  counts, window identities, residual diagnostics, and physical observables.
- No data race, nested oversubscription regression, or thread-dependent
  convergence behavior appears under the supported MKL configuration.
- Diagnostics make dense QW and wire dense-adapter resource costs visible.
- Performance evidence is reproducible enough to guide backend choice while
  remaining separate from physics correctness gates.
- The full certification matrix and relevant regression suite pass under the
  documented OpenMP/MKL policy.

## Verification

Run serial and 2/4-thread QW comparisons, the wire and all-geometry suites,
thread-capped parallel ctest, and timing/memory measurements for representative
dense and FEAST workloads.

## Implementation

The diagonalization certification matrix now reruns the certified QW
DENSE+INDEX cell with `OMP_NUM_THREADS=1`, `2`, and `4`.  It requires exact
three-point cardinality and finite output for every run, then compares every
state at every k-point against the serial result.  The existing QW OpenMP
region keeps `HT_loc`, solver instances, result objects, and certification
arrays private to each worker; `mkl_set_num_threads_local(1)` prevents nested
MKL parallelism.  Wire branch tracking remains serial.

Focused evidence on 2026-08-16:

```text
OMP_NUM_THREADS=1 python3 tests/integration/verify_diagonalization_certification.py build /data/8bandkp-fdm
```

passed the full matrix, including the serial/2/4-thread QW comparison.  The
supported ctest command remains:

```text
OMP_NUM_THREADS=$(( $(nproc)/4 )) ctest --test-dir build -j4 --output-on-failure
```

Thread counts are a reproducibility/correctness gate; machine-specific
speedups and memory measurements are reported separately from physics tests.

## Closure evidence (2026-08-16)

The manual benchmark passed with `OMP_NUM_THREADS=1 MKL_NUM_THREADS=1`:

| Case | Elapsed (s) | Peak child RSS (KB) | k-points | States |
|---|---:|---:|---:|---:|
| QW DENSE INDEX | 0.221 | 32784 | 3 | 4 |
| QW FEAST FULL | 0.274 | 32784 | 3 | 4 |
| Wire DENSE INDEX / CSR adapter | 0.062 | 32784 | 3 | 24 |

The sample is recorded in `docs/reference/eigensolver-certification.md` and
is diagnostic evidence rather than a machine-specific threshold. The capped
focused unit, verification, wire-regression, convergence, standard-star, and
coverage runs passed; unrelated topology/BdG re-certification remains in the
downstream handoff.
