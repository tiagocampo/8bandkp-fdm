# Eigensolver certification and threading policy

The diagonalization contract is checked at the executable seam: every
consumer must receive valid provenance, finite eigenpairs, scaled residual,
normalization, and orthogonality certification. Exact cardinality is enforced
when a consumer requests it; an ENERGY consumer may intentionally accept every
state in its window because that count can change with momentum.
The all-geometry matrix exercises the supported bulk, QW, and wire dispatch
cells and the intentional rejection cells.

## ENERGY windows and cardinality

For FEAST `ENERGY` mode, `nev > 0` means an exact returned-state count is part
of the contract. `nev = 0` means that the consumer accepts the complete set of
states returned inside `[emin, emax]`; the count is allowed to vary from one
`k`-point to another. The topology spectral-function path uses this variable
cardinality contract.

This is separate from wire band and optical selection. Those consumers need a
complete, certified spectrum in their configured window and may reject a run
when the returned states do not match the requested selection. A rejection that
names the returned count, window, and solver status is evidence that the gate is
working, not a result to pad with zeros.

For a production FEAST ENERGY run, choose `m0` above the largest expected
in-window count over the entire sweep. If FEAST reaches `m0`, reports an
incomplete result, or returns an unexpected count, narrow the window or raise
`m0`, then rerun the physical consumer and inspect its certification output.

Run the matrix directly with:

```bash
OMP_NUM_THREADS=1 python3 tests/integration/verify_diagonalization_certification.py \
    build /data/8bandkp-fdm
```

The matrix also reruns the QW dense/index cell at one, two, and four OpenMP
threads.  These runs must have identical certified eigenvalues and exact
cardinality at every k-point.

## Which wire states appear in bandStructure output?

For a wire with Hamiltonian dimension N, `simulation_setup_init` sets
`nev_wire = min(num_vb + num_cb, N)`. Both input counts must be positive.
The sum controls how many energies appear per k-point in
`output/eigenvalues.dat`. The two counts alone cannot identify band character.

| Solver mode | Selection by `select_certified_wire_eigenpairs` |
| --- | --- |
| FULL | Certify all N states, then export global indices 1 through `nev_wire` (lowest energies). |
| DENSE INDEX | Request and export exactly those same global indices. |
| ENERGY | Require exactly `nev_wire` states in the configured interval. If the interval covers the entire spectrum, select the same global indices as FULL. |

For example, the normal 21 × 21 Rashba wire at Γ has N = 3528. With
`num_vb = 8` and `num_cb = 4`, DENSE FULL exports twelve energies between
−98.3090 and −97.8930 eV. These do not locate the conduction edge near
μ = 0.637928 eV. To inspect levels near μ, use an explicit ENERGY interval
with a matching count. Check the eigenvectors for conduction character
before assigning a band label. See `tests/unit/test_wire_solver_contract.pf`
for the selection and rejection cases.

## Manual performance evidence

Run the bounded three-case benchmark from the repository root with:

```bash
OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python3 tests/integration/benchmark_diagonalization_certification.py build
```

It emits a JSON table after each case has passed the same executable-output
contract: QW DENSE INDEX measures the native dense-LAPACK index path, QW FEAST
FULL measures the FEAST full-spectrum path, and wire DENSE INDEX measures the
wire CSR-to-dense adapter followed by dense-LAPACK index selection.  The cases
use three k-point rows and certify four QW states or 24 wire states.

The reported elapsed time and peak child RSS are diagnostic evidence only.
They are hardware- and environment-dependent, have no machine-specific
thresholds, and are not registered as a CTest test.

Recorded sample (2026-08-16, commit `c2a240b`, one OpenMP/MKL thread):

| Case | Elapsed (s) | Peak child RSS (KB) | k-points | States |
|---|---:|---:|---:|---:|
| QW DENSE INDEX | 0.221 | 32784 | 3 | 4 |
| QW FEAST FULL | 0.274 | 32784 | 3 | 4 |
| Wire DENSE INDEX / CSR adapter | 0.062 | 32784 | 3 | 24 |

These values are a reproducibility sample, not performance thresholds; rerun
the command on the target machine when comparing backend choices.

For parallel ctest, cap OpenMP threads so test processes do not oversubscribe
the machine:

```bash
OMP_NUM_THREADS=$(( $(nproc)/4 )) ctest --test-dir build -j4 --output-on-failure
```

QW k-points are distributed across OpenMP workers.  Each worker owns its
Hamiltonian, solver, eigensolver result, and certification buffers; shared
profiles and immutable caches are read-only.  MKL is kept sequential within
the sweep through `mkl_set_num_threads_local(1)`.  Wire branch tracking stays
serial because it depends on the preceding certified k-point.

Timing, memory, and dense-adapter costs are diagnostic evidence only; they do
not replace the numerical and physics correctness gates.
