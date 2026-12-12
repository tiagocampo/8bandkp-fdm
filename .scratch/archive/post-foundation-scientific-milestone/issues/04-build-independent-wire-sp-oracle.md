# 04: Build the independent wire-SP oracle

**What to build:** A standalone `wire-sp-oracle-v2` 8-band wire Schrödinger–Poisson oracle matched to the bounded GaAs certificate geometry, grids, occupations, candidate selection, and fixed-point controls. The oracle produces independent per-grid physical evidence, with certificate schema identity exactly `sp-wire-fixed-point-certificate-v1` and implementation provenance separate from that schema.

**Blocked by:** None (can start immediately)

**Status:** resolved

**Approved superseding eigensolver contract:** Canonical preflight/reference
spot checks use a lazy SciPy import and `scipy.linalg.eigh` with
`subset_by_value` and `driver="evr"`. Canonical 11²/21²/31² fixed-point
runtime uses a separate independent sorted CSR assembly and lazy
`scipy.sparse.linalg.eigsh` shift-invert with checked-in capacities 173/273/378.
It requests all `k` Ritz pairs, applies exact inclusive filtering to [−1.75,
5.5] eV, and fails closed for partial ARPACK output, malformed or non-finite
paired raw values/vectors, residual/orthogonality >1e-8, endpoint uncertainty,
or `d_k <= R + delta` interval incompleteness. Raw pairs are deterministically
stable-sorted by eigenvalue and returned ordinal before QR/Rayleigh--Ritz; only
the normalized/repaired output is required to be ascending. Bounded diagnostic runs use full
`numpy.linalg.eigh` and do not require SciPy. Missing SciPy is a hard failure
for canonical mode, with guidance to use `--diagnostic --eigensolver numpy`;
there is no dense runtime fallback. Provenance records separate
`preflight_backend="scipy.linalg.eigh/evr"` and
`runtime_backend="scipy.sparse.linalg.eigsh/shift-invert"` identities,
`oracle_version=wire-sp-oracle-v2`, SciPy version, interval-selection method,
and uniform-offset reuse rule. The certificate schema remains exactly
`sp-wire-fixed-point-certificate-v1`.

The fixed-point mixer retains the settled residual definition, history length
7, initial zero potential, `mixing_alpha=0.3`, fixed-point equations,
`tolerance_eV=1e-8`, and `max_iterations=100`. Its private
`constrained-nullspace-svd-v2` Pulay implementation uses `c0=1/m`, a
deterministic sum-zero null-space basis, and truncated SVD/lstsq with
`rcond=1e-12`. When the unconstrained coefficients exceed `||c||₂ <= 2m`, a
deterministic Tikhonov trust-region solve in null-space coordinates uses
monotone bisection to find the bounded solution. It accepts only finite
coefficients with tight `sum(c)` and an extrapolated residual no worse than
the equal-history baseline; otherwise it uses the deterministic
linear-mixing fallback and appends exactly one history pair. Runtime progress
and fragments are now `wire-sp-runtime-progress-v3` and
`wire-sp-runtime-fragment-v3` and carry
`diis_algorithm=constrained-nullspace-svd-v2`; all prior v1-mixer/v2-runtime
checkpoints and fragments (including the v4 canonical checkpoint) are
rejected. This numerical stabilization is independent of the unchanged dense
preflight record `sp-wire-preflight-v2`.

The checked-in preflight record uses schema `sp-wire-preflight-v2` at
`tests/regression/data/wire_sp_preflight_v2.json`; it carries the exact window,
base interval, grid/k/offset coverage, per-case counts, capacity calculation,
and provenance/configuration hashes.

- [x] Independently model intrinsic GaAs with zero donor and acceptor density, charge-neutrality occupation, a fixed 55 Å by 55 Å rectangle, cell-centered 11², 21², and 31² grids, all-edge zero Dirichlet boundaries, and FDorder 2.
- [x] Use the [−1.75, 5.5] eV candidate window for the 0 through 0.2 Å^-1 k_parallel sweep, bound every grid potential to [−0.5, +0.5] eV, and preflight every grid and k point with the bracketing uniform offsets −0.5, 0, and +0.5 eV. At each fixed grid and kpar, solve once at zero potential over the expanded [−2.25, 6.0] eV base interval, then apply `H(V) = H(0) - V*I` and `E(V) = E(0) - V` to shift/filter the offset records; do not reuse across kpar values or nonuniform potentials.
- [x] Record the maximum returned candidate count and use the upward-rounded one-and-a-quarter multiple as checked-in subspace capacity with a minimum of 32; fail on missing manifolds or capacity saturation and never widen the runtime window silently.
- [x] Use the agreed temperature, k_parallel quadrature, occupation model, mixing, DIIS history, tolerance, iteration cap, and fixed-point controls; produce one machine-readable oracle record for each grid with schema identity exactly sp-wire-fixed-point-certificate-v1 and the approved provenance fields.
- [x] Independently perform the dense eigensolve, charge integration, and two-dimensional Poisson solve without importing or calling the production Fortran solver or consuming its output; backend and dependency behavior follow the approved contract above.
- [x] Apply conduction weight from bands 7–8 and valence weight from bands 1–6, require winning-manifold weight at least 0.5 and separation at least 0.1, reject ambiguous candidates, select four lowest conduction and eight highest valence states, and store the selected twelve in ascending energy order without padding or position-based truncation.
- [x] Order candidates by energy, then descending winning-manifold weight, then stable returned ordinal; at exact or near degeneracy validate the selected invariant subspace or projector and aggregate charge rather than individual vector identity, and retain Kramers-pair language only at Γ.
- [x] Report converged status, potential change, maximum potential, lowest selected CB energy, line charge in cm^-1, neutrality, Poisson, boundary, returned-state, and provenance evidence with coordinates in Å, energies and potentials in eV, and Poisson residuals in V/nm^2.
- [x] Canonical preflight uses outward-rounded SciPy `evr`; canonical runtime uses outward-rounded shift-invert `eigsh` with exact inclusive filtering, finite paired raw `(D, k)` Ritz output validation, deterministic stable pair sorting (`pre-repair-stable-pair-sort-v1/order-insensitive-subspace`) before QR/Rayleigh--Ritz, finite ascending normalized/repaired values, residual and `VᴴV` orthogonality residuals ≤1e-8, endpoint uncertainty rejection, and `d_k > R + delta` completeness. Diagnostic runs use full `numpy.linalg.eigh` without importing SciPy. Fail closed for missing, malformed, non-finite, partial, non-converged, or geometry-mismatched oracle records; diagnostic iteration-cap output is distinct and cannot be promoted to canonical evidence.

## Evidence

The independent implementation has atomic, content-hashed per-k fragments,
JSON progress manifests, cached finite-difference spatial operators, an
independent sorted CSR assembler, and a thread-pinned runtime policy with
deterministic isolated-process parallelism.
The bounded suite covers CSR/dense parity, sparse interval gates, partial
ARPACK, endpoint/completeness, residual/orthogonality, capacity, no dense
fallback, nonuniform-potential and cross-k reuse rejection, and fragment
provenance. The checked-in preflight record validates all 369 logical offset
records and 123 hashed zero-potential base fragments; no production import,
executable, or output is used by the oracle.

The earlier dense preflight command attempted was:

```text
python3 tests/integration/wire_sp_oracle.py --output-dir /tmp/wire-sp-oracle-v2.8DX6LV/output --preflight-record tests/regression/data/wire_sp_preflight_v2.json --checkpoint-dir /tmp/wire-sp-oracle-v2.8DX6LV/checkpoint --eigensolver scipy --allow-expensive-canonical
```

The resumable run first reached complete 11² and 21² preflight coverage and
38/41 31² zero-potential base solves (the first 31² solve was completed before
the resume). Its 31² dense `evr` policy used one solve at a time with an
8-thread LAPACK limit; each completed base solve took approximately 45–60 s.
The preflight-only resume completed the final three base solves in 176.24 s
and aggregated all 123 hashed base fragments into the checked-in record
`tests/regression/data/wire_sp_preflight_v2.json`. The physical canonical
fixed-point convergence and cross-grid certificate claims remain unclaimed.
The superseding sparse runtime is the remaining claimed work and has not yet
been evidenced in this ticket.

The one superseding sparse runtime attempt was launched with one worker and
math threads limited to one:

```text
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 tests/integration/wire_sp_oracle.py --output-dir /tmp/wire-sp-oracle-sparse-v3/output --preflight-record tests/regression/data/wire_sp_preflight_v2.json --checkpoint-dir /tmp/wire-sp-oracle-sparse-v3/checkpoint --eigensolver scipy --allow-expensive-canonical
```

It completed 11² iteration 1 (41/41 k points), entered iteration 2, and
preserved 22 atomic runtime fragments for k indices 0–21 before being stopped
after no further progress. The manifest remains at iteration 2 with zero
committed k entries, so the unreferenced fragments are retained only as
validated diagnostic evidence; 21² and 31² were not started, and no canonical
oracle output or converged grid record was produced. Fragment validation passed
for all 22 files, including runtime solver identity and array shape/finite
checks. The run occupied approximately 160 seconds by checkpoint timestamps;
the last fragment was written at 21:31:48 local time.

The post-stop resume audit validated all 22 orphan fragments against the
iteration-2 potential/configuration hash and exact k-point metadata; the safe
resume point was k index 22/41. The runtime loader now atomically adopts such a
valid fragment set before solving the next k point, so an interruption between
fragment and manifest publication cannot force those solves to be repeated.
Adaptive k-point parallelism remains disabled: the CSR bytes are bounded, but
per-worker sparse-factor memory and SciPy state are not yet bounded enough to
justify 4/2/1 workers for 11²/21²/31². The approved one-worker/math-thread
policy is therefore retained.

The exact sparse command was then resumed from that checkpoint with the same
one-worker/math-thread policy. It adopted the 22 orphan fragments, completed
the remaining 19 k points of 11² iteration 2, and wrote all 41 k fragments for
11² iteration 3. It then made no iteration-boundary or iteration-4 fragment
progress for approximately ten minutes; a single Ctrl-C ended the quiet
process with exit 1. No ARPACK exception, physical rejection, or output record
was produced. A no-eigensolve replay of the persisted iteration-3 fragments
completed charge/Poisson work in under 0.05 s, so the stall is isolated to the
post-iteration sparse/final-spectrum phase. The 41 iteration-3 fragments and
iteration-3 progress checkpoint remain preserved for a future resume; 21² and
31² were not started.

The fixed-point control flow explains the missing iteration-4 fragment. Each
iteration completes all k-point runtime solves and fragments first, then runs
charge neutrality, charge-density integration, Poisson, and DIIS mixing. Only
after those stages does it publish the next-iteration progress. A converged
iteration then enters a separate final-spectrum loop at `iterations + 1`,
which performs one more `_run_runtime_spectrum` call per k point before the
reported charge/Poisson observables are assembled. The stalled run reached
all 41 iteration-3 fragments and was therefore between that iteration's
post-processing and its first final-spectrum fragment.

Runtime progress now records atomically flushed `stage`, `stage_status`, and
`k_index` fields before and after every final-spectrum solve; final fragments
are included in the after-solve manifest. No in-process wall-clock watchdog
was added because SciPy/ARPACK has no safe cancellation API: terminating a
live eigsh call could corrupt BLAS/ARPACK state or the checkpoint. The next
resume from the preserved iteration-3 orphans will adopt them, then publish
`stage=final-spectrum, stage_status=before-solve, k_index=0` immediately before
the predicted first final re-evaluation solve.

The first instrumented resume also exposed a routing edge: a
`final-spectrum/complete` checkpoint was being treated as a new fixed-point
iteration. That process was stopped after it unnecessarily re-entered grid
11²; its current preserved state is final-spectrum iteration 5, k index 21,
with 22 validated fragments. The loader now recognizes a completed
final-spectrum checkpoint, skips the fixed-point loop, and reuses its final
fragments directly. A short regression test covers this route; the current
grid-21 iteration-4 checkpoint remains at k index 2/41 for the next canonical
resume.

After the stage-routing repair, the exact canonical command resumed grid 11²
without recomputing its completed final spectrum and advanced grid 21² to
iteration 4. It then failed closed at k index 6 (`kpar=0.03 Å^-1`) after
`eigsh` returned 273 Ritz pairs whose orthogonality residual exceeded the
required 1e-8 bound. The preceding six grid-21 fragments (k indices 0–5) are
SHA/provenance/candidate validated; the failing k has no fragment, and the
next safe resume point is k index 6. The last successful fragment was written
at 22:59:11 local time, with a 26.602 s last completion interval. No physical
rejection, grid-31 solve, or canonical output record exists; the ticket
remains unresolved.

### Canonical sparse completion (v5)

The fresh canonical v5 run completed successfully with eight isolated worker
processes and `OMP_NUM_THREADS=OPENBLAS_NUM_THREADS=MKL_NUM_THREADS=1`:

```text
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 tests/integration/wire_sp_oracle.py \
  --output-dir /tmp/wire-sp-oracle-sparse-v5-constrained-nullspace-svd-v2/output \
  --preflight-record tests/regression/data/wire_sp_preflight_v2.json \
  --checkpoint-dir /tmp/wire-sp-oracle-sparse-v5-constrained-nullspace-svd-v2/checkpoint \
  --eigensolver scipy --allow-expensive-canonical --runtime-workers 8 \
  --runtime-peak-rss-bytes 2179500000
```

The output `wire_sp_oracle_v1.json` has SHA-256
`2280e10921cbe6c19e135f11ec7cd0ea8368c3da8205fdf2b29af38a9284b2f0`,
`status=converged`, `evidence_mode=canonical`, schema
`sp-wire-fixed-point-certificate-v1`, and `oracle_version=wire-sp-oracle-v2`.
The strict reader accepted the record for all three grids. The machine-readable
per-grid gates are:

| grid | iterations | ΔV (eV) | max φ (eV) | lowest CB (eV) | line/neutrality (cm^-1) | Poisson (V/nm²) | candidates/capacity |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 11² | 1 | 7.5803141004e-10 | 7.5803141004e-10 | 1.2706096947 | 9.1593996e-12 | 1.7328728780e-9 | 110 / 173 |
| 21² | 32 | 8.0123144387e-9 | 1.7459310429e-3 | 1.2794182371 | 1.6921746e-6 | 2.6625042960e-8 | 192 / 273 |
| 31² | 31 | 9.8804045601e-9 | 1.7981209910e-3 | 1.2794977462 | 9.6305860e-6 | 7.7361327956e-8 | 268 / 378 |

All selected-state counts were 12, returned-state status was complete, boundary
potential was exactly zero, and manifold classification was `ok`. Refinement
is stable: the lowest selected CB energy changes by 8.8085424e-3 eV from 11²
to 21² and 7.9508514e-5 eV from 21² to 31². The 31² fixed-point runtime recorded eight
worker iteration wall times of approximately 815–824 s and a maximum observed
child RSS of 2.1795 GB; the required math-thread pinning and checkpoint reserve
were maintained. The historical final-spectrum re-evaluation was serial (one
worker, one math thread) and did not capture a separate final-stage RSS
observation; the evidence bundle records that distinction explicitly. Current
code routes final-spectrum through the same bounded worker-pool helper and uses
the observed 2,177,888,256-byte peak, rounded conservatively to a 2.1795 GB
measured planning baseline, so
eight workers remain safe with the recorded ~51 GiB available memory, 12 GiB
reserve, and 1.3 safety factor. The first seven 21²/31² iterations used deterministic linear
warm-up, followed by accepted constrained SVD mixing; no fallback or rejection
occurred. Runtime checkpoint diagnostics are flat and bounded (no recursive
history), and no temporary writer artifacts remain. The validated canonical
JSON is persisted at
`tests/regression/data/wire_sp_oracle_v2_evidence/wire_sp_oracle_v1.json`;
`MANIFEST.json` and `SHA256SUMS` bind its SHA-256, the checked-in dense
preflight, final progress manifests, final-fragment aggregate hashes, solver /
mixer identity, and temporary raw-checkpoint source. The raw NPZ arrays remain
temporary and are intentionally not duplicated in Git.

Implementation and runtime commits are `a802af8e`, `17cb444d`, `4f5fcc67`,
`c3e6b844`, and `a7ba8499`; the focused oracle suite passed all 88 tests in
1.719 s. The generated canonical logs and raw NPZ checkpoint arrays remain
outside the repository as temporary artifacts; the compact tracked evidence
bundle and its exact source hashes provide clean-checkout review evidence. No
production executable, production solver, or production output was consumed.

### Spec-review remediation

The preflight record now carries a nested exact backend identity (SciPy version,
`evr` driver/method, interval selection, and uniform-offset reuse rule), and
the resumable preflight fragment/progress metadata validates that identity
before reuse. Runtime progress carries the corresponding sparse solver,
ARPACK method, SciPy version, and preflight identity; cross-backend progress
is rejected. The record migration preserves the physical grid rows exactly,
as shown by the unchanged projection hash in `MANIFEST.json`. Raw sparse
`eigsh` Ritz values/vectors are checked as finite paired output, then
deterministically stable-pair-sorted by value and returned ordinal before
QR/Rayleigh--Ritz repair; normalized output remains finite and ascending. The
tracked canonical JSON predates the temporary raw-order rejection gate, so its
SHA-256 is preserved while current provenance records
`pre-repair-stable-pair-sort-v1/order-insensitive-subspace`. The focused suite
covers cross-backend rejection, raw-pair permutation invariance, non-finite
rejection, and a real SciPy sparse ordering spot. The tracked final progress
files are immutable evidence snapshots (`evidence_only=true`, `resumable=false`)
with no raw arrays and cannot serve as resume inputs.

## Answer

The independent `wire-sp-oracle-v2` implementation and its dense SciPy `evr`,
sparse SciPy `eigsh`, NumPy diagnostic, constrained-nullspace SVD, and
deterministic multi-process checkpoint contracts are implemented and
short-test verified. Exact uniform offset reuse is recorded as 369 logical
offset records reduced to 123 dense preflight base eigensolves. The runtime
upper bound is 12,423 sparse eigensolves, for 12,546 total eigensolves. The
checked-in preflight validates all 369 logical records from 123 base solves,
with per-grid maxima/capacities of 138/173, 218/273, and 302/378. Existing
candidate-preflight CSV fragment hashes are retained in the tracked manifest;
the independent SciPy base arrays remain temporary.
The canonical v5 sparse runtime converged all 11², 21², and 31² grids under
the 1e-8 eV gate and emitted the validated record above. The tracked compact
bundle is `tests/regression/data/wire_sp_oracle_v2_evidence/`; its compact
immutable checkpoint snapshots are evidence-only and the canonical output hash
remains `2280e10921cbe6c19e135f11ec7cd0ea8368c3da8205fdf2b29af38a9284b2f0`;
no production solver or production output was consumed.
