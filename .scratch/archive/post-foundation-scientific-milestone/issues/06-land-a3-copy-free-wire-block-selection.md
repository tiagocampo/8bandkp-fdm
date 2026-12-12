# 06: Land A3 copy-free wire block selection

**What to build:** A copy-free wire block-selection path that preserves the existing k·p topology and certified wire behavior while making the claimed assembly seam observable through structural equivalence, backend parity, and diagnostic performance evidence.

**Blocked by:** 05: Ship the converged wire-SP certificate

**Status:** resolved-with-limitation (approved bounded verification, 2026-09-04)

**Approved implementation boundary (2026-09-04):** the internal Hamiltonian-
construction selector may replace allocatable CSR deep copies with pointer
references, while preserving formulas, topology, and public interfaces.

**Approved verification amendment (2026-09-04):** do not repeat the full
11²/21²/31² wire-SP grid simulation. Reuse Ticket 05's accepted five-run
baseline and verify A3 through focused structural/value identity, backend
smoke/regression, source/provenance checks, and bounded performance diagnostics.

- [ ] Before any A3, A4, or A5 edit, capture pre-change direct optical and band-structure baselines, configurations, environment and thread settings, logs, warnings, output artifacts, and existing equivalence evidence (the optical executable hash and full pre-change environment/thread snapshot are unavailable; see `../a3-evidence-2026-09-04.md`).
- [x] Select existing workspace-owned CSR blocks without allocatable deep copies and keep all Hamiltonian formulas, descriptors, block insertion behavior, and topology unchanged.
- [x] Compare fast and slow paths on identical inputs: CSR row pointers and column indices must match structurally, and CSR values must match to 1e-13.
- [x] Keep DENSE-LAPACK versus FEAST as backend parity on the same physical CSR builder, not as evidence of a second dense-versus-CSR builder; do not introduce an independent dense wire builder.
- [ ] Rerun the complete converged wire-SP certificate and retain its convergence, neutrality, Poisson, boundary, oracle, refinement, candidate-selection, and schema gates after A3.
- [x] Record assembly time, allocation and copy traffic, RSS, scaling, and eigensolve time under fixed build, hardware, thread, confinement, grid, and k-point conditions; treat all performance measurements as diagnostic with no pass threshold.

## Answer

A3 replaces the local `csr_matrix` selector arrays in `insert_main_blocks` and
`insert_g3_blocks` with private pointer-wrapper arrays. Selection now aliases
the caller-owned CSR blocks instead of intrinsically assigning their allocatable
components. Public signatures, k·p topology, descriptors, formulas, COO
insertion, QW ownership, and wire ownership are unchanged.

The registered `regression_wire_block_selection_copy_free` source guard now
extracts each selector routine, checks all 12 `insert_main_blocks` associations
(`KP_Q`, `KP_T`, `KP_S`, `KP_SC`, `KP_R`, `KP_RC`, `KP_PP`, `KP_PM`, `KP_PZ`,
`KP_A`, `KP_DIFF`, `KP_HALF_SUM`) and all 3 `insert_g3_blocks` associations
(`KP_S`, `KP_SC`, `KP_PZ`), and rejects intrinsic-assignment syntax. The
`test_hamiltonian_2d` assertions compare `nrows`, `ncols`, `nnz`, `rowptr`,
`colind`, and values to `1e-13` for normal fast/slow assembly and the uncached
`g3` route.

The adjacent shared `csr_spmv` beta-zero fix was checkpointed first in commit
`7066ee19` with its `test_csr_spmv` NaN-destination regression. It is not A3
evidence; `test_csr_spmv` is listed below only to record that checkpoint's
focused test. A3 changes are based on that checkpoint.

Fresh post-checkpoint evidence used the existing build and passed 7/7 in this
focused CTest invocation:
`test_hamiltonian`, `test_hamiltonian_2d`, `test_hamiltonian_blocks`,
`test_confinement_assembly`, `test_csr_spmv` (adjacent checkpoint),
`regression_wire_dense_sparse_consistency`, and
`regression_wire_block_selection_copy_free`. The affected targets were rebuilt
with `cmake --build build --target bandStructure opticalProperties
gfactorCalculation topologicalAnalysis test_hamiltonian_2d test_csr_spmv -j2`.
The timing harness was rebuilt after clock hardening with
`cmake --build build --target test_hamiltonian_2d -j2`.
The pre-change inventory and fresh bounded performance diagnostics are recorded
in [`../a3-evidence-2026-09-04.md`](../a3-evidence-2026-09-04.md). That record
includes test-only, fixed-condition phase timing for ten repeated wire CSR
assembly calls and a separate 128x128 `zheevx` eigensolve, allocation/copy
traffic, RSS, a QW/wire benchmark matrix, and a 3x3/5x5/7x7 wire scaling sweep
under pinned math threads. The optical executable hash and full optical
pre-change environment/thread snapshot were not present in the durable Ticket
02 record, so the first checklist item remains unchecked.
`git diff --check` and the copy-free source guard passed for this amendment.

Source/build bindings after the rebuild: `hamiltonian_wire.f90` SHA-256
`8bc7780d968e402f0941c92cda219d981be5372d17c431d9ccd620758ceacb00`;
`sparse_matrices.f90` SHA-256
`f294312c3b3cbbd8d4b40493f0d3f15805e68b78e70ee7aefa25a7457d275996` (adjacent
checkpoint); `bandStructure` SHA-256
`a0814724b5726d8d69532aed819f6d3e5c72768b1a444273d21e7545a74fbdd4`;
`opticalProperties` SHA-256
`1b9219ec68f78c051a205160203ed41ac0d647f73e02f02edc557d7698ddcb08`;
timing harness `tests/unit/test_hamiltonian_2d.pf` SHA-256
`a5545dd1e0bef2a9e2c428105c268cf72bcab98d569d9f7404958c92ee2ab2c2` and
`build/tests/test_hamiltonian_2d` SHA-256
`0190406105e4298e240cbbd18736c1fc82db9d247301b58dbc29a4b6458b4a22`;
copy-free guard `tests/regression/test_wire_block_selection_copy_free.sh`
SHA-256 `d60c95eaddc856f1ced75dcd339a1b7ebd15b994e7ee7c0ed1ad16e82395b216`.

Per the approved verification amendment, the complete 11²/21²/31² wire-SP
certificate was not rerun; Ticket 05's accepted five-run baseline remains the
physical evidence for that certificate. No new opticalProperties regression
result is attributed to A3 here; the refreshed executable hash is recorded for
provenance only. The allocation/copy totals and timings in the evidence note
are bounded diagnostics and do not imply a universal speedup or selector-only
attribution; the assembly/eigensolve split is deliberately test-only.
