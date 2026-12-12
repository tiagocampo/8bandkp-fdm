# Performance and architecture audit

Date: 2026-08-23
Scope: live worktree at `/data/8bandkp-fdm`; performance and module-deepening opportunities only.

## Executive summary

The current implementation is materially healthier than the 2026-08-22 review baseline. The k-aware optical velocity path, Simpson-grid construction, eigensolver result provenance/certification, and wire CSR value-only path are present in the live tree and their focused tests pass. The remaining high-leverage work is concentrated at representation seams, not in another abstraction layer:

1. The QW CSR builder updates cached block values but still reallocates derived blocks and rebuilds the full Hamiltonian CSR structure at every k-point because `main.f90` frees `HT_csr_loc` after every solve.
2. QW optics configured for FEAST holds a dense Hamiltonian and therefore enters the dense-to-CSR adapter on every k-point, including two dense scans, COO allocation, and CSR sorting.
3. Wire COO assembly has an otherwise allocation-free fast path, but `insert_main_blocks` copies twelve allocatable CSR matrices into a local array on every call; Fortran intrinsic assignment copies the allocatable components.
4. The code has two dense-to-CSR implementations. The public `dnscsr_z_mkl` name describes MKL but its body is a pure Fortran insertion-sort converter, while the eigensolver owns a separate merge-sort converter.
5. Optical accumulation allocates the same `Ytmp(dim)` scratch array once per enabled observable, once per k-point. This is a smaller but direct locality/allocation opportunity after the Hamiltonian path is fixed.

All five are dependency category 1 (in-process, local-substitutable). None requires a new public interface. Each can be tested at an existing seam by preserving the current public module surface and replacing the internal work path. The QW fast path and wire fast path should be made structurally symmetric; the wire path is the working reference.

## Validation evidence

The worktree was already dirty; this audit did not modify source or existing documentation. A full configured build completed successfully (Ninja steps 1/293 through 293/293). `ctest --test-dir build -N` reports 177 registered tests.

Focused tests, all passing:

| Scope | Command/result | Elapsed evidence |
|---|---|---:|
| Core modules | 12 tests: Hamiltonian, 2-D Hamiltonian, eigensolver, optics, optical QW, SC, setup, topology, Green functions, Landau | 12/12; 37.16 s |
| Dispatch and certification | `verification_dense_sparse_all_geometries`, `verification_diagonalization_certification`, `verification_qw_window_envelope` | 3/3; 9.20 s combined |
| FEAST/LAPACK parity | QW band structure, QW optics, Landau dense/FEAST | 3/3; 81.38 s combined |
| Threading | `verification_gfactor_thread_determinism` | 1/1; 1.42 s |

The passing FEAST tests establish correctness, not performance: they do not assert allocation counts, CSR-structure reuse, or dense-to-CSR conversion frequency. The 36.39 s `test_optical_qw` unit test and 11.51 s `verification_qw_optics_dense_feast` are useful baseline timings for a before/after benchmark on the same build and thread count.

## Current architecture that should be preserved

* `eigensolver` exposes `solve_dense` and `solve_sparse` through the existing solver surface; `feast_solve_dense` and `dense_solve_sparse_dispatch` are explicit representation adapters (`src/math/eigensolver.f90:1982-2035`). The dense-to-CSR route is correct but expensive for a large dense k-sweep. Do not move builder policy into the eigensolver.
* The result metadata and certified selectors in `src/math/eigensolver.f90:713-789,1300-1735` now make requested-band provenance explicit. The focused certification and window tests pass. This is a useful deep seam; no replacement is proposed.
* `wire_workspace` correctly preserves a CSR matrix across k-points and calls `csr_set_values_from_coo` when the cached structure is live (`src/physics/hamiltonian_wire.f90:1295-1344`).
* OpenMP/MKL policy is coherent in the main sweeps: QW/Landau/optics set MKL local threads to one before an OpenMP region (`src/apps/main.f90:927-930`, `src/apps/main_optics.f90:132`, `:365-400`), while the g-factor route uses MKL outside its certification reduction. The g-factor thread-determinism verification passes. A future benchmark should measure nested-thread configurations, but a threading redesign is not warranted by this audit.
* `simulation_setup` remains a deep orchestration module under ADR 0001. Its wide state is a cost, but deleting it would duplicate initialization, builder dispatch, eigensolver setup, and cleanup across four applications. This audit does not recommend splitting the type without a concrete second seam.

## Ranked findings

The five findings below are the requested architecture candidate cards. Each card names the existing seam, applies the deletion test, describes the before/after flow, and records dependency category and ADR compatibility.

### P1 — QW CSR fast path still rebuilds structure and reallocates derived blocks

**Evidence.** `ZB8bandQW_csr` calls `build_kp_derived_csr_blocks` on every cached k-point (`src/physics/hamiltonian_qw.f90:337-356`). That helper calls `csr_add` twice (`src/physics/hamiltonian_wire.f90:1080-1112`); `csr_add` allocates COO arrays, copies both operands, builds a new CSR, and frees the temporaries (`src/math/sparse_matrices.f90:767-826`). The QW path then calls `csr_build_from_coo_cached` on every fast-path call (`src/physics/hamiltonian_qw.f90:377-391`), which allocates sort/permutation and CSR arrays (`src/math/sparse_matrices.f90:258-342`). The code comments explicitly document the reason: the production QW FEAST loop frees the Hamiltonian after each solve (`src/apps/main.f90:898-920`), so `HT_csr%nnz` is zero on the next call.

The existing wire path demonstrates the intended locality: it calls `update_kp_derived_csr_values` (`src/physics/hamiltonian_wire.f90:276-283`) and then `finalize_coo_to_csr`, which uses `csr_set_values_from_coo` when `HT_csr%nnz > 0` (`src/physics/hamiltonian_wire.f90:309-313,1295-1324`).

**Deletion test.** Deleting the QW-specific rebuild branch is safe only after the caller keeps the persistent CSR structure. The replacement uses existing `update_kp_derived_csr_values` and `csr_set_values_from_coo`; no new interface is required. If the persistent lifetime cannot be guaranteed, the branch is necessary for correctness, so the seam must first be fixed at the caller.

**Candidate.** Keep `HT_csr_loc` alive for the QW FEAST sweep, initialize the sentinel structure once, update derived values with the existing value-only helper, and use the existing COO-to-CSR mapping without rebuilding `rowptr`/`colind`. Preserve the first-call Γ-to-sentinel guard; the cached structure must remain the sentinel structure, not a Γ-only pattern.

**Before diagram.** `k -> update 10 blocks -> csr_add(Q,T) twice [alloc/copy] -> COO scatter -> cached sort-map rebuild [alloc rowptr/colind] -> FEAST -> free HT_csr`.

**After diagram.** `first k -> sentinel structure + mapping -> persistent HT_csr`; then `each k -> update 10 values + update derived values -> COO scatter -> csr_set_values_from_coo -> FEAST`.

**Depth/leverage/locality.** The seam is `hamiltonian_qw` workspace ownership plus the existing `sparse_matrices` value-update primitive. Depth is good after the caller lifetime is corrected; leverage is high because the path runs once per QW k-point and currently allocates proportional to matrix NNZ; locality improves from repeated CSR metadata allocation to contiguous value updates.

**Dependency category / ADR.** Category 1, in-process. No ADR conflict; this strengthens ADR 0005 FEAST parity and the cache invariant in `src/physics/AGENTS.md`. It must not alter the k.p, strain, or Zeeman SSOTs.

**Proof.** Run `verification_qw_bandstructure_dense_feast` and `verification_dense_sparse_all_geometries`, compare exact requested eigenpair counts, then benchmark the same QW config at 21 and 101 k-points with `OMP_NUM_THREADS=1,4`. Add an allocation/structure assertion around the existing workspace in a unit/integration test; the current passing tests do not prove reuse.

### P1 — QW optics FEAST crosses dense/CSR representation on every k-point

**Evidence.** In the QW optics sweep, `main_optics` builds a dense `HT_loc` and calls `solver_loc%solve_dense` (`src/apps/main_optics.f90:365-400`). The source comment identifies the resulting path: FEAST uses `feast_solve_dense`, which calls `dense_to_csr_work` (`src/apps/main_optics.f90:375-380`, `src/math/eigensolver.f90:1979-1992`). `dense_to_csr_work` scans the full `N*N` dense matrix twice, allocates COO arrays sized to the nonzero count, and calls the sorting CSR builder (`src/math/eigensolver.f90:2302-2336`). For a QW matrix this occurs inside the OpenMP k-loop. The normal band-structure FEAST path already builds CSR directly (`src/apps/main.f90:898-901`), so this is an application representation mismatch rather than an eigensolver contract problem.

The nearby dense-solver comment says that no large dense caller routes through CSR (`src/math/eigensolver.f90:2010-2013`), but the current QW optics FEAST path is precisely such a caller. That comment should be corrected together with the routing decision so the module's depth reflects the live dependency graph.

**Deletion test.** Delete only the QW optics dense-to-CSR crossing after routing the optics sweep through the existing QW CSR builder/workspace and `solve_sparse`. The existing `solve_dense` surface remains necessary for DENSE optics and bulk/Landau. No new interface is needed; the existing builder and solver methods are sufficient.

**Candidate.** Make QW optics follow the already-tested CSR FEAST production path, retaining dense LAPACK for `method=DENSE`. If a dense optics mode is intentionally retained for all methods, cache one dense-to-CSR sparsity structure and update values; the first option has better depth because the QW builder already owns the k-dependent CSR locality.

**Before diagram.** `k -> dense QW H -> solve_dense -> dense_to_csr (2 scans + COO + sort) -> FEAST -> discard CSR`.

**After diagram.** `k -> ZB8bandQW_csr workspace -> persistent CSR values -> solve_sparse FEAST`; dense mode remains `k -> ZB8bandQW -> solve_dense LAPACK`.

**Depth/leverage/locality.** The seam is the existing application choice between dense and CSR, not a missing abstraction. Leverage is high for FEAST optics because the conversion is repeated inside the hot k-loop; locality improves by keeping the Hamiltonian in the format consumed by FEAST. The result certification seam remains unchanged.

**Dependency category / ADR.** Category 1, in-process. No ADR conflict; this is aligned with ADR 0005's FEAST parity rule and does not change ADR 0003's Landau application-layer sweep.

**Proof.** The current `test_optical_qw` (36.39 s) and `verification_qw_optics_dense_feast` (11.51 s) are the baselines. Run both with the same thread count after the change, compare spectra and certified eigenpairs, and instrument/assert that the FEAST QW path calls CSR assembly once per persistent workspace rather than once per k-point.

### P1 — Wire block-table adapter copies all CSR block storage on each assembly

**Evidence.** `insert_main_blocks` creates `type(csr_matrix), target :: blks(12)` and assigns twelve incoming matrices into it (`src/physics/hamiltonian_wire.f90:1139-1168`). `csr_matrix` contains allocatable `values`, `colind`, and `rowptr` components (`src/math/sparse_matrices.f90:40-52`); intrinsic derived-type assignment therefore copies those allocatable components. The pointer selector then reads the copied array (`src/physics/hamiltonian_wire.f90:1170-1175`). This helper is called from the wire fast path for every k-point (`src/physics/hamiltonian_wire.f90:280-283`), after the fast path has already updated cached block values in place. `insert_g3_blocks` repeats the same copy-producing pattern for three blocks (`src/physics/hamiltonian_wire.f90:1020-1048`).

**Deletion test.** Delete the local `blks(12)` adapter and its assignments while keeping the existing 52-entry k.p block table and `insert_csr_block_scaled`. The block selection can be made copy-free at this existing private helper seam; no public interface or SSOT change is necessary. Deleting the k.p table is not acceptable: it remains the single source of truth.

**Candidate.** Replace the copy-producing local array with a copy-free selection path over the existing block arguments (for example, a pointer association whose targets are the incoming arguments, or a direct table-driven dispatch). The implementation must retain the table-driven topology and support the same `KP_*` tags. Apply the same treatment to `insert_g3_blocks`.

**Before diagram.** `cached CSR blocks -> 12 allocatable CSR assignments -> copied block arrays -> 52-entry table -> COO scatter`.

**After diagram.** `cached CSR blocks -> copy-free tag selection -> 52-entry table -> COO scatter`.

**Depth/leverage/locality.** The seam is inside `hamiltonian_wire`, where the module already owns both the descriptor table adapter and the scatter loop. Depth is currently shallow because the adapter materializes an unrelated copy; leverage is high in wire and velocity assembly; locality improves by reading the workspace-owned CSR arrays directly and avoiding allocation/copy traffic.

**Dependency category / ADR.** Category 1, in-process. No ADR conflict; preserve the `get_kp_block_table` SSOT and the generic descriptor rule in `src/physics/AGENTS.md`. This is not a proposal to change the public block-table interface.

**Proof.** Run `test_hamiltonian_2d` and `verification_dense_sparse_all_geometries`, then benchmark a wire 21x21 or 31x31 sweep at three and 21 k-points. An allocation tracer or compiler allocation report should show no allocatable CSR component copies in the fast path.

### P2 — Two dense-to-CSR converters duplicate policy and work

**Evidence.** `utils::dnscsr_z_mkl` is publicly exported (`src/core/utils.f90:8-10`) but performs a pure Fortran dense scan, insertion into oversized COO arrays, insertion sort, duplicate merge, and a second CSR build (`src/core/utils.f90:16-64,147-170`). It is used by Landau FEAST envelope setup (`src/apps/main.f90:451-476`) and by tests. Separately, `eigensolver::dense_to_csr_work` scans the dense matrix twice and calls the merge-sort CSR builder (`src/math/eigensolver.f90:2305-2336`). The names, nonzero rules, and allocation policies are separate despite representing the same representation conversion.

**Deletion test.** `dnscsr_z_mkl` can be deleted after its call sites migrate to the existing `sparse_matrices::dense_to_csr`/equivalent conversion path and tests retain the same structure and values. The result is one conversion policy and one sort implementation. Do not delete the Landau envelope logic; ADR 0003 keeps that sweep in `main`.

**Candidate.** Consolidate call sites on the existing sparse-matrix conversion policy, retaining the current tolerance/zero semantics explicitly. Remove the misleading `_mkl` name and the insertion-sort implementation only after tests demonstrate identical CSR structure and values for Landau, optical, and BdG fixtures. This is a deletion/refactoring candidate, not a new interface.

**Before diagram.** `Landau envelope -> utils::dnscsr_z_mkl [N*N scan + insertion sort]`; `FEAST dense adapter -> eigensolver::dense_to_csr_work [N*N scan + merge sort]`.

**After diagram.** `both callers -> one existing dense-to-CSR policy -> CSR consumer`.

**Depth/leverage/locality.** The seam is in-process representation conversion. Runtime leverage is moderate because Landau conversion occurs only at two endpoints, but maintenance leverage is high: one policy controls sparsity and allocation behavior. Locality improves mainly by deleting temporary arrays and duplicate code, not by changing the eigensolver algorithm.

**Dependency category / ADR.** Category 1, in-process. No ADR conflict if the Landau sweep remains in `main` (ADR 0003) and FEAST parity remains unchanged (ADR 0005).

**Proof.** `test_landau`, `verification_landau_dense_feast`, `test_optical_qw`, `test_trk_sum_rule`, and `test_bdg_pfaffian_witness_csr` should compare CSR `rowptr`, `colind`, and values under the chosen zero rule. The current focused run passed Landau and optical tests.

### P2 — Optical accumulation repeats scratch allocation and CSR SpMV work across observables

**Evidence.** Each of the four accumulation routines allocates and deallocates a `Ytmp(dim)` vector: absorption (`src/physics/optical_spectra.f90:501-601`), spontaneous emission (`:607-677`), gain (`:683-765`), and ISBT (`:771-835`). The QW and wire application loops can call all four for the same eigenvectors and velocity matrices (`src/apps/main_optics.f90:408-433,551-577`). Each routine also repeats the three-direction CSR SpMV and `zdotc` matrix-element calculation.

**Deletion test.** Delete the per-routine `Ytmp` allocation after moving scratch ownership to the already-live per-k optics computation. Keep the four observable-specific occupation/prefactor paths; they are not interchangeable physics. No new public interface is required if the scratch remains private to the optics module or is reused by the existing caller scope.

**Candidate.** Reuse one dimensioned scratch vector for all enabled observables at a k-point and compute the three-direction velocity matrix elements once per valence/conduction pair, then feed the existing accumulation formulas. Preserve separate observable state and occupation factors. This is lower priority than the Hamiltonian conversion work because the lineshape loops still dominate for large energy grids.

**Before diagram.** `k -> absorption alloc/free Ytmp + 3 SpMV`; `k -> spontaneous alloc/free Ytmp + 3 SpMV`; `k -> gain alloc/free Ytmp + 3 SpMV`; `k -> ISBT alloc/free Ytmp + SpMV`.

**After diagram.** `k -> one reusable scratch + shared velocity matrix elements -> existing absorption/spontaneous/gain/ISBT accumulators`.

**Depth/leverage/locality.** The seam is the `optical_spectra` module's accumulation boundary. Depth is moderate because the module already centralizes output state; leverage is moderate and scales with enabled observables; locality improves through scratch reuse and fewer CSR SpMV traversals.

**Dependency category / ADR.** Category 1, in-process. No ADR conflict; preserve commutator-based velocity operators and the unified accumulation contract documented in `src/physics/AGENTS.md`.

**Proof.** Run `test_optical`, `test_optical_qw`, `test_optical_spectra`, and `verification_qw_optics_dense_feast`; compare all enabled spectra and spin-resolved outputs. Benchmark with each observable combination to show the allocation and SpMV reductions.

## Lower-ranked observations

* **Self-consistent loop duplication (P3 architectural debt).** QW and wire SC control flows occupy separate long routines (`src/physics/sc_loop.f90:58-334` and `:580-884`) with duplicated grid selection, profile mixing, Fermi handling, DIIS history, certification, and cleanup. A split along existing geometry concerns could deepen the module, but the public argument sets and 1-D/2-D storage differ. The deletion test does not yet justify a shared abstraction, and no new interface is proposed here. First measure SC iteration time and allocation counts; the existing wire path already retains `HT_csr_sc` across iterations (`src/physics/sc_loop.f90:729-760`).
* **Topology determinant allocation (P3, dormant branch).** `det_small` allocates LU and pivot arrays for `n_occ > 2` on every plaquette (`src/physics/topological_analysis.f90:218-244`). Current lattice callers use small occupied subspaces, and the focused topology tests pass. Keep this as a local scratch/cached-factorization candidate only if multi-occupied Berry curvature becomes a measured workload.
* **I/O is not currently a hot seam.** The named writers in `src/io/outputFunctions.f90` and the consolidated topology writers are architecturally sound. Batching file opens could reduce syscall count, but no timing evidence makes it competitive with QW CSR conversion or wire block copies.
* **OpenMP/MKL policy is a measurement seam, not a redesign.** The default sequential MKL setting and explicit `mkl_set_num_threads_local(1)` calls avoid the documented oversubscription trap. Add a benchmark matrix for `OMP_NUM_THREADS=1,4` and MKL sequential/threaded builds before changing policy.

## Recommended order

1. Fix QW persistent CSR lifetime and switch its cached path to existing value-only updates; add a structure-reuse assertion and benchmark.
2. Route QW optics FEAST through the existing CSR QW builder/workspace; retain dense only for LAPACK mode and prove spectra unchanged.
3. Remove the wire `csr_matrix` deep-copy adapter in `insert_main_blocks` and `insert_g3_blocks`; benchmark wire assembly separately from eigensolve time.
4. Consolidate the two dense-to-CSR conversion implementations under the existing sparse conversion policy.
5. Reuse optics scratch and velocity matrix elements across enabled observables.

These changes deepen existing modules at their current seams, increase locality, and delete work. They do not require new public interfaces, new configuration controls, or changes to the Hamiltonian, strain, Zeeman, basis-ordering, or eigensolver SSOT contracts.
