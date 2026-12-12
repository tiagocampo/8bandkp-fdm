# 07: Consolidate A4 dense-to-CSR conversion

**What to build:** One canonical exact-nonzero dense-to-CSR conversion policy across the agreed production callers, preserving caller ownership and all externally visible solver, optics, Landau, and wire behavior.

**Blocked by:** 06: Land A3 copy-free wire block selection

**Status:** resolved

- [x] Migrate the production setup velocity and temporary-H conversions, dense FEAST entry conversion, QW sparse Hamiltonian route, and Landau sweep endpoint to one canonical policy; fold private eight-band and N-band helpers into it while leaving existing canonical users unchanged.
- [x] Retain every strictly nonzero matrix entry, produce canonical sorted and merged CSR, return fresh caller-owned storage, require explicit caller release, and forbid aliasing; make any compatibility facade delegate without a second filter or sort.
- [x] Preserve the intentional QW block-specific 1e-300 sentinel conversion and exclude wire COO assembly from this policy.
- [x] Exercise exact zeros, ordinary values, and nonzero values in the open interval below 1e-10; prove that production nonzero entries do not occupy that legacy interval, or fail and require review before migration.
- [x] Demonstrate structural row-pointer and column-index equivalence, value equivalence, certified solver equivalence, QW DENSE/FEAST optics equivalence, and Landau behavior preservation before accepting A4.

## Answer

Implemented and verified. `sparse_matrices::dense_to_csr` is the canonical exact-nonzero converter and now fills fresh row-major CSR storage directly after counting entries. Setup velocity/temporary-H, FEAST dense entry, dense QW sparse entry, and Landau endpoint callers use it; private setup/eigensolver converters were removed. `dnscsr_z_mkl` validates its legacy `N`/dense-shape contract, delegates once, and reports `csr%nnz`. The QW `dense_to_csr_block` 1e-300 sentinel path and wire COO assembly were unchanged.

The conversion fixture failed before implementation (`expected nnz=3`, `actual=2`) and passed after migration, retaining a `5e-12-2e-12i` entry, canonical row/column structure, values, and caller-owned storage. The checked-in production-feed audit reports minimum nonzero magnitudes of `3.4100e-1` (bulk setup velocity), `2.5832e-2` (temporary-H/FEAST dense entry), `7.1900e-1` (QW setup velocity), `2.5832e-2` (QW sparse production feed), `3.2368e-5` (Landau k=0), `1.1430e-1` (Landau k=max), and `1.1430e-1` (FEAST dense entry); every `legacy_interval_count=0`. The intentional QW 1e-300 block-sentinel path is explicitly classified as exempt.

The focused facade regression was RED before the guard (`missing dimension-contract diagnostic`; old facade reached the driver sentinel) and GREEN after it (`test_dnscsr_shape_mismatch`). Verified with `cmake --build build -j2`, `git diff --check`, `test_utils`, `test_csr_structural`, `test_simulation_setup`, `test_eigensolver`, `test_hamiltonian` (including `test_qw_csr_vs_dense` and `test_qw_dense_csr_operator_equivalence_warm_cache`), `verification_qw_sparse_solver`, `verification_qw_optics_dense_feast`, `test_trk_sum_rule`, `test_optical_qw` (OMP/MKL=1), and `regression_landau_bulk_inas_bsweep`; all passed.
