# Diagonalization verification matrix

## Scope and conclusion

This audit distinguishes four axes that the repository intentionally keeps independent:

- confinement geometry: bulk, QW, wire, and Landau;
- matrix representation held by the caller: dense or CSR/sparse;
- diagonalization backend: LAPACK DENSE or MKL FEAST;
- requested eigenvalue mode: FULL, INDEX, or ENERGY.

That distinction is required by the project terminology: dense/CSR is the caller-side matrix format, while DENSE-LAPACK/FEAST is the backend; either backend can adapt to either format (CONTEXT.md:36-47). A requested band window is the lowest num_cb conduction states plus the highest num_vb valence states for QW/wire/Landau; bulk normally computes all eight states (CONTEXT.md:15-25).

The geometry and fixed eight-band basis used in this report follow UBIQUITOUS_LANGUAGE.md:16-38. The test categories and verification ladder follow tests/integration/AGENTS.md:11-31; convergence tests are therefore treated as physics/discretization evidence unless they also select and compare diagonalizer paths.

The strongest conclusion is:

> Production tests genuinely cover bulk-DENSE/LAPACK, QW-DENSE/LAPACK, QW-CSR/FEAST, wire-CSR/DENSE-LAPACK, wire-CSR/FEAST, and Landau dense/FEAST paths, including several k-point sweeps. They do not provide an equally complete matrix for exact requested-window semantics, direct dense-solver polymorphic calls, or the wire branch of the standalone optical executable. Unit tests exhaustively exercise resolver/configuration combinations, but their numerical backend tests route through solve_sparse; they are not a substitute for production dense-call coverage.

Bulk FEAST is deliberately not an omitted supported combination: configuration validation rejects explicit bulk FEAST (src/core/defs.f90:839-846). FEAST plus INDEX is also intentionally invalid; FEAST uses ENERGY for windows (src/core/defs.f90:848-857, src/math/eigensolver.f90:689-711). The corresponding design decisions are documented in ADR 0004 (docs/adr/0004-auto-resolves-method-aware.md:15-37) and ADR 0005 (docs/adr/0005-feast-parity-everywhere-except-bulk.md:41-70).

## What the production dispatch actually does

The solver factory resolves AUTO method first and then selects a compatible mode. AUTO resolves to DENSE in bulk/QW/Landau and FEAST in wire; AUTO mode becomes ENERGY for FEAST, FULL for bulk DENSE, and INDEX for QW/Landau DENSE (src/core/defs.f90:1121-1198). The setup layer derives the global dimension and band/window indices for each geometry (src/core/simulation_setup.f90:98-173):

- bulk has N=8 and uses the dense 8 by 8 Hamiltonian (src/core/simulation_setup.f90:196-204, src/core/simulation_setup.f90:409-447);
- QW has N=8*fd_step; FEAST selects a CSR Hamiltonian and a preliminary energy envelope, while DENSE retains the dense Hamiltonian (src/core/simulation_setup.f90:206-292, src/core/simulation_setup.f90:409-447);
- wire has N=8*nx*ny, is assembled as CSR, and derives its solver from the requested method/mode (src/core/simulation_setup.f90:294-347);
- Landau is dense and uses INDEX for DENSE or ENERGY for FEAST (src/core/simulation_setup.f90:387-401, src/apps/main.f90:393-486).

The band-structure application then uses solve_dense for bulk, solve_dense for the QW DENSE branch, and solve_sparse for QW FEAST and wire (src/apps/main.f90:808-918, src/apps/main.f90:264-361). Landau k sweeps call the dense interface even when the selected FEAST backend adapts dense input to CSR (src/apps/main.f90:488-551; src/math/eigensolver.f90:789-802). The optical executable has separate bulk, QW, and wire paths: bulk hard-codes DENSE/INDEX (src/apps/main_optics.f90:135-177), QW honors the configured backend and has a FEAST envelope (src/apps/main_optics.f90:304-405), and wire uses CSR plus solve_sparse (src/apps/main_optics.f90:475-606). The g-factor executable uses CSR/solve_sparse for wire and expands bulk/QW to a full gamma-point spectrum before Lowdin processing (src/apps/main_gfactor.f90:82-131, src/apps/main_gfactor.f90:253-312).

## Coverage matrix

| Combination | Tests that truly execute it | Evidence and qualification |
|---|---|---|
| Bulk, dense caller, LAPACK | Yes | Default bulk regression configs omit solver and use a k sweep, for example tests/regression/configs/bulk_gaas_kx.toml:1-12. The production bulk branch calls solve_dense (src/apps/main.f90:808-818). The rung-1 gate checks exact eight eigenvalues across five materials (tests/integration/verify_8band_rung1_bulk_k0.py:138-171), and verify_dense_sparse_all_geometries.py also runs explicit bulk DENSE FULL and INDEX cases (tests/integration/verify_dense_sparse_all_geometries.py:50-96). |
| Bulk, CSR caller, LAPACK | Only in low-level adapter tests; not a normal bulk application path | DENSE solve_sparse converts CSR to dense (src/math/eigensolver.f90:810-844). Unit tests exercise that adapter (tests/unit/test_eigensolver.pf:532-599, :650-767), but bulk setup constructs dense input (src/core/simulation_setup.f90:409-447). |
| Bulk, dense caller, FEAST | Intentionally rejected | validate_semantic rejects FEAST for bulk (src/core/defs.f90:839-846). No executable test should be expected for this cell. |
| QW, dense caller, LAPACK | Yes, including k sweeps | QW DENSE uses the dense builder and solve_dense (src/apps/main.f90:873-918). verify_qw_bandstructure_dense_feast.py compares an 11-point DENSE QW sweep with FEAST (tests/integration/verify_qw_bandstructure_dense_feast.py:70-122, :173-230); QW regression configs include 11- and 51-point sweeps without an explicit solver (tests/regression/configs/qw_alsbw_gasbw_inasw.toml:1-12, tests/regression/configs/qw_gaas_algaas_absorption.toml:1-24). |
| QW, CSR caller, FEAST | Yes, in band structure, optics, and g-factor | QW FEAST builds CSR and calls solve_sparse (src/apps/main.f90:771-872). Dedicated tests cover the fast path (tests/integration/verify_qw_sparse_solver.py:86-220), band structure with an 11-point sweep (tests/integration/verify_qw_bandstructure_dense_feast.py:70-122, :240-272), optics with a 21-point sweep (tests/integration/verify_qw_optics_dense_feast.py:67-147, :228-313), and QW g-factor full-spectrum output (tests/integration/verify_qw_gfactor_dense_feast.py:60-114, :163-210). |
| QW, CSR caller, LAPACK | Only in the generic CSR-to-dense unit adapter; no production QW path | DENSE can accept CSR (src/math/eigensolver.f90:810-844), but production QW selects CSR only when the method is FEAST (src/core/simulation_setup.f90:206-292, src/apps/main.f90:829-872). |
| Wire, dense caller, LAPACK | No normal production caller path; generic dense-interface coverage only | Wire setup always constructs CSR and the application calls solve_sparse, so a wire DENSE configuration exercises the DENSE backend through the CSR adapter, not a dense caller (src/core/simulation_setup.f90:294-347, src/apps/main.f90:264-361, src/math/eigensolver.f90:810-844). |
| Wire, CSR caller, FEAST | Yes, with k-point execution | Wire setup is CSR-based and the application calls solve_sparse for the first and subsequent k points (src/core/simulation_setup.f90:294-347, src/apps/main.f90:264-361). The wire rung-4 verifier runs FEAST cases and a DENSE-versus-FEAST k=0 comparison (tests/integration/verify_8band_rung4_wire.py:151-181, :241-360). The standard wire regression config includes FEAST/ENERGY and nsteps=3 (tests/regression/configs/wire_gaas_21x21.toml:1-38). |
| Wire, CSR caller, LAPACK | Yes, with explicit ENERGY windows and convergence coverage | The wire dense/FEAST consistency test creates separate DENSE and FEAST configurations; both use the production CSR caller, while the DENSE configuration adapts CSR to LAPACK and the FEAST configuration solves CSR directly (tests/integration/test_wire_dense_sparse_consistency.sh:1-52; configs tests/regression/configs/wire_gaas_dense_sparse_dense.toml:1-37 and tests/regression/configs/wire_gaas_dense_sparse_sparse.toml:1-38; src/math/eigensolver.f90:789-844). The wire convergence verifier also uses DENSE/ENERGY (tests/integration/test_wire_convergence.py:29-72). |
| Landau, dense caller, LAPACK | Yes, including a k sweep | The default Landau path is DENSE/INDEX and the k sweep calls solve_dense (src/apps/main.f90:393-551). landau_bulk_InAs.toml requests ten k steps without an explicit solver (tests/regression/configs/landau_bulk_InAs.toml:1-22). The dedicated comparator runs DENSE and FEAST and checks the full sweep (tests/integration/verify_landau_dense_feast.py:75-125, :205-275). |
| Landau, dense caller, FEAST | Yes, through the dense-to-CSR adapter | The FEAST Landau branch uses ENERGY and an energy envelope, while the caller still passes dense matrices (src/apps/main.f90:393-551; adapter src/math/eigensolver.f90:789-802). verify_landau_dense_feast.py requires the FEAST k-sweep diagnostic (tests/integration/verify_landau_dense_feast.py:205-275). |
| Any geometry, FEAST plus INDEX | No; correctly rejected | Structural validation rejects this combination (src/core/defs.f90:848-857, src/math/eigensolver.f90:689-711). |
| QW/wire/Landau requested INDEX band window | Partially covered | Resolver and slice reconciliation are strongly unit-tested (tests/unit/test_eigensolver.pf:770-908, :963-1169; tests/unit/test_solver_derivation.pf:132-308). Production QW DENSE derives il:iu from num_vb/num_cb (src/apps/main.f90:658-689). However, main executable comparisons commonly compare only the minimum number of common columns (tests/integration/verify_dense_sparse_all_geometries.py:317-376, tests/integration/verify_qw_bandstructure_dense_feast.py:173-203), so they do not generally prove that the exact requested band count and band identities were returned. |
| QW/wire/Landau requested ENERGY window | Partially covered, strongest in QW envelope and wire comparator | QW FEAST envelope behavior is exercised over three k points with exactly eight nonzero real eigenvalues per point (tests/integration/verify_qw_window_envelope.py:66-182). Wire explicitly supplies emin=-1.5, emax=2.0 in both DENSE and FEAST configs (tests/integration/verify_dense_sparse_all_geometries.py:172-255). Generic reconciliation is unit-tested (tests/unit/test_eigensolver.pf:963-1169), but integration comparators do not always assert exact nev_found or exact boundary inclusion. |
| Bulk/QW/wire k-point sweeps | Yes, but unevenly | Bulk has regression and rung dispersion sweeps (tests/integration/verify_8band_rung2_dispersion.py:49-82; tests/regression/configs/bulk_inas_kx.toml:1-12). QW has dedicated 11-point band-structure and 21-point optics comparisons (tests/integration/verify_qw_bandstructure_dense_feast.py:70-122, tests/integration/verify_qw_optics_dense_feast.py:67-147). Wire has a 9-step dense/FEAST consistency run (tests/integration/test_wire_dense_sparse_consistency.sh:1-52) and the application loops over later k points (src/apps/main.f90:317-361). |
| Convergence suites as diagonalizer coverage | No, mostly physics/discretization coverage | QW grid/order, wire, self-consistent, and exciton suites mostly use one k point or a fixed solver choice; examples are QW grid/order (tests/integration/test_qw_grid_convergence.py:35-187, tests/integration/test_qw_order_convergence.py:28-109) and SC (tests/integration/test_sc_convergence.py:34-86). CTest registers them as convergence tests (tests/CMakeLists.txt:1527-1582), but they do not form a backend-by-geometry diagonalization matrix. |

## Unit, regression, verification, and configuration audit

### Unit tests

The eigensolver unit suite is strong for contracts and weak for production call shape. It tests FEAST diagonal/tridiagonal CSR cases (tests/unit/test_eigensolver.pf:78-174), FEAST workspace/cache behavior (tests/unit/test_eigensolver.pf:337-451), polymorphic ENERGY/FULL behavior (tests/unit/test_eigensolver.pf:453-530), DENSE backend modes through the CSR adapter (tests/unit/test_eigensolver.pf:532-599), and backend names/window reconciliation (tests/unit/test_eigensolver.pf:928-1169). The solver-derivation unit table covers 48 geometry/method/mode rows, exercises 43 valid rows, and skips the five invalid FEAST+INDEX rows (tests/unit/test_solver_derivation.pf:132-212).

The important limitation is that the numerical unit tests call solve_sparse; the file contains no direct numerical solve_dense call. Thus they verify DENSE-on-CSR conversion and FEAST sparse operation, but not the exact polymorphic dense entry point used by bulk/QW/Landau production paths. The test itself explicitly says it is not a full executable test (tests/unit/test_solver_derivation.pf:1-19).

### Regression and verification tests

CTest registration confirms dedicated verification targets for defaults, QW sparse solving, all-geometry dense/FEAST consistency, QW window envelopes, QW g-factor, QW optics, QW band structure, and Landau (tests/CMakeLists.txt:1238-1384). The 8-band ladder provides independent bulk, QW, wire, g-factor, and optical gates (tests/integration/verify_8band_rung1_bulk_k0.py:1-30, verify_8band_rung3_qw.py:1-16, verify_8band_rung4_wire.py:1-18, verify_8band_rung7_gfactor.py:1-26, verify_8band_rung8_optical.py:260-380). Standard-star registrations and labels are present (tests/CMakeLists.txt:1417-1471), but their purpose is physics validation rather than a complete solver dispatch cross-product.

The all-geometry verifier is useful breadth evidence, but it compares common columns rather than requiring equal output cardinality (tests/integration/verify_dense_sparse_all_geometries.py:317-376). The QW band-structure comparator has the same minimum-column behavior (tests/integration/verify_qw_bandstructure_dense_feast.py:173-203). By contrast, the wire shell test compares every row and column at a tight tolerance (tests/integration/test_wire_dense_sparse_consistency.sh:1-52), making it the strongest direct dense-versus-FEAST equivalence test in the repository.

### Configuration and coverage metadata

Most baseline configs intentionally omit solver, so they test resolver defaults rather than explicit backend/mode selection. The default verifier uses inline configs for bulk, QW, wire, and Landau and checks geometry-appropriate output counts (tests/integration/verify_solver_defaults.py:34-133, :179-247). Explicit solver-bearing configs are concentrated in wire comparisons and dedicated FEAST verification.

The coverage matrix does not encode diagonalizer dimensions. Its universe is defined as (observable, geometry, material) (tests/integration/coverage_matrix.py:1-16, :103-145), and annotation parsing recognizes observable, geometry, material, reference, and tier, not matrix format, backend, mode, requested-window kind, or k-point count (tests/integration/coverage_matrix.py:72-100). Consequently, a green coverage-matrix result cannot establish diagonalization coverage. Running the repository coverage tool produced 41 green, 30 yellow, 7 red, and 26 orphan cells; solver-focused annotations are orphaned because the universe has no solver axes. CTest registers the coverage check (tests/CMakeLists.txt:1504-1512), but it is a physics-observable matrix, not this architectural matrix.

The FEAST tests depend on the normal MKL FEAST build path, enabled by the source target definition (src/CMakeLists.txt:40-52). The topology tests should not be counted as ordinary 8-band diagonalization evidence: BHZ is a four-band dense model (src/apps/main_topology.f90:287-340), while BdG is a 16N Nambu-space wire problem (src/apps/main_topology.f90:440-515).

## Strongest existing evidence

1. tests/integration/test_wire_dense_sparse_consistency.sh:1-52 is the strongest backend equivalence test because it runs real wire configurations and compares all output rows/columns, not just a common prefix.
2. tests/integration/verify_qw_bandstructure_dense_feast.py:70-122, :173-272 proves a real QW k sweep through DENSE/LAPACK and FEAST/CSR, including a FEAST backend diagnostic.
3. tests/integration/verify_qw_optics_dense_feast.py:67-147, :228-313 proves the same backend split in a second consumer over 21 k points.
4. tests/integration/verify_landau_dense_feast.py:75-125, :205-275 proves dense caller adaptation to FEAST over a ten-step Landau sweep.
5. tests/integration/verify_qw_window_envelope.py:66-182 is the clearest production test of an FEAST energy envelope and per-k output cardinality.
6. tests/unit/test_solver_derivation.pf:132-308 plus tests/unit/test_eigensolver.pf:770-908 provide the most exhaustive resolver/configuration evidence, though they do not replace executable physics tests.

## Highest-value missing tests

1. Add one executable exact-window matrix test for QW and wire. For each backend, assert the requested num_cb/num_vb band count, exact nev_found, boundary inclusion, and band identity at every selected k point. Do not compare only the minimum common columns. Include one explicit FEAST ENERGY window and one DENSE INDEX band slice. This would test production behavior around reconcile_band_slice (src/math/eigensolver.f90:713-747) rather than only isolated unit cases.
2. Add direct unit tests that call both solve_dense and solve_sparse for both backend implementations, including FEAST dense-to-CSR and DENSE CSR-to-dense adapters. Current numerical tests route through solve_sparse (tests/unit/test_eigensolver.pf:453-599, :650-767), leaving the dense polymorphic entry point under-tested.
3. Add a real wire opticalProperties integration test for both DENSE and FEAST, with a k sweep and a backend diagnostic. The existing similarly named selection test invokes gfactorCalculation, not opticalProperties (tests/integration/test_wire_optical_selection.sh:1-31; compare the actual wire optical branch in src/apps/main_optics.f90:475-606).
4. Extend the coverage universe/annotation schema with solver axes: geometry, caller format, backend, mode, requested-window kind, and sweep cardinality. Without this, the CTest coverage matrix cannot report whether a cell is only documented, only unit-tested, or executed by a full application (tests/integration/coverage_matrix.py:72-145).
5. Keep an explicit negative test for bulk FEAST and FEAST+INDEX as architectural invariants, but label these as rejected cells rather than missing combinations. The validation rules already exist (src/core/defs.f90:839-857); the gap is making their status visible in the matrix.

## Bottom line

The repository has credible end-to-end coverage for the main supported backend paths: bulk DENSE/LAPACK, QW DENSE/LAPACK, QW CSR/FEAST, wire CSR-caller DENSE-versus-FEAST, and Landau dense-versus-FEAST, with real sweeps in the most important band-structure and optics comparisons. Its unit layer is especially strong on resolver and window contracts.

The matrix is not yet a proof of exact requested-window behavior across applications, nor of every caller-format/backend adapter. The most consequential gaps are exact cardinality/boundary assertions, direct dense-interface unit coverage, wire opticalProperties coverage, and solver-aware coverage metadata.
