# Close the foundation verification gate

Type: task
Status: resolved
Parent: ../map.md
Blocked by: 01, 02, 03

## Question

Establish the trustworthy baseline needed to choose the next major scientific deliverable: reconcile the dirty g-factor closeout, make coverage claims depend on executed/passed evidence, and record fresh normal/Debug plus bounded full-suite results without broadening any physics claim.

## Answer

The foundation gate is closed without broadening the scientific claims. Commit `1dd6f5d` reconciled the prior g-factor closeout. Coverage cells now fail closed unless their runnable test was both executed and passed in supplied CTest JUnit evidence, and `make coverage` runs CTest before rendering the matrix.

Fresh evidence: the normal build and a clean Debug build completed; all 16 focused g-factor tests passed; the checked-in bulk-GaAs conduction-band configuration produced a certified, complete-complement Gamma-point result with `g_x`, `g_y`, and `g_z` approximately `-0.315003901`; six corrected wire integration checks passed; isolated self-consistency convergence passed in 3377.12 s; and the bounded remaining suite passed 179/180 under four-way contention. Its sole timeout, the cross-geometry certificate, then passed in isolation in 629.01 s. Thus every registered test has fresh passing evidence, while Gamma-only g-factor, periodic-strain, and expected-rejection boundaries remain explicit.

## Evidence

- Builds: `cmake --build build`; clean Debug: `cmake -S . -B build-review-debug -G Ninja -DCMAKE_BUILD_TYPE=Debug -DBUILD_TESTING=ON -DMKL_DIR=/opt/intel/oneapi/mkl/latest/lib/cmake/mkl -DPFUNIT_DIR=/home/tiago/.local/pfunit/PFUNIT-4.16/cmake -DFETCHCONTENT_SOURCE_DIR_TEST-DRIVE=/data/8bandkp-fdm/build/_deps/test-drive-src`, then `cmake --build build-review-debug -j2` — passed.
- Focused g-factor: serial `OMP_NUM_THREADS=1` focused 16-test g-factor selection — 16/16 passed; direct fixture `tests/regression/configs/gfactor_bulk_gaas_cb.toml` produced the stated Gamma-point values.
- Corrected wire checks: `ctest --test-dir build -R '^(regression_sc_wire_gaas|regression_wire_optical_selection|regression_wire_parser_optional_sections|regression_wire_certified_consumers|strain_validation_wire|convergence_wire)$' --output-on-failure` — 6/6 passed, using the checked-in wire fixtures `tests/regression/configs/sc_wire_gaas.toml`, `tests/regression/configs/wire_gaas_optical_window.toml`, `tests/regression/configs/wire_gaas_rectangle.toml`, `tests/regression/configs/wire_inas_gaas_strain.toml`, and `tests/regression/configs/wire_certification_reject_sc.toml` plus each verifier's generated sweep config.
- Self-consistency: `ctest --test-dir build -R '^convergence_sc$' --output-on-failure` — passed in 3377.12 s.
- Bounded contention: `OMP_NUM_THREADS=1 ctest --test-dir build -j4 --output-on-failure --output-junit build/coverage-junit.xml -E '^convergence_sc$'` — 179/180 passed; `verification_cross_geometry_certification_matrix` timed out. Isolated rerun, `OMP_NUM_THREADS=1 ctest --test-dir build -j1 --output-on-failure -R '^verification_cross_geometry_certification_matrix$'`, passed in 629.01 s.
