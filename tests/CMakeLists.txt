# tests/CMakeLists.txt — pFUnit unit tests + regression tests

add_subdirectory(support)

# Independent finite-field r×v oracle for the certified g-factor routes.
# This is a test-only driver: it constructs the direct orbital moment from
# the coordinate and velocity operators and never calls the Löwdin response.
add_executable(ldos_batch_benchmark integration/ldos_batch_benchmark.f90)
target_link_libraries(ldos_batch_benchmark PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)

add_executable(ldos_batch_driver integration/ldos_batch_driver.f90)
target_link_libraries(ldos_batch_driver PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)
add_test(NAME test_ldos_batch_driver COMMAND ldos_batch_driver)
set_tests_properties(test_ldos_batch_driver PROPERTIES LABELS "unit" TIMEOUT 30)
add_test(NAME test_ldos_sweep_phases COMMAND ldos_batch_driver sweep)
set_tests_properties(test_ldos_sweep_phases PROPERTIES LABELS "unit" TIMEOUT 30)
add_test(NAME test_ldos_sweep_duplicate_diagonal COMMAND ldos_batch_driver duplicate_diagonal)
set_tests_properties(test_ldos_sweep_duplicate_diagonal PROPERTIES LABELS "unit" TIMEOUT 30)
add_test(NAME test_ldos_sweep_first_zero COMMAND ldos_batch_driver repeat_zero)
set_tests_properties(test_ldos_sweep_first_zero PROPERTIES LABELS "unit" TIMEOUT 30)
add_test(NAME test_ldos_batch_failures COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_ldos_batch_failures.sh $<TARGET_FILE:ldos_batch_driver>)
set_tests_properties(test_ldos_batch_failures PROPERTIES LABELS "unit" TIMEOUT 30)

add_executable(bdg_split_nonfinite integration/bdg_split_nonfinite.f90)
target_link_libraries(bdg_split_nonfinite PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)
add_test(NAME test_bdg_split_nonfinite COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_bdg_split_nonfinite.sh $<TARGET_FILE:bdg_split_nonfinite>)
set_tests_properties(test_bdg_split_nonfinite PROPERTIES LABELS "unit" TIMEOUT 30)

add_executable(bdg_legacy_lock integration/bdg_legacy_lock.f90)
target_link_libraries(bdg_legacy_lock PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)
add_test(NAME test_bdg_legacy_lock COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_bdg_legacy_lock.sh $<TARGET_FILE:bdg_legacy_lock>)
set_tests_properties(test_bdg_legacy_lock PROPERTIES LABELS "unit" TIMEOUT 30)

add_executable(bdg_run_directory integration/bdg_run_directory.f90)
target_link_libraries(bdg_run_directory PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)
add_test(NAME test_bdg_run_directory COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_bdg_run_directory.sh $<TARGET_FILE:bdg_run_directory>)
set_tests_properties(test_bdg_run_directory PROPERTIES LABELS "unit" TIMEOUT 30)

add_executable(bdg_writer_paths integration/bdg_writer_paths.f90)
target_link_libraries(bdg_writer_paths PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)
add_test(NAME test_bdg_writer_paths COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_bdg_writer_paths.sh $<TARGET_FILE:bdg_writer_paths>)
set_tests_properties(test_bdg_writer_paths PROPERTIES LABELS "unit" TIMEOUT 30)

add_executable(bdg_spectral_solver_failure integration/bdg_spectral_solver_failure.f90 integration/zheev_failure_stub.f90)
target_link_libraries(bdg_spectral_solver_failure PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)
add_test(NAME test_bdg_spectral_solver_failure COMMAND bdg_spectral_solver_failure)
set_tests_properties(test_bdg_spectral_solver_failure PROPERTIES LABELS "unit" TIMEOUT 30)
add_executable(spectral_dense_solver_failure integration/spectral_dense_solver_failure.f90 integration/zheev_failure_stub.f90)
target_link_libraries(spectral_dense_solver_failure PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)
add_test(NAME test_spectral_dense_solver_failure COMMAND spectral_dense_solver_failure)
set_tests_properties(test_spectral_dense_solver_failure PROPERTIES LABELS "unit" TIMEOUT 30)

add_executable(bdg_spectral_failure_app ${PROJECT_SOURCE_DIR}/src/apps/main_topology.f90 integration/zheev_failure_stub.f90)
target_link_libraries(bdg_spectral_failure_app PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)
add_test(NAME test_bdg_spectral_failure_outputs COMMAND bash
    ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_bdg_spectral_failure_outputs.sh
    $<TARGET_FILE:bdg_spectral_failure_app>
    ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/topology_bdq_spectral_wire.toml)
set_tests_properties(test_bdg_spectral_failure_outputs PROPERTIES LABELS "unit" TIMEOUT 30)
add_test(NAME test_dense_spectral_failure_outputs COMMAND bash
    ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_dense_spectral_failure_outputs.sh
    $<TARGET_FILE:bdg_spectral_failure_app>
    ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/topology_spectral_bulk.toml
    ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/topology_spectral_qw.toml)
set_tests_properties(test_dense_spectral_failure_outputs PROPERTIES LABELS "integration" TIMEOUT 30)
add_executable(bdg_nambu_failure_app ${PROJECT_SOURCE_DIR}/src/apps/main_topology.f90 integration/pardiso_nambu_failure_stub.f90)
target_link_libraries(bdg_nambu_failure_app PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)
add_test(NAME test_bdg_nambu_failure_outputs COMMAND bash
    ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_bdg_nambu_failure_outputs.sh
    $<TARGET_FILE:bdg_nambu_failure_app>
    ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/topology_bdq_spectral_wire.toml)
set_tests_properties(test_bdg_nambu_failure_outputs PROPERTIES LABELS "unit" TIMEOUT 30)
add_test(NAME test_bdg_app_lock COMMAND bash
    ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_bdg_app_lock.sh
    $<TARGET_FILE:bdg_spectral_failure_app>
    ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/topology_bdq_spectral_wire.toml)
set_tests_properties(test_bdg_app_lock PROPERTIES LABELS "unit" TIMEOUT 30)
add_test(NAME test_bdg_multik_outputs COMMAND bash
    ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_bdg_multik_outputs.sh
    $<TARGET_FILE:topologicalAnalysis>
    ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/topology_bdq_spectral_wire.toml)
set_tests_properties(test_bdg_multik_outputs PROPERTIES LABELS "unit" TIMEOUT 30)

add_executable(gfactor_field_oracle integration/gfactor_field_oracle.f90)
target_link_libraries(gfactor_field_oracle PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)
set_target_properties(gfactor_field_oracle PROPERTIES
    Fortran_MODULE_DIRECTORY ${CMAKE_Fortran_MODULE_DIRECTORY})

# Fixture-only production driver for the De Caro-Tapfer periodic-strip
# eigenstrain certificate. It is not a user-facing executable or TOML route.
add_executable(periodic_eigenstrain_driver integration/periodic_eigenstrain_driver.f90)
target_link_libraries(periodic_eigenstrain_driver PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)
set_target_properties(periodic_eigenstrain_driver PROPERTIES
    Fortran_MODULE_DIRECTORY ${CMAKE_Fortran_MODULE_DIRECTORY})

# Production FEAST driver for the SC-local variable-cardinality wire
# candidate preflight.  The Python aggregator runs one isolated process per
# grid and is the only path that writes the checked-in preflight artifact.
add_executable(sc_wire_candidate_preflight integration/sc_wire_candidate_preflight.f90)
target_link_libraries(sc_wire_candidate_preflight PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)
set_target_properties(sc_wire_candidate_preflight PROPERTIES
    Fortran_MODULE_DIRECTORY ${CMAKE_Fortran_MODULE_DIRECTORY})

# Manual finite-difference diagnostic retained as a buildable test utility.
# It is intentionally not registered with CTest because its output is for
# human inspection rather than a stable pass/fail assertion.
add_executable(fd_sign_compare fd_sign_compare.f90)
target_link_libraries(fd_sign_compare PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)
set_target_properties(fd_sign_compare PROPERTIES
    Fortran_MODULE_DIRECTORY ${CMAKE_Fortran_MODULE_DIRECTORY})

# Q1 rejects inputs outside its explicit experimental geometry/boundary contract.
add_executable(strain_q1_contract_driver integration/strain_q1_contract_driver.f90)
target_link_libraries(strain_q1_contract_driver PRIVATE 8bandkp_common)
add_test(NAME test_strain_q1_contract
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_strain_q1_contract.sh
        $<TARGET_FILE:strain_q1_contract_driver>)
set_tests_properties(test_strain_q1_contract PROPERTIES LABELS "unit" TIMEOUT 30)

# pFUnit installs as PFUNIT (uppercase) — use CMAKE_PREFIX_PATH or -DPFUNIT_DIR.
# Unit tests are part of the required BUILD_TESTING contract; do not silently
# configure a weaker suite when pFUnit is unavailable.
find_package(PFUNIT REQUIRED)

if(PFUNIT_FOUND)
    # --- pFUnit unit tests ---
    add_pfunit_ctest(test_bulk_gamma_curvature
        TEST_SOURCES unit/test_bulk_gamma_curvature.pf
        LINK_LIBRARIES 8bandkp_common
        LABELS "unit"
    )

    add_pfunit_ctest(test_outward_intervals
        TEST_SOURCES unit/test_outward_intervals.pf
        LINK_LIBRARIES 8bandkp_common
        LABELS "unit"
    )

    add_pfunit_ctest(test_pfaffian_bounds
        TEST_SOURCES unit/test_pfaffian_bounds.pf
        LINK_LIBRARIES 8bandkp_common
        LABELS "unit"
    )

    add_pfunit_ctest(test_hermitian_gap_bounds
        TEST_SOURCES unit/test_hermitian_gap_bounds.pf
        LINK_LIBRARIES 8bandkp_common
        LABELS "unit"
    )

    add_pfunit_ctest(test_defs
        TEST_SOURCES unit/test_defs.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_lattice_trim_candidate
        TEST_SOURCES unit/test_lattice_trim_candidate.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_finitedifferences
        TEST_SOURCES unit/test_finitedifferences.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_utils
        TEST_SOURCES unit/test_utils.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_parameters
        TEST_SOURCES unit/test_parameters.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_hamiltonian
        TEST_SOURCES unit/test_hamiltonian.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_poisson
        TEST_SOURCES unit/test_poisson.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_charge_density
        TEST_SOURCES unit/test_charge_density.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_sc_loop
        TEST_SOURCES unit/test_sc_loop.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_geometry
        TEST_SOURCES unit/test_geometry.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_hamiltonian_2d
        TEST_SOURCES unit/test_hamiltonian_2d.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_finite_chain_sparse
        TEST_SOURCES unit/test_finite_chain_sparse.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_eigensolver
        TEST_SOURCES unit/test_eigensolver.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_wire_solver_contract
        TEST_SOURCES unit/test_wire_solver_contract.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_strain_q1
        TEST_SOURCES unit/test_strain_q1.pf
        LINK_LIBRARIES 8bandkp_common
        LABELS "unit"
    )

    add_pfunit_ctest(test_strain_solver
        TEST_SOURCES unit/test_strain_solver.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_hamiltonian_blocks
        TEST_SOURCES unit/test_hamiltonian_blocks.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_confinement_assembly
        TEST_SOURCES unit/test_confinement_assembly.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_wire_boundary_oracle
        TEST_SOURCES unit/test_wire_boundary_oracle.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit;verification;convergence"
    )

    add_pfunit_ctest(test_csr_spmv
        TEST_SOURCES unit/test_csr_spmv.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_csr_helpers
        TEST_SOURCES unit/test_csr_helpers.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_csr_structural
        TEST_SOURCES unit/test_csr_structural.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_krylov_helpers
        TEST_SOURCES unit/test_krylov_helpers.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_krylov_snapshots
        TEST_SOURCES unit/test_krylov_snapshots.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_optical
        TEST_SOURCES unit/test_optical.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_optical_qw
        TEST_SOURCES unit/test_optical_qw.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_optical_certificate
        TEST_SOURCES unit/test_optical_certificate.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_topology_types
        TEST_SOURCES unit/test_topology_types.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_topology_parser
        TEST_SOURCES unit/test_topology_parser.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_magnetic_field
        TEST_SOURCES unit/test_magnetic_field.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_velocity_observables
        TEST_SOURCES unit/test_velocity_observables.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_gfactor_certification
        TEST_SOURCES unit/test_gfactor_certification.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_chern_number
        TEST_SOURCES unit/test_chern_number.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_bdg_hamiltonian
        TEST_SOURCES unit/test_bdg_hamiltonian.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    # T1 (U13 Bloch-Pfaffian chart): Bloch-periodic H_BdG(k_par) stack
    # builder. Stack shape H_k_array(:,:,n_k) dense complex, matches
    # kitaev_majorana_number consumer at src/math/pfaffian.f90:120-171.
    # RED on main (symbol not found); GREEN once build_bdg_hamiltonian_1d_bloch
    # is implemented with the n_k=1 bit-for-bit regression guard.
    add_pfunit_ctest(test_bdg_hamiltonian_bloch
        TEST_SOURCES unit/test_bdg_hamiltonian_bloch.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    # Issue 02 (U5, Layer A of U4): PHS oracle pinning the BdG hole-block
    # canonical convention (-conjg(H0(-k)) per ADR 0007). Four-field matrix
    # (no_Z/Z x no_P/P) at generic k + cross-builder spectral identity.
    # RED on pre-Issue-03 code; GREEN post-Issue-03.
    add_pfunit_ctest(test_bdg_phs
        TEST_SOURCES unit/test_bdg_phs.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_bdg_config
        TEST_SOURCES unit/test_bdg_config.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_bdg_evaluator
        TEST_SOURCES unit/test_bdg_evaluator.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_bdg_pfaffian_witness_csr
        TEST_SOURCES unit/test_bdg_pfaffian_witness_csr.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_bdg_kitaev_majorana
        TEST_SOURCES unit/test_bdg_kitaev_majorana.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    # T2 (U13 Bloch-Pfaffian chart): strict S1xS2 product seam
    # (`eval_bdg_pfaffian_witness_product_csr`). Wires the k-product
    # Majorana number (S1) through the slim projected Pfaffian (S2) and
    # applies the L3 disagreement mapping (cases i-v). RED on main (seam
    # not implemented yet); GREEN once T2 lands.
    add_pfunit_ctest(test_bdg_pfaffian_witness_product_csr
        TEST_SOURCES unit/test_bdg_pfaffian_witness_product_csr.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    # Task 1.5 (P1 BdG stabilization, ADR 0008 §2): cross-module pinning
    # of pairing_sign/pairing_partner as PUBLIC exports from bdg_hamiltonian.
    # RED until Task 1.6 adds them to the public list.
    add_pfunit_ctest(test_pairing_sign_cross_module
        TEST_SOURCES unit/test_pairing_sign_cross_module.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    # Task 1.7 (P1 BdG stabilization, ADR 0008 §2): Hermiticity of dense-QW
    # BdG output. RED until Task 1.8 swaps pairing_sign(pairing_partner(ib))
    # for pairing_sign(ib) at bdg_hamiltonian.f90:547.
    add_pfunit_ctest(test_dense_qw_block_21_sign
        TEST_SOURCES unit/test_dense_qw_block_21_sign.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    # Task 1.9 (P1 BdG stabilization, ADR 0008 §2): class-D PHS oracle for
    # the dense-QW builder at generic k_par with Bx != 0. Pins that the
    # QW path (which has NO Peierls phase) satisfies C H(k) C^{-1} = -H(-k)
    # for diagonal Zeeman perturbations; serves as the QW witness of the
    # same canonical hole-block convention (ADR 0007) the wire builder
    # already pins via test_bdg_phs.pf.
    add_pfunit_ctest(test_phs_qw_peierls_symmetric
        TEST_SOURCES unit/test_phs_qw_peierls_symmetric.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_phase_diagram
        TEST_SOURCES unit/test_phase_diagram.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_green_functions
        TEST_SOURCES unit/test_green_functions.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_edge_states
        TEST_SOURCES unit/test_edge_states.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_landau
        TEST_SOURCES unit/test_landau.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_z2_invariant
        TEST_SOURCES unit/test_z2_invariant.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_fd_convergence
        TEST_SOURCES unit/test_fd_convergence.pf
        LINK_LIBRARIES 8bandkp_common
        LABELS "unit"
    )

    add_pfunit_ctest(test_simulation_setup
        TEST_SOURCES unit/test_simulation_setup.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    # Issue #02: drives the solver-config derivation entry point directly
    # across every (geometry x method x mode) combination without running a
    # full executable (the case untestable through simulation_setup_init).
    add_pfunit_ctest(test_solver_derivation
        TEST_SOURCES unit/test_solver_derivation.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_optical_spectra
        TEST_SOURCES unit/test_optical_spectra.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_trk_sum_rule
        TEST_SOURCES unit/test_trk_sum_rule.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    # Issue 01: Pfaffian math (Parlett-Reid tridiagonalization)
    add_pfunit_ctest(test_pfaffian
        TEST_SOURCES unit/test_pfaffian.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    # Issue 01: Kitaev-chain Majorana number harness
    add_pfunit_ctest(test_kitaev_majorana
        TEST_SOURCES unit/test_kitaev_majorana.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    add_pfunit_ctest(test_selected_lattice_reference
        TEST_SOURCES unit/test_selected_lattice_reference.pf
        LINK_LIBRARIES 8bandkp_common
        LABELS "unit"
    )
    set_tests_properties(test_selected_lattice_reference PROPERTIES RUN_SERIAL TRUE)

    add_pfunit_ctest(test_controlled_majorana_stage1
        TEST_SOURCES unit/test_controlled_majorana_stage1.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )
    # The parser opens input.toml in the current directory. Keep generated
    # data private to this test even when the build tree is outside the repo.
    configure_file(regression/configs/wire_inas_controlled_majorana_stage1.toml
                   controlled_stage1/baseline.toml COPYONLY)
    set_tests_properties(test_controlled_majorana_stage1 PROPERTIES
        RUN_SERIAL TRUE
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/controlled_stage1")

    add_pfunit_ctest(test_kitaev_strict
        TEST_SOURCES unit/test_kitaev_strict.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    # Issue 04 (U6): Sticlet Majorana polarization as MZM discriminator.
    # Tests the pure function majorana_polarization + polarization_result_t
    # added to src/physics/topological_analysis.f90. Spin-sector signs s_σ
    # derived from KTD7 Nambu ordering per ADR 0007.
    add_pfunit_ctest(test_majorana_polarization
        TEST_SOURCES unit/test_majorana_polarization.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    # Task 1.12 (P1 BdG stabilization, ADR 0008 §3): pins the
    # complex-coherence branch of majorana_polarization against SOC-active
    # BdG inputs where the per-site u·v* product is purely imaginary
    # (Rashba/Dresselhaus spinor phase that the real-valued tests in
    # test_majorana_polarization.pf cannot exercise).
    add_pfunit_ctest(test_majorana_polarization_soc
        TEST_SOURCES unit/test_majorana_polarization_soc.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )

    # Task B.1 (PR #41 BdG/Majorana blocker-fix plan, spec §4.1):
    # Cross-builder identity test with shared-H0 invariant. Pins that
    # both build_bdg_hamiltonian_1d (wire) and build_bdg_hamiltonian_qw
    # route through the canonical -conjg(H0(-k)) wrapper. Fixture (a)
    # tests the wrapper directly at k=0, B=0; fixture (b) tests the wire
    # builder at generic k with Bx != 0 (Peierls regime).
    add_pfunit_ctest(test_cross_builder_hole_block_identity
        TEST_SOURCES unit/test_cross_builder_hole_block_identity.pf
        LINK_LIBRARIES 8bandkp_common 8bandkp_test_support
        LABELS "unit"
    )
endif()

# Issue 04 Fix Round 1 (Important 1): standalone Fortran driver that
# intentionally triggers `error stop` on size mismatch in
# majorana_polarization. pFUnit 4.x cannot catch Fortran `error stop`
# (per ADR 0002 + test_parameters.pf precedent), so the size-mismatch
# branch is verified by spawning this driver from a shell integration
# test (test_majorana_polarization_size_mismatch.sh) and checking the
# exit code + error message. Compiled unconditionally (no pFUnit needed)
# so the error-stop path is always covered.
add_executable(test_majorana_polarization_size_mismatch
    integration/test_majorana_polarization_size_mismatch.f90
)
target_link_libraries(test_majorana_polarization_size_mismatch PRIVATE 8bandkp_common)
add_test(
    NAME validation_majorana_polarization_size_mismatch
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_majorana_polarization_size_mismatch.sh
        $<TARGET_FILE:test_majorana_polarization_size_mismatch>
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(validation_majorana_polarization_size_mismatch PROPERTIES LABELS "unit" TIMEOUT 30)

add_test(NAME test_majorana_polarization_isolation
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_majorana_polarization_isolation.py)
set_tests_properties(test_majorana_polarization_isolation PROPERTIES LABELS "unit;bdg" TIMEOUT 30)

# The compatibility facade must preserve its legacy N/shape contract while
# delegating conversion to sparse_matrices::dense_to_csr. pFUnit cannot catch
# Fortran error stop, so verify the rejection with a standalone driver.
add_executable(test_dnscsr_shape_mismatch
    integration/test_dnscsr_shape_mismatch.f90
)
target_link_libraries(test_dnscsr_shape_mismatch PRIVATE 8bandkp_common)
add_test(
    NAME test_dnscsr_shape_mismatch
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_dnscsr_shape_mismatch.sh
        $<TARGET_FILE:test_dnscsr_shape_mismatch>
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(test_dnscsr_shape_mismatch PROPERTIES LABELS "unit" TIMEOUT 30)

# The QW cfg wrapper must reject undersized caller-owned term arrays.
add_executable(test_qw_unsupported_direction integration/test_qw_unsupported_direction.f90)
target_link_libraries(test_qw_unsupported_direction PRIVATE 8bandkp_common)
add_test(NAME test_qw_unsupported_direction COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_qw_unsupported_direction.sh $<TARGET_FILE:test_qw_unsupported_direction>)
set_tests_properties(test_qw_unsupported_direction PROPERTIES LABELS "unit" TIMEOUT 30)

add_executable(test_qw_preallocated_shape integration/test_qw_preallocated_shape.f90)
target_link_libraries(test_qw_preallocated_shape PRIVATE 8bandkp_common)
add_test(NAME test_qw_preallocated_shape
    COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_qw_preallocated_shape.sh
        $<TARGET_FILE:test_qw_preallocated_shape>)
set_tests_properties(test_qw_preallocated_shape PROPERTIES LABELS "unit" TIMEOUT 30)

# ENERGY windows must be finite for both solver backends.
add_executable(test_solver_window_finite integration/test_solver_window_finite.f90)
target_link_libraries(test_solver_window_finite PRIVATE 8bandkp_common)
add_test(NAME test_solver_window_finite
    COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_solver_window_finite.sh
        $<TARGET_FILE:test_solver_window_finite>)
set_tests_properties(test_solver_window_finite PROPERTIES LABELS "unit" TIMEOUT 30)

# End-to-end rejection of nonfinite ENERGY windows through TOML.
add_test(NAME test_solver_nonfinite_input
    COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_solver_nonfinite_input.sh
        $<TARGET_FILE:bandStructure>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/qw_alsbw_gasbw_inasw.toml)
set_tests_properties(test_solver_nonfinite_input PROPERTIES LABELS "regression" TIMEOUT 150)

# --- Regression tests ---
# Use shell scripts from tests/integration/ to avoid CMake shell escaping issues

add_test(
    NAME test_compare_output
    COMMAND python3 -m unittest tests.regression.test_compare_output -v
    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
)
set_tests_properties(
    test_compare_output
    PROPERTIES LABELS "unit;regression-meta" TIMEOUT 30
)

add_test(
    NAME test_full_wire_gap_provenance
    COMMAND python3 -m unittest tests.integration.test_full_wire_gap_provenance -v
    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
)
set_tests_properties(test_full_wire_gap_provenance PROPERTIES LABELS "unit;regression-meta" TIMEOUT 30)

# Bulk GaAs band structure
add_test(
    NAME regression_bulk_gaas
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_bulk_bandstructure.sh
        $<TARGET_FILE:bandStructure>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/bulk_gaas_kx.toml
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/data/bulk_gaas_kx
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/compare_output.py
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

# QW AlSbW/GaSbW/InAsW band structure
add_test(
    NAME regression_qw_alsbw_gasbw_inasw
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_qw_bandstructure.sh
        $<TARGET_FILE:bandStructure>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/qw_alsbw_gasbw_inasw.toml
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/data/qw_alsb_gasb_inas
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/compare_output.py
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

add_test(
    NAME regression_qw_character_and_output_dir
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_qw_character_and_output_dir.sh
        $<TARGET_FILE:bandStructure>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/qw_alsbw_gasbw_inasw.toml
        ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_qw_state_character.py
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

add_test(
    NAME regression_qw_absorption_polarization
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_qw_absorption_polarization.sh
        $<TARGET_FILE:opticalProperties>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/qw_gaas_algaas_absorption.toml
        ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_qw_absorption_polarization.py
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

add_test(
    NAME regression_qw_absorption_strained_polarization
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_qw_absorption_polarization.sh
        $<TARGET_FILE:opticalProperties>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/qw_ingaas_algaas_strained_absorption.toml
        ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_qw_absorption_polarization.py
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

add_test(
    NAME regression_scattering_transition_sanity
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_scattering_transition_sanity.sh
        $<TARGET_FILE:bandStructure>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/qw_gaas_algaas_qcse_scattering.toml
        ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_scattering_transition_sanity.py
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

# g-factor CB
add_test(
    NAME regression_gfactor_cb
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_qw_gfactor_route.py
        $<TARGET_FILE:gfactorCalculation>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/gfactor_qw_cb.toml
        CB-leading
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

add_test(
    NAME regression_gfactor_no_optics
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_gfactor_no_optics.sh
        $<TARGET_FILE:gfactorCalculation>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/gfactor_qw_no_optics.toml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

# g-factor Bulk GaAs VB
add_test(
    NAME regression_gfactor_bulk_gaas_vb
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_gfactor_expected_rejection.sh
        $<TARGET_FILE:gfactorCalculation>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/gfactor_bulk_gaas_vb.toml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

# g-factor Bulk GaAsW CB
add_test(
    NAME regression_gfactor_bulk_gaasw_cb
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_gfactor.sh
        $<TARGET_FILE:gfactorCalculation>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/gfactor_bulk_gaasw_cb.toml
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/data/gfactor_bulk_gaasw_cb
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/compare_output.py
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

# g-factor QW VB (AlSbW/GaSbW/InAsW)
add_test(
    NAME regression_gfactor_qw_vb
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_qw_gfactor_route.py
        $<TARGET_FILE:gfactorCalculation>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/gfactor_qw_vb.toml
        VB-leading
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

# Bulk InAs band structure
add_test(
    NAME regression_bulk_inas
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_bulk_bandstructure.sh
        $<TARGET_FILE:bandStructure>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/bulk_inas_kx.toml
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/data/bulk_inas_kx
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/compare_output.py
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

# Landau levels in InAs bulk at B=5T (Zeeman + Peierls)
add_test(
    NAME regression_landau_inas
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_landau_levels.sh
        $<TARGET_FILE:bandStructure>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/landau_InAs.toml
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/data/landau_InAs
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

# Landau mode (confinement=3) bulk regression tests
add_test(
    NAME regression_landau_bulk_gaas
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_landau_bulk.sh
        $<TARGET_FILE:bandStructure>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/landau_bulk_GaAs.toml
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/data/landau_bulk_GaAs
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/compare_output.py
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

add_test(
    NAME regression_landau_bulk_inas
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_landau_bulk.sh
        $<TARGET_FILE:bandStructure>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/landau_bulk_InAs.toml
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/data/landau_bulk_InAs
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/compare_output.py
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

add_test(
    NAME regression_landau_bulk_inas_bsweep
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_landau_bulk.sh
        $<TARGET_FILE:bandStructure>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/landau_bulk_InAs_Bsweep.toml
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/data/landau_bulk_InAs_Bsweep
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/compare_output.py
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

# Landau analytical validation (CB ground state vs E_n = E_C + hbar*omega_c/2)
add_test(
    NAME regression_landau_analytical
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_landau_analytical.py
        $<TARGET_FILE:bandStructure>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/landau_bulk_InAs.toml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    regression_bulk_gaas regression_qw_alsbw_gasbw_inasw
    regression_qw_character_and_output_dir regression_qw_absorption_polarization
    regression_qw_absorption_strained_polarization
    regression_scattering_transition_sanity regression_gfactor_cb
    regression_gfactor_no_optics regression_gfactor_bulk_gaas_vb
    regression_gfactor_bulk_gaasw_cb regression_gfactor_qw_vb
    regression_bulk_inas
    regression_landau_inas regression_landau_bulk_gaas regression_landau_bulk_inas
    regression_landau_bulk_inas_bsweep regression_landau_analytical
    PROPERTIES LABELS "regression"
)

# SC GaAs/AlAs QW self-consistent calculation
add_test(
    NAME regression_sc_gaas_alas_qw
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_sc_loop.sh
        $<TARGET_FILE:bandStructure>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/sc_gaas_alas_qw.toml
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/data/sc_gaas_alas_qw
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/compare_output.py
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    regression_sc_gaas_alas_qw
    PROPERTIES LABELS "regression"
)

# SC InAs/AlSb QW self-consistent (narrow-gap Type-II, Winkler parameters, 77K)
add_test(
    NAME regression_sc_qw_inas_alsb
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_sc_qw_inas_alsb.sh
        $<TARGET_FILE:bandStructure>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/sc_qw_inas_alsb.toml
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/data/sc_qw_inas_alsb
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/compare_output.py
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    regression_sc_qw_inas_alsb
    PROPERTIES LABELS "regression"
)

add_test(
    NAME regression_qw_optical_matrix_selection
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_qw_optical_matrix_selection.sh
        $<TARGET_FILE:gfactorCalculation>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/qw_gaas_algaas_optics_selection.toml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    regression_qw_optical_matrix_selection
    PROPERTIES LABELS "regression"
)

# QW optical properties via opticalProperties executable (commutator-based velocity)
add_test(
    NAME regression_qw_optics_commutator
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_qw_optics_commutator.sh
        $<TARGET_FILE:opticalProperties>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/qw_optics_commutator.toml
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/data/qw_optics_commutator
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/compare_output.py
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    regression_qw_optics_commutator
    PROPERTIES LABELS "regression"
)

# QCSE GaAs/AlGaAs QW without electric field (Harrison benchmark)
add_test(
    NAME regression_qcse_gaas_algaas
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_qcse_no_ef.sh
        $<TARGET_FILE:bandStructure>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/sc_qcse_gaas_algaas.toml
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/data/sc_qcse_gaas_algaas
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/compare_output.py
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

# QCSE GaAs/AlGaAs QW with electric field -70 kV/cm (Stark shift validation)
add_test(
    NAME regression_qcse_gaas_algaas_ef
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_qcse_with_ef.sh
        $<TARGET_FILE:bandStructure>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/sc_qcse_gaas_algaas_ef.toml
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/data/sc_qcse_gaas_algaas_ef
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/compare_output.py
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    regression_qcse_gaas_algaas regression_qcse_gaas_algaas_ef
    PROPERTIES LABELS "regression"
)

# Stark shift verification (compares reference eigenvalues, no simulation)
add_test(
    NAME regression_stark_shift
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_stark_shift.py
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/sc_qcse_gaas_algaas_ef.toml
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/data/sc_qcse_gaas_algaas/eigenvalues.dat
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/data/sc_qcse_gaas_algaas_ef/eigenvalues.dat
)
set_tests_properties(regression_stark_shift PROPERTIES LABELS "regression")

# Build/test metadata contract: catches drift between documented labels and
# the CTest inventory, and verifies BUILD_TESTING remains fail-closed.
add_test(
    NAME test_build_metadata
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_build_metadata.py ${CMAKE_BINARY_DIR}
    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
)
set_tests_properties(test_build_metadata PROPERTIES LABELS "regression-meta" TIMEOUT 180)

add_test(
    NAME test_shell_diagnostics
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_shell_diagnostics.py
    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
)
set_tests_properties(
    test_shell_diagnostics
    PROPERTIES LABELS "unit;regression-meta" TIMEOUT 30
)

add_test(
    NAME test_plotting_helper_reuse
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_plotting_helper_reuse.py
    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
)
set_tests_properties(
    test_plotting_helper_reuse
    PROPERTIES
        LABELS "unit;regression-meta"
        TIMEOUT 30
        ENVIRONMENT "MPLCONFIGDIR=${CMAKE_BINARY_DIR}/mplconfig"
)

# Modulation-doped AlAs/GaAs/AlAs QW self-consistent (charge neutrality mode)
add_test(
    NAME regression_sc_mod_doped_gaas_algaas
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_sc_mod_doped.sh
        $<TARGET_FILE:bandStructure>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/sc_mod_doped_gaas_algaas.toml
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/data/sc_mod_doped_gaas_algaas
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/compare_output.py
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    regression_sc_mod_doped_gaas_algaas
    PROPERTIES LABELS "regression"
)

# Bulk doped GaAs self-consistent (uniform n-type, no barriers)
add_test(
    NAME regression_sc_bulk_gaas_doped
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_sc_bulk_doped.sh
        $<TARGET_FILE:bandStructure>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/sc_bulk_gaas_doped.toml
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/data/sc_bulk_gaas_doped
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/compare_output.py
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    regression_sc_bulk_gaas_doped
    PROPERTIES LABELS "regression"
)

# Wire GaAs rectangular wire k=0 physics regression.  The original broad
# sweep remains at regression/configs/wire_gaas_rectangle.toml with its
# historical data and is intentionally not a normal green CTest.
add_test(
    NAME regression_wire_gaas_rectangle
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_wire_bandstructure.sh
        $<TARGET_FILE:bandStructure>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_gaas_rectangle_k0.toml
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/data/wire_gaas_rectangle_k0
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/compare_output.py
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    regression_wire_gaas_rectangle
    PROPERTIES LABELS "regression"
)

# Wire InAs/GaAs core-shell with strain k=0 physics regression.  The original
# broad sweep remains at regression/configs/wire_inas_gaas_strain.toml with
# its historical data and is intentionally not a normal green CTest.
add_test(
    NAME regression_wire_inas_gaas_core_shell
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_wire_core_shell.sh
        $<TARGET_FILE:bandStructure>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_inas_gaas_strain_k0.toml
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/data/wire_inas_gaas_core_shell_k0
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/compare_output.py
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    regression_wire_inas_gaas_core_shell
    PROPERTIES LABELS "regression"
)

# Wire InSb g-factor (extreme g-factor regime)
add_test(
    NAME regression_wire_insb_gfactor
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_wire_insb_gfactor.sh
        $<TARGET_FILE:gfactorCalculation>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_insb_gfactor.toml
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/data/wire_insb_gfactor
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/compare_output.py
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    regression_wire_insb_gfactor
    PROPERTIES LABELS "regression"
)

add_test(
    NAME regression_wire_optical_selection
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_wire_optical_selection.sh
        $<TARGET_FILE:gfactorCalculation>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_gaas_optical_window.toml
        ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_wire_optical_selection.py
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    regression_wire_optical_selection
    PROPERTIES LABELS "regression"
)

add_test(
    NAME regression_wire_optical_absorption
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_wire_optical_absorption.sh
        $<TARGET_FILE:opticalProperties>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_gaas_optical_absorption.toml
        ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_wire_optical_absorption.py
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    regression_wire_optical_absorption
    PROPERTIES LABELS "regression"
)

add_test(
    NAME regression_wire_parser_optional_sections
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_wire_parser_optional_sections.sh
        $<TARGET_FILE:bandStructure>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_gaas_rectangle.toml
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_inas_gaas_strain.toml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    regression_wire_parser_optional_sections
    PROPERTIES LABELS "regression"
)

add_test(
    NAME regression_wire_dense_sparse_consistency
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_wire_dense_sparse_consistency.sh
        $<TARGET_FILE:bandStructure>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_gaas_dense_sparse_dense.toml
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_gaas_dense_sparse_sparse.toml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    regression_wire_dense_sparse_consistency
    PROPERTIES LABELS "regression"
)

# A3 source/provenance guard: wire block selectors must not intrinsically
# assign allocatable CSR matrices into a local tag-indexed array.
add_test(
    NAME regression_wire_block_selection_copy_free
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/regression/test_wire_block_selection_copy_free.sh
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    regression_wire_block_selection_copy_free
    PROPERTIES LABELS "regression"
)

# Wire consumers must reject an ENERGY result whose returned cardinality is
# not the exact numcb+numvb contract; no consumer may use a positional prefix.
add_test(
    NAME regression_wire_certified_consumers
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_wire_certified_consumers.sh
        $<TARGET_FILE:opticalProperties>
        $<TARGET_FILE:bandStructure>
        $<TARGET_FILE:gfactorCalculation>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_certification_reject_optics.toml
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_certification_reject_sc.toml
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_certification_reject_gfactor.toml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    regression_wire_certified_consumers
    PROPERTIES LABELS "regression" TIMEOUT 300
)

# Short production FEAST gate: one 11^2 grid, three k points, and the three
# approved uniform offsets.  The canonical 11^2/21^2/31^2 preflight is a
# separately timed, one-shot artifact-generation command.
add_test(
    NAME verification_sc_wire_candidate_preflight_short
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/sc_wire_candidate_preflight.py
        --driver $<TARGET_FILE:sc_wire_candidate_preflight>
        --config ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/sc_wire_gaas_certificate.toml
        --grid-sizes 11
        --kpar-points 3
        --workers 1
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    verification_sc_wire_candidate_preflight_short
    PROPERTIES LABELS "verification" TIMEOUT 600
)

# Fast pure-Python contract gate for bootstrap saturation, atomic fragment
# metadata/resume validation, deterministic merge, and post-coverage capacity.
add_test(
    NAME verification_sc_wire_candidate_preflight_contract
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_sc_wire_candidate_preflight.py
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    verification_sc_wire_candidate_preflight_contract
    PROPERTIES LABELS "verification" TIMEOUT 30
)

# Fast runtime guard for the checked-in production preflight.  It validates
# exact grid/k/offset coverage, hashes, maximum-count/capacity calculation,
# and rejects missing or stale evidence without launching FEAST.
add_test(
    NAME verification_sc_wire_candidate_preflight_record
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/sc_wire_candidate_preflight.py
        --driver $<TARGET_FILE:sc_wire_candidate_preflight>
        --config ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/sc_wire_gaas_certificate.toml
        --grid-sizes 11 21 31
        --kpar-points 41
        --fragment-dir ${CMAKE_CURRENT_SOURCE_DIR}/regression/data/wire_sp_candidate_preflight_v2.fragments
        --validate-record ${CMAKE_CURRENT_SOURCE_DIR}/regression/data/wire_sp_candidate_preflight_v2.json
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    verification_sc_wire_candidate_preflight_record
    PROPERTIES LABELS "verification" TIMEOUT 30
)

# Interior-box k=0 regression with the historical hexagon setting. The
# fixture has no cut cells. The historical sweep remains in the archive.
add_test(
    NAME regression_wire_gaas_hexagon
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_wire_hexagon.sh
        $<TARGET_FILE:bandStructure>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_gaas_hexagon_interior_k0.toml
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/data/wire_gaas_hexagon_interior_k0/eigenvalues.txt
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/compare_output.py
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    regression_wire_gaas_hexagon
    PROPERTIES LABELS "regression"
)

# SC wire convergence
add_test(
    NAME regression_sc_wire_gaas
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_sc_wire.sh
        $<TARGET_FILE:bandStructure>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/sc_wire_gaas.toml
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/data/sc_wire_gaas
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/compare_output.py
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    regression_sc_wire_gaas
    PROPERTIES LABELS "regression"
)

# Topological analysis QHE (Chern number via QWZ model)
add_test(
    NAME regression_topology_qhe
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_topology_qhe.sh
        $<TARGET_FILE:topologicalAnalysis>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/topology_qhe_qwz.toml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    regression_topology_qhe
    PROPERTIES LABELS "regression"
)

# QWZ Chern number regression (three u values: -0.8, 0.5, 2.5)
add_test(
    NAME regression_topology_qwz_chern
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_chern_qwz.sh
        $<TARGET_FILE:topologicalAnalysis>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/topology_qwz_chern_u-0.8.toml
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/topology_qwz_chern_u0.5.toml
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/topology_qwz_chern_u2.5.toml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    regression_topology_qwz_chern
    PROPERTIES LABELS "regression"
)

# BHZ Z2 invariant regression (trivial d=58A and topological d=70A)
add_test(
    NAME regression_topology_bhz_z2
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_bhz_z2.sh
        $<TARGET_FILE:topologicalAnalysis>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/topology_bhz_z2_trivial.toml
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/topology_bhz_z2_topological.toml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    regression_topology_bhz_z2
    PROPERTIES LABELS "regression"
)

# QW Fu-Kane parity Z2 regression
add_test(
    NAME regression_topology_qw_fukane_z2
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_qw_fukane_z2.sh
        $<TARGET_FILE:topologicalAnalysis>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/topology_qw_fukane.toml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    regression_topology_qw_fukane_z2
    PROPERTIES LABELS "regression"
)

# QWZ conductance regression
add_test(
    NAME regression_topology_conductance_qwz
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_topology_conductance_qwz.sh
        $<TARGET_FILE:topologicalAnalysis>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/topology_conductance_qwz.toml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    regression_topology_conductance_qwz
    PROPERTIES LABELS "regression"
)

# Topological spectral mode regressions
add_test(
    NAME regression_topology_spectral_bulk
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_topology_spectral.sh
        $<TARGET_FILE:topologicalAnalysis>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/topology_spectral_bulk.toml
        1
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

add_test(
    NAME regression_topology_spectral_qw
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_topology_spectral.sh
        $<TARGET_FILE:topologicalAnalysis>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/topology_spectral_qw.toml
        1
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

add_test(
    NAME regression_topology_spectral_wire
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_topology_spectral.sh
        $<TARGET_FILE:topologicalAnalysis>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/topology_spectral_wire.toml
        1
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

add_test(
    NAME test_unknown_material_rejected
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_unknown_material_rejected.sh
        $<TARGET_FILE:topologicalAnalysis>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/topology_spectral_wire.toml
)
set_tests_properties(test_unknown_material_rejected PROPERTIES LABELS "regression" TIMEOUT 30)

set_tests_properties(
    regression_topology_spectral_bulk regression_topology_spectral_qw
    regression_topology_spectral_wire
    PROPERTIES LABELS "regression"
)

# Validate BdG LDOS, A(k,E) and Nambu-resolved LDOS artifacts.
# A valid spectrum alone cannot establish a Majorana certificate.
add_test(
    NAME regression_bdq_spectral_wire
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_bdg_spectral.sh
        $<TARGET_FILE:topologicalAnalysis>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/topology_bdq_spectral_wire.toml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
add_test(
    NAME regression_bdq_spectral_wire_inasw
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_bdg_spectral.py
        $<TARGET_FILE:topologicalAnalysis>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/topology_bdq_spectral_wire_inasw.toml
        --artifacts-only
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(
    regression_bdq_spectral_wire regression_bdq_spectral_wire_inasw
    PROPERTIES LABELS "regression" TIMEOUT 600
)

# Fail-closed status test uses synthetic files; no physical simulation.
add_test(NAME test_bdg_spectral_status
    COMMAND python3 -m unittest tests.integration.test_bdg_spectral_status -v
    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
set_tests_properties(test_bdg_spectral_status PROPERTIES LABELS "unit" TIMEOUT 30)

# Topological BdG spectral evidence is a registered verifier, not merely a
# documented companion.  The coverage matrix links its three annotations to
# this CTest entry through the direct Python command.
add_test(
    NAME verification_bdg_spectral_topological
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_bdg_spectral_topological.py
        $<TARGET_FILE:topologicalAnalysis>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_inas_gaas_bdg_topological.toml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(
    verification_bdg_spectral_topological
    PROPERTIES LABELS "verification" TIMEOUT 1800
)

# Wire BdG strain-omission regression (#04):
# Asserts the wire BdG spectrum SHIFTS when [strain] is applied. Before #04
# the wire BdG driver skipped compute_strain, so strained/unstrained runs
# were identical (the latent physics defect). Physically they must differ.
add_test(
    NAME regression_wire_bdg_strain_shift
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_wire_bdg_strain_shift.sh
        $<TARGET_FILE:topologicalAnalysis>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_inas_gaas_strain_bdg.toml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(
    regression_wire_bdg_strain_shift
    PROPERTIES LABELS "regression;strain-validation" TIMEOUT 900
)

# U8: wire BdG all-zero fix regression. mu at the conduction subband edge
# (0.6601 eV, core/shell wire) + transverse B_vec=[Bx,0,0] gives the
# topological open->close->reopen (B_crit~2.8T). Also asserts the auto-window
# fallback is NOT used on the BdG path (U8 removes it).
add_test(
    NAME regression_wire_bdg_topological
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_wire_bdg_topological.sh
        $<TARGET_FILE:topologicalAnalysis>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_inas_gaas_bdg_topological.toml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(
    regression_wire_bdg_topological
    PROPERTIES LABELS "regression;strain-validation" TIMEOUT 900
)

# Manual full-spectrum check of the 5 x 2 fixed-kz and four-slice fixtures.
add_executable(wire_bdg_gap_reference EXCLUDE_FROM_ALL regression/wire_bdg_gap_reference.f90)
target_link_libraries(wire_bdg_gap_reference PRIVATE 8bandkp_common)

add_test(
    NAME regression_wire_bdg_topological_2d
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/regression/test_wire_bdg_topological_2d.sh
        $<TARGET_FILE:topologicalAnalysis>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_inas_gaas_bdg_topological_2d.toml
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/data/wire_inas_gaas_bdg_topological_2d_phase.dat
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(
    regression_wire_bdg_topological_2d
    PROPERTIES LABELS "regression" TIMEOUT 900
)

# U13 T3: Bloch-periodic dispatch regression guard. Asserts the
# fixed-kz default path (nk_par absent) and the explicit nk_par=1
# knob produce byte-identical outputs from committed equivalent fixtures.
# Fails if the dispatch silently diverges.
add_test(
    NAME regression_bdg_u13_nk_par_equiv
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/regression/test_bdg_u13_nk_par_equiv.sh
        $<TARGET_FILE:topologicalAnalysis>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_inas_gaas_bdg_topological_2d_equiv_absent.toml
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_inas_gaas_bdg_topological_2d_nk1.toml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(
    regression_bdg_u13_nk_par_equiv
    PROPERTIES LABELS "regression" TIMEOUT 900
)

# U13 T3: nk_par > 1 smoke. Verifies the new dispatch branch (Bloch
# stack + T2 strict seam) executes end-to-end without error on a
# committed nk_par=4 smoke fixture.
add_test(
    NAME regression_bdg_u13_nk_par_sweep
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/regression/test_bdg_u13_nk_par_sweep.sh
        $<TARGET_FILE:topologicalAnalysis>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_inas_gaas_bdg_topological_2d_nk4_smoke.toml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(
    regression_bdg_u13_nk_par_sweep
    PROPERTIES LABELS "regression" TIMEOUT 900
)

# U10 T1b: smoke test for the per-B min-|Pf| proxy producer
# (write_wire_slim_pfaffian_witness in src/io/outputFunctions.f90). Drives
# the wire_bdg 2D sweep and asserts output/wire_slim_pfaffian_witness.dat
# exists with nB data rows in the lecture 13 acceptance-gate regex format
# (B=<val> <space> |Pf|=<val>). Full non-flat assertion is T4.
add_test(
    NAME regression_wire_slim_pfaffian_witness
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_wire_slim_pfaffian_witness.sh
        $<TARGET_FILE:topologicalAnalysis>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_inas_gaas_bdg_topological_2d.toml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(
    regression_wire_slim_pfaffian_witness
    PROPERTIES LABELS "regression" TIMEOUT 900
)

# U10 T2: smoke test for the new sibling fixture
# wire_inas_gaas_bdg_topological_phase.toml (config-driven writer path).
# Asserts output/z2_phase_diagram_phase.dat and
# output/wire_slim_pfaffian_witness_phase.dat are present, both files
# well-formed (witness matches lecture 13 regex; phase diagram has
# (B, mu, z2, gap) rows). Non-flat colormap assertion is T4.
add_test(
    NAME regression_wire_bdg_topological_phase
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_wire_bdg_topological_phase.sh
        $<TARGET_FILE:topologicalAnalysis>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_inas_gaas_bdg_topological_phase.toml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(
    regression_wire_bdg_topological_phase
    PROPERTIES LABELS "regression" TIMEOUT 900
)

# A.1 [TDD-red]: slim Pfaffian witness projects onto conduction bands,
# not band-1 sites. Pins the row-index bug at
# src/physics/topological_analysis.f90:1722, :1827 (idx=[7,8,...] reads
# band-1 rows for band-major wire H0). Fails until A.2 lands the
# multi-site band-major scan fix.
add_test(
    NAME regression_slim_pfaffian_witness_projection
    COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_slim_pfaffian_witness_projection.sh
    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
)
set_tests_properties(
    regression_slim_pfaffian_witness_projection
    PROPERTIES LABELS "regression" TIMEOUT 60
)

# Issue 05 / Unit U7: dense-QW BdG rung end-to-end certification.
# Drives a B-sweep on the dense 16N x 16N BdG QW Hamiltonian and asserts
# the canonical class-D open->close->reopen pattern at B_crit (covers AE2
# + AE4). Uses the existing run_bdg_qw executable path + Issue 00's
# evaluator output (min_gap); the pure-function Pfaffian and
# polarization seams are consumed by Issue 01 / 04 pFUnit tests and by
# Issue 07's slim Pfaffian witness.
add_test(
    NAME regression_dense_qw_bdg_rung
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_dense_qw_bdg_rung.sh
        $<TARGET_FILE:topologicalAnalysis>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/topology_dense_qw_bdg.toml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(
    regression_dense_qw_bdg_rung
    PROPERTIES LABELS "regression" TIMEOUT 900
)

# Separate from the fixed 0–4 T regression. No phase certification.
add_test(
    NAME regression_dense_qw_zeeman_scale
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_dense_qw_zeeman_scale.py
        $<TARGET_FILE:topologicalAnalysis>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/topology_dense_qw_bdg.toml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(regression_dense_qw_zeeman_scale PROPERTIES LABELS "regression" TIMEOUT 120)

add_test(
    NAME regression_qw_field_splitting
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_qw_field_splitting.py
        $<TARGET_FILE:topologicalAnalysis>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/topology_dense_qw_bdg.toml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(regression_qw_field_splitting PROPERTIES LABELS "regression" TIMEOUT 120)

# Topological sweep mode regressions
add_test(
    NAME regression_topology_sweep_bhz
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_topology_sweep.sh
        $<TARGET_FILE:topologicalAnalysis>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/topology_sweep_bhz.toml
        bhz_analytic
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

# Issue 08 / Unit U12: Lecture 13 acceptance gate. Runs the 5-section
# lecture script + asserts 4-witness B_crit agreement + asserts the
# false-PASS line is gone + asserts the Issue 07 regression is green.
# Regression lock against the all-zero B_crit false-PASS failure mode
# (per docs/solutions/patterns/2026-06-27-lecture-table-simulation-extracted.md).
add_test(
    NAME lecture_13_acceptance_gate
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_lecture_13_acceptance_gate.sh
        ${CMAKE_BINARY_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(
    lecture_13_acceptance_gate
    PROPERTIES LABELS "regression;acceptance-gate" TIMEOUT 1200
)

# Lecture 05 certificate consumer: reject uncertified fixtures before plots.
add_test(
    NAME lecture_05_certification_gate
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_lecture_05_certification_gate.py
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(
    lecture_05_certification_gate
    PROPERTIES LABELS "regression;acceptance-gate" TIMEOUT 30
)

add_test(
    NAME lecture_foundational_evidence_audit
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_foundational_lecture_evidence.py
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(
    lecture_foundational_evidence_audit
    PROPERTIES LABELS "regression;acceptance-gate" TIMEOUT 30
)

add_test(
    NAME lecture_applied_evidence_audit
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_applied_lecture_evidence.py
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(
    lecture_applied_evidence_audit
    PROPERTIES LABELS "regression;acceptance-gate" TIMEOUT 30
)

add_test(
    NAME regression_topology_sweep_qw
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_topology_sweep.sh
        $<TARGET_FILE:topologicalAnalysis>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/topology_sweep_qw.toml
        qw_fukane
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    regression_topology_sweep_bhz regression_topology_sweep_qw
    PROPERTIES LABELS "regression"
)

# Rashba wire gap at Bx=6 T (mu=637.928 meV, Delta=0.2 meV)
add_test(
    NAME regression_topology_rashba_phase
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_rashba_phase_boundary.sh
        $<TARGET_FILE:topologicalAnalysis>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/topology_rashba_phase.toml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    regression_topology_rashba_phase
    PROPERTIES LABELS "regression"
)

add_test(
    NAME regression_rashba_detuning
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_rashba_detuning.py
        $<TARGET_FILE:topologicalAnalysis>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/topology_rashba_phase.toml
)
set_tests_properties(regression_rashba_detuning PROPERTIES
    LABELS "regression" TIMEOUT 630 PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=4;MKL_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1"
)

# --- 8-Band Verification Ladder (4 rungs) ---
# Rung 1: Bulk k=0 structural validation (R1-R5)
add_test(
    NAME verification_rung1_bulk_k0
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_8band_rung1_bulk_k0.py
        ${CMAKE_BINARY_DIR}
        ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

# Required verification evidence must fail closed when executables, configs,
# or observable output are absent.
add_test(
    NAME verification_required_evidence_fail_closed
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_required_evidence_fail_closed.py
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(
    verification_required_evidence_fail_closed
    PROPERTIES LABELS "verification" TIMEOUT 60
)

# Rung 2: Bulk dispersion effective mass validation (R6-R9)
add_test(
    NAME verification_rung2_dispersion
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_8band_rung2_dispersion.py
        ${CMAKE_BINARY_DIR}
        ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

# Rung 3: QW subband energy validation (R10, R12, R13)
add_test(
    NAME verification_rung3_qw
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_8band_rung3_qw.py
        ${CMAKE_BINARY_DIR}
        ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

# Rung 4: Wire internal consistency validation (R14-R16)
add_test(
    NAME verification_rung4_wire
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_8band_rung4_wire.py
        ${CMAKE_BINARY_DIR}
        ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

# Rung 7: g-factor validation vs Roth formula (R7.1, R7.2)
add_test(
    NAME verification_rung7_gfactor
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_8band_rung7_gfactor.py
        ${CMAKE_BINARY_DIR}
        ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

# Rung 8: Optical observables validation (R8.1, R8.2, R8.3)
add_test(
    NAME verification_rung8_optical
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_8band_rung8_optical.py
        ${CMAKE_BINARY_DIR}
        ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

# The independent ticket-01 oracle is run once by the certificate verifier;
# this short parser/contract test remains independently registered below.
add_test(
    NAME verification_qw_optics_oracle_contract
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_qw_optics_oracle.py
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(
    verification_qw_optics_oracle_contract
    PROPERTIES LABELS "verification" TIMEOUT 120
               ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1"
)

# Bounded contract checks for the independent wire Schrödinger–Poisson oracle.
# The full canonical SciPy certificate remains an explicit long-running action.
add_test(
    NAME verification_wire_sp_oracle_contract
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_wire_sp_oracle.py
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(
    verification_wire_sp_oracle_contract
    PROPERTIES LABELS "verification" TIMEOUT 120
               ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1"
)

# Fast schema/refinement/oracle-metric contract checks for the direct wire
# Schrödinger--Poisson certificate.  The production certificate below is an
# explicit long-running action because it executes six canonical bandStructure
# runs (DENSE and FEAST at 11²/21²/31²).
add_test(
    NAME verification_wire_sp_certificate_contract
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_wire_sp_certificate.py
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(
    verification_wire_sp_certificate_contract
    PROPERTIES LABELS "verification" TIMEOUT 120
               ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1"
)

# Bounded regression for the certificate-local threaded DENSE ENERGY kz route.
# It runs the checked-in 11² fixture with serial and threaded MKL policies and
# compares the complete ordered spectrum and signed-k identity mapping.  The
# test is meaningful only for the supported gnu_thread MKL build.
if(MKL_THREADING STREQUAL "gnu_thread")
    add_test(
        NAME verification_wire_sp_certificate_parallel
        COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_wire_sp_certificate_parallel.py
            --executable ${CMAKE_BINARY_DIR}/src/bandStructure
            --source-dir ${CMAKE_SOURCE_DIR}
        WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
    )
    set_tests_properties(
        verification_wire_sp_certificate_parallel
        PROPERTIES LABELS "verification" TIMEOUT 600
                   ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1"
    )
endif()

add_test(
    NAME verification_wire_sp_certificate
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_wire_sp_certificate.py
        ${CMAKE_BINARY_DIR} ${CMAKE_SOURCE_DIR}
        --summary ${CMAKE_BINARY_DIR}/wire_sp_certificate.json
        --artifact-dir ${CMAKE_BINARY_DIR}/wire_sp_certificate_artifacts
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(
    verification_wire_sp_certificate
    PROPERTIES LABELS "verification" TIMEOUT 43200
               ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1"
)

# Finite-kx QW optical certificate: direct opticalProperties DENSE/FEAST
# artifacts, independent ticket-01 oracle, quadrature, selection-rule, and
# complete-state TRK support gates.
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    add_test(
        NAME test_optical_certificate_guard_bounds
        COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_optical_guard_bounds.py
            ${CMAKE_Fortran_COMPILER} ${CMAKE_SOURCE_DIR} ${CMAKE_BINARY_DIR}
    )
    set_tests_properties(test_optical_certificate_guard_bounds PROPERTIES LABELS "regression" TIMEOUT 30)
    add_test(
        NAME bdg_direct_saturation_guard
        COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_bdg_direct_saturation_guard.py
            ${CMAKE_Fortran_COMPILER} ${CMAKE_SOURCE_DIR}
    )
    set_tests_properties(bdg_direct_saturation_guard PROPERTIES LABELS "integration;bdg" TIMEOUT 30)
endif()

add_test(
    NAME verification_qw_optical_certificate_contract
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_optical_certificate_contract.py
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(
    verification_qw_optical_certificate_contract
    PROPERTIES LABELS "verification" TIMEOUT 120
               ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1"
)

add_test(
    NAME verification_qw_optical_certificate
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_qw_optical_certificate.py
        ${CMAKE_BINARY_DIR} ${CMAKE_SOURCE_DIR}
        --evidence ${CMAKE_BINARY_DIR}/qw_optical_certificate.json
        --artifact-dir ${CMAKE_BINARY_DIR}/qw_optical_certificate_artifacts
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(
    verification_qw_optical_certificate
    PROPERTIES LABELS "verification" TIMEOUT 3600
               ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;QW_OPTICS_THREADS=2;QW_OPTICS_ORACLE_JOBS=2"
)

set_tests_properties(
    verification_rung1_bulk_k0 verification_rung2_dispersion
    verification_rung3_qw verification_rung4_wire
    verification_rung7_gfactor verification_rung8_optical
    PROPERTIES LABELS "verification"
)

# Bulk g-factor certification: Roth rows, strained VB, and unstrained HH/LH rejection.
add_test(
    NAME verification_bulk_gfactor_certification
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_bulk_gfactor_certification.py
        ${CMAKE_BINARY_DIR}
        ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(
    verification_bulk_gfactor_certification
    PROPERTIES LABELS "verification" TIMEOUT 1200
)

# Wire g-factor certification: 7x7 FD mesh GaAs wire, full-spectrum certified seam.
# Exercises select_certified_wire_gfactor_target on a geometry where the Kramers
# partner is smeared across the (nx*ny)-fold near-degenerate manifold.
add_test(
    NAME verification_wire_gfactor_certification
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_wire_gfactor_certification.py
        ${CMAKE_BINARY_DIR}
        ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(
    verification_wire_gfactor_certification
    PROPERTIES LABELS "verification" TIMEOUT 1200
)

# Finite-kz wire dispersion identity diagnostics and expected g-factor rejection.
add_test(
    NAME verification_wire_kz_diagnostic
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_wire_kz_diagnostic.py
        ${CMAKE_BINARY_DIR}
        ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(
    verification_wire_kz_diagnostic
    PROPERTIES LABELS "verification" TIMEOUT 1200
)

# Cross-geometry g-factor certification matrix: aggregates bulk/QW/wire cert
# rows into a single evidence file (output/cross_geometry_cert_matrix.{dat,json})
# with the schema-validated `certified`/`expected-rejection`/`benchmark-only`
# labels, optional convergence sweep, and provenance fields for every row.
add_test(
    NAME verification_cross_geometry_certification_matrix
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_cross_geometry_gfactor_matrix.py
        ${CMAKE_BINARY_DIR}
        ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(
    verification_cross_geometry_certification_matrix
    PROPERTIES LABELS "verification" TIMEOUT 1200
)

# Direct finite-field r×v oracle versus the certified Löwdin response.
add_test(
    NAME verification_gfactor_field_oracle
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_gfactor_field_oracle.py
        ${CMAKE_BINARY_DIR}
        ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(
    verification_gfactor_field_oracle
    PROPERTIES LABELS "verification" TIMEOUT 1200
)

# Complete-spectrum wire backend parity: the FEAST window must expose the
add_test(NAME verification_wire_gfactor_refinement
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_wire_gfactor_refinement.py
        ${CMAKE_BINARY_DIR} ${CMAKE_SOURCE_DIR})
set_tests_properties(verification_wire_gfactor_refinement PROPERTIES
    LABELS "verification;convergence" TIMEOUT 180 RUN_SERIAL TRUE)

# Complete-spectrum wire backend parity: the FEAST window must expose the
# same Lowdin complement as DENSE before the g-tensor can be compared.
add_test(
    NAME verification_wire_gfactor_dense_feast
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_wire_gfactor_dense_feast.py
        ${CMAKE_BINARY_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(
    verification_wire_gfactor_dense_feast
    PROPERTIES LABELS "verification" TIMEOUT 1200
)

# OpenMP-safe Löwdin accumulation: identical tensor at one and four threads.
add_test(
    NAME verification_gfactor_thread_determinism
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_gfactor_thread_determinism.py
        $<TARGET_FILE:gfactorCalculation>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/gfactor_qw_gaas_algaas_20nm.toml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(
    verification_gfactor_thread_determinism
    PROPERTIES LABELS "verification" TIMEOUT 900
)

# Explicit bulk DENSE FULL/INDEX/ENERGY paths and hard narrow-window failure.
add_test(
    NAME verification_bulk_solver_modes
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_bulk_solver_modes.py
        ${CMAKE_BINARY_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(
    verification_bulk_solver_modes
    PROPERTIES LABELS "verification" TIMEOUT 120
)

# Ticket 07: explicit QW DENSE FULL/INDEX/ENERGY paths must emit the same
# certified global gap window at every k-point.
add_test(
    NAME verification_qw_dense_modes
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_qw_dense_modes.py
        ${CMAKE_BINARY_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(
    verification_qw_dense_modes
    PROPERTIES LABELS "verification" TIMEOUT 240
)

# --- Strain Verification (Rungs 5-6) ---
add_test(
    NAME verification_rung5_strain_bulk
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_strain_rung5_bulk.py
        ${CMAKE_BINARY_DIR} ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

add_test(
    NAME verification_rung6_strain_qw
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_strain_rung6_qw.py
        ${CMAKE_BINARY_DIR} ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    verification_rung5_strain_bulk verification_rung6_strain_qw
    PROPERTIES LABELS "verification" TIMEOUT 600
)

# --- Solver Smart Defaults Verification ---
add_test(
    NAME verification_solver_defaults
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_solver_defaults.py
        ${CMAKE_BINARY_DIR} ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    verification_solver_defaults
    PROPERTIES LABELS "verification" TIMEOUT 600
)

# --- QW Dense vs Sparse (FEAST) Solver Agreement ---
add_test(
    NAME verification_qw_sparse_solver
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_qw_sparse_solver.py
        ${CMAKE_BINARY_DIR} ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    verification_qw_sparse_solver
    PROPERTIES LABELS "verification" TIMEOUT 600
)

# --- Dense vs Sparse eigenvalue agreement across all geometries ---
# Extends the dense-vs-sparse rung to bulk/QW/wire/Landau. QW and wire
# are the genuine dense-vs-FEAST cross-check; bulk and Landau verify
# mode-dispatch consistency (FEAST invalid for 8x8 bulk; Landau FEAST
# enablement is issue #10).
add_test(
    NAME verification_dense_sparse_all_geometries
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_dense_sparse_all_geometries.py
        ${CMAKE_BINARY_DIR} ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    verification_dense_sparse_all_geometries
    PROPERTIES LABELS "verification" TIMEOUT 600
)

# Ticket 10: executable exact-cardinality/provenance certification matrix
# across the documented bulk, QW, and wire dispatch cells.
add_test(
    NAME verification_diagonalization_certification
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_diagonalization_certification.py
        ${CMAKE_BINARY_DIR} ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    verification_diagonalization_certification
    PROPERTIES LABELS "verification" TIMEOUT 1200
)

# --- QW dispersion-aware energy-window envelope (issue #03) ---
# A wide-k QW FEAST sweep with AUTO window (emin = emax = 0). The envelope
# authority (apply_solver_window) unions the Gershgorin bounds at the sweep
# endpoints (k = 0 and k = k_max) into ONE stable window; asserts FEAST
# delivers the requested eigenvalue count at every k-point, including the
# dispersion extremum. At HEAD (pre-#03) the envelope block was unreachable
# and the sweep fell through to the type-default [-1, +1] window, which
# under-delivered at k_max.
add_test(
    NAME verification_qw_window_envelope
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_qw_window_envelope.py
        ${CMAKE_BINARY_DIR} ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    verification_qw_window_envelope
    PROPERTIES LABELS "verification" TIMEOUT 300
)

# --- QW g-factor FEAST-enable regression (issue #08) ---
# Runs the gfactorCalculation executable on the SAME GaSbW/InAsW/AlSbW QW
# twice - method=DENSE+FULL and method=FEAST+ENERGY (AUTO window) - and
# asserts (1) the g-factor tensor matches within 1e-6 relative and (2)
# BOTH backends return the FULL 8N spectrum (8*fd_step eigenfunctions).
# Before #08 the QW+FEAST combo was rejected by a stopgap guard; this test
# gates the removal of that guard. A truncated FEAST spectrum would move
# the Lowdin g-factor, so the agreement check catches silent truncation.
add_test(
    NAME verification_qw_gfactor_dense_feast
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_qw_gfactor_dense_feast.py
        ${CMAKE_BINARY_DIR} ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    verification_qw_gfactor_dense_feast
    PROPERTIES LABELS "verification" TIMEOUT 600
)

# --- QW optics FEAST-enable regression (issue #09) ---
# Runs the opticalProperties executable on the SAME Al30Ga70As/GaAs QW
# twice - method=DENSE (AUTO->DENSE+INDEX, the golden default) and
# method=FEAST+ENERGY (AUTO sweep-envelope window) - and asserts (1) the
# FEAST path is actually taken (dispatch gate: a FEAST/envelope
# diagnostic appears in stdout; at HEAD method=FEAST was silently
# overridden to DENSE) and (2) the output spectra (absorption_TE/TM,
# gain_TE/TM, spontaneous_TE/TM, ISBT - whichever the config enables)
# match within 1e-6 relative. Divergent optics would mean the FEAST
# window truncated the spectrum or the band indexing shifted between
# INDEX and ENERGY mode.
add_test(
    NAME verification_qw_optics_dense_feast
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_qw_optics_dense_feast.py
        ${CMAKE_BINARY_DIR} ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    verification_qw_optics_dense_feast
    PROPERTIES LABELS "verification" TIMEOUT 600
)

add_test(NAME optical_spectrum_contract
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_optical_spectrum_contract.py)
set_tests_properties(optical_spectrum_contract PROPERTIES LABELS "verification;optics" TIMEOUT 15)

add_test(NAME optical_density_resolution
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_optical_density_resolution.py ${CMAKE_BINARY_DIR})
set_tests_properties(optical_density_resolution PROPERTIES LABELS "verification;optics" TIMEOUT 40)

add_executable(optical_population_guard_driver integration/optical_population_guard_driver.f90)
target_link_libraries(optical_population_guard_driver PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)
set_target_properties(optical_population_guard_driver PROPERTIES
    Fortran_MODULE_DIRECTORY ${CMAKE_Fortran_MODULE_DIRECTORY})
add_test(NAME optical_population_guards
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_optical_population_guards.py $<TARGET_FILE:optical_population_guard_driver>)
set_tests_properties(optical_population_guards PROPERTIES LABELS "verification;optics" TIMEOUT 20)

add_test(NAME qw_gain_population_contract
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_qw_gain_population_contract.py)
set_tests_properties(qw_gain_population_contract PROPERTIES LABELS "verification;optics" TIMEOUT 15)

# --- QW band-structure FEAST-enable regression (review #4) ---
# Runs bandStructure on the SAME AlGaAs/GaAs QW twice - method=DENSE
# (AUTO->DENSE+INDEX, the golden default) and method=FEAST+ENERGY (AUTO
# sweep-envelope window) - and asserts the gap-straddling eigenvalue bands
# agree within tolerance. Pre-#4 the QW FEAST CSR path returned the deepest
# valence bands (lowest-M copy); this locks the corrected [il,iuu] slice.
add_test(
    NAME verification_qw_bandstructure_dense_feast
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_qw_bandstructure_dense_feast.sh
        ${CMAKE_BINARY_DIR} ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(
    verification_qw_bandstructure_dense_feast
    PROPERTIES LABELS "verification" TIMEOUT 600
)

# --- Landau FEAST-enable regression (issue #10) ---
# Runs the bandStructure executable on the SAME InAs Landau config twice -
# method=DENSE (AUTO->DENSE+INDEX, the golden default) and method=FEAST+ENERGY
# (AUTO sweep-envelope window) - and asserts (1) the FEAST path is actually
# taken (dispatch gate: a FEAST/envelope diagnostic appears in stdout; at HEAD
# method=FEAST hit a broken result-handling path that assumed INDEX sizing)
# and (2) the eigenvalues.dat output matches within 1e-6 relative. Divergent
# eigenvalues would mean the FEAST window truncated the spectrum, the
# result-handling extracted the wrong slice, or the band indexing shifted
# between INDEX and ENERGY mode. The config is the golden landau_InAs.toml
# shape (InAs, nx=100, Bz=5T, ky-sweep nsteps=10) - a genuine in-plane
# k-dispersion sweep at FIXED B (the B-sweep fan diagram is a separate
# application-layer block, untouched by issue #10 per ADR 0003).
add_test(
    NAME verification_landau_dense_feast
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_landau_dense_feast.py
        ${CMAKE_BINARY_DIR} ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    verification_landau_dense_feast
    PROPERTIES LABELS "verification" TIMEOUT 600
)

# --- Wire Strain Validation ---
add_test(
    NAME strain_validation_wire
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_strain_wire_profile.py
        ${CMAKE_BINARY_DIR} ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    strain_validation_wire
    PROPERTIES LABELS "strain-validation" TIMEOUT 600
)

add_test(
    NAME strain_validation_periodic_eigenstrain
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_periodic_eigenstrain_certificate.py
        ${CMAKE_BINARY_DIR} ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
)
set_tests_properties(
    strain_validation_periodic_eigenstrain
    PROPERTIES LABELS "strain-validation" TIMEOUT 300
)

# Publication gate for the strain/SP handoff matrix. The matrix is a metadata
# contract; the executable physics gates remain the tests above.
add_test(
    NAME strain_validation_evidence_matrix
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_strain_evidence_matrix.py
    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
)
set_tests_properties(
    strain_validation_evidence_matrix
    PROPERTIES LABELS "strain-validation" TIMEOUT 60
)

# Downstream strain/SP intake and lecture-publication boundary. This is a
# metadata/coverage gate: it must fail closed when profiles, state identity,
# eigenpair quality, or rebuilt route-specific velocity operators are absent.
add_test(
    NAME strain_validation_downstream_handoff
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_strain_sp_handoff.py
    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
)
set_tests_properties(
    strain_validation_downstream_handoff
    PROPERTIES LABELS "strain-validation;convergence" TIMEOUT 60
)

# Combined strain+SP U/S/P/C final publication artifact.  The verifier owns
# the matched controls and publishes either a promotion or a measured
# expected_rejection; this CTest entry validates the committed payload only.
add_test(
    NAME strain_validation_combined_candidate
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_combined_strain_sp_candidate.py
        ${CMAKE_BINARY_DIR} ${CMAKE_SOURCE_DIR} --validate-only
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(
    strain_validation_combined_candidate
    PROPERTIES LABELS "strain-validation;verification" TIMEOUT 60
)

add_test(
    NAME strain_validation_combined_candidate_contract
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_combined_strain_sp_candidate.py
    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
)
set_tests_properties(
    strain_validation_combined_candidate_contract
    PROPERTIES LABELS "strain-validation" TIMEOUT 60
)

add_test(
    NAME strain_validation_combined_candidate_publisher_smoke
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_combined_strain_sp_candidate.py
        --publisher-smoke
    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
)
set_tests_properties(
    strain_validation_combined_candidate_publisher_smoke
    PROPERTIES LABELS "strain-validation;verification" TIMEOUT 60
)

# Wire strain quantitative validation (wide-core InAs/GaAs vs Bir-Pikus analytical)
add_test(
    NAME strain_validation_wire_quantitative
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_strain_wire_quantitative.py
        ${CMAKE_BINARY_DIR} ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    strain_validation_wire_quantitative
    PROPERTIES LABELS "strain-validation;verification" TIMEOUT 600
)

# --- Standard-Star Benchmarks (S1-S7) ---
# Physics validation against published literature observables.
# Each test runs the Fortran executables and compares against analytical
# predictions or regression reference values.

add_test(
    NAME star_s1_gaas_bulk
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_star_gaas_bulk.py
        ${CMAKE_BINARY_DIR} ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

add_test(
    NAME star_s2_inas_bulk
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_star_inas_bulk.py
        ${CMAKE_BINARY_DIR} ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

add_test(
    NAME star_s3_insb_bulk
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_star_insb_bulk.py
        ${CMAKE_BINARY_DIR} ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

add_test(
    NAME star_s4_gaas_algaas_qw
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_star_gaas_algaas_qw.py
        ${CMAKE_BINARY_DIR} ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

add_test(
    NAME star_s5_inas_gasb_qw
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_star_inas_gasb_qw.py
        ${CMAKE_BINARY_DIR} ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

add_test(
    NAME star_s6_inas_gaas_strained_qw
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_star_inas_gaas_qw.py
        ${CMAKE_BINARY_DIR} ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

add_test(
    NAME star_s7_inas_wire
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_star_inas_wire.py
        ${CMAKE_BINARY_DIR} ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    star_s1_gaas_bulk star_s2_inas_bulk star_s3_insb_bulk
    star_s4_gaas_algaas_qw star_s5_inas_gasb_qw
    star_s6_inas_gaas_strained_qw star_s7_inas_wire
    PROPERTIES LABELS "standard-star;verification"
              TIMEOUT 600
)

# --- Phase 21: Publishable Validation Benchmarks ---

# ISBT oscillator strength benchmark (2 materials × 3 widths vs infinite-well)
add_test(
    NAME verification_isbt_benchmark
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_isbt_benchmark.py
        ${CMAKE_BINARY_DIR} ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

# SC Schrödinger-Poisson benchmark (charge neutrality, Fermi level, subband shift, potential)
add_test(
    NAME verification_sc_benchmark
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_sc_benchmark.py
        ${CMAKE_BINARY_DIR} ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

set_tests_properties(
    verification_isbt_benchmark
    PROPERTIES LABELS "verification;standard-star"
              TIMEOUT 1200
)

set_tests_properties(
    verification_sc_benchmark
    PROPERTIES LABELS "verification;standard-star"
              TIMEOUT 900
)

add_test(
    NAME coverage_metadata_contract
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_coverage_metadata.py
    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
)
set_tests_properties(coverage_metadata_contract PROPERTIES LABELS "coverage" TIMEOUT 60)

# --- Illustrative Plot Generators (Issue 11 / Plot 7) ---
# Synthetic-data plot companions for lecture material. These are
# illustrative-only (tier=illustrative in COVERAGE annotations) and do
# NOT wire to a Fortran executable — the canonical physics is exercised
# on real BdG eigenvectors by test_majorana_polarization.pf. The plot
# tests run the Python script and confirm it exits 0 (file written).
add_test(
    NAME plot_majorana_polarization_synthetic
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/plot_majorana_polarization_synthetic.py
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(plot_majorana_polarization_synthetic PROPERTIES LABELS "plot" TIMEOUT 60)

# --- Convergence Tests (Richardson Extrapolation on Physics Observables) ---
# On-demand only: ctest -L convergence

# Exciton smoke test (R11a)
add_test(
    NAME convergence_exciton_smoke
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_exciton_smoke.py
        ${CMAKE_BINARY_DIR} ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(convergence_exciton_smoke PROPERTIES LABELS "convergence" TIMEOUT 120)

# QW grid convergence (U4): S4 GaAs/AlGaAs, S5 InAs/GaSb, S6 InAs/GaAs strained
add_test(
    NAME convergence_qw_grid
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_qw_grid_convergence.py
        ${CMAKE_BINARY_DIR} ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(convergence_qw_grid PROPERTIES LABELS "convergence" TIMEOUT 1800)

# QW FD order convergence (U5): S4-S6 at orders {2,4,6,8,10}
add_test(
    NAME convergence_qw_order
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_qw_order_convergence.py
        ${CMAKE_BINARY_DIR} ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(convergence_qw_order PROPERTIES LABELS "convergence" TIMEOUT 1200)

# Wire grid convergence (U6): S7 InAs wire
add_test(NAME convergence_helpers_analytic
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_convergence_helpers.py)
set_tests_properties(convergence_helpers_analytic PROPERTIES LABELS "verification;convergence" TIMEOUT 15)

add_test(NAME wire_cell_domain_guard
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_wire_cell_domain.py)
set_tests_properties(wire_cell_domain_guard PROPERTIES LABELS "verification;convergence" TIMEOUT 15)

# Wire grid convergence (U6): S7 InAs wire
add_test(
    NAME convergence_wire
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_wire_convergence.py
        ${CMAKE_BINARY_DIR} ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(convergence_wire PROPERTIES LABELS "convergence" TIMEOUT 3600)

# SC convergence benchmark (U7): GaAs/AlAs QW SC loop
add_test(
    NAME convergence_sc
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_sc_convergence.py
        ${CMAKE_BINARY_DIR} ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(convergence_sc PROPERTIES LABELS "convergence" TIMEOUT 3600)

# Exciton convergence benchmark (U8): GaAs/AlGaAs QW exciton
add_test(
    NAME convergence_exciton
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_exciton_convergence.py
        ${CMAKE_BINARY_DIR} ${CMAKE_SOURCE_DIR}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(convergence_exciton PROPERTIES LABELS "convergence" TIMEOUT 1200)

# Validation rejection tests: verify error-stop branches reject bad configs
# Covers error-stop paths in validate()/validate_semantic() that pFUnit cannot test.
add_test(
    NAME validation_rejects_bad_configs
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_validate_rejects_bad_configs.sh
        $<TARGET_FILE:bandStructure>
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(validation_rejects_bad_configs PROPERTIES LABELS "validation" TIMEOUT 60)

# U8: BdG solver-window validate guard rejection test.
add_test(
    NAME validation_rejects_bad_topology
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_topology_validate_rejects.sh
        $<TARGET_FILE:topologicalAnalysis>
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(validation_rejects_bad_topology PROPERTIES LABELS "validation" TIMEOUT 60)

add_test(
    NAME controlled_majorana_stage1_integration
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_controlled_majorana_stage1.sh
        $<TARGET_FILE:topologicalAnalysis>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_inas_controlled_majorana_stage1.toml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

add_test(
    NAME controlled_wire_finite_solver_config
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_controlled_wire_finite_solver_config.sh
        $<TARGET_FILE:topologicalAnalysis>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_inas_controlled_majorana_stage1.toml
)
set_tests_properties(controlled_wire_finite_solver_config PROPERTIES
    LABELS "integration;controlled-majorana;configuration"
    TIMEOUT 60
)

# The large leg is eigenpair-only; a hard-cap timeout remains visible in the
add_test(NAME selected_ldos_cli_guards
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_selected_ldos_cli.py
        $<TARGET_FILE:topologicalAnalysis>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_inas_controlled_finite_feast.toml)
set_tests_properties(selected_ldos_cli_guards PROPERTIES LABELS "integration;verification" TIMEOUT 40)

add_test(NAME selected_ldos_three_contacts
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_selected_ldos_contacts.py
        $<TARGET_FILE:topologicalAnalysis>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_inas_controlled_finite_feast.toml)
set_tests_properties(selected_ldos_three_contacts PROPERTIES
    LABELS "integration;verification;controlled-majorana" TIMEOUT 100)

add_test(NAME selected_ldos_model_reference
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_selected_ldos_reference.py)
set_tests_properties(selected_ldos_model_reference PROPERTIES
    LABELS "integration;verification;controlled-majorana" TIMEOUT 15
    ENVIRONMENT "OPENBLAS_NUM_THREADS=1")

add_test(NAME qw_convergence_observable_contracts
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_qw_convergence_observables.py)
set_tests_properties(qw_convergence_observable_contracts PROPERTIES
    LABELS "integration;convergence;verification" TIMEOUT 15)

add_test(NAME runner_timeout_capture
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_runner_timeout_capture.py)
set_tests_properties(runner_timeout_capture PROPERTIES
    LABELS "integration;verification" TIMEOUT 15)

# The large leg is eigenpair-only; a hard-cap timeout remains visible in the
# log and fails this acceptance test rather than counting as a pass.
add_test(
    NAME controlled_wire_sparse_probe
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_controlled_wire_sparse_probe.sh
        $<TARGET_FILE:probe_controlled_wire_sparse>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_inas_controlled_majorana_stage1.toml
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_inas_controlled_sparse_mu0_probe.toml
)
set_tests_properties(controlled_wire_sparse_probe PROPERTIES
    LABELS "integration;controlled-majorana;sparse-probe"
    RUN_SERIAL TRUE
    TIMEOUT 180
)

add_test(
    NAME controlled_wire_recursive_ldos_probe
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_controlled_wire_recursive_ldos_probe.sh
        $<TARGET_FILE:probe_controlled_wire_sparse>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_inas_controlled_recursive_ldos_probe.toml
)
set_tests_properties(controlled_wire_recursive_ldos_probe PROPERTIES
    LABELS "integration;controlled-majorana;recursive-ldos-probe"
    RUN_SERIAL TRUE
    TIMEOUT 180
)
set_tests_properties(
    controlled_majorana_stage1_integration
    PROPERTIES LABELS "integration;verification" TIMEOUT 900
)

add_test(
    NAME benchmark_controlled_majorana_stage1_resources
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/benchmark_controlled_majorana_stage1.py
        --build-dir ${CMAKE_BINARY_DIR}
        --workers 12
        --compare-serial
    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
)
set_tests_properties(
    benchmark_controlled_majorana_stage1_resources
    PROPERTIES LABELS "benchmark;resource-gate;controlled-majorana" PROCESSORS 12 RUN_SERIAL TRUE TIMEOUT 180
)

add_test(
    NAME majorana_observables_verifier
    COMMAND python3 -m unittest tests/integration/test_majorana_observables_verifier.py -v
    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
)
set_tests_properties(majorana_observables_verifier PROPERTIES LABELS "verification" TIMEOUT 60)

add_test(NAME wire_gain_populations_dense_feast
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_wire_gain_populations.py
        ${CMAKE_BINARY_DIR} ${PROJECT_SOURCE_DIR})
set_tests_properties(wire_gain_populations_dense_feast PROPERTIES LABELS "verification;optics" TIMEOUT 180)

add_executable(selected_lattice_json_driver integration/selected_lattice_json_driver.f90)
target_link_libraries(selected_lattice_json_driver PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)
add_test(NAME selected_lattice_json_contract
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_selected_lattice_json_contract.py
        $<TARGET_FILE:selected_lattice_json_driver>)
set_tests_properties(selected_lattice_json_contract PROPERTIES LABELS "verification;topology" TIMEOUT 30)

add_test(NAME bulk_optics_dispatch
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_bulk_optics_dispatch.py
        ${CMAKE_BINARY_DIR} ${PROJECT_SOURCE_DIR})
set_tests_properties(bulk_optics_dispatch PROPERTIES LABELS "verification;optics" TIMEOUT 60)

add_test(NAME qw_convergence_completeness
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_qw_convergence_completeness.py)
set_tests_properties(qw_convergence_completeness PROPERTIES LABELS "verification;convergence" TIMEOUT 15)

add_test(NAME qw_sweep_parity_guards
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_qw_sweep_parity_guards.py)
set_tests_properties(qw_sweep_parity_guards PROPERTIES LABELS "verification" TIMEOUT 15)

add_test(NAME wire_gfactor_energy_closure_rejection
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_wire_gfactor_energy_closure.py
        $<TARGET_FILE:gfactorCalculation>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_gaas_k0_complete.toml)
set_tests_properties(wire_gfactor_energy_closure_rejection PROPERTIES
    LABELS "verification;expected-rejection" TIMEOUT 60)

add_test(NAME represented_optical_response_units
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_represented_optical_response.py
        ${CMAKE_BINARY_DIR} ${CMAKE_SOURCE_DIR})
set_tests_properties(represented_optical_response_units PROPERTIES LABELS "verification;optics" TIMEOUT 300)

add_executable(parameter_renormalization_driver integration/parameter_renormalization_driver.f90)
target_link_libraries(parameter_renormalization_driver PRIVATE 8bandkp_common)
add_test(NAME parameter_renormalization_negative_energy_rejection
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_parameter_renormalization.py
        $<TARGET_FILE:parameter_renormalization_driver>)
set_tests_properties(parameter_renormalization_negative_energy_rejection PROPERTIES
    LABELS "verification;expected-rejection" TIMEOUT 30)

# Signed-vector Zeeman assembly and cache/override contracts.
foreach(vector_zeeman_case bulk qw landau wire bdg peierls)
    set(vector_zeeman_target vector_zeeman_${vector_zeeman_case})
    add_executable(${vector_zeeman_target}
        integration/vector_zeeman_${vector_zeeman_case}.f90)
    target_link_libraries(${vector_zeeman_target} PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)
    add_test(NAME ${vector_zeeman_target} COMMAND $<TARGET_FILE:${vector_zeeman_target}>)
    set_tests_properties(${vector_zeeman_target} PROPERTIES
        LABELS "integration;zeeman" TIMEOUT 30)
endforeach()

# Canonical cross-momentum matrix PHS is stronger than eigenvalue pairing.
add_executable(bdg_matrix_phs_counterexample integration/bdg_matrix_phs_counterexample.f90)
target_link_libraries(bdg_matrix_phs_counterexample PRIVATE 8bandkp_common)
add_test(NAME bdg_matrix_phs_counterexample COMMAND $<TARGET_FILE:bdg_matrix_phs_counterexample>)
set_tests_properties(bdg_matrix_phs_counterexample PROPERTIES LABELS "integration;bdg" TIMEOUT 30)
add_test(NAME verification_qw_bdg_matrix_phs
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_qw_bdg_matrix_phs.py
        $<TARGET_FILE:topologicalAnalysis>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/topology_dense_qw_bdg.toml)
set_tests_properties(verification_qw_bdg_matrix_phs PROPERTIES
    LABELS "verification;bdg" TIMEOUT 180)

add_executable(bdg_nambu_ldos_pairing integration/bdg_nambu_ldos_pairing.f90)
target_link_libraries(bdg_nambu_ldos_pairing PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)
add_test(NAME bdg_nambu_ldos_pairing COMMAND $<TARGET_FILE:bdg_nambu_ldos_pairing>)
set_tests_properties(bdg_nambu_ldos_pairing PROPERTIES LABELS "integration;bdg;ldos" TIMEOUT 30)

add_test(NAME verification_bdg_ldos_export_sum
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_bdg_ldos_export_sum.py
        $<TARGET_FILE:topologicalAnalysis>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/topology_bdq_spectral_wire.toml)
set_tests_properties(verification_bdg_ldos_export_sum PROPERTIES
    LABELS "verification;bdg;ldos" TIMEOUT 90)

add_test(NAME verification_qw_bdg_polarization_output
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_qw_bdg_polarization_output.py
        $<TARGET_FILE:topologicalAnalysis>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/topology_dense_qw_bdg.toml)
set_tests_properties(verification_qw_bdg_polarization_output PROPERTIES
    LABELS "verification;bdg" TIMEOUT 60)


add_executable(pairing_basis_covariance integration/pairing_basis_covariance.f90)
target_link_libraries(pairing_basis_covariance PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)
add_test(NAME pairing_basis_covariance COMMAND $<TARGET_FILE:pairing_basis_covariance>)
set_tests_properties(pairing_basis_covariance PROPERTIES LABELS "integration;bdg" TIMEOUT 30)

# Explicit local projection API; no production model activation or global certification.
add_executable(normal_projection_contract integration/normal_projection_contract.f90)
target_link_libraries(normal_projection_contract PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)
add_test(NAME normal_projection_contract
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_normal_projection_contract.py
        $<TARGET_FILE:normal_projection_contract>)
set_tests_properties(normal_projection_contract PROPERTIES LABELS "integration;experimental" TIMEOUT 120)

# A faulty upper retained doublet must not pass a lowest-branch-only check.
add_executable(normal_dispersion_all_modes integration/normal_dispersion_all_modes.f90)
target_link_libraries(normal_dispersion_all_modes PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)
add_test(NAME normal_dispersion_all_modes
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/verify_normal_dispersion_all_modes.py
        $<TARGET_FILE:normal_dispersion_all_modes>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_inas_controlled_finite_feast.toml)
set_tests_properties(normal_dispersion_all_modes PROPERTIES LABELS "integration;normal-projection" TIMEOUT 120)

# Explicit experimental energy-dependent normal kernel: no application activation.
add_executable(schur_normal_contract integration/schur_normal_contract.f90)
target_link_libraries(schur_normal_contract PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)
add_test(NAME schur_normal_contract COMMAND $<TARGET_FILE:schur_normal_contract>)
set_tests_properties(schur_normal_contract PROPERTIES LABELS "integration;experimental" TIMEOUT 30)

# Representation conversion only: no Hamiltonian or physical model activation.
add_executable(partition_state_adapter_contract integration/partition_state_adapter_contract.f90)
target_link_libraries(partition_state_adapter_contract PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)
add_test(NAME partition_state_adapter_contract COMMAND $<TARGET_FILE:partition_state_adapter_contract>)
set_tests_properties(partition_state_adapter_contract PROPERTIES LABELS "integration;experimental" TIMEOUT 30)

add_executable(velocity_state_projection_contract integration/velocity_state_projection_contract.f90)
target_link_libraries(velocity_state_projection_contract PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)
add_test(NAME velocity_state_projection_contract COMMAND $<TARGET_FILE:velocity_state_projection_contract>)
set_tests_properties(velocity_state_projection_contract PROPERTIES LABELS "integration;optics" TIMEOUT 30)

# Current builders -> experimental normal Schur states -> raw transition projections.
# Fixed discrete wire diagnostic; never a Majorana or full optical-spectrum gate.
add_executable(normal_schur_workflow integration/normal_schur_workflow.f90)
target_link_libraries(normal_schur_workflow PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)
add_test(NAME normal_schur_workflow
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/run_normal_schur_workflow.py
        $<TARGET_FILE:normal_schur_workflow>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_inas_controlled_finite_feast.toml)
set_tests_properties(normal_schur_workflow PROPERTIES LABELS "integration;experimental;optics" TIMEOUT 180)

foreach(field IN ITEMS 0.01 -0.01)
    add_test(NAME normal_schur_magnetic_${field}
        COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/run_normal_schur_workflow.py
            $<TARGET_FILE:normal_schur_workflow>
            ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_inas_controlled_finite_feast.toml ${field})
    set_tests_properties(normal_schur_magnetic_${field} PROPERTIES
        LABELS "integration;experimental;magnetic" TIMEOUT 180)
endforeach()

add_test(NAME normal_schur_magnetic_response
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/run_normal_schur_workflow.py
        $<TARGET_FILE:normal_schur_workflow>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_inas_controlled_finite_feast.toml response)
set_tests_properties(normal_schur_magnetic_response PROPERTIES LABELS "integration;experimental;magnetic" TIMEOUT 660)

add_test(NAME normal_schur_spatial_response
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/run_normal_schur_workflow.py
        $<TARGET_FILE:normal_schur_workflow>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_inas_controlled_finite_feast.toml spatial)
set_tests_properties(normal_schur_spatial_response PROPERTIES LABELS "integration;experimental;convergence" TIMEOUT 600)

add_executable(normal_wire_solver_observables integration/normal_wire_solver_observables.f90)
target_link_libraries(normal_wire_solver_observables PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)
add_test(NAME normal_wire_solver_observable_parity
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/run_normal_wire_solver_parity.py
        $<TARGET_FILE:normal_wire_solver_observables>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_inas_normal_observable_parity.toml)
set_tests_properties(normal_wire_solver_observable_parity PROPERTIES LABELS "integration;experimental;optics;magnetic" TIMEOUT 300)

add_test(NAME normal_wire_solver_negative_field_parity
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/run_normal_wire_solver_parity.py
        $<TARGET_FILE:normal_wire_solver_observables>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_inas_normal_observable_parity.toml 6 120 -0.005)
set_tests_properties(normal_wire_solver_negative_field_parity PROPERTIES LABELS "integration;experimental;optics;magnetic" TIMEOUT 300)

add_executable(bdg_partition_contract integration/bdg_partition_contract.f90)
target_link_libraries(bdg_partition_contract PRIVATE 8bandkp_common)
add_test(NAME bdg_partition_adapter_contract COMMAND bdg_partition_contract)
set_tests_properties(bdg_partition_adapter_contract PROPERTIES LABELS "integration;experimental;bdg" TIMEOUT 30)
add_executable(bdg_schur_state_covariance integration/bdg_schur_state_covariance.f90)
target_link_libraries(bdg_schur_state_covariance PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)
add_test(NAME bdg_schur_state_covariance
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/run_bdg_schur_state_covariance.py
        $<TARGET_FILE:bdg_schur_state_covariance>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_inas_bdg_schur_export.toml)
set_tests_properties(bdg_schur_state_covariance PROPERTIES LABELS "integration;experimental;bdg" TIMEOUT 240)

add_test(NAME topology_full_bdg_schur_export
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/run_bdg_schur_state_covariance.py
        $<TARGET_FILE:topologicalAnalysis>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_inas_bdg_schur_export.toml --app)
set_tests_properties(topology_full_bdg_schur_export PROPERTIES LABELS "integration;experimental;bdg" TIMEOUT 240)

# Experimental explicit full-model finite-wire LDOS API, no default/application activation.
add_executable(finite_wire_api integration/finite_wire_api.f90)
target_link_libraries(finite_wire_api PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)
add_test(NAME finite_wire_api
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/run_finite_wire_api.py
        $<TARGET_FILE:finite_wire_api>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_inas_bdg_schur_export.toml)
set_tests_properties(finite_wire_api PROPERTIES LABELS "integration;experimental;bdg" TIMEOUT 240)

add_executable(finite_wire_batch integration/finite_wire_batch.f90)
target_link_libraries(finite_wire_batch PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)
add_test(NAME finite_wire_batch COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/run_finite_wire_batch.py
    $<TARGET_FILE:finite_wire_batch> ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_inas_bdg_schur_export.toml)
set_tests_properties(finite_wire_batch PROPERTIES LABELS "integration;experimental;bdg" TIMEOUT 240)

# Parameterized library consumer for bounded convergence jobs; no app/default activation.
add_executable(full_wire_ldos_point integration/full_wire_ldos_point.f90)
target_link_libraries(full_wire_ldos_point PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)

add_test(NAME full_wire_ldos_job_contract COMMAND python3
    ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_full_wire_ldos_job.py)
set_tests_properties(full_wire_ldos_job_contract PROPERTIES LABELS "integration;experimental;bdg" TIMEOUT 30)

add_test(NAME full_wire_probe_contrast COMMAND python3
    ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_full_wire_probe_contrast.py)
set_tests_properties(full_wire_probe_contrast PROPERTIES LABELS "integration;experimental;bdg" TIMEOUT 30)

add_executable(full_wire_ldos_regions integration/full_wire_ldos_regions.f90)
target_link_libraries(full_wire_ldos_regions PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)
add_test(NAME full_wire_ldos_regions COMMAND python3
    ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_full_wire_ldos_regions.py
    $<TARGET_FILE:full_wire_ldos_regions>
    ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_inas_bdg_schur_export.toml)
set_tests_properties(full_wire_ldos_regions PROPERTIES LABELS "integration;experimental;bdg" TIMEOUT 150)

add_executable(region_trace_oracle integration/region_trace_oracle.f90)
target_link_libraries(region_trace_oracle PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)
add_test(NAME region_trace_oracle COMMAND $<TARGET_FILE:region_trace_oracle>)
set_tests_properties(region_trace_oracle PROPERTIES LABELS "integration;numerical;experimental" TIMEOUT 30)

if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    find_program(BDG_FEAST_TEST_CC NAMES cc gcc)
    if(BDG_FEAST_TEST_CC)
        add_test(NAME bdg_feast_later_failure
            COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_bdg_feast_later_failure.py
                $<TARGET_FILE:topologicalAnalysis> ${BDG_FEAST_TEST_CC}
                ${CMAKE_CURRENT_SOURCE_DIR}/integration/feast_fail_second.c
                ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_bdg_feast_second_failure.toml)
        set_tests_properties(bdg_feast_later_failure PROPERTIES LABELS "integration;bdg" TIMEOUT 45)
    endif()
endif()

add_executable(region_batch_failure integration/region_batch_failure.f90)
target_link_libraries(region_batch_failure PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)
add_test(NAME region_batch_failure COMMAND $<TARGET_FILE:region_batch_failure>)
set_tests_properties(region_batch_failure PROPERTIES LABELS "integration;numerical;experimental" TIMEOUT 30)

add_executable(region_spectrum integration/region_spectrum.f90)
target_link_libraries(region_spectrum PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)
add_test(NAME region_spectrum COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/run_region_spectrum.py
    $<TARGET_FILE:region_spectrum> ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_inas_bdg_schur_export.toml)
set_tests_properties(region_spectrum PROPERTIES LABELS "integration;experimental;bdg" TIMEOUT 150)

add_executable(region_spectrum_batch integration/region_spectrum_batch.f90)
add_executable(full_wire_gap_ldos integration/full_wire_gap_ldos.f90)
target_link_libraries(full_wire_gap_ldos PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)
add_test(NAME full_wire_gap_ldos COMMAND $<TARGET_FILE:full_wire_gap_ldos>)
set_tests_properties(full_wire_gap_ldos PROPERTIES LABELS "integration;numerical;experimental" TIMEOUT 30)
target_link_libraries(region_spectrum_batch PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)
add_test(NAME region_spectrum_batch COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/run_region_spectrum_batch.py
    $<TARGET_FILE:region_spectrum_batch> ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_inas_bdg_schur_export.toml)
set_tests_properties(region_spectrum_batch PROPERTIES LABELS "integration;experimental;bdg" TIMEOUT 150)

add_test(NAME full_wire_ldos_region_grid COMMAND python3
    ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_full_wire_ldos_region_grid.py
    $<TARGET_FILE:full_wire_ldos_regions>
    ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_inas_bdg_schur_export.toml)
set_tests_properties(full_wire_ldos_region_grid PROPERTIES LABELS "integration;experimental;bdg" TIMEOUT 150)

add_test(NAME region_window_diagnostic COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_region_window_diagnostic.py)
set_tests_properties(region_window_diagnostic PROPERTIES LABELS "integration;experimental;bdg" TIMEOUT 30)

add_executable(bloch_spectrum_oracle integration/bloch_spectrum_oracle.f90)
target_link_libraries(bloch_spectrum_oracle PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)
add_test(NAME bloch_spectrum_oracle COMMAND $<TARGET_FILE:bloch_spectrum_oracle>)
set_tests_properties(bloch_spectrum_oracle PROPERTIES LABELS "integration;numerical;experimental" TIMEOUT 30)
add_executable(full_wire_bloch_samples integration/full_wire_bloch_samples.f90)
add_test(NAME full_wire_joint_cli COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_full_wire_joint_cli.py $<TARGET_FILE:full_wire_bloch_samples>)
add_test(NAME full_wire_joint_supervisor COMMAND python3 -m unittest tests.integration.test_full_wire_joint_supervisor)
add_test(NAME full_wire_joint_cgroup COMMAND python3 -m unittest tests.integration.test_full_wire_joint_cgroup)
set_tests_properties(full_wire_joint_cgroup PROPERTIES WORKING_DIRECTORY ${PROJECT_SOURCE_DIR} LABELS "integration;experimental" TIMEOUT 30)
set_tests_properties(full_wire_joint_supervisor PROPERTIES WORKING_DIRECTORY ${PROJECT_SOURCE_DIR} LABELS "integration;experimental" TIMEOUT 30)
set_tests_properties(full_wire_joint_cli PROPERTIES LABELS "integration;experimental" TIMEOUT 30)
add_test(NAME full_wire_joint_stages_synthetic COMMAND $<TARGET_FILE:full_wire_bloch_samples> --test-joint-stages)
set_tests_properties(full_wire_joint_stages_synthetic PROPERTIES LABELS "integration;experimental;numerical" TIMEOUT 30)
target_link_libraries(full_wire_bloch_samples PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)
add_test(NAME full_wire_bloch_samples COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_full_wire_bloch_samples.py
    $<TARGET_FILE:full_wire_bloch_samples> ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_inas_bdg_schur_export.toml)
set_tests_properties(full_wire_bloch_samples PROPERTIES LABELS "integration;experimental;bdg" TIMEOUT 150)

add_executable(log_pfaffian_oracle integration/log_pfaffian_oracle.f90)
target_link_libraries(log_pfaffian_oracle PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)
add_test(NAME log_pfaffian_oracle COMMAND $<TARGET_FILE:log_pfaffian_oracle>)
set_tests_properties(log_pfaffian_oracle PROPERTIES LABELS "integration;numerical;experimental" TIMEOUT 30)

add_executable(log_trim_oracle integration/log_trim_oracle.f90)
target_link_libraries(log_trim_oracle PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)
add_test(NAME log_trim_oracle COMMAND $<TARGET_FILE:log_trim_oracle>)
set_tests_properties(log_trim_oracle PROPERTIES LABELS "integration;numerical;experimental" TIMEOUT 30)
add_test(NAME full_wire_trim_candidate COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_full_wire_trim_candidate.py
    $<TARGET_FILE:full_wire_bloch_samples> ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_inas_bdg_schur_export.toml)
set_tests_properties(full_wire_trim_candidate PROPERTIES LABELS "integration;experimental;bdg" TIMEOUT 150)

add_executable(full_wire_spin_frame_audit integration/full_wire_spin_frame_audit.f90)
target_link_libraries(full_wire_spin_frame_audit PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)

add_test(NAME test_topology_output_names
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/regression/test_topology_filenames.py
        $<TARGET_FILE:topologicalAnalysis>)
set_tests_properties(test_topology_output_names PROPERTIES LABELS "unit;configuration" TIMEOUT 60)

add_test(NAME test_run_case
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/regression/test_run_case.py ${CMAKE_BINARY_DIR})
set_tests_properties(test_run_case PROPERTIES LABELS "integration;configuration" TIMEOUT 180)

add_test(NAME test_qw_gamma_reuse
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/regression/test_qw_gamma_reuse.py
        $<TARGET_FILE:bandStructure>)
set_tests_properties(test_qw_gamma_reuse PROPERTIES LABELS "regression" TIMEOUT 180)

add_executable(qw_gamma_pfaffian integration/qw_gamma_pfaffian.f90)
target_link_libraries(qw_gamma_pfaffian PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)
configure_file(regression/configs/topology_dense_qw_bdg.toml qw_gamma_case/input.toml COPYONLY)
add_test(NAME regression_qw_gamma_pfaffian COMMAND qw_gamma_pfaffian)
set_tests_properties(regression_qw_gamma_pfaffian PROPERTIES
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/qw_gamma_case"
    LABELS "regression" TIMEOUT 30 ENVIRONMENT "OMP_NUM_THREADS=1")

add_executable(qw_center_residual integration/qw_center_residual.f90)
target_link_libraries(qw_center_residual PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)
configure_file(regression/configs/topology_dense_qw_bdg.toml qw_center_case/input.toml COPYONLY)
add_test(NAME verification_qw_center_residual COMMAND qw_center_residual 3.883)
add_test(NAME verification_qw_center_residual_3879mT COMMAND qw_center_residual 3.879)
set_tests_properties(verification_qw_center_residual verification_qw_center_residual_3879mT PROPERTIES
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/qw_center_case"
    LABELS "verification;numerical" TIMEOUT 30 ENVIRONMENT "OMP_NUM_THREADS=1")
