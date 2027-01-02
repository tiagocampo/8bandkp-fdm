# Common source files for both executables
set(COMMON_SOURCES
    core/defs.f90
    core/parameters.f90
    core/utils.f90
    core/simulation_setup.f90
    math/sparse_matrices.f90
    math/finite_chain_selected_green.f90
    math/finite_chain_sparse.f90
    math/geometry.f90
    math/finitedifferences.f90
    math/eigensolver.f90
    math/linalg.f90
    math/pfaffian.f90
    math/outward_intervals.f90
    math/pfaffian_bounds.f90
    math/hermitian_gap_bounds.f90
    physics/kramers_convention.f90
    physics/velocity_observables.f90
    physics/gfactor_certification.f90
    io/outputFunctions.f90
    physics/confinement_init.f90
    physics/hamiltonian_blocks.f90
    physics/hamiltonian_wire.f90
    physics/hamiltonian_qw.f90
    physics/hamiltonianConstructor.f90
    physics/charge_density.f90
    physics/poisson.f90
    physics/sc_loop.f90
    physics/strain_types.f90
    physics/strain_q1_kernel.f90
    physics/strain_q1_adapter.f90
    physics/strain_pde.f90
    physics/strain_solver.f90
    physics/spin_matrices_8band.f90
    physics/gfactor_functions.f90
    physics/optical_spectra.f90
    physics/optical_certificate.f90
    physics/exciton.f90
    physics/scattering.f90
    physics/spin_projection.f90
    physics/magnetic_field.f90
    physics/wire_setup.f90
    core/full_bdg_schur_export.f90
    core/full_wire_blocks_experimental.f90
    core/full_wire_ldos_experimental.f90
    physics/bdg_partition_adapter.f90
    physics/partition_state_adapter.f90
    physics/normal_eliminated_kernel.f90
    physics/projected_normal_derivative.f90
    physics/controlled_majorana_wire.f90
    io/input_parser.f90
    physics/topological_analysis.f90
    physics/bdg_hamiltonian.f90
    physics/green_functions.f90
    physics/bdg_observables.f90
    physics/spectral_bdg_wire.f90
)

# This primitive relies on correctly rounded IEEE operations and gradual
# underflow. Keep its contract independent of the application's Release flags.
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    set_source_files_properties(math/outward_intervals.f90 math/hermitian_gap_bounds.f90 math/pfaffian_bounds.f90 PROPERTIES
        COMPILE_OPTIONS "-fno-fast-math;-frounding-math;-fsignaling-nans;-ffp-contract=off;-fno-lto"
    )
else()
    set_source_files_properties(math/outward_intervals.f90 math/hermitian_gap_bounds.f90 math/pfaffian_bounds.f90 PROPERTIES
        COMPILE_DEFINITIONS OUTWARD_INTERVALS_UNVERIFIED=1
    )
endif()

# Create library of common code
add_library(8bandkp_common STATIC ${COMMON_SOURCES})

# Link MKL, FFTW3, toml-f, and OpenMP used by shared physics reductions.
target_link_libraries(8bandkp_common PUBLIC
    MKL::MKL FFTW3::FFTW3 toml-f-lib OpenMP::OpenMP_Fortran
)

# Module include directory for consumers
target_include_directories(8bandkp_common PUBLIC
    ${CMAKE_Fortran_MODULE_DIRECTORY}
)

# Enable MKL FEAST eigensolver (available when building with Intel MKL)
target_compile_definitions(8bandkp_common PUBLIC USE_MKL_FEAST)

# fortran_stdlib (optional — string handling, error types, etc.)
if(fortran_stdlib_FOUND)
    target_link_libraries(8bandkp_common PUBLIC fortran_stdlib::fortran_stdlib)
endif()

# Preprocessor for files with #ifdef/#include
set_source_files_properties(
    ${COMMON_SOURCES}
    apps/main.f90
    apps/main_gfactor.f90
    apps/main_optics.f90
    apps/main_topology.f90
    PROPERTIES
    Fortran_PREPROCESS ON
)

# Main band structure executable
add_executable(bandStructure apps/main.f90)
target_link_libraries(bandStructure PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)
if(MKL_THREADING STREQUAL "gnu_thread")
    target_compile_definitions(bandStructure PRIVATE MKL_THREADING_GNU_THREAD)
endif()

# G-factor calculation executable
add_executable(gfactorCalculation
    apps/main_gfactor.f90
)
target_link_libraries(gfactorCalculation PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)

# Optical properties executable
add_executable(opticalProperties
    apps/main_optics.f90
)
target_link_libraries(opticalProperties PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)

# Topological analysis executable (QHE/QSHE/BdG modes)
add_executable(topologicalAnalysis
    apps/main_topology.f90
)
target_link_libraries(topologicalAnalysis PRIVATE 8bandkp_common OpenMP::OpenMP_Fortran)

install(TARGETS bandStructure gfactorCalculation opticalProperties topologicalAnalysis
    RUNTIME DESTINATION bin)

# Set module output directory for all targets
set_target_properties(8bandkp_common bandStructure gfactorCalculation opticalProperties topologicalAnalysis
    PROPERTIES
    Fortran_MODULE_DIRECTORY ${CMAKE_Fortran_MODULE_DIRECTORY}
)
