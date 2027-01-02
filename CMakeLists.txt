cmake_minimum_required(VERSION 3.15)
project(8bandkp-fdm Fortran)

# --- Require Fortran 2018 standard ---
set(CMAKE_Fortran_STANDARD 2018)
set(CMAKE_Fortran_STANDARD_REQUIRED ON)
set(CMAKE_Fortran_EXTENSIONS OFF)

# --- Find dependencies ---
# Intel MKL (oneAPI provides MKLConfig.cmake)
# Defaults: LP64 interface + sequential MKL to avoid oversubscription in
# OpenMP sweeps and parallel test runs. Standalone gfortran solves can opt into
# gnu_thread with -DMKL_THREADING=gnu_thread so MKL shares libgomp with the
# application's OpenMP regions. Keep intel_thread for Intel-compiler builds.
set(MKL_INTERFACE "lp64" CACHE STRING "MKL interface: lp64 or ilp64")
set(MKL_THREADING "sequential" CACHE STRING "MKL threading: sequential, gnu_thread, intel_thread")
find_package(MKL CONFIG REQUIRED)

# FFTW3
list(APPEND CMAKE_MODULE_PATH "${CMAKE_SOURCE_DIR}/cmake")
find_package(FFTW3 REQUIRED)
if(NOT TARGET FFTW3::FFTW3)
    add_library(FFTW3::FFTW3 INTERFACE IMPORTED)
    set_target_properties(FFTW3::FFTW3 PROPERTIES
        INTERFACE_LINK_LIBRARIES "${FFTW3_LIBRARIES}"
        INTERFACE_INCLUDE_DIRECTORIES "${FFTW3_INCLUDE_DIRS}"
        INTERFACE_LINK_DIRECTORIES "${FFTW3_LIBRARY_DIRS}")
endif()

# OpenMP for parallel regions
find_package(OpenMP REQUIRED)

# fortran_stdlib (optional — used selectively for string handling, error types, etc.)
find_package(fortran_stdlib CONFIG QUIET)
if(fortran_stdlib_FOUND)
  message(STATUS "Found fortran_stdlib")
else()
  message(STATUS "fortran_stdlib not found - building without stdlib support")
endif()

# toml-f (TOML parser for Fortran — vendored as submodule in subprojects/toml-f)
# Use the pinned source manifest. The upstream top-level project always
# configures its own tests and downloads test-drive, even for app-only builds.
function(build_tomlf)
    set(srcs "")
    add_subdirectory(subprojects/toml-f/src)
    add_library(toml-f-lib STATIC ${srcs})
    set(modules "${CMAKE_CURRENT_BINARY_DIR}/tomlf-modules")
    set_target_properties(toml-f-lib PROPERTIES
        Fortran_MODULE_DIRECTORY "${modules}" POSITION_INDEPENDENT_CODE ON)
    target_include_directories(toml-f-lib PUBLIC "${modules}")
endfunction()
build_tomlf()

# --- Fortran compiler flags (gfortran) ---
if(CMAKE_Fortran_COMPILER_ID MATCHES "GNU")
    set(CMAKE_Fortran_FLAGS "-std=f2018 -ffree-line-length-none -fno-second-underscore -ffree-form -fimplicit-none -m64 -fno-strict-aliasing")
    # NOTE: -ffast-math was replaced by its individual safe components.
    # Kept: -fno-signed-zeros (~2%), -freciprocal-math (~3%), -fno-trapping-math
    # Dropped: -ffinite-math-only (removes NaN/Inf guards), -funsafe-math-optimizations
    # Added: -fno-strict-aliasing (needed for MKL PARDISO which is polymorphic real/complex)
    set(CMAKE_Fortran_FLAGS_RELEASE "-O3 -march=haswell -mtune=haswell -ftree-vectorize -fstack-arrays -fno-signed-zeros -freciprocal-math -fno-trapping-math -fno-strict-aliasing -flto=auto -fuse-linker-plugin")
    set(CMAKE_Fortran_FLAGS_DEBUG "-g -fbacktrace -fbounds-check -fcheck=all")
endif()

# Preserve the previous effective default set by the toml-f subproject.
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE RelWithDebInfo CACHE STRING "Build type" FORCE)
endif()

# --- Centralize .mod files ---
set(CMAKE_Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/modules)

# --- Build the project ---
add_subdirectory(src)

install(PROGRAMS scripts/run_case.py DESTINATION bin RENAME 8bandkp-run)
install(FILES LICENSE DESTINATION share/8bandkp)
install(FILES
    tests/regression/configs/bulk_gaas_kx.toml
    tests/regression/configs/gfactor_bulk_gaas_cb.toml
    tests/regression/configs/bulk_gaas_optics.toml
    tests/regression/configs/topology_bhz_z2_topological.toml
    DESTINATION share/8bandkp/examples)

# --- Testing ---
option(BUILD_TESTING "Build tests (requires pFUnit for unit tests)" OFF)
if(BUILD_TESTING)
    enable_testing()
    add_subdirectory(tests)
endif()
