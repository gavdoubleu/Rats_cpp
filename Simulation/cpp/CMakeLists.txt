cmake_minimum_required(VERSION 3.16)
project(plague_rats_cpp CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

# ---------------------------------------------------------------------------
# Dependencies
# ---------------------------------------------------------------------------
find_package(HDF5 REQUIRED COMPONENTS CXX)
find_package(yaml-cpp REQUIRED)
find_package(OpenMP REQUIRED)
find_package(Python3 REQUIRED COMPONENTS Interpreter)

set(HDF5_INCLUDE_HINTS /usr/include/hdf5/serial /usr/include/hdf5/openmpi)
if(HDF5_FOUND)
  foreach(hint ${HDF5_INCLUDE_HINTS})
    if(EXISTS ${hint})
      list(APPEND HDF5_INCLUDE_DIRS ${hint})
    endif()
  endforeach()
endif()

# ---------------------------------------------------------------------------
# Core library
# ---------------------------------------------------------------------------
add_library(plague_rats STATIC
    src/ode.cpp
    src/network.cpp
    src/state_io.cpp
    src/output_writer.cpp
    src/spatial_binning.cpp
    src/ic_generator.cpp
    src/rat_seed.cpp
    src/burn_in.cpp
    src/stepper.cpp)

set_target_properties(plague_rats PROPERTIES POSITION_INDEPENDENT_CODE ON)

target_include_directories(plague_rats PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/include
    ${HDF5_INCLUDE_DIRS})

target_link_libraries(plague_rats PUBLIC
    OpenMP::OpenMP_CXX
    ${HDF5_CXX_LIBRARIES}
    ${HDF5_LIBRARIES})

if(TARGET yaml-cpp::yaml-cpp)
  target_link_libraries(plague_rats PUBLIC yaml-cpp::yaml-cpp)
else()
  target_link_libraries(plague_rats PUBLIC yaml-cpp)
endif()

# ---------------------------------------------------------------------------
# Regression baseline: auto-regenerated whenever compartments.h changes
# ---------------------------------------------------------------------------
set(REGRESSION_BASELINE_H ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression_baseline.h)
set(COMPARTMENTS_H        ${CMAKE_CURRENT_SOURCE_DIR}/include/plague_rats/compartments.h)
set(GEN_SCRIPT            ${CMAKE_CURRENT_SOURCE_DIR}/scripts/gen_regression_baseline.py)

add_custom_command(
    OUTPUT  ${REGRESSION_BASELINE_H}
    COMMAND ${Python3_EXECUTABLE} ${GEN_SCRIPT} ${COMPARTMENTS_H} ${REGRESSION_BASELINE_H}
    DEPENDS ${GEN_SCRIPT} ${COMPARTMENTS_H}
    COMMENT "Generating regression baseline for current N_JUV/N_LARV"
)
add_custom_target(gen_regression_baseline DEPENDS ${REGRESSION_BASELINE_H})

# ---------------------------------------------------------------------------
# Tests and tools: only when plague_rats is the top-level CMake project.
# When consumed as a subdirectory (e.g. via june2's add_subdirectory), all
# test/tool targets are suppressed to avoid target-name collisions.
# ---------------------------------------------------------------------------
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)

# ---------------------------------------------------------------------------
# Test binary: test_ode (Phase 1 — single-node ODE correctness)
# ---------------------------------------------------------------------------
add_executable(test_ode
    tests/test_ode.cpp)

target_include_directories(test_ode PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/tests)

target_link_libraries(test_ode PRIVATE plague_rats)
add_dependencies(test_ode gen_regression_baseline)

# ---------------------------------------------------------------------------
# Test binary: test_network (Phase 2 — network / cross-node terms)
# ---------------------------------------------------------------------------
add_executable(test_network
    tests/test_network.cpp)

target_include_directories(test_network PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/tests)

target_link_libraries(test_network PRIVATE plague_rats)
add_dependencies(test_network gen_regression_baseline)

# ---------------------------------------------------------------------------
# Test binary: test_io (Phase 3 — YAML / HDF5 I/O + output writer)
# ---------------------------------------------------------------------------
set(MEDIEVAL_H5 "/home/gavin/Documents/MAY2/june_zero/rat_ode_medieval.h5"
    CACHE PATH "Path to rat_ode_medieval.h5 for graph loader test")

add_executable(test_io
    tests/test_io.cpp)

target_include_directories(test_io PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/tests)

target_compile_definitions(test_io PRIVATE
    MEDIEVAL_H5_PATH="${MEDIEVAL_H5}")

target_link_libraries(test_io PRIVATE plague_rats)

# ---------------------------------------------------------------------------
# Main binary: plague_rats_cpp
# ---------------------------------------------------------------------------
add_executable(plague_rats_cpp main.cpp)
target_link_libraries(plague_rats_cpp PRIVATE plague_rats)

# ---------------------------------------------------------------------------
# Test binary: test_integration (Phase 4 — end-to-end + regression)
# ---------------------------------------------------------------------------
add_executable(test_integration
    tests/test_integration.cpp)

target_include_directories(test_integration PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/tests
    ${HDF5_INCLUDE_DIRS})

target_link_libraries(test_integration PRIVATE plague_rats)

# ---------------------------------------------------------------------------
# Test binary: test_ic_generator (Phase 5 — IC generator correctness)
# ---------------------------------------------------------------------------
add_executable(test_ic_generator
    tests/test_ic_generator.cpp)

target_include_directories(test_ic_generator PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/tests)

target_link_libraries(test_ic_generator PRIVATE plague_rats)

# ---------------------------------------------------------------------------
# Test binary: test_rat_seed (Rat seed: what it adds and what it rejects)
# ---------------------------------------------------------------------------
add_executable(test_rat_seed
    tests/test_rat_seed.cpp)

target_include_directories(test_rat_seed PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/tests)

target_link_libraries(test_rat_seed PRIVATE plague_rats)

# ---------------------------------------------------------------------------
# Test binary: test_burn_in (Burn-in: convergence, failure, refusing infection)
# ---------------------------------------------------------------------------
add_executable(test_burn_in
    tests/test_burn_in.cpp)

target_include_directories(test_burn_in PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/tests)

target_link_libraries(test_burn_in PRIVATE plague_rats)

# ---------------------------------------------------------------------------
# Tool: burn_in (writes the Seasonal disease-free state)
# ---------------------------------------------------------------------------
add_executable(burn_in tools/burn_in.cpp)
target_link_libraries(burn_in PRIVATE plague_rats)

# ---------------------------------------------------------------------------
# Tool: gen_initial_state
# ---------------------------------------------------------------------------
add_executable(gen_initial_state tools/gen_initial_state.cpp)
target_link_libraries(gen_initial_state PRIVATE plague_rats)

# ---------------------------------------------------------------------------
# Test binary: test_stepper (Phase 3 — Stepper class)
# ---------------------------------------------------------------------------
add_executable(test_stepper
    tests/test_stepper.cpp)

target_include_directories(test_stepper PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/tests)

target_link_libraries(test_stepper PRIVATE plague_rats)

# ---------------------------------------------------------------------------
# Benchmark: benchmark
# ---------------------------------------------------------------------------
add_executable(benchmark benchmarks/benchmark.cpp)
target_link_libraries(benchmark PRIVATE plague_rats)

endif()  # CMAKE_SOURCE_DIR == CMAKE_CURRENT_SOURCE_DIR

# ---------------------------------------------------------------------------
# June plugin: plague_rats_june_plugin.so
# Requires JUNE2_INCLUDE_DIR pointing to june2/include (set at configure time).
# ---------------------------------------------------------------------------
# PLAGUE_RATS_MPI=ON lets the plugin run under several MPI ranks (each rank steps
# the whole rat network; see plugin/plague_rats_june_plugin.h). Build it with the
# same MPI as disease_sim, as for HDF5. OFF: the plugin refuses to start unless it
# owns every node, i.e. on one rank.
option(PLAGUE_RATS_MPI "Build the JUNE2 plugin with MPI (several ranks per run)" OFF)

if(DEFINED JUNE2_INCLUDE_DIR)
    add_library(plague_rats_june_plugin SHARED plugin/plague_rats_june_plugin.cpp)
    target_include_directories(plague_rats_june_plugin PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}/include
        ${CMAKE_CURRENT_SOURCE_DIR}/plugin
        ${JUNE2_INCLUDE_DIR})
    target_link_libraries(plague_rats_june_plugin PRIVATE plague_rats)
    if(PLAGUE_RATS_MPI)
        find_package(MPI REQUIRED COMPONENTS CXX)
        target_link_libraries(plague_rats_june_plugin PUBLIC MPI::MPI_CXX)
        target_compile_definitions(plague_rats_june_plugin PUBLIC PLAGUE_RATS_WITH_MPI)
    endif()

    # Test binary: test_plugin (plugin driven through JUNE2's interface)
    if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
        add_executable(test_plugin tests/test_plugin.cpp)
        target_include_directories(test_plugin PRIVATE
            ${CMAKE_CURRENT_SOURCE_DIR}/tests
            ${JUNE2_INCLUDE_DIR})
        target_link_libraries(test_plugin PRIVATE plague_rats_june_plugin plague_rats)

        # Test binary: test_plugin_mpi (run under mpiexec -n 1, 2, 4: the rat state
        # over several ranks must be bit-identical to one rank's)
        if(PLAGUE_RATS_MPI)
            add_executable(test_plugin_mpi tests/test_plugin_mpi.cpp)
            target_include_directories(test_plugin_mpi PRIVATE
                ${CMAKE_CURRENT_SOURCE_DIR}/tests)
            target_link_libraries(test_plugin_mpi PRIVATE plague_rats_june_plugin plague_rats)
        endif()
    endif()
    message(STATUS "plague_rats_june_plugin: enabled (JUNE2_INCLUDE_DIR=${JUNE2_INCLUDE_DIR}, MPI=${PLAGUE_RATS_MPI})")
else()
    message(STATUS "plague_rats_june_plugin: skipped (set -DJUNE2_INCLUDE_DIR=<june2/include>)")
endif()
