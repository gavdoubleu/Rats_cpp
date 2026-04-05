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
    src/ic_generator.cpp)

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
# Test binary: test_ode (Phase 1 — single-node ODE correctness)
# ---------------------------------------------------------------------------
add_executable(test_ode
    tests/test_ode.cpp)

target_include_directories(test_ode PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/tests)

target_link_libraries(test_ode PRIVATE plague_rats)

# ---------------------------------------------------------------------------
# Test binary: test_network (Phase 2 — network / cross-node terms)
# ---------------------------------------------------------------------------
add_executable(test_network
    tests/test_network.cpp)

target_include_directories(test_network PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/tests)

target_link_libraries(test_network PRIVATE plague_rats)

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
# Tool: gen_initial_state
# ---------------------------------------------------------------------------
add_executable(gen_initial_state tools/gen_initial_state.cpp)
target_link_libraries(gen_initial_state PRIVATE plague_rats)

# ---------------------------------------------------------------------------
# Benchmark: benchmark
# ---------------------------------------------------------------------------
add_executable(benchmark benchmarks/benchmark.cpp)
target_link_libraries(benchmark PRIVATE plague_rats)
