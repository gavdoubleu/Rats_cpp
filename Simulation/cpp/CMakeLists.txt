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
    src/ode.cpp)

target_include_directories(plague_rats PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/include
    ${HDF5_INCLUDE_DIRS})

target_link_libraries(plague_rats PUBLIC
    OpenMP::OpenMP_CXX)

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
