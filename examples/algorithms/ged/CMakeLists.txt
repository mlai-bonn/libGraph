# GED example: needs a GEDLIB checkout (default: external/gedlib, override with -DGEDLIB_ROOT=...) with its
# external libraries built (ext/nomad.3.8.1/lib, ext/libsvm.3.22, ext/fann.2.2.0/lib), and Boost (system
# Boost via find_package, or an extracted Boost in <GEDLIB_ROOT>/ext/boost). GUROBI is optional: with it
# the example uses the exact method F2, otherwise the BIPARTITE heuristic.
#
#   cmake -S examples/algorithms/ged -B build-ged && cmake --build build-ged
cmake_minimum_required(VERSION 3.20)

if (NOT TARGET libGraph::libGraph)
    project(GEDExample LANGUAGES CXX)
    set(LIBGRAPH_BUILD_TESTS OFF)
    add_subdirectory(../../.. ${CMAKE_CURRENT_BINARY_DIR}/libGraph)
endif ()
list(APPEND CMAKE_MODULE_PATH ${CMAKE_CURRENT_SOURCE_DIR}/../../../cmake)

set(GEDLIB_ROOT ${CMAKE_CURRENT_SOURCE_DIR}/../../../external/gedlib CACHE PATH "Path to the GEDLIB checkout")
if (NOT EXISTS ${GEDLIB_ROOT}/src/env/ged_env.hpp)
    message(FATAL_ERROR "GEDLIB not found in GEDLIB_ROOT=${GEDLIB_ROOT}")
endif ()

# Boost: GEDLIB's bundled boost.1.69.0 does not compile as C++20, so use a newer one.
find_package(Boost CONFIG QUIET)
if (Boost_FOUND)
    set(GED_BOOST_INCLUDE_DIRS ${Boost_INCLUDE_DIRS})
elseif (EXISTS ${GEDLIB_ROOT}/ext/boost/boost)
    set(GED_BOOST_INCLUDE_DIRS ${GEDLIB_ROOT}/ext/boost)
else ()
    message(FATAL_ERROR "Boost not found: install it or extract it to ${GEDLIB_ROOT}/ext/boost")
endif ()

find_package(GUROBI QUIET)
find_package(OpenMP)

find_library(GED_NOMAD_LIBRARY nomad HINTS ${GEDLIB_ROOT}/ext/nomad.3.8.1/lib REQUIRED)
find_library(GED_SVM_LIBRARY svm HINTS ${GEDLIB_ROOT}/ext/libsvm.3.22 REQUIRED)
find_library(GED_FANN_LIBRARY doublefann HINTS ${GEDLIB_ROOT}/ext/fann.2.2.0/lib REQUIRED)

add_executable(GEDExample main.cpp)
target_compile_definitions(GEDExample PRIVATE GEDLIB)
target_include_directories(GEDExample SYSTEM PRIVATE
        ${GEDLIB_ROOT}
        ${GED_BOOST_INCLUDE_DIRS}
        ${GEDLIB_ROOT}/ext/eigen.3.3.4/Eigen
        ${GEDLIB_ROOT}/ext/nomad.3.8.1/src
        ${GEDLIB_ROOT}/ext/nomad.3.8.1/ext/sgtelib/src
        ${GEDLIB_ROOT}/ext/lsape.5/cpp/include
        ${GEDLIB_ROOT}/ext/libsvm.3.22
        ${GEDLIB_ROOT}/ext/fann.2.2.0/include)
# GCC 15 rejects some template bodies in the bundled Eigen 3.3.4
if (CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND CMAKE_CXX_COMPILER_VERSION VERSION_GREATER_EQUAL 15)
    target_compile_options(GEDExample PRIVATE -Wno-template-body)
endif ()
target_link_libraries(GEDExample PRIVATE libGraph::libGraph ${GED_SVM_LIBRARY} ${GED_NOMAD_LIBRARY} ${GED_FANN_LIBRARY})
if (GUROBI_FOUND)
    target_compile_definitions(GEDExample PRIVATE GUROBI)
    target_link_libraries(GEDExample PRIVATE GUROBI::GUROBI)
endif ()
if (OpenMP_CXX_FOUND)
    target_link_libraries(GEDExample PRIVATE OpenMP::OpenMP_CXX)
endif ()
