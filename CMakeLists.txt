# libGraph: header-only C++20 graph library.
#
#   cmake -S . -B build                 # configure (tests are built by default for the top-level project)
#   cmake --build build -j              # build the tests
#   ctest --test-dir build              # run them
#
# Consumers: add_subdirectory(libGraph) or FetchContent, then
#   target_link_libraries(my_target PRIVATE libGraph::libGraph)
# and include "libGraph.h" (core), "libGraphHops.h" (Hops) or "libGraphGED.h" (GED).
cmake_minimum_required(VERSION 3.21) # PROJECT_IS_TOP_LEVEL
project(libGraph LANGUAGES CXX)

option(LIBGRAPH_BUILD_TESTS "Build the GoogleTest suite (Google_tests)" ${PROJECT_IS_TOP_LEVEL})
option(LIBGRAPH_BUILD_EXAMPLES "Build the examples that need no external data or libraries" OFF)
option(LIBGRAPH_BUILD_EXECUTABLES "Build executables/graph_conversions" OFF)

add_library(libGraph INTERFACE)
add_library(libGraph::libGraph ALIAS libGraph)
target_include_directories(libGraph INTERFACE
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:include>)
target_compile_features(libGraph INTERFACE cxx_std_20)

# Hops uses OpenMP when it is available (it runs single-threaded otherwise). Link this target to get it.
find_package(OpenMP)
add_library(libGraph_Hops INTERFACE)
add_library(libGraph::Hops ALIAS libGraph_Hops)
target_link_libraries(libGraph_Hops INTERFACE libGraph::libGraph)
if (OpenMP_CXX_FOUND)
    target_link_libraries(libGraph_Hops INTERFACE OpenMP::OpenMP_CXX)
endif ()

if (LIBGRAPH_BUILD_TESTS)
    enable_testing()
    add_subdirectory(Google_tests)
endif ()

if (LIBGRAPH_BUILD_EXAMPLES)
    add_subdirectory(examples/graphs)
    add_subdirectory(examples/tu_datasets)
endif ()

if (LIBGRAPH_BUILD_EXECUTABLES)
    add_subdirectory(executables/graph_conversions)
endif ()
