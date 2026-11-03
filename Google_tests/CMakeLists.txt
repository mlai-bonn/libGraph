# GoogleTest suite of libGraph.
#
# Every tests/*.cpp file becomes its own test executable (libGraph_test_<file>), so new test files are
# picked up without editing this file (re-run CMake, or rely on CONFIGURE_DEPENDS). Each executable links
# GTest::gtest_main, so test files must not define main().
#
# Usually configured from the repository root (cmake -S . -B build). Configuring this directory on its own
# (cmake -S Google_tests -B build) also works: it then pulls in the root project for libGraph::libGraph.
cmake_minimum_required(VERSION 3.20)

if (NOT TARGET libGraph::libGraph)
    project(Google_tests LANGUAGES CXX)
    set(LIBGRAPH_BUILD_TESTS OFF)
    add_subdirectory(.. ${CMAKE_CURRENT_BINARY_DIR}/libGraph)
    enable_testing()
endif ()

option(LIBGRAPH_SANITIZE "Build the tests (and googletest) with AddressSanitizer and UBSan" OFF)
if (LIBGRAPH_SANITIZE)
    add_compile_options(-fsanitize=address,undefined -fno-omit-frame-pointer -fno-sanitize-recover=undefined)
    add_link_options(-fsanitize=address,undefined)
    add_compile_definitions(_GLIBCXX_ASSERTIONS)
endif ()

# googletest: use the local checkout in Google_tests/lib when present, otherwise download a pinned release.
if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/lib/CMakeLists.txt)
    set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
    set(BUILD_GMOCK OFF CACHE BOOL "" FORCE)
    add_subdirectory(lib ${CMAKE_CURRENT_BINARY_DIR}/googletest EXCLUDE_FROM_ALL)
else ()
    include(FetchContent)
    FetchContent_Declare(googletest
            URL https://github.com/google/googletest/archive/refs/tags/v1.16.0.tar.gz
            DOWNLOAD_EXTRACT_TIMESTAMP TRUE)
    set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
    set(BUILD_GMOCK OFF CACHE BOOL "" FORCE)
    FetchContent_MakeAvailable(googletest)
endif ()
if (NOT TARGET GTest::gtest_main)
    add_library(GTest::gtest_main ALIAS gtest_main)
endif ()

find_package(OpenMP)
include(GoogleTest)

file(GLOB LIBGRAPH_TEST_SOURCES CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/tests/*.cpp)
set(LIBGRAPH_TEST_TARGETS)
foreach (test_source IN LISTS LIBGRAPH_TEST_SOURCES)
    get_filename_component(test_name ${test_source} NAME_WE)
    set(test_target libGraph_test_${test_name})
    add_executable(${test_target} ${test_source})
    target_include_directories(${test_target} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests)
    target_compile_definitions(${test_target} PRIVATE LIBGRAPH_SOURCE_DIR="${PROJECT_SOURCE_DIR}")
    target_link_libraries(${test_target} PRIVATE libGraph::libGraph GTest::gtest_main)
    if (OpenMP_CXX_FOUND)
        target_link_libraries(${test_target} PRIVATE OpenMP::OpenMP_CXX)
    endif ()
    gtest_discover_tests(${test_target} DISCOVERY_TIMEOUT 120 PROPERTIES LABELS unit)
    list(APPEND LIBGRAPH_TEST_TARGETS ${test_target})
endforeach ()

# Two translation units that both include every umbrella header must link (ODR, PLAN.md P-03).
add_executable(libGraph_link_test link/link_tu_a.cpp link/link_tu_b.cpp)
target_link_libraries(libGraph_link_test PRIVATE libGraph::libGraph)
if (OpenMP_CXX_FOUND)
    target_link_libraries(libGraph_link_test PRIVATE OpenMP::OpenMP_CXX)
endif ()
add_test(NAME libGraph_link_test COMMAND libGraph_link_test)
set_tests_properties(libGraph_link_test PROPERTIES LABELS build)

# Builds all test executables: cmake --build <dir> --target libGraph_tests
add_custom_target(libGraph_tests DEPENDS ${LIBGRAPH_TEST_TARGETS} libGraph_link_test)
