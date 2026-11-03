# Graph format conversion tool. Built from the repository root with -DLIBGRAPH_BUILD_EXECUTABLES=ON,
# or configured on its own (cmake -S executables/graph_conversions -B build).
cmake_minimum_required(VERSION 3.20)

if (NOT TARGET libGraph::libGraph)
    project(graph_conversions LANGUAGES CXX)
    set(LIBGRAPH_BUILD_TESTS OFF)
    add_subdirectory(../.. ${CMAKE_CURRENT_BINARY_DIR}/libGraph)
endif ()

# convert_graphs.cpp uses OpenMP directly
find_package(OpenMP REQUIRED)
add_executable(ConvertGraphs convert_graphs.cpp)
target_link_libraries(ConvertGraphs PRIVATE libGraph::libGraph OpenMP::OpenMP_CXX)
