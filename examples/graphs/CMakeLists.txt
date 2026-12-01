# Built from the repository root with -DLIBGRAPH_BUILD_EXAMPLES=ON, or configured on its own
# (cmake -S examples/graphs -B build).
cmake_minimum_required(VERSION 3.20)

if (NOT TARGET libGraph::libGraph)
    project(GraphExamples LANGUAGES CXX)
    set(LIBGRAPH_BUILD_TESTS OFF)
    add_subdirectory(../.. ${CMAKE_CURRENT_BINARY_DIR}/libGraph)
endif ()

add_executable(GraphExamples main.cpp)
target_link_libraries(GraphExamples PRIVATE libGraph::libGraph)
