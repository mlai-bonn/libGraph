# Built from the repository root with -DLIBGRAPH_BUILD_EXAMPLES=ON, or configured on its own
# (cmake -S examples/tu_datasets -B build).
cmake_minimum_required(VERSION 3.20)

if (NOT TARGET libGraph::libGraph)
    project(TUDatasets LANGUAGES CXX)
    set(LIBGRAPH_BUILD_TESTS OFF)
    add_subdirectory(../.. ${CMAKE_CURRENT_BINARY_DIR}/libGraph)
endif ()

add_executable(TUDatasets main.cpp)
target_link_libraries(TUDatasets PRIVATE libGraph::libGraph)
