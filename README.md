# libGraph: A C++ library for graph-based tasks

libGraph is a header-only C++20 library providing graph data structures, binary graph serialization, and implementations/wrappers of several graph algorithms (HOPS pattern counting, geodesic cores, outerplanar subgraphs, spanning trees, and graph edit distance via [gedlib](https://github.com/dbblumenthal/gedlib)).

Include one of the umbrella headers:

| Header | Content | Dependencies |
|---|---|---|
| [libGraph.h](include/libGraph.h) | graph classes, I/O, closures, algorithms | none |
| [libGraphHops.h](include/libGraphHops.h) | the above plus HOPS | OpenMP optional (single-threaded without it) |
| [libGraphGED.h](include/libGraphGED.h) | `libGraph.h` plus graph edit distance | none for edit paths; GEDLIB and Boost for the GEDLIB wrapper (define `GEDLIB`) |

## Usage

With CMake (`add_subdirectory` or `FetchContent`):

```cmake
add_subdirectory(libGraph)
target_link_libraries(my_target PRIVATE libGraph::libGraph)  # or libGraph::Hops, which also links OpenMP if found
```

Without CMake, add `include/` to the include path and compile as C++20.

## Repository layout

| Path | Content |
|---|---|
| `include/` | The library itself (header-only) |
| `include/GraphDataStructures/` | Graph classes (`GraphBase.h`, `GraphData.h`, …) |
| `include/Algorithms/` | GED wrapper, geodesic core, outerplanar subgraphs, spanning trees, metric approximation |
| `include/Hops/` | HOPS embedding/pattern counting and its ChoPS extensions |
| `include/Closures/` | Graph closure operators |
| `include/io/` | File evaluation and I/O helpers |
| `examples/` | Standalone example projects (`graphs`, `tu_datasets`, `algorithms/ged`), each with its own `CMakeLists.txt`; `graphs` and `tu_datasets` are also part of the root build |
| `executables/` | `graph_conversions` (graph format converter); `test` is a legacy harness that no longer builds |
| `Google_tests/` | GoogleTest test suite |
| `tools/ci/` | Header self-containment and ODR checks used by CI |
| `python/graph_plotting/` | Python helper for plotting graphs |
| `cmake/` | `FindGUROBI.cmake` for the optional Gurobi-based exact GED methods |

## Requirements

- C++20 compiler (CI uses g++ 13 and 14)
- CMake ≥ 3.21 (for the root project)
- Optional: OpenMP (parallel HOPS runs)
- Optional: [gedlib](https://github.com/dbblumenthal/gedlib) and Boost for computing graph edit distances (enabled with `#define GEDLIB`)
- Optional: Gurobi for the exact GED methods F1/F2/COMPACT_MIP (enabled with `#define GUROBI`)

## Graph classes

- **GraphStruct**: undirected (labeled) graph
- **DGraphStruct**: directed (labeled) graph
- **DDataGraph**: directed graph with node and edge features
- **UDataGraph**: undirected graph with node and edge features
- **GraphData\<T\>**: collection of graphs of one of the above classes, for saving and loading multiple graphs in one file

## Algorithms

### HOPS [(paper)](https://dl.acm.org/doi/10.1145/3394486.3403180)
Estimating pattern (tree/graph) embedding counts by sampling.
1. Construct class: `Hops(GraphData<GraphStruct> graphs, std::string out_path = "")`
2. Run hops: `Hops::Run(size_t graphId, GraphStruct& pattern, RunParameters)`
3. Read the result from `hops.hopsEvaluation` (e.g. `hopsEstimation`)

Notes:
- Random streams: `FastRun` (`iteration_per_node`) seeds the generator of every root image from (seed, root image),
  `RandomRun` (`runtime`) every thread from (seed, thread), both through a `std::seed_seq` (`hops_detail::SeedStream`).
  FastRun results do not depend on the thread count. Until Nov 2026 the generators were seeded with `seed + root` and
  `seed + thread`, so runs with consecutive seeds shared streams and their estimates were correlated (ChoPS-L2);
  **since that fix a given seed produces different numbers than before.**
- A user `RunParameters::spanningTree` must be directed away from its root (one node of in-degree 0, all others
  in-degree 1); otherwise `Run` throws `std::invalid_argument` (ChoPS-L1).
- The ChoPS extensions (plans, root distributions, re-weighting, diagnostics; see `include/Hops/HopsOptions.h` and
  `RunParameters`) are off by default. With the defaults a given seed gives the results of the plain sampler.
- `Evaluation::threads` is the number of threads that actually ran (ChoPS-L4).

### Geodesic Core [(paper)](https://arxiv.org/abs/2206.07350)
See `include/Algorithms/GeodesicCore/`.

### Outerplanar subgraphs & spanning trees
Maximal outerplanar subgraph algorithms (Mitchell, DFS-based) and spanning tree utilities in `include/Algorithms/Graph/`.

### Graph Edit Distance (GED)
For GED computations we wrap the external library [gedlib](https://github.com/dbblumenthal/gedlib) (`include/Algorithms/GED/`). On top of the raw distance, the module can reconstruct *edit paths* (sequences of intermediate graphs from a source to a target graph) with configurable operation-ordering strategies.

Build steps:

1. Navigate to the [external](external) folder and clone the gedlib repository:
```bash
git clone https://github.com/dbblumenthal/gedlib.git
```
2. Follow the [instructions](https://github.com/dbblumenthal/gedlib/blob/master/README.md) in the gedlib repository to build the library.
   Hints:
    - You need: CMake, Doxygen and OpenMP
    - If using the C++20 standard (as in this repo) replace boost 1.69.0 by boost 1.89.0 [(download)](https://archives.boost.io/release/1.89.0/source/boost_1_89_0.tar.gz).
    - If everything is installed properly, use:
      ```bash
      python install.py
      ```
      to build the library.
3. Define `GEDLIB` before including `libGraphGED.h` (and `GUROBI` if the MIP-based exact methods are wanted).
4. [examples/algorithms/ged](examples/algorithms/ged) contains a complete example using gedlib with our graph classes. Its [CMakeLists.txt](examples/algorithms/ged/CMakeLists.txt)
   shows the include paths and libraries (configure it on its own; override the gedlib location with `-DGEDLIB_ROOT=...`).

## Tests

The GoogleTest suite in `Google_tests/` covers the graph classes, I/O, algorithms, closures, cores, outerplanar subgraphs, HOPS and the GED edit paths:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure -j 8
```

Every `Google_tests/tests/*.cpp` file becomes its own executable. googletest is downloaded unless `Google_tests/lib` contains a checkout. Tests that need external graph data are skipped if it is missing (set its location with the environment variable `LIBGRAPH_TEST_DATA`). The GEDLIB wrapper itself is not covered by the suite.

| CMake option | Default | Effect |
|---|---|---|
| `LIBGRAPH_BUILD_TESTS` | ON if top-level | build the test suite |
| `LIBGRAPH_SANITIZE` | OFF | build the tests with ASan and UBSan |
| `LIBGRAPH_BUILD_EXAMPLES` | OFF | build `examples/graphs` and `examples/tu_datasets` |
| `LIBGRAPH_BUILD_EXECUTABLES` | OFF | build `executables/graph_conversions` |

`tools/ci/check_headers.sh` and `tools/ci/check_odr.sh` check that every header compiles on its own and that two translation units link; run them with and without `-fopenmp` after changing headers.

## Binary graph formats (`.bgf`, `.bgfs`)

`.bgfs` is the compact variant and the default of `Save`: it stores counts and node ids as 32-bit integers, so it needs fewer than 2^32 nodes and edges. It also stores node features as `unsigned int`; use `.bgf` for real-valued or negative node features. Edge features are doubles in both formats.

All headers come first, then all bodies in the same order.

| Field | `.bgf` | `.bgfs` |
|---|---|---|
| **File** | | |
| format version (= 1) | int | int |
| number of graphs | int | int |
| **Header, for each graph** | | |
| length of the graph name, graph name | unsigned int, bytes | unsigned int, bytes |
| graph type | enum `GraphType` | enum `GraphType` |
| number of nodes | size_t | unsigned int |
| number of node features | unsigned int | unsigned int |
| per node feature: name length, name | unsigned int, bytes | unsigned int, bytes |
| number of edge records | size_t | unsigned int |
| number of edge features | unsigned int | unsigned int |
| per edge feature: name length, name | unsigned int, bytes | unsigned int, bytes |
| **Body, for each graph** | | |
| per node: each node feature | double | unsigned int |
| per edge: source, destination | size_t, size_t | unsigned int, unsigned int |
| per edge, after its ids: each edge feature | double | double |

Undirected graphs store every edge once (source ≤ destination), directed graphs every arc; self-loops are stored once.

Note: the format stores raw in-memory representations (`size_t`, enum values), so files are not portable across platforms with different type sizes or endianness.
