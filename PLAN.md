# libGraph: fix and optimization plan

Audit date: 2026-11-03. **This is a plan only. No source file was changed.**

## How it was produced

**Five parallel scanners** covered the whole library:

| Scanner | Scope | Findings |
|---|---|---|
| 1 | Core: `GraphBase.h`, `GraphStructs.h`, `GraphExtended.h`, typedefs and enums | 30 (C1-) |
| 2 | Containers: `GraphData`, directed and featured graphs, outerplanar data, `GraphFunctions`, `SimplePatterns` | 34 (C2-) |
| 3 | Algorithms and closures | 22 (C3-) |
| 4 | GED module | 19 (C4-) |
| 5 | Hops, I/O, loaders, build, tests, executables | 41 (C5-), plus 4 cross-scope notes (X1–X4) |

**Three independent reviewers** then checked those findings:

| Reviewer | Lens | Result |
|---|---|---|
| **A** | Re-verified every bug, build and test claim against the code, mostly with its own sanitizer repros | 110 confirmed, 3 plausible, 8 severity changes, **0 rejected**; 4 missed bugs (A-M1..M4) |
| **B** | Verified the optimizations with benchmarks, and checked how fixes interact | 38 keep, 8 modify; 20 fix couplings (K1–K20); 11 missed optimizations (B-M1..M11) |
| **C** | Deduplication, reconciliation with TODO.md, coverage gaps, fix order | 150 raw findings in 54 clusters; 9 new findings (R-01..R-09) |

This file merges all of it. Each actionable item is a **cluster `P-xx`**: one root cause, one fix. The scanners' and
reviewers' IDs are listed under each cluster so the detail can be traced. The raw reports and repro programs are
in the session scratchpad (see the appendix); they are not part of the repo.

Unless a test says otherwise, repros used g++ 15.2, `-std=c++20`, ASan, UBSan and `_GLIBCXX_ASSERTIONS`.

---

## 1. Executive summary

The library is in worse shape than TODO.md suggests:
- **Nothing in TODO.md (2026-06-12) has been fixed.** Three of its items are misdescribed and four understate the problem.
- **The GoogleTest suite does not compile** (81 errors, stale API). That is why the regressions below went unnoticed.
- **The two examples, `executables/test` and `convert_graphs` do not build or run** on their default input.
- **Including `libGraph.h` from two `.cpp` files fails to link** (73 duplicate symbols, ODR).
- Without Boost, the include fails outright, because of one unused include.

**Crashes and wrong results in everyday operations** (all reproduced):

| # | What | Where | Cluster |
|---|---|---|---|
| 1 | `GraphStruct(name, n)` crashes; with labels, the labels are silently dropped. This hits every sized constructor, `SubGraph`, spanning trees and labelled Hops. | `GraphBase.h:612-619` | P-01 |
| 2 | Every BINARY `Save` segfaults (`Out.write((char*)(true), 1)`). | `GraphBase.h:1056`, `GraphDirectedBase.h:417` | P-02 |
| 3 | `AddNode()` / `RemoveNode()` on unlabelled graphs read out of bounds (heap) or hit UB. | `GraphBase.h:666/681`, `RemoveNode` | P-10 |
| 4 | The label index appends instead of rebuilding: degrees double on every `SetLabels` or `AddNode`, and memory grows O(V·E) (16k nodes take 2.2 GB). | `update_node_label_information` | P-11 |
| 5 | Labelled Hops reads out of bounds on every run; dense-label (≥10 labels) graphs crash. | `Hops.h:965-973` + label API | P-12 |
| 6 | Directed `AddNodes(k)` grows the in/out degree tables by 1, so `AddEdge` writes out of range. | `GraphDirectedBase.h:452-469` | P-22 |
| 7 | All four Dijkstra variants return wrong distances and drop the source from the path. | featured-base headers | P-31 |
| 8 | GED edit paths: 2378 of 21000 random cases are wrong (10.8%). Three fixes bring that to 0. | `GEDEvaluation.h:591`, `:637` | P-41 |
| 9 | The TU dataset loader gives every node attribute the same value, crashes on unlabelled datasets (IMDB, COLLAB, REDDIT) and mis-parses edge attributes. | `LoadSaveGraphDatasets.h` | P-49 |
| 10 | The recursive BCC overflows the stack on a 50k-node path, even at -O2 without sanitizers. | `GraphAlgorithms.h:395/469` | P-34 |
| 11 | Mitchell's outerplanar subgraph kept 4 of 9 edges on an outerplanar input, including edges not in G. | `OuterplanarSubgraphMitchell.h` | P-33 |
| 12 | `UDataGraph`/`DDataGraph` files saved in the default `.bgfs` format cannot be read back. | `WriteGraph`/`WriteNodeFeatures` | P-18 |
| 13 | `GraphData<T>("file.edges")` throws "Not a directory", so `convert_graphs` dies on its default input. | `GraphData.h:584`, `LoadSave.h:108` | P-55 |
| 14 | Hops writes out of bounds for any disconnected pattern. | `Hops.h:291-299` | P-46 |

**Biggest measured speedups** (reviewer B):

| What | Before | After | Cluster |
|---|---|---|---|
| Building a graph node by node (the C1-07 and C1-03 fixes with an early return) | 3.4 s and 2.2 GB at 16k nodes | 0.01 s at 200k nodes | P-10/P-11 |
| GED edit-path generation (move constructors, the C1-03 fix, lazy labelled adjacency) | 560 µs/op at n≈200 | 41 µs/op (13.6×); 6.4× at n≈25 | P-25/P-11 |
| `.edges` loading (bulk sort instead of insertion sort) | 5.3 s at 2M edges; 45 s for a 200k-leaf hub | 0.76 s; 24 ms | P-19 |
| `MergeGEDResults` | O(R²), infeasible at NCI1 scale | O(R log R) | P-44 |
| `SubGraph` | quadratic (≈200 s at 1M nodes) | linear | P-32 |

---

## 2. Ground rules for executing this plan

1. **Phase 0 first.** Make it build, link from two translation units and run the test suite under sanitizers.
   Then every later fix lands with a regression test.
2. **Core invariants before modules.** Hops, GED and all algorithms go through `GraphBase`.
3. **Performance only after correctness tests are green.** Several optimizations change behaviour: moves, hashing,
   lazy label index.
4. **Respect the couplings in §4.** Some fixes are UB, or a slowdown, if they land alone.
5. **Output-changing fixes are bundled under one dataset version bump** (K9): GED path generation and hashing.

---

## 3. Phased plan

Each cluster entry reads: **ID: title, followed by severity**, then:
- **Members:** the raw IDs it covers.
- **Fix:** the change that resolves all members.
- **Notes:** reviewer corrections and couplings, where there are any.

Severities are after reviewer A's reconciliation.

### Phase 0: build, link and test harness (unblockers)

Order inside the phase: P-06 + P-07 → P-03 → P-01 + P-02 → P-04 → P-05 → P-08.

- **P-06: the umbrella header forces Boost, OpenMP and GED on every consumer.** HIGH
  - Members: C1-23, C4-02, C5-05 (C3-21 and C4-18 in part).
  - Fix:
    - Delete the unused `#include <boost/graph/filtered_graph.hpp>` (`GEDEvaluation.h:8`).
    - Add direct includes: `<list>` to `GEDStructs.h`; `<numeric>`, `<random>` and `<set>` to `GEDEvaluation.h`.
    - Split the umbrella into `libGraph.h` (core), `libGraphHops.h` and `libGraphGED.h`.
    - Guard `omp_*` with `#ifdef _OPENMP`.
    - Move `#ifdef GEDLIB` outside the include guard.
  - Notes:
    - B found that deleting the line alone already compiles. Add the includes anyway, for self-containment.
    - **Do not** use C4-18's `#error` option (K13).
- **P-07: headers are not self-contained.** MEDIUM
  - Members: C2-23, C3-21, C5-06, TODO "missing direct includes".
  - Fix: add the direct includes. CI runs `-fsyntax-only` on each header as the first include.
- **P-03: ODR violations, from non-`inline` out-of-class definitions and `static` free functions in headers.** HIGH
  - Members: C2-08, C3-04, C5-03, TODO "ODR violations".
  - Fix: add `inline` to the 73 symbols listed in `hdr/odr.txt`, and turn `static` header functions into `inline`.
  - Notes:
    - CI must link two TUs **both with and without `-DGEDLIB`**. C5-03 claimed the GED items now link cleanly, which is wrong: `GEDLIBWrapper.h:217, 276, 308, 333` are still non-inline and only compiled under `GEDLIB`.
    - K16: keep `inline`-in-header for now. A later `.cpp` split needs P-07 first, and no `#ifdef _OPENMP`/`GEDLIB` inside inline bodies.
- **P-01: `create_graph` calls `SetLabels` before `_graph` is allocated.** HIGH
  - Members: C1-01, C2-25, C3-03, X1. It is the root cause of C5-11 part 1, the label loss in C2-24 and every `T(name, n)` path.
  - Fix (`GraphBase.h:612-619`):
    - Allocate `_graph`/`_degrees` first.
    - Call `SetLabels` only when labels are non-empty; otherwise set `labelType = UNLABELED`.
    - Compare against `nodes()`.
  - Notes: **it must ship with the C1-07 part of P-10 and the C1-03 part of P-11** (A, K5). Otherwise the next `AddNode` reads out of bounds, and C1-03 alone makes node-by-node building 3.7× slower.
- **P-02: BINARY save writes from address 0x1.** HIGH
  - Members: C1-02, C2-03, plus `ConvertWikiTopcats`.
  - Fix: `const bool onlyGraph = true; Out.write(reinterpret_cast<const char*>(&onlyGraph), 1);` in both writers. The file format is unchanged.
- **P-04: the GoogleTest suite does not compile, and some tests cannot fail.** HIGH
  - Members: C1-24, C5-01, C2-22, C5-09.
  - Fix:
    - Port the tests to the current API (`AddEdge`, `IsEdge`, `GraphStruct(name,(INDEX)n)`).
    - Rewrite `SimplePatterns` on `T(name,n)` with the default `T=GraphStruct`.
    - Replace "data file missing → return" with `GTEST_SKIP()`.
    - Write outputs under `::testing::TempDir()`.
  - Notes: the suite needs P-01 to *run*, not to compile.
- **P-05: build infrastructure is missing or broken.** HIGH
  - Members: C5-04, C5-10, R-07, TODO "No root CMakeLists" / "No CI" / "Hard-coded compiler" / "Broken executables/test".
  - Current problems: there is no root CMake and no CI, gtest is not fetchable, and the `executables/test` target is broken.
  - Fix:
    - A root `CMakeLists.txt` with an INTERFACE target `libGraph::libGraph`.
    - Fetch googletest with `FetchContent`, and use `gtest_discover_tests`.
    - Remove `CMAKE_CXX_COMPILER /usr/bin/g++-11`.
    - Delete `executables/test`, or fold it into GoogleTest (`closures.h` uses the non-existent `GraphClosureSP`; `load_save.h:108` uses `||`, which masks failures).
    - CI matrix: gcc and clang (+libc++), ASan/UBSan, two-TU link, a per-header syntax check, and examples.
- **P-08: the examples do not build.** MEDIUM
  - Members: C5-02, C4-07, C5-08.
  - Fix:
    - Rename the API calls; use `Circle<UDataGraph>(3)` and `target_graph->`.
    - Fix the Boost path (`ext/boost.1.89.0` does not exist; use `find_package(Boost)`).
    - Guard the FindGUROBI target.
  - Notes: C4-07 also needs P-04's `SimplePatterns` rewrite (A).

**Tests:**
- A two-TU link test, with and without `-DGEDLIB`.
- A per-header `-fsyntax-only` loop.
- `GraphStruct("g",(INDEX)3)` has 3 nodes, 0 labels and `UNLABELED`; `GraphStruct("g",3,{1,2,3})` keeps its labels.
- A BINARY save→load round trip.
- A sanitizer CI job.
- The examples build.

### Phase 1: core invariants (GraphBase)

Order: P-10 → P-11 → P-12, then P-13, P-14, P-15, P-16, P-54, P-26, P-30.

- **P-10: node mutation leaves the side tables inconsistent.** HIGH
  - Members: C1-07 (raised to HIGH by A), C2-10, C1-26, R-06, A-M2, C2-34; C4-10 in part.
  - Fix:
    - Enforce the invariant "each per-node table (`_labels`, `_node_data`, `_edge_data`, in/out degrees) is empty or has size `nodes()`" in one place.
    - Base `AddNodes`/`RemoveNode` become the only mutation path, with protected hooks `on_nodes_added(k)` and `on_node_removed(id)`.
    - Push labels only when `!_labels.empty()`.
    - `RemoveNode` returns `bool` or throws, and the hooks run only on success.
    - Label-file count ≠ `nodes()` → throw.
    - `RemoveNodes` removes in descending order, deduplicated.
  - Notes: K6: once unlabelled graphs really are `UNLABELED`, `GEDEvaluation.h:77` drops relabel operations that GEDLIB still charges for. Handle that in P-41.
- **P-11: the label index appends instead of rebuilding, and is rebuilt O(V+E) on every node edit.** HIGH
  - Members: C1-03, C1-15 (MODIFY), C2-32, B-M1, B-M2.
  - Fix, in stages:
    1. `clear()` then `assign()` the label structures, plus an early `UNLABELED` return when labels are empty. Ship with P-01 and P-10.
    2. A lazy labelled adjacency: dirty flag, rebuilt on the first labelled query. Only Hops reads it. `operator==` must stop comparing these caches.
    3. Optionally, incremental updates in `AddEdge`/`RemoveEdge`.
  - Notes:
    - Measured: 2.2 GB → 7 MB, and GED copies get cheaper (B-M2: the C1-03 fix alone halves GED time at n≈200).
    - K20: settle the P-12 label-index scheme before making updates incremental.
- **P-12: the label-aware query API is wrong for DENSE storage and for raw (unmapped) labels.** HIGH
  - Members: C1-04, C1-05, C1-06, C5-11, C5-21.
  - Fix:
    - One accessor layer (`degreeByLabel`, `degree(n,label)`, `neighbor(n,i,label)`, `has_neighbor_label`). It maps raw labels through `labelMappingPair.first.find()` (unknown means 0) and branches SPARSE/DENSE, using `find()` and never `operator[]` in getters.
    - `isBigger` translates the pattern's labels into the graph's mapping.
    - Hops builds `BFSOrderLabelMap` from `currentPattern->labels()`.
    - `MIN_LABEL_BIG_GRAPH` uses `min_element` by frequency.
  - Notes: depends on P-01 and P-11. A: Hops indexes `degreeByLabel(..)[label]` directly (`Hops.h:971,973`), so it must map there too.
- **P-13: the reverse label mapping is off by one.** LOW (latent)
  - Members: C1-29, C2-20, X3.
  - Fix: capture `id = labelMapping.size()` before both inserts (`GraphFunctions.h:345-350`).
- **P-14: the connectivity cache is never invalidated.** MEDIUM
  - Members: C1-17, C4-05, C4-14, B-M11.
  - Problems: the cache goes stale, a 0-node graph crashes, and GED runs a BFS on every edge step.
  - Fix:
    - One `invalidate_derived()`, called from every mutator.
    - `GetConnectivity` returns early when n==0.
    - GED computes connectivity only when `connected_only` is set.
  - Notes: K8: invalidate before removing the per-step checks.
- **P-15: `GraphExtended` search state is wrong.** MEDIUM
  - Members: C1-14, C3-17, A-M3.
  - Problems: the reset semantics are wrong and `_parents` is never resized. A-M3: `GetConnectedComponents` aborts on `back()` of an empty vector after `Reset`, rather than just returning a wrong result. Both spanning trees share the same reset code.
  - Fix: on a size change, fill with 0 and set `_visited_id = 1`; resize `_parents`.
- **P-16: `AddEdge`/`RemoveEdge` robustness.** MEDIUM
  - Members: C1-13, C2-17, X4.
  - Problems: no bounds check, inconsistent self-loops, and data written before the existence check.
  - Fix:
    - Validate ids (`std::out_of_range`).
    - **Self-loops: store once and count once.** Do not reject them, because TU datasets contain self-loops (A). Apply the policy in iterators and in all writers (P-18).
    - In data graphs: `if (check && IsEdge) return false;`, then insert, then store the data.
  - Notes: K14: TU `_A.txt` lists both directions, so dedupe before skipping existence checks.
- **P-54: the base `GetNodeData`/`GetEdgeData` return a reference to a temporary.** HIGH
  - Members: TODO "dangling references" (`GraphBase.h:153,157`, still present).
  - Fix: return a reference to a function-local `static const std::vector<double>`, keeping the `const&` signature (K18: returning by value breaks the overrides).
  - Notes: this is a prerequisite of the C4-03 fix.
- **P-26: the `random_neighbor_in_range` partial Fisher–Yates swaps into slot 0 and unsorts the adjacency row.** LOW (latent; no caller passes a generator)
  - Members: C1-11.
  - Fix: swap with `[minIdx]` on a scratch copy, and guard degree 0.
  - Notes: K7: fix before C5-19's `binary_search`.
- **P-30: `CheckTree` misclassifies graphs, and Hops uses two different tree predicates.** MEDIUM-HIGH
  - Members: C2-09, R-02.
  - Problems: `CheckTree` says a triangle plus an edge is a tree, and K1 is not.
  - Fix:
    - `CheckTree` = `n==1 || (m==n-1 && connected)`. Directed graphs use the underlying undirected graph.
    - Hops uses `currentPatternIsTree` at `:290` and passes the reconciled `labelType` to `RootedPattern`.

**Tests:**
- A `check_invariants(g)` property test over random `AddNode(s)`, `RemoveNode(s)`, `AddEdge`, `RemoveEdge` and `RelabelNode` sequences.
- Labelled degree against brute force for labels {0..k-1}, {5,7,9} and ≥10 labels.
- `SetLabels` twice is idempotent.
- Connectivity after `RemoveNode`, and on a 0-node graph.
- `CheckTree` on K1, a triangle plus an edge, and a directed tree.
- Self-loop round trip.
- ASan on the default `GetNodeData`.
- A label-count mismatch throws.

### Phase 2: API signatures and I/O round trips

Order: P-09 → P-22, then P-18, P-21, P-19, P-20, P-17, P-23, P-24, P-55.

- **P-09: overload and signature design.** HIGH
  - Members: C1-22, C2-04, C2-12, C1-25, C5-28, C2-18; C2-11 in part.
  - Problems:
    - `Load` name hiding: derived `Load`s hide the base virtual and drop `format`.
    - `GraphData<DGraphStruct>` and `GraphData<DDataGraph>` don't compile.
    - `{x}` binds to the `bool` `AddEdge` overload.
    - `T(name, 0)` is ambiguous.
    - Constructor parameter order is inconsistent.
  - Fix:
    - One `Load(path, LoadOptions)` with `override`, plus `-Woverloaded-virtual`.
    - `using GraphStruct::AddEdge;` in the directed types, and override the 3-argument data `AddEdge` in `DDataGraph`.
    - Rename or tag the `AddEdge(u,v,bool)` overload.
    - A `std::filesystem::path` (or a tag) for the path constructor.
    - One constructor parameter order for all graph types.
- **P-22: directed graph semantics.** HIGH
  - Members: C2-02, C2-11, C1-12 (LOW), TODO "in/out degree" (misdescribed: it is implemented, but corrupts memory).
  - Fix:
    - `_in/_out_degrees.resize(nodes())` through the P-10 hook.
    - Loaders use the virtual `AddEdge`, and only `Src→Dst` on `.bin`.
    - A directed `first_edge`/iterator, and guard `startNode < nodes()`.
  - Notes: depends on P-09 and P-10. K17: directed loading becomes one-way, which changes round-trip results; C2-02 must land first.
- **P-18: writers and the format enum.** HIGH
  - Members: C2-07, C1-18, C1-19, C1-20, X2 (LOW, dead code), C1-21, C1-30, B-M4.
  - Problems:
    - Data-graph writers ignore `Format`, so `.bgfs` output can't be read back.
    - The label-feature check is wrong.
    - The PEREGRINE output is wrong.
    - There is a fall-through and duplicated writer code.
  - Fix:
    - One writer per format (header, nodes, edges), shared by `GraphStruct`, `UDataGraph` and `DDataGraph`. It branches on `saveParams.Format` and advertises labels only when `_labels.size()==nodes()`.
    - Delete `Save_0`, which has no callers.
    - Add the missing `break`s and drop `default:` so `-Wswitch` fires.
    - Use `'\n'` instead of `std::endl` (5× faster).
- **P-21: the BGF reader.** MEDIUM
  - Members: C1-08, C2-16, C5-31, C2-30, A-M4, TODO "binary serialization" / "README format mismatch".
  - Problems:
    - No input validation.
    - Multi-graph files desync on edge counts.
    - The reader body is duplicated three times.
    - The format is not portable.
    - `.bin` doesn't skip labels when `withLabels=false`.
  - Fix:
    - One validated `ReadBGF` body: check the stream after every read, cap lengths, bounds-check src/dst, use `graphsEdges[i]`, `break` after `graphId`.
    - Document the layout and version. Fixed-width types go in a later format version.
- **P-19: text loaders (`.edges`, `.txt`, dimacs, aids).** MEDIUM
  - Members: C1-09, C1-16, C2-19, B-M5.
  - Problems:
    - Tokens are reused across lines.
    - Comment lines are not skipped.
    - Isolated nodes are lost.
    - Attributes are parsed with `stoull`.
    - Edge insertion costs O(Σdeg²).
  - Fix:
    - One shared tokenizer: per-line tokens; skip blank lines and lines starting with `#`, `%` or `c`; honour the header count; validate ids; `stod`/`from_chars`.
    - **Bulk adjacency build**: push both directions, then `sort`+`unique` once (73% of load time today; 6.9× overall). Keep the rows sorted (K7).
- **P-20: `IdsToOriginalIds` direction is inconsistent, and `SubGraph` stores it inverted and drops labels.** MEDIUM
  - Members: C1-10 (LOW), C2-24.
  - Fix: define the member as new→original everywhere. In `SubGraph`, use a local `old2new` and copy the labels.
- **P-17: `UDataGraph::RelabelEdge` updates only one orientation.** MEDIUM
  - Members: C2-06, C4-04.
  - Fix: also call `add_edge_data(EDGE{v,u}, data)`.
  - Notes: GED always passes i<j, so BGF output is unaffected, but the in-memory graph and `operator==` are wrong. This becomes moot if P-28's canonical edge data lands (K15).
- **P-23: `GraphData` GRAPHLIST/AIDS loaders.** MEDIUM
  - Members: C2-01 (lowered to LOW: only ASan flags it, and it is a dead load), C2-15.
  - Fix: delete the `*std::max(begin,end)` line, and rewrite GRAPHLIST as a state machine.
- **P-24: directory loading and naming.** MEDIUM
  - Members: C2-13, C2-14, C5-30, R-05.
  - Problems:
    - Graphs are loaded N² times.
    - `Save()` with default parameters overwrites the input file.
    - Label/name pairing is by index.
    - One label file is used for every graph.
  - Fix:
    - Collect and sort the file list once.
    - Load each matched path directly.
    - Pair labels by stem.
    - Build names with `std::filesystem::path`.
- **P-55 (new, A-M1): `GraphData<T>` from a single non-BGF file throws "Not a directory".** HIGH
  - Fix: if `graphPath` is a regular file, load that one file instead of calling `add(dir…)`.
  - Notes: this unblocks `convert_graphs`, whose default `-e .edges` currently dies on the first file.

**Tests:**
- A round-trip matrix: {GraphStruct, DGraphStruct, UDataGraph, DDataGraph} × {BGF, BGFS, BINARY, EDGES} × {labelled, unlabelled, self-loop, isolated node}.
- A multi-graph `.bgf` with `graphId=1`.
- A malformed-file corpus must throw, not crash.
- `.edges` files with comments and a header count.
- A static instantiation test of `GraphData<T>` for every T.
- `RelabelEdge` is symmetric.
- A directory with 3 matching files yields 3 graphs.
- `Save()` never overwrites the input.
- A single-file `GraphData`.

### Phase 3: algorithm and closure correctness

Order: P-31, P-32, P-34, P-35, P-36, P-37, P-38, P-40, then P-33 (quarantine first, rewrite last).

- **P-31: all four Dijkstra variants compute wrong distances, and the path drops the source.** HIGH
  - Members: C2-05.
  - Fix: one templated Dijkstra with lazy deletion (`if d > dist[u] continue`), a predecessor vector, and the path walked from `src`.
- **P-32: `SubGraph`, `OuterplanarGraphData` and `IsMaximalOuterplanarSubgraph` do needless work, and `IsOuterPlanar` has a typo.** MEDIUM
  - Members: C2-27 (MODIFY), C2-28, C3-14.
  - Problems:
    - `SubGraph` is quadratic.
    - `OuterplanarGraphData` copies the whole graph once per component.
    - `IsOuterPlanar` checks `src` twice instead of `src` and `dst`.
    - `IsMaximalOuterplanarSubgraph` re-runs everything for every edge.
  - Fix:
    - An `old2new` vector in `SubGraph` (together with P-20).
    - `static_cast<const GraphStruct&>(*this)` in `set()`. B: plain `*this` does not compile, because `T` would become `OuterplanarGraphData`.
    - Count the BB nodes, then call `AddNodes` once.
    - Use `dst` in the second `find`.
    - Re-check only the BCC that contains (u,v).
- **P-34: the recursive BCC overflows the stack at a depth of about 50k.** HIGH
  - Members: C3-02.
  - Fix: an iterative Hopcroft–Tarjan, shared by both overloads.
  - Notes: this also affects `IsOuterPlanar`, `OuterplanarGraphData` and the statistics code.
- **P-35: degenerate-input guards.** MEDIUM
  - Members: C3-05, C3-06, C3-13, C3-22, R-03.
  - Problems:
    - `uniform_int_distribution(0,n-1)` is used with n=0.
    - `AddRandomEdges` hangs because its capacity check uses (n²−1)/2.
    - `LayeringPartition` hangs on disconnected graphs.
    - Results can be empty.
    - `OUTERPLANAR_SPANNING_GRAPHS` is unimplemented and reads out of bounds.
    - The evaluation code has a hard-coded `../out/` side effect.
  - Fix:
    - Entry-point guards.
    - Use `n*(n-1)/2` as the capacity.
    - Skip `INDEX(-1)` distances.
    - Throw for unimplemented enum values.
    - Take the output path from the parameters; use `create_directories`.
- **P-36: `DFSSpanningTree` is not a DFS tree (it returns a star on a triangle), and `root=-1` writes out of bounds.** MEDIUM
  - Members: C3-07.
  - Fix: mark visited on pop, using (node, parent) frames. Handle -1 as the BFS version does. Drop the double construction.
- **P-37: the closure parameter lifecycle.** MEDIUM
  - Members: C3-08, C3-09, C3-11, R-04.
  - Problems:
    - `closed_set` and `added_elements` carry over between calls, which corrupts CoreRandom.
    - The parameter downcast is unchecked.
    - Some flags stay set between calls.
    - The forbidden-set API is dead.
  - Fix:
    - `closure()` resets every output on every path (`closed_set = input_set`, `added_elements.clear()`) and never writes its inputs.
    - **Use `dynamic_cast` + `throw`** for the downcast. A: option 1 (change the parameter type) does not compile, because `BaseOperator::closure` is pure virtual.
    - Add virtual destructors.
    - `clear()` resets `element_to_add`.
    - Implement or delete `forbidden_elements`.
    - CoreGrow clears its state at the start of each run.
- **P-38: `substructure_approximation` recomputes the exact full-graph closure (`:480`), can recurse forever, and uses a threshold from an empty list.** MEDIUM
  - Members: C3-10.
  - Fix:
    - Delete line 480.
    - Compute the threshold from the substructures actually used.
    - Decide `>` vs `>=`.
    - Cache the loaded substructures.
- **P-40: outerplanar statistics and the DFS subgraph.** MEDIUM
  - Members: C3-12, C3-15, C3-16, R-08.
  - Problems:
    - The statistics crash on forests.
    - Only one component is covered.
    - The faces code is dead.
    - `subgraphs(out_path)` deletes every `.bgfs` file in the target directory.
    - The polymorphic base has no virtual destructor.
  - Fix:
    - Push 0 for empty statistics.
    - Restart the DFS from unvisited nodes.
    - Delete `GetBiconnectedOuterplanarFaces`.
    - Delete only `subgraph_\d+\.bgfs`, or write into a fresh subdirectory.
    - Add `virtual ~OuterplanarSubgraph() = default`.
- **P-33: Mitchell's outerplanar subgraph is broken in six independent ways.** HIGH
  - Members: C3-01.
  - The six defects:
    1. The edge set is built from neighbour indices, not neighbour ids.
    2. Component-local ids are written straight into the global subgraph.
    3. Bridges are dropped.
    4. The subgraph is never `Reset`.
    5. Calling `generate` twice breaks the object (state is not per call).
    6. Its `hashNodePair` is weak (C1-27). Fix it during the rewrite: Mitchell is its only user, and a new hash changes the output.
  - Fix: first remove it from `algorithms.h` or mark it experimental, then rewrite it.

**Tests:**
- Dijkstra against Bellman–Ford on random weighted graphs.
- BCC on a 200k-node path, and against brute force.
- The DFS tree has only back edges.
- A reused closure parameter object gives the same result as a fresh one.
- CoreGrow is deterministic per seed.
- Every entry point accepts 0-node and disconnected graphs.
- `AddRandomEdges` up to a complete graph terminates.
- Statistics on a tree.
- `subgraphs()` leaves foreign files alone.
- The Mitchell output is a subset of E(G) and outerplanar.

### Phase 4: GED

Order: P-41 → P-42 → P-43 → P-44 → P-45. Hold P-25 (moves) until these tests exist.

- **P-41: edit-path operation construction.** HIGH
  - Members: C4-01, C4-03, plus TODO "Missing break", "Dead applied-twice guard", "Off-by-one" (its `add_edge` part is really C4-01), "`fixed_operations` inconsistent", "`connected_only` unimplemented".
  - Fix:
    - In `add_edge`, use `< back().nodes()` (or an `inserted` bitmap), computed before any insertion.
    - Inserted nodes take `target_graph->GetNodeData(node)`. A: in the unlabelled branch, use `AddNodes(1, {}, {GetNodeData(node)})`, because `label(node)` reads out of bounds there.
    - Add the `break`s.
    - Hoist `last_operation` out of the loop, and make each iteration pop explicitly.
    - Count relabels as fixed, and bound `Random*` by `fixed_operations` (`RandomRelabel*` too).
    - Handle K6: relabel operations on graphs that are now `UNLABELED`.
  - Notes:
    - Depends on P-54, P-17 and P-10.
    - Measured: 2378/21000 wrong → 0/21000 with the C4-01, C4-03 and C4-04 fixes.
- **P-42: strategy validation.** MEDIUM
  - Members: C4-08, TODO "`GetValidStrategy` complexity", TODO "`EditPathStrategiesToStringShort` UB".
  - Fix:
    - A set-based `GetValidStrategy`, called inside `get_edit_path` and throwing on invalid input. Its Random-combination check can currently never fire.
    - Short names for `Random*`.
    - Guard against an empty result.
- **P-43: result validity, mapping consistency and the cost model.** MEDIUM
  - Members: C4-09, C4-10 (plausible), TODO "`CheckResultValidity` heuristic", "signed/unsigned", "redundant `valid=true`", "`counter` semantics", "`ComputeGEDResults` dir logic".
  - Fix:
    - One validator: bijection consistency, id ranges, `dummy_node()` and an `INVALID_NODE` constant. It sets `valid` both ways.
    - `CreateAllEditPaths` skips invalid results and compares against `edit_operations.size()` (K19; it currently assumes unit costs and throws otherwise).
    - Create the results directory when it is missing.
- **P-44: result and edit-path files.** MEDIUM
  - Members: C4-06 (plausible), C4-11, C4-12, C4-15, C4-19, B-M9.
  - Problems:
    - Substring filename matching, so PTC and PTC_MR collide (data loss).
    - Files are opened in append mode.
    - `path_counter` and the BGF step numbering diverge.
    - The merge is quadratic.
    - The CSV header is inconsistent.
  - Fix:
    - Exact filename-prefix matching.
    - Truncate per-pair files.
    - Merge with sort+unique (or a hash set) and moves.
    - Step-indexed names.
    - A `valid` column.
    - Optionally, stream steps straight to the BGF writer.
- **P-45: GED hot-path inefficiencies, uninitialised state and error handling.** LOW-MEDIUM
  - Members: C4-16, C4-18 (MODIFY), B-M10, TODO "`const_cast`/raw-pointer" (also at `GEDFunctions.h:445-446, 491-492`), "`cerr` + continue", "commented-out code".
  - Fix:
    - Vector-based ordering; `'\n'`; call `get_node_map` once.
    - Default member initialisers; `lowest()`.
    - Throw instead of printing to `cerr`.
    - Resolve graphs by id, not raw pointers.
    - Drop the redundant `IsEdge`.

**Tests:**
- Port `scratchpad/t/ep.cpp` to a GoogleTest property test: 3000 random pairs × 7 strategies; the final graph equals the target; the path length equals the number of operations; expected 0 failures.
- A strategy table test.
- Inconsistent maps are rejected.
- A merge or cleanup with `PTC` and `PTC_MR` in one directory keeps both.
- A rerun after a crash produces no duplicates.
- Non-unit costs do not throw.

### Phase 5: Hops and dataset loaders

- **P-46: Hops estimator correctness.** HIGH
  - Members: C5-12, C5-13, C5-14, C5-15, C5-17, R-01.
  - Problems:
    - An empty root set gives an out-of-bounds read or NaN.
    - With default parameters, GED mode reports −1.
    - GED mode ignores labels.
    - Snapshots are lost.
    - The "variance" is really the second moment.
    - Disconnected patterns write out of bounds.
  - Fix:
    - Validate at `Run`: the pattern is connected, the root set is non-empty, and `iteration_per_node`/`runtime` are non-empty and ascending.
    - Always min-merge the GED result.
    - Keep the reconciled `labelType` and call `LabeledGraphEditDistance`.
    - Assign `snapshots`.
    - Compute the variance as E[X²]−E[X]².
  - Notes: depends on P-01, P-12, P-22 and P-30. `RootedPattern` reads `tree.out_degree()`, so it needs P-22.
- **P-47: Hops evaluation.** MEDIUM
  - Members: C5-16, C5-18.
  - Problems: `Evaluation` stores a dangling `pattern` pointer, and the saved columns are wrong or inconsistent.
  - Fix:
    - `Evaluation` stores values, not raw pointers.
    - `Automorphisms` passes `graphs[graphId]`.
    - Honour `save`.
    - Compute the errors once.
- **P-48: Hops performance.** MEDIUM
  - Members: C5-19, C5-20, B-M6.
  - Fix:
    - Add each non-tree edge once (`src < dst`) and use `binary_search` (needs P-26, K7).
    - Use a deque BFS.
    - Check the clock every k iterations.
    - **Use a per-thread histogram instead of storing every sample.** Memory is currently runtime × threads × rate, tens of GB on long runs.
- **P-49: the TU Dortmund loader.** HIGH
  - Members: C5-22, C5-23, C5-24, C5-25, C5-26, C5-27, C5-29.
  - Problems:
    - All node attributes come out equal to the first one.
    - Edge attributes become a zero vector, then an out-of-bounds read.
    - Datasets without node labels crash.
    - The file is opened `in|out`, so a read-only mount fails.
    - Malformed input is not handled.
    - The `use_node_attributes` flag is dropped.
    - The loader is slow.
  - Fix: rewrite `LoadTUDortmundGraphData` around one tokenizer:
    - `stod(item)` for attributes, and CSV parsing for edge attributes.
    - Guard `isNodeLabels`.
    - Open with `ifstream` and check the open.
    - A `vector` idMap with `.at`.
    - Validate lengths.
    - Forward `use_node_attributes`.
    - Move graphs; log only when `print` is set.
  - Notes: depends on P-09 and P-16.
- **P-50: CSV and string helpers.** MEDIUM
  - Members: C5-33, C5-34, C5-36, C5-38, R-09.
  - Problems:
    - `vectorToString` compares values instead of indices.
    - `FileEvaluation` reads out of bounds and builds wrong LaTeX rows.
    - `DataIO<T>::ToLatexTable` is never defined (a free template is defined instead).
    - One insert position is reused across headers and tables.
    - Append mode never checks the existing header.
  - Fix:
    - Index-based joins; quote CSV cells.
    - Fix the counters; use `create_directories`.
    - Compute the insert position per table.
    - In append mode, check the existing header.
- **P-51: statistics helpers, argv parsing and portability.** MEDIUM
  - Members: C5-35, C5-37, C5-07.
  - Fix:
    - Correct `median` (both the odd and even cases) and `GetkFoldIndices(seed)`.
    - Bounds-check `argc`.
    - Use `std::ios_base::openmode` and `.string()`.
- **P-52: the GML label loader.** MEDIUM
  - Members: C5-32.
  - Fix: parse per line with a success check, track the `node[`/`edge[` context, and key by id.

**Tests:**
- Hops on K4 against a triangle and an edge, in every label mode including labels {5,7}, within tolerance of brute force.
- GED mode, triangle in K4, gives 0.
- A deterministic estimator has variance 0.
- Snapshots are non-empty.
- A disconnected pattern throws.
- `Automorphisms` + `print` under ASan.
- 4-node TU fixtures (with and without labels and attributes) on a read-only mount.
- `median({5,1,4})==4`.
- `GetkFoldIndices(4,9)` covers all 9 indices.
- A GML fixture.

### Phase 6: performance (after Phases 1–5 are green)

- **P-25: graph types are copy-only, so every "move" is a deep copy.** HIGH (perf)
  - Members: C2-26, C4-13, C2-31, TODO "use-after-move in remove_edge".
  - Fix:
    - **In the same PR, first** read `edit_path_graphs.back()` in `remove_edge` (K1). Once moves exist, the current code is real UB; an assertion abort was confirmed.
    - Add the rule-of-five defaults with `noexcept` moves to `GraphStruct`, and **delete the user-declared destructors in `UDataGraph`, `DDataGraph` and `BBTree`** (K2; otherwise they still only copy).
    - `reserve()` in `GraphData` and `EditPath`.
    - **Keep `std::sort`**, not `stable_sort` (K12: it would reorder persisted GED graph ids).
  - Notes:
    - Measured: GED 3.7× faster.
    - K3: this must land before the "move" suggestions in C5-20, C5-29 and C2-30 mean anything.
- **P-11, stages 2 and 3** (lazy, then optional incremental label index), if Phase 1 shipped only stage 1.
- **P-28: core storage layout.** LOW-MEDIUM
  - Members: C1-28 (MODIFY), C2-29 (MODIFY), B-M7, B-M8.
  - Fix:
    - Hot BFS loops iterate `get_neighbors(u)` instead of making a per-element virtual call (BFS 2× faster, no API change).
    - `std::move` in `UDataGraph::RemoveNode`.
    - Later: edge data stored parallel to the adjacency, as one canonical copy (62% of the cost of copying a `UDataGraph`). Do this after P-25, the lazy labels and P-19 (K15).
    - Optionally, a compact adjacency for large graphs.
  - Notes: K10: dropping `_degrees` needs the `RemoveNode` changes, and keep `degree()` virtual if directed graphs override it.
- **P-39: closure and core performance.** MEDIUM
  - Members: C3-18 (MODIFY), C3-19 (MODIFY), C3-20.
  - Fix:
    - Drop the O(n) refills, but **first add a visited check in `bfs_backward`** (K11; stale predecessors are already a latent bug).
    - B: C3-18's claim that the fill frees memory is wrong, because capacity is kept.
    - Drop the stored `closures` vector and clamp `generator_size`.
    - **Do not hoist `nodes`** (it breaks per-seed reproducibility).
- **P-27: hash quality and determinism.** LOW
  - Members: C4-17, TODO "weak hash combine". C1-27, the weak hash in Mitchell's `hashNodePair`, moved to P-33.
  - Fix: one `hash_combine` helper, plus sorting `operations_vector` before the shuffle.
  - Notes: K9: bundle with every other GED change that alters the generated paths (missing `break`, `fixed_operations`, C4-08, C4-16) under one dataset version bump.
- Also in this phase, the performance parts of:
  - P-19: the bulk loader, if it was not done in Phase 2.
  - P-32.
  - P-44: the merge.
  - P-45.

**Tests:**
- `static_assert(std::is_nothrow_move_constructible_v<T>)` for every graph type.
- A copy-counting test: at most L+1 copies per edit path.
- `GraphData` order is unchanged after the sort.
- Non-gating benchmarks:
  - node-by-node build of 10⁵ nodes;
  - `.edges` load with a hub;
  - CoreGrow at 10⁵ nodes;
  - Merge of 10⁵ pairs.

### Phase 7: cleanup and documentation

- **P-29: dead or broken helpers.** LOW
  - Members: C2-21, C2-33, C2-34.
  - Fix: delete `GraphFunctions::DFS/ReorderGraph/OptOrdering` and `OuterplanarGraphData::Regenerate`, or rewrite them. Strip the stdout noise.
- **P-53: executables and repo hygiene.** MEDIUM
  - Members: C5-39, C5-40, C5-41, TODO "build artifacts", "`geodesic_core` has no sources", "`_graph` rename artifacts".
  - Fix:
    - `convert_graphs`: `continue` after graphml, a per-file `out_dir`, exact extension matching.
    - **Anchor the uncommitted `.gitignore` additions** before committing them (`target/`, `dist/`, `*.log`, …).
    - Delete `executables/geodesic_core`.
    - Fix the about 75 stale "_graph" comments.
    - The plotting script resolves its path from `__file__`.
- The remaining cleanup parts of P-18 and P-45.
- CI uses `-Wall -Wextra -Wswitch -Woverloaded-virtual -Werror`.

---

## 4. Fix couplings (reviewer B, merged with reviewers A and C)

"X before Y" means landing Y alone is unsafe, slower, or pointless.

| # | Coupling |
|---|---|
| K1 | Fix the use-after-move in `remove_edge` **before or with** the P-25 moves. It is the only read-after-move in the repo. |
| K2 | P-25 must also delete the destructors in `UDataGraph`, `DDataGraph` and `BBTree`, or those types stay copy-only. |
| K3 | P-25 before the "move" suggestions in C5-20, C5-29 and C2-30. |
| K4 | P-01 before P-32/P-20 `SubGraph`, the C3-03 paths and `SimplePatterns` (P-04): all use `T(name, n)`. |
| K5 | P-01, the C1-07 part of P-10 and the C1-03 part of P-11 ship **together**. C1-03 alone is 3.7× slower; P-01 alone exposes the C1-07 out-of-bounds read. |
| K6 | P-10/P-11 make `AddNodes`-built graphs `UNLABELED`. GED (`GEDEvaluation.h:77`, `:637`) must handle that in P-41. |
| K7 | P-26 before or with C5-19's `binary_search`. P-19's bulk loader must keep rows sorted. |
| K8 | The C4-05 cache invalidation before C4-14 removes the per-step connectivity checks. |
| K9 | Every GED change that alters generated paths goes in one version bump: P-27, C4-16, the missing `break`, `fixed_operations`, C4-08. |
| K10 | Dropping `_degrees` (P-28) only together with the `RemoveNode` changes (P-10). |
| K11 | Removing the C3-18 fill needs a visited check in `bfs_backward`. |
| K12 | Keep `std::sort` in `GraphData`, because `stable_sort` reorders persisted GED graph ids. |
| K13 | Removing the Boost include and splitting the umbrella conflict with C4-18's `#error` option. Use the include-guard move instead. |
| K14 | Honouring `check_existence=false` (P-16) only after the loaders deduplicate both directions. |
| K15 | The P-28 edge-data layout comes after P-19 and P-17 (and makes P-17 moot). |
| K16 | `inline` now; a `.cpp` split only after P-07, and with no `#ifdef` inside inline bodies. |
| K17 | The `Load` override (P-09) changes directed round trips. C2-02 (P-22) must land first. |
| K18 | P-54 before C4-03 (P-41). Keep the `const&` signature. |
| K19 | C4-01 before C4-09. The new length check compares with `edit_operations.size()`. |
| K20 | Decide the P-12 label-index scheme before making label updates incremental (P-11 stage 3). |

---

## 5. Suggestions the reviewers rejected or corrected

| Original suggestion | Verdict | Reason |
|---|---|---|
| C3-11 option 1: change `closure()` to take `GraphClosureParameters&` | **wrong** | `BaseOperator::closure` is pure virtual, so `GraphClosure` would become abstract. Use `dynamic_cast` + throw. |
| C2-26: switch to `stable_sort` | **drop** | It changes the order of equal-size graphs and breaks persisted GED ids (K12). |
| C3-19: hoist `nodes` out of the loop | **drop** | It breaks per-seed reproducibility for an O(n) saving. |
| C2-27: pass plain `*this` to `SubGraph` | **wrong** | It does not compile (`T = OuterplanarGraphData`). Use `static_cast<const GraphStruct&>`. |
| C3-18: "the fill frees memory" | **wrong premise** | libstdc++ keeps the capacity. It is just an O(n) pass. |
| C4-18: an `#error` when GEDLIB is missing | **drop** | It breaks every consumer without GEDLIB (K13). |
| C1-13: reject self-loops | **modify** | TU datasets contain self-loops. Store them once and count them once. |
| C1-03: "return early when `_labels` is empty" | **incomplete** | It never fires until C1-07 stops pushing 0 labels. Fix both together. |
| C4-03: `label(node)` in the unlabelled branch | **incomplete** | It reads out of bounds. Use `AddNodes(1, {}, {GetNodeData(node)})`. |
| C4-07: `Circle<UDataGraph>(3)` | **incomplete** | It also needs the `SimplePatterns` rewrite (C2-22). |
| C5-03: "GED ODR functions now link cleanly" | **false** | They are only compiled with `-DGEDLIB`, which the test did not define. |
| X2: "the `.edges` save fall-through hits `convert_graphs`" | **false** | `Save_0` has no callers. The live `Save` has its `break`. |
| C2-01: "aborts under `_GLIBCXX_ASSERTIONS`" | **false** | Only ASan flags it, and the load is dead. Severity lowered to LOW. |

Severity changes by reviewer A:
- Raised: C1-07 to HIGH; C4-04 to MEDIUM.
- Lowered: C1-10, C1-11, C1-12, C2-01 and X2 to LOW; C2-06 to MEDIUM.

---

## 6. TODO.md reconciliation

None of the 30 TODO.md items is fixed. Once this plan is accepted, TODO.md can point here.

| TODO.md item | Cluster | Status |
|---|---|---|
| Dangling refs in `GetNodeData`/`GetEdgeData` | P-54 | open |
| Missing `break` (`GEDEvaluation.h:340-347`, `384`) | P-41 | open |
| Use-after-move in `remove_edge` | P-25 | **misdescribed**: not UB today, because there are no move constructors. It becomes UB with P-25, so fix it first. |
| Dead "applied twice" guard | P-41 | open |
| Off-by-one `>` vs `>=` | P-41/P-43 | **partly misdescribed**: `>` is latent with GEDLIB's sentinel. The `add_edge` part is really C4-01 (a wrong bound), which causes 4–13% wrong paths. |
| `EditPathStrategiesToStringShort` UB | P-42 | open |
| ODR in the GED wrapper | P-03 | open, and **much wider** (73 symbols) |
| `const_cast`/raw-pointer lifetime | P-45 | open, and there are more sites |
| Broken `executables/test` | P-05 | open, and **worse** |
| `ComputeGEDResults` directory logic | P-43 | open |
| `CheckResultValidity` heuristic | P-43 | open |
| `counter` semantics | P-43 | open |
| Binary serialization portability | P-21 | open |
| Signed/unsigned, `-1` sentinels | P-43 | open (also in `BaseOperator.h:18`) |
| Missing direct includes | P-07/P-06 | open, and **affects every header group** |
| `GetValidStrategy` complexity | P-42 | open, and it also has functional bugs |
| Weak hash combine | P-27 | open |
| `std::cerr` + continue | P-45 | open |
| No tests for GED | P-04/P-41 | open: **the whole suite doesn't compile** |
| No root CMakeLists / no CI / hard-coded compiler | P-05 | open |
| Build artifacts / IDE folders | P-53 | mostly done. The uncommitted `.gitignore` rules need anchoring. |
| `geodesic_core` has no sources | P-53 | open |
| Commented-out code / `_graph` comment artifacts | P-45/P-53 | open |
| Redundant `valid = true` | P-43 | open |
| `fixed_operations` inconsistent | P-41 | open, and extended to `RandomRelabel*` |
| In/out degree for directed graphs | P-22 | **misdescribed**: it is implemented, but it corrupts memory |
| "Throw exception" placeholders | P-10/P-19/P-21 | open |
| `connected_only` in `get_edit_path` | P-41/P-14 | open |
| README / format mismatch | P-21/P-18 | open |

---

## 7. Remaining gaps (not audited)

- OpenMP thread safety in Hops: shared RNGs, critical sections, `privateEstimations`. Add a ThreadSanitizer CI job once Hops builds.
- The time-limit and options handling in `GEDLIBWrapper::ComputeGEDResult`.
- A fuzz or round-trip test for `EditOperation::Read/WriteToBinary`.
- Correctness of `CoreRandomAlgorithm` (only its performance was reviewed; `intersection_loss.back()` safety was not checked).
- Whether the existing GoogleTest assertions are semantically right (revisit after P-04).
- libc++ and MSVC portability.

---

## Appendix A: raw ID → cluster

- **C1:**
  - 01 P-01
  - 02 P-02
  - 03 P-11
  - 04, 05, 06 P-12
  - 07 P-10
  - 08 P-21
  - 09 P-19
  - 10 P-20
  - 11 P-26
  - 12 P-22
  - 13 P-16
  - 14 P-15
  - 15 P-11
  - 16 P-19
  - 17 P-14
  - 18, 19, 20, 21 P-18
  - 22 P-09
  - 23 P-06
  - 24 P-04
  - 25 P-09
  - 26 P-10
  - 27 P-33
  - 28 P-28
  - 29 P-13
  - 30 P-18
- **C2:**
  - 01 P-23
  - 02 P-22
  - 03 P-02
  - 04 P-09
  - 05 P-31
  - 06 P-17
  - 07 P-18
  - 08 P-03
  - 09 P-30
  - 10 P-10
  - 11 P-22
  - 12 P-09
  - 13, 14 P-24
  - 15 P-23
  - 16 P-21
  - 17 P-16
  - 18 P-09
  - 19 P-19
  - 20 P-13
  - 21 P-29
  - 22 P-04
  - 23 P-07
  - 24 P-20
  - 25 P-01
  - 26 P-25
  - 27, 28 P-32
  - 29 P-28
  - 30 P-21
  - 31 P-25
  - 32 P-11
  - 33, 34 P-29
- **C3:**
  - 01 P-33
  - 02 P-34
  - 03 P-01
  - 04 P-03
  - 05, 06 P-35
  - 07 P-36
  - 08, 09 P-37
  - 10 P-38
  - 11 P-37
  - 12 P-40
  - 13 P-35
  - 14 P-32
  - 15, 16 P-40
  - 17 P-15
  - 18, 19, 20 P-39
  - 21 P-07
  - 22 P-35
- **C4:**
  - 01 P-41
  - 02 P-06
  - 03 P-41
  - 04 P-17
  - 05 P-14
  - 06 P-44
  - 07 P-08
  - 08 P-42
  - 09, 10 P-43
  - 11, 12 P-44
  - 13 P-25
  - 14 P-14
  - 15 P-44
  - 16 P-45
  - 17 P-27
  - 18 P-45
  - 19 P-44
- **C5:**
  - 01 P-04
  - 02 P-08
  - 03 P-03
  - 04 P-05
  - 05 P-06
  - 06 P-07
  - 07 P-51
  - 08 P-08
  - 09 P-04
  - 10 P-05
  - 11 P-12
  - 12–15 P-46
  - 16 P-47
  - 17 P-46
  - 18 P-47
  - 19, 20 P-48
  - 21 P-12
  - 22–27 P-49
  - 28 P-09
  - 29 P-49
  - 30 P-24
  - 31 P-21
  - 32 P-52
  - 33, 34 P-50
  - 35 P-51
  - 36 P-50
  - 37 P-51
  - 38 P-50
  - 39, 40, 41 P-53
- **X (scanner 5's cross-scope notes):**
  - X1 P-01
  - X2 P-18
  - X3 P-13
  - X4 P-16
- **R (reviewer C):**
  - R-01 P-46
  - R-02 P-30
  - R-03 P-35
  - R-04 P-37
  - R-05 P-24
  - R-06 P-10
  - R-07 P-05
  - R-08 P-40
  - R-09 P-50
- **A (reviewer A):**
  - A-M1 P-55
  - A-M2 P-10
  - A-M3 P-15
  - A-M4 P-21
- **B (reviewer B):**
  - B-M1, B-M2 P-11
  - B-M4 P-18
  - B-M5 P-19
  - B-M6 P-48
  - B-M7, B-M8 P-28
  - B-M9 P-44
  - B-M10 P-45
  - B-M11 P-14

## Appendix B: source reports and repro programs

These are session-local, in `/tmp/claude-1000/-home-florian-Documents-CodeProjectsGit-libGraph/c51fd30a-77ef-4680-9908-06e1a3060f7d/scratchpad/`.

Reports:
- Scanners: `scan_1_core.md`, `scan_2_containers.md`, `scan_3_algorithms.md`, `scan_4_ged.md`, `scan_5_hops_io_build.md`.
- Reviewers: `review_A_bugs.md`, `review_B_opt.md`, `review_C_merge.md`.

Repro and benchmark programs:

| Directory | Contents |
|---|---|
| `t/` | core repros; `ep.cpp` is the GED edit-path property test, the seed for the Phase 4 test |
| `s3/` | algorithm repros |
| `hdr/` | `odr.txt`, the 73-symbol `inline` checklist |
| `rc/` | reviewer C's probes |
| `reviewA/` | reviewer A's repros |
| `reviewB/` | reviewer B's benchmarks b1–b8; `incB/` is a patched header copy with a switch per fix |
