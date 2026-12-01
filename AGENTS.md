# Agents

Canonical instructions for every AI coding agent in this project;
`CLAUDE.md` and `GEMINI.md` import this file. Write guidance **here**, and
keep it to what an agent would otherwise get wrong: it is loaded into every
session. [PROJECT.md](./PROJECT.md) maps the rest of the project.

## Project

Header-only C++20 graph library: graph data structures and serialization,
HOPS/ChoPS subgraph-count estimation, geodesic closures and cores, outerplanar
subgraphs, and graph edit distance (GED) paths. The sibling project ChoPS uses
it for the experiments of a paper, so estimator results and file formats matter
to code outside this repository.

Include one of the three umbrella headers in `include/`:

| Header | Adds | Needs |
|---|---|---|
| `libGraph.h` | graphs, I/O, closures, algorithms | nothing |
| `libGraphHops.h` | `Hops/` | OpenMP optional (single-threaded without it) |
| `libGraphGED.h` | `Algorithms/GED/` | nothing for edit paths; the GEDLIB wrapper only compiles with `GEDLIB` defined |

`Hops/Hops.h` holds the sampler; the other `Hops/Hops*.h` files are the ChoPS
extensions (plans, root distributions, re-weighting, certificates, diagnostics).

## Running

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release   # tests are on by default
cmake --build build -j
ctest --test-dir build --output-on-failure -j 8

cmake --build build --target libGraph_test_HopsFixTests   # one test file
./build/Google_tests/libGraph_test_HopsFixTests           # run it (ctest -R matches Suite.Test names, not files)

cmake -S . -B build/asan -DCMAKE_BUILD_TYPE=Debug -DLIBGRAPH_SANITIZE=ON   # ASan + UBSan

for f in "" -fopenmp; do tools/ci/check_headers.sh $f && tools/ci/check_odr.sh $f; done
```

- CI (`.github/workflows/ci.yml`) runs the tests with g++ 13 and 14 (Debug and
  Release, once without OpenMP), the sanitizers, the header and ODR checks, and
  the examples (`-DLIBGRAPH_BUILD_EXAMPLES=ON -DLIBGRAPH_BUILD_EXECUTABLES=ON`).
- Run the header and ODR scripts after any header change. A passing ctest does
  not cover them.
- `<test>_NOT_BUILT` in ctest means that test file failed to compile.
- Skipped tests need external data (`LIBGRAPH_TEST_DATA`, default
  `../../GraphData/`). Skips and the `DISABLED_` tests are normal.
- googletest comes from `Google_tests/lib` if present, otherwise it is downloaded.
- `examples/algorithms/ged` is separate: it needs a built `external/gedlib` and Boost.
- `executables/test` is a legacy harness that fails to configure on purpose.

## Conventions

**Headers**
- Every header must compile as the first include, with and without `-fopenmp`.
- Mark free functions, out-of-class definitions and globals `inline`. No
  `static` free functions: several translation units must link.
- Guard `omp_*` with `#ifdef _OPENMP`. No Boost in headers outside the GEDLIB wrapper, and no
  `#error` when GEDLIB is missing.

**Graph classes** (`GraphStruct` in `GraphBase.h` is the base)
- Node ids are contiguous; `RemoveNode` shifts higher ids down.
- Every per-node table is empty or has exactly `nodes()` entries. Derived
  classes keep theirs in sync through `on_nodes_added` / `on_node_removed`;
  do not override the node mutators.
- Every structural mutator calls `invalidate_derived()` (connectivity, label index).
- Adjacency rows stay sorted; edge checks use `binary_search`.
- Self-loops are stored once and counted once; do not reject them (TU datasets contain them).
- Keep graph types nothrow-movable. No user-declared destructors in derived types.
- `GetNodeData` / `GetEdgeData` return `const&`; keep that signature.
- Invalid input throws (`std::invalid_argument`, `std::out_of_range`); do not print and continue.

**Reproducibility: do not change silently**
- With default `RunParameters`, Hops results for a given seed must stay
  bit-identical. New options are off by default. Seed through
  `hops_detail::SeedStream`, never `seed + i`. FastRun must not depend on the thread count.
- Keep `std::sort` in `GraphData`: `stable_sort` would change persisted GED graph ids.
- File formats, the default CSV header and generated GED edit paths are read
  elsewhere. Change them only deliberately, and say so.
- Peregrine exports end every line with `\n`.

**Tests**
- Any new `Google_tests/tests/*.cpp` becomes its own executable automatically.
  Do not define `main()`.
- Every fix gets a regression test. Write files only under
  `libgraph_test::OutDir(...)` with a name unique to the test (it deletes the
  directory first, and ctest runs in parallel). Use `GTEST_SKIP()` for missing data.

**Ids and stale docs**
- `P-xx` (clusters) and `K..` (couplings) refer to `PLAN.md`; `D..`/`L..` with a
  `ChoPS-` prefix refer to ChoPS's `paper/notes/code_errors.md`. Use them in comments and commits, e.g.
  `P-46: Hops input validation`. Check `PLAN.md` §4 and §5 before refactoring:
  they list fixes that are unsafe alone and suggestions already rejected.
- `PLAN.md` (2026-11-03) and `TODO.md` (2026-06) describe the code **before**
  the fixes. Check code and `git log` before treating an item as open.

**Do not touch**
- `.worktrees/` and `.claude/worktrees/` are checkouts of other branches:
  exclude them from searches and never edit them as if they were this tree.
- `external/`, `Google_tests/lib/` and data or result directories are local and untracked.
