//
// Regression tests for the closure and geodesic core fixes of PLAN.md (P-37, P-38, P-39).
//

#include <algorithm>
#include <deque>
#include <filesystem>
#include <iterator>
#include <limits>
#include <numeric>
#include <random>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "libGraph.h"
#include "test_utils.h"

namespace {
    // Geodesic closure by brute force: repeatedly add every node on a shortest path between two members.
    std::set<NodeId> BruteForceClosure(const GraphStruct &g, std::set<NodeId> set, int theta = std::numeric_limits<int>::max()) {
        const INDEX n = g.nodes();
        std::vector<std::vector<INDEX>> d(n);
        for (NodeId u = 0; u < n; ++u) {
            GraphFunctions::BFSDistances(g, u, d[u]);
        }
        constexpr INDEX inf = static_cast<INDEX>(-1);
        bool changed = true;
        while (changed) {
            changed = false;
            for (NodeId a: std::vector<NodeId>(set.begin(), set.end())) {
                for (NodeId b: std::vector<NodeId>(set.begin(), set.end())) {
                    if (a >= b || d[a][b] == inf || d[a][b] > (INDEX) theta) continue;
                    for (NodeId x = 0; x < n; ++x) {
                        if (d[a][x] != inf && d[x][b] != inf && d[a][x] + d[x][b] == d[a][b] && !set.count(x)) {
                            set.insert(x);
                            changed = true;
                        }
                    }
                }
            }
        }
        return set;
    }

    std::set<NodeId> RandomSubset(INDEX n, INDEX k, std::mt19937_64 &gen) {
        std::set<NodeId> s;
        while (s.size() < std::min(k, n)) {
            s.insert(std::uniform_int_distribution<NodeId>(0, n - 1)(gen));
        }
        return s;
    }

    GraphStruct DisconnectedGraph() {
        // two cycles {0..5} and {6..11}, no edge between them
        GraphStruct g("two_cycles", (INDEX) 12);
        for (NodeId i = 0; i < 6; ++i) {
            g.AddEdge(i, (i + 1) % 6);
            g.AddEdge(6 + i, 6 + (i + 1) % 6);
        }
        return g;
    }
}

// ---------------------------------------------------------------------------------------------------------
// P-37: closure parameter lifecycle
// ---------------------------------------------------------------------------------------------------------

TEST(P37ClosureLifecycle, PlainClosureParametersThrow) {
    GraphStruct g = SimplePatterns::Circle(5);
    GraphClosure closure(g);
    ClosureParameters plain({.input_set = {0, 2}});
    EXPECT_THROW(closure.closure(plain), std::invalid_argument);
    // through the base class
    BaseOperator<GraphStruct> &op = closure;
    GraphClosureParameters ok({.input_set = {0, 2}});
    EXPECT_NO_THROW(op.closure(ok));
    EXPECT_EQ(ok.closed_set, std::set<NodeId>({0, 1, 2}));
}

TEST(P37ClosureLifecycle, ReusedParametersEqualFreshOnes) {
    std::mt19937_64 gen(1);
    GraphStruct er = SimplePatterns::ErdosRenyi(60, 120, 3, true);
    GraphStruct disconnected = DisconnectedGraph();
    std::vector<GraphStruct *> graphs = {&er, &disconnected};
    const std::vector<EGraphClosureType> types = {EGraphClosureType::EXACT_GEODESIC,
                                                  EGraphClosureType::EXACT_GEODESIC_ITERATIVE,
                                                  EGraphClosureType::APPROXIMATION_PRECLOSURE};
    for (GraphStruct *g: graphs) {
        GraphClosure closure(*g);
        GraphClosureParameters reused;
        for (int trial = 0; trial < 60; ++trial) {
            const EGraphClosureType type = types[trial % types.size()];
            const INDEX k = std::uniform_int_distribution<INDEX>(0, 4)(gen);
            std::set<NodeId> input = RandomSubset(g->nodes(), k, gen);
            reused.input_set = input;
            reused.closureType = type;
            closure.closure(reused);

            GraphClosureParameters fresh;
            fresh.input_set = input;
            fresh.closureType = type;
            GraphClosure fresh_closure(*g);
            fresh_closure.closure(fresh);
            EXPECT_EQ(reused.closed_set, fresh.closed_set) << "trial " << trial;
            EXPECT_EQ(reused.added_elements, fresh.added_elements) << "trial " << trial;
            EXPECT_EQ(reused.input_set, input) << "the input must not change, trial " << trial;
            EXPECT_EQ(reused.element_to_add, ClosureParameters::NO_ELEMENT);
            EXPECT_FALSE(reused.onlyPreClosure) << "the preclosure flag must not stick, trial " << trial;
            if (type != EGraphClosureType::APPROXIMATION_PRECLOSURE) {
                EXPECT_EQ(fresh.closed_set, BruteForceClosure(*g, input)) << "trial " << trial;
            }
        }
    }
}

TEST(P37ClosureLifecycle, EarlyReturnsResetOutputs) {
    GraphStruct g = SimplePatterns::Circle(6);
    GraphClosure closure(g);
    GraphClosureParameters params({.input_set = {0, 3}});
    closure.closure(params);
    EXPECT_EQ(params.closed_set.size(), 6u);
    EXPECT_EQ(params.added_elements, std::set<NodeId>({1, 2, 4, 5}));
    EXPECT_TRUE(params.output_is_all);
    // empty input: empty closure (it used to keep the previous closed_set)
    params.input_set.clear();
    closure.closure(params);
    EXPECT_TRUE(params.closed_set.empty());
    EXPECT_TRUE(params.added_elements.empty());
    EXPECT_FALSE(params.output_is_all);
    // one element
    params.input_set = {4};
    closure.closure(params);
    EXPECT_EQ(params.closed_set, std::set<NodeId>({4}));
    EXPECT_TRUE(params.added_elements.empty());
}

TEST(P37ClosureLifecycle, ElementToAddIsAnInputNotAnOutput) {
    GraphStruct path = SimplePatterns::Path(9); // 10 nodes 0..9
    GraphClosure closure(path);
    GraphClosureParameters params({.input_set = {2, 3, 4}});
    params.element_to_add = 7;
    closure.closure(params);
    EXPECT_EQ(params.closed_set, std::set<NodeId>({2, 3, 4, 5, 6, 7}));
    EXPECT_EQ(params.added_elements, std::set<NodeId>({5, 6, 7}));
    EXPECT_EQ(params.input_set, std::set<NodeId>({2, 3, 4}));
    EXPECT_EQ(params.element_to_add, 7u);
    // clear() resets element_to_add
    params.clear();
    EXPECT_EQ(params.element_to_add, ClosureParameters::NO_ELEMENT);
    closure.closure(params);
    EXPECT_EQ(params.closed_set, std::set<NodeId>({2, 3, 4}));
    // the iterative mode does not leave element_to_add behind either
    params.closureType = EGraphClosureType::EXACT_GEODESIC_ITERATIVE;
    params.input_set = {0, 5};
    closure.closure(params);
    EXPECT_EQ(params.closed_set.size(), 6u);
    EXPECT_EQ(params.element_to_add, ClosureParameters::NO_ELEMENT);
    params.closureType = EGraphClosureType::EXACT_GEODESIC;
    params.input_set = {8, 9};
    closure.closure(params);
    EXPECT_EQ(params.closed_set, std::set<NodeId>({8, 9}));
}

TEST(P37ClosureLifecycle, InvalidInputAndUnimplementedType) {
    GraphStruct g = SimplePatterns::Circle(4);
    GraphClosure closure(g);
    GraphClosureParameters params({.input_set = {0, 4}});
    EXPECT_THROW(closure.closure(params), std::out_of_range);
    params.input_set = {0, 1};
    params.closureType = EGraphClosureType::APPROXIMATION_LAYERING;
    EXPECT_THROW(closure.closure(params), std::invalid_argument);
}

TEST(P37ClosureLifecycle, ForbiddenElementsAreReported) {
    GraphStruct path = SimplePatterns::Path(5);
    GraphClosure closure(path);
    const std::set<NodeId> forbidden = {3};
    GraphClosureParameters params({.input_set = {0, 2}});
    params.forbidden_elements = &forbidden;
    closure.closure(params);
    EXPECT_FALSE(params.output_intersects_forbidden);
    params.input_set = {0, 4};
    closure.closure(params);
    EXPECT_TRUE(params.output_intersects_forbidden);
}

TEST(P37ClosureLifecycle, OuterplanarGraphDataClosureDoesNotAccumulate) {
    // two triangles joined by a path: 0-1-2-0, 2-3, 3-4, 4-5-6-4
    GraphStruct g("g", (INDEX) 8);
    g.AddEdge(0, 1);
    g.AddEdge(1, 2);
    g.AddEdge(2, 0);
    g.AddEdge(2, 3);
    g.AddEdge(3, 4);
    g.AddEdge(4, 5);
    g.AddEdge(5, 6);
    g.AddEdge(6, 4);
    g.AddEdge(6, 7);
    OuterplanarGraphData data(g);
    GraphClosure closure(data);
    GraphClosure plain_closure(g);
    GraphClosureParameters reused;
    std::mt19937_64 gen(9);
    for (int trial = 0; trial < 40; ++trial) {
        std::set<NodeId> input = RandomSubset(8, std::uniform_int_distribution<INDEX>(0, 3)(gen), gen);
        reused.input_set = input;
        closure.closure(reused);
        GraphClosureParameters fresh;
        fresh.input_set = input;
        plain_closure.closure(fresh);
        EXPECT_EQ(reused.closed_set, fresh.closed_set) << "trial " << trial;
        EXPECT_EQ(reused.closed_set, BruteForceClosure(g, input)) << "trial " << trial;
        EXPECT_EQ(reused.added_elements, fresh.added_elements) << "trial " << trial;
    }
}

TEST(P37CoreGrow, DeterministicPerSeedAndNoAccumulation) {
    GraphStruct g = SimplePatterns::ErdosRenyi(300, 900, 2, true);
    CoreGrowAlgorithm grow(g);
    CoreGrowAlgorithmParameters params = {.num_runs = 8, .grow_steps = 6, .core_percentage = 0.5, .seed = 4};
    grow.Run(params);
    const std::vector<NodeId> first = params.core_nodes;
    // the same parameter object again
    grow.Run(params);
    EXPECT_EQ(params.core_nodes, first);
    // a fresh parameter object
    CoreGrowAlgorithmParameters fresh = {.num_runs = 8, .grow_steps = 6, .core_percentage = 0.5, .seed = 4};
    CoreGrowAlgorithm(g).Run(fresh);
    EXPECT_EQ(fresh.core_nodes, first);
    EXPECT_TRUE(std::is_sorted(first.begin(), first.end()));
    EXPECT_EQ(std::adjacent_find(first.begin(), first.end()), first.end());
}

TEST(P37CoreGrow, FirstGrowthStepIsANeighbourOfTheStartVertex) {
    // A path: every grown closed set is a sub-path, so after one grow step from start s the core has 2 nodes
    // {s, s +- 1}. The old code seeded run 2 from run 1's added elements, which could jump anywhere.
    GraphStruct path = SimplePatterns::Path(99);
    CoreGrowAlgorithm grow(path);
    for (int seed = 0; seed < 20; ++seed) {
        CoreGrowAlgorithmParameters params = {.num_runs = 5, .grow_steps = 1, .core_percentage = 0.2, .seed = seed};
        grow.Run(params);
        // core_percentage 0.2 of 5 runs: every node in at least one closure; 5 closures of 2 nodes => at most 10 nodes
        EXPECT_LE(params.core_nodes.size(), 10u);
    }
}

TEST(P37CoreGrow, EmptyAndDisconnectedGraphs) {
    GraphStruct empty;
    CoreGrowAlgorithmParameters params;
    EXPECT_NO_THROW(CoreGrowAlgorithm(empty).Run(params));
    EXPECT_TRUE(params.core_nodes.empty());

    GraphStruct isolated("isolated", (INDEX) 5);
    CoreGrowAlgorithmParameters p2 = {.num_runs = 4, .grow_steps = 3};
    EXPECT_NO_THROW(CoreGrowAlgorithm(isolated).Run(p2));

    GraphStruct disconnected = DisconnectedGraph();
    CoreGrowAlgorithmParameters p3 = {.num_runs = 10, .grow_steps = 4};
    EXPECT_NO_THROW(CoreGrowAlgorithm(disconnected).Run(p3));
}

// ---------------------------------------------------------------------------------------------------------
// P-38: substructure approximation
// ---------------------------------------------------------------------------------------------------------

namespace {
    struct SubstructureFixture {
        GraphStruct graph = SimplePatterns::ErdosRenyi(80, 200, 6, true);
        std::vector<GraphStruct> trees;
        std::set<NodeId> input = {0, 1, 2, 3};

        SubstructureFixture() {
            BFSSpanningTrees(graph, trees, 12, 3);
        }

        // frequency of each node over the closures of input on the trees, computed directly
        std::vector<NodeId> Frequency() {
            std::vector<NodeId> frequency(graph.nodes(), 0);
            for (auto &tree: trees) {
                GraphClosureParameters p;
                p.input_set = input;
                GraphClosure(tree).closure(p);
                for (NodeId v: p.closed_set) ++frequency[v];
            }
            return frequency;
        }
    };
}

TEST(P38Substructure, InMemoryAndFileBranchesAgreeAndDoNotReturnTheExactClosure) {
    SubstructureFixture f;
    const std::vector<NodeId> frequency = f.Frequency();
    std::set<NodeId> expected = f.input;
    for (NodeId v = 0; v < f.graph.nodes(); ++v) {
        if (frequency[v] > 1) expected.insert(v);
    }

    GraphClosure closure(f.graph);
    GraphClosureParameters memory;
    memory.input_set = f.input;
    memory.closureType = EGraphClosureType::APPROXIMATION_SUBSTRUCTURE;
    for (auto &tree: f.trees) memory.sub_structures.push_back(&tree);
    closure.closure(memory);
    EXPECT_EQ(memory.closed_set, expected);
    EXPECT_EQ(memory.frequency, frequency);
    EXPECT_EQ(memory.absolute_threshold, 1u) << "the threshold is an input";

    const std::string dir = libgraph_test::OutDir("P38Substructures");
    for (size_t i = 0; i < f.trees.size(); ++i) {
        f.trees[i].Save({.graphPath = dir + "/", .Name = "tree_" + std::to_string(i), .Format = GraphFormat::BGFS});
    }
    GraphClosureParameters files;
    files.input_set = f.input;
    files.closureType = EGraphClosureType::APPROXIMATION_SUBSTRUCTURE;
    files.path_to_substructures = dir;
    closure.closure(files);
    EXPECT_EQ(files.frequency, frequency) << "the file branch used to count the exact closure of the full graph";
    EXPECT_EQ(files.closed_set, expected);

    GraphClosureParameters exact;
    exact.input_set = f.input;
    closure.closure(exact);
    EXPECT_NE(files.closed_set, exact.closed_set) << "fixture should distinguish approximation from exact closure";

    // the files are loaded once per GraphClosure and path: deleting them does not change the next result
    std::filesystem::remove_all(dir);
    GraphClosureParameters again = files;
    closure.closure(again);
    EXPECT_EQ(again.closed_set, files.closed_set);
}

TEST(P38Substructure, RelativeThresholdOneIsTheIntersection) {
    SubstructureFixture f;
    const std::vector<NodeId> frequency = f.Frequency();
    GraphClosure closure(f.graph);
    GraphClosureParameters params;
    params.input_set = f.input;
    params.closureType = EGraphClosureType::APPROXIMATION_SUBSTRUCTURE;
    params.relative_threshold = 1.0;
    for (auto &tree: f.trees) params.sub_structures.push_back(&tree);
    closure.closure(params);
    std::set<NodeId> intersection;
    for (NodeId v = 0; v < f.graph.nodes(); ++v) {
        if (frequency[v] == f.trees.size()) intersection.insert(v);
    }
    EXPECT_EQ(params.closed_set, intersection);
    EXPECT_TRUE(std::includes(params.closed_set.begin(), params.closed_set.end(), f.input.begin(), f.input.end()));
    // 0.5: at least half of the trees
    params.relative_threshold = 0.5;
    closure.closure(params);
    for (NodeId v = 0; v < f.graph.nodes(); ++v) {
        EXPECT_EQ(params.closed_set.count(v) == 1, 2 * frequency[v] >= f.trees.size() || f.input.count(v)) << v;
    }
}

TEST(P38Substructure, InvalidConfigurationsThrow) {
    SubstructureFixture f;
    GraphClosure closure(f.graph);
    GraphClosureParameters params;
    params.input_set = f.input;
    params.closureType = EGraphClosureType::APPROXIMATION_SUBSTRUCTURE;
    for (auto &tree: f.trees) params.sub_structures.push_back(&tree);
    // recursing into the approximation used to loop forever
    params.closure_on_substructures = EGraphClosureType::APPROXIMATION_SUBSTRUCTURE;
    EXPECT_THROW(closure.closure(params), std::invalid_argument);
    params.closure_on_substructures = EGraphClosureType::EXACT_GEODESIC;
    GraphStruct small = SimplePatterns::Path(3);
    params.sub_structures.push_back(&small);
    EXPECT_THROW(closure.closure(params), std::invalid_argument);
}

// ---------------------------------------------------------------------------------------------------------
// P-39: closure without O(n) refills (K11), CoreRandom memory
// ---------------------------------------------------------------------------------------------------------

TEST(P39ClosurePerformance, ReusedClosureMatchesBruteForceWithThetaAndComponents) {
    // one GraphClosure object for many calls: stale predecessors of nodes that the current search does not reach
    // (theta cutoff, other component) must not leak into the result
    std::mt19937_64 gen(31);
    GraphStruct er = SimplePatterns::ErdosRenyi(40, 70, 8, true);
    GraphStruct disconnected = DisconnectedGraph();
    for (GraphStruct *g: {&er, &disconnected}) {
        GraphClosure closure(*g);
        for (int trial = 0; trial < 300; ++trial) {
            GraphClosureParameters params;
            params.input_set = RandomSubset(g->nodes(), std::uniform_int_distribution<INDEX>(2, 5)(gen), gen);
            params.theta = std::uniform_int_distribution<int>(0, 3)(gen) == 0 ? std::numeric_limits<int>::max()
                                                                            : std::uniform_int_distribution<int>(1, 4)(gen);
            closure.closure(params);
            EXPECT_EQ(params.closed_set, BruteForceClosure(*g, params.input_set, params.theta))
                                << "trial " << trial << " theta " << params.theta;
        }
    }
}

TEST(P39ClosurePerformance, IncrementalClosureMatchesBruteForce) {
    std::mt19937_64 gen(3);
    GraphStruct g = SimplePatterns::ErdosRenyi(50, 90, 4, true);
    GraphClosure closure(g);
    for (int trial = 0; trial < 50; ++trial) {
        GraphClosureParameters params;
        params.input_set = BruteForceClosure(g, RandomSubset(50, 2, gen));
        params.element_to_add = std::uniform_int_distribution<NodeId>(0, 49)(gen);
        closure.closure(params);
        std::set<NodeId> expected_input = params.input_set;
        expected_input.insert(params.element_to_add);
        EXPECT_EQ(params.closed_set, BruteForceClosure(g, expected_input)) << "trial " << trial;
    }
}

namespace {
    // The old CoreRandom loop (fresh closure objects, fresh identity permutation per iteration), as a reference
    std::vector<NodeId> ReferenceRandomCore(GraphStruct &g, int generator_size, int iterations, int seed) {
        std::mt19937_64 generator(seed);
        std::set<NodeId> overlap;
        for (int i = 0; i < iterations; ++i) {
            GraphClosureParameters params;
            std::vector<NodeId> nodes(g.nodes());
            std::iota(nodes.begin(), nodes.end(), 0);
            for (int j = 0; j < generator_size; ++j) {
                int rand_idx = std::uniform_int_distribution<int>(j, ((int) nodes.size()) - 1)(generator);
                params.input_set.insert(nodes[rand_idx]);
                std::swap(nodes[rand_idx], nodes[j]);
            }
            GraphClosure(g).closure(params);
            if (i == 0) {
                overlap = params.closed_set;
            } else {
                std::set<NodeId> next;
                std::set_intersection(overlap.begin(), overlap.end(), params.closed_set.begin(), params.closed_set.end(),
                                      std::inserter(next, next.end()));
                overlap = next;
            }
        }
        return {overlap.begin(), overlap.end()};
    }
}

TEST(P39CoreRandom, SameCoreAsTheReferenceLoopAndDeterministic) {
    GraphStruct g = SimplePatterns::ErdosRenyi(120, 200, 5, true);
    for (int seed: {0, 1, 2}) {
        CoreAlgorithmParameters params = {.generator_size = 3, .core_iterations = 6, .seed = seed};
        CoreRandomAlgorithm(g).Run(params);
        EXPECT_EQ(params.core_nodes, ReferenceRandomCore(g, 3, 6, seed)) << "seed " << seed;
        EXPECT_EQ(params.intersection_loss.size(), 5u);
        const auto first = params.core_nodes;
        CoreRandomAlgorithm(g).Run(params);
        EXPECT_EQ(params.core_nodes, first) << "reusing the parameters, seed " << seed;
        EXPECT_EQ(params.intersection_loss.size(), 5u) << "intersection_loss is reset per run";
    }
}

TEST(P39CoreRandom, DegenerateInputs) {
    GraphStruct small = SimplePatterns::Circle(4);
    // generator_size > nodes() used to build uniform_int_distribution(j, n - 1) with j > n - 1
    CoreAlgorithmParameters params = {.generator_size = 10, .core_iterations = 3};
    EXPECT_NO_THROW(CoreRandomAlgorithm(small).Run(params));
    EXPECT_EQ(params.core_nodes.size(), 4u);
    GraphStruct empty;
    CoreAlgorithmParameters p2;
    EXPECT_NO_THROW(CoreRandomAlgorithm(empty).Run(p2));
    EXPECT_TRUE(p2.core_nodes.empty());
    GraphStruct disconnected = DisconnectedGraph();
    CoreAlgorithmParameters p3 = {.generator_size = 3, .core_iterations = 5};
    EXPECT_NO_THROW(CoreRandomAlgorithm(disconnected).Run(p3));
}

// ---------------------------------------------------------------------------------------------------------
// Integration with the core fixes: the TREE fast path (P-30 CheckTree) and self-loops counted once (P-16)
// ---------------------------------------------------------------------------------------------------------

TEST(IntegrationClosure, TreeFastPathOnRealTreesOnly) {
    std::mt19937_64 gen(12);
    for (int trial = 0; trial < 30; ++trial) {
        GraphStruct g = SimplePatterns::ErdosRenyi(40, 80, trial, true);
        GraphStruct tree;
        std::vector<bool> visited;
        std::vector<INDEX> distances;
        ASSERT_EQ(BFSSpanningTree(g, tree, 0, visited, distances, false, trial), 1);
        ASSERT_EQ(tree.GetType(), GraphType::TREE);
        ASSERT_TRUE(GraphFunctions::CheckTree(tree));
        GraphClosure closure(tree);
        GraphClosureParameters params;
        params.input_set = RandomSubset(40, 4, gen);
        closure.closure(params);
        EXPECT_EQ(params.closed_set, BruteForceClosure(tree, params.input_set)) << "trial " << trial;
    }
    // a triangle with a pendant edge (the old CheckTree called it a tree) is not one; K1 is
    GraphStruct triangle_plus_edge("t", (INDEX) 4);
    triangle_plus_edge.AddEdge(0, 1);
    triangle_plus_edge.AddEdge(1, 2);
    triangle_plus_edge.AddEdge(2, 0);
    triangle_plus_edge.AddEdge(2, 3);
    EXPECT_FALSE(GraphFunctions::CheckTree(triangle_plus_edge));
    GraphStruct one("k1", (INDEX) 1);
    EXPECT_TRUE(GraphFunctions::CheckTree(one));
}

TEST(IntegrationClosure, SelfLoopsDoNotChangeTheClosure) {
    GraphStruct g = SimplePatterns::Circle(8);
    GraphStruct looped = SimplePatterns::Circle(8);
    looped.AddEdge(0, 0);
    looped.AddEdge(5, 5);
    GraphClosure a(g), b(looped);
    std::mt19937_64 gen(2);
    for (int trial = 0; trial < 30; ++trial) {
        GraphClosureParameters pa, pb;
        pa.input_set = pb.input_set = RandomSubset(8, 2, gen);
        a.closure(pa);
        b.closure(pb);
        EXPECT_EQ(pa.closed_set, pb.closed_set) << "trial " << trial;
    }
    std::vector<std::vector<NodeId>> components;
    GraphAlgorithms::GetBiconnectedComponents(looped, components);
    ASSERT_EQ(components.size(), 1u);
    EXPECT_EQ(components[0].size(), 8u);
    EXPECT_TRUE(GraphAlgorithms::IsOuterPlanar(looped));
    OuterPlanarSubgraphMitchell mitchell(looped);
    GraphStruct sub;
    mitchell.generate(sub, 0, false);
    EXPECT_EQ(sub.edges(), 8u) << "the cycle is kept, the loops are not part of an outerplanar subgraph";
    GraphStruct dfs_tree;
    std::vector<bool> visited;
    std::vector<INDEX> distances;
    EXPECT_EQ(DFSSpanningTree(looped, dfs_tree, 0, visited, distances), 1);
    EXPECT_EQ(dfs_tree.edges(), 7u);
}

TEST(IntegrationClosure, BadIdsThrowInsteadOfCorrupting) {
    GraphStruct g = SimplePatterns::Circle(5);
    EXPECT_THROW(g.AddEdge(0, 9), std::out_of_range);
    GraphClosure closure(g);
    GraphClosureParameters params({.input_set = {0, 2}});
    params.element_to_add = 9;
    EXPECT_THROW(closure.closure(params), std::out_of_range);
}
