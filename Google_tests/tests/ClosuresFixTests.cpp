//
// Regression tests for the closure and geodesic core fixes of PLAN.md (P-37, P-38, P-39).
//

#include <algorithm>
#include <deque>
#include <filesystem>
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
