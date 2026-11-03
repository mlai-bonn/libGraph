// Regression tests for the Phase 1 core fixes of PLAN.md (GraphBase and the derived graph types).

#include <algorithm>
#include <fstream>
#include <iterator>
#include <limits>
#include <random>
#include <set>
#include <stdexcept>
#include <string>
#include <thread>
#include <type_traits>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "libGraph.h"
#include "test_utils.h"

// ---------------------------------------------------------------- P-13: reverse label mapping

TEST(CoreLabelMapping, ReverseMappingIsInverseOfForwardMapping) {
    Labels labels{9, 5, 7, 5};
    const auto [forward, reverse] = GraphFunctions::GetLabelMappingPair(labels);
    ASSERT_EQ(forward.size(), 3);
    ASSERT_EQ(reverse.size(), 3);
    EXPECT_EQ(forward.at(5), 0);
    EXPECT_EQ(forward.at(7), 1);
    EXPECT_EQ(forward.at(9), 2);
    for (const auto& [label, id] : forward) {
        EXPECT_EQ(reverse.at(id), label);
    }
}

// ---------------------------------------------------------------- P-10: one node mutation path

namespace {
// every per-node table is empty or has nodes() entries
template <typename G>
void ExpectNodeTablesConsistent(const G& g) {
    EXPECT_TRUE(g.labels().empty() || g.labels().size() == g.nodes());
    EXPECT_EQ(g.graph().size(), g.nodes());
}
}

TEST(CoreNodeMutation, RemoveNodeReturnsFalseForNodeWithEdgesAndThrowsOutOfRange) {
    GraphStruct g("g", 3, {10, 11, 12});
    g.AddEdge(0, 1);
    EXPECT_FALSE(g.RemoveNode(1));
    EXPECT_EQ(g.nodes(), 3);
    EXPECT_EQ(g.labels(), Labels({10, 11, 12}));
    EXPECT_THROW(g.RemoveNode(3), std::out_of_range);
    EXPECT_TRUE(g.RemoveNode(2));
    EXPECT_EQ(g.labels(), Labels({10, 11}));
    EXPECT_TRUE(g.IsEdge(0, 1));
}

TEST(CoreNodeMutation, RemoveNodesUsesOriginalIds) {
    // used to remove original nodes 1 and 3 for {1, 2}
    GraphStruct g("g", 5, {0, 1, 2, 3, 4});
    EXPECT_TRUE(g.RemoveNodes({1, 2, 2}));
    EXPECT_EQ(g.nodes(), 3);
    EXPECT_EQ(g.labels(), Labels({0, 3, 4}));
    EXPECT_THROW(g.RemoveNodes({0, 7}), std::out_of_range);
    EXPECT_EQ(g.nodes(), 3);
}

TEST(CoreNodeMutation, UDataGraphNodeDataFollowsNodes) {
    UDataGraph g("u", (INDEX) 2);
    EXPECT_TRUE(g.GetNodeData(1).empty());
    g.AddNodes(2, {}, {{1.0}, {2.0}});
    g.AddNode();
    g.AddNode(5, {3.0});
    EXPECT_EQ(g.nodes(), 6);
    EXPECT_EQ(g.GetNodeData(2), std::vector<double>({1.0}));
    EXPECT_EQ(g.GetNodeData(5), std::vector<double>({3.0}));
    EXPECT_THROW(g.AddNodes(2, {}, {{1.0}}), std::invalid_argument);
    EXPECT_EQ(g.nodes(), 6);
    g.AddEdge(2, 3, std::vector<double>{7.0});
    // a refused removal must not touch the node data (C2-10)
    EXPECT_FALSE(g.RemoveNode(2));
    EXPECT_EQ(g.GetNodeData(2), std::vector<double>({1.0}));
    EXPECT_TRUE(g.RemoveNode(0));
    EXPECT_EQ(g.GetNodeData(1), std::vector<double>({1.0}));
    EXPECT_EQ(g.GetEdgeData(EDGE{1, 2}), std::vector<double>({7.0}));
    EXPECT_EQ(g.GetEdgeData(EDGE{2, 1}), std::vector<double>({7.0}));
    ExpectNodeTablesConsistent(g);
}

TEST(CoreNodeMutation, DDataGraphRemoveNodeReindexesEdgeData) {
    DDataGraph g("d", 3, {0, 0, 0});
    g.AddEdge(1, 2, std::vector<double>{4.0}, true);
    EXPECT_TRUE(g.RemoveNode(0));
    EXPECT_EQ(g.GetEdgeData(EDGE{0, 1}), std::vector<double>({4.0}));
    EXPECT_EQ(g.out_degree(0), 1);
    EXPECT_EQ(g.in_degree(1), 1);
}

TEST(CoreNodeMutation, DirectedAddNodesGrowsInOutDegrees) {
    // used to grow the in/out degree tables by one, whatever the number of nodes (C2-02)
    DGraphStruct d;
    d.AddNodes(5);
    EXPECT_TRUE(d.AddEdge(0, 4));
    d.AddNode();
    EXPECT_TRUE(d.AddEdge(5, 4));
    EXPECT_EQ(d.in_degree(4), 2);
    EXPECT_EQ(d.out_degree(5), 1);
    EXPECT_EQ(d._in_degrees.size(), d.nodes());
    EXPECT_EQ(d._out_degrees.size(), d.nodes());
    EXPECT_TRUE(d.RemoveNode(1));
    EXPECT_EQ(d._in_degrees.size(), d.nodes());
    EXPECT_EQ(d.in_degree(3), 2); // old node 4
}

TEST(CoreNodeMutation, RandomMutationSequenceKeepsInvariants) {
    constexpr bool kWithSelfLoops = true; // P-16: self-loops are stored and counted once
    std::mt19937_64 gen(42);
    GraphStruct g("g", 4, {0, 1, 2, 3});
    for (int step = 0; step < 2000; ++step) {
        const int op = std::uniform_int_distribution<int>(0, 4)(gen);
        const auto n = g.nodes();
        if (op == 0) {
            g.AddNode(std::uniform_int_distribution<Label>(0, 5)(gen));
        } else if (op == 1 && n > 0) {
            g.RemoveNode(std::uniform_int_distribution<NodeId>(0, n - 1)(gen));
        } else if (op == 2 && n > 1) {
            const NodeId u = std::uniform_int_distribution<NodeId>(0, n - 1)(gen);
            const NodeId v = std::uniform_int_distribution<NodeId>(0, n - 1)(gen);
            if (u != v || kWithSelfLoops) {
                g.AddEdge(u, v);
            }
        } else if (op == 3 && n > 1) {
            g.RemoveEdge(std::uniform_int_distribution<NodeId>(0, n - 1)(gen), std::uniform_int_distribution<NodeId>(0, n - 1)(gen));
        } else if (op == 4 && n > 0) {
            g.RelabelNode(std::uniform_int_distribution<NodeId>(0, n - 1)(gen), std::uniform_int_distribution<Label>(0, 12)(gen));
        }
        ASSERT_EQ(g.labels().size(), g.nodes());
        ASSERT_EQ(g.graph().size(), g.nodes());
        INDEX half_edges = 0;
        for (NodeId v = 0; v < g.nodes(); ++v) {
            half_edges += g.degree(v);
            ASSERT_TRUE(std::is_sorted(g.get_neighbors(v).begin(), g.get_neighbors(v).end()));
        }
        INDEX self_loops = 0;
        for (NodeId v = 0; v < g.nodes(); ++v) {
            self_loops += g.IsEdge(v, v) ? 1 : 0;
        }
        ASSERT_EQ(half_edges, 2 * g.edges() - self_loops);
    }
}

// ---------------------------------------------------------------- P-14: derived caches are invalidated

TEST(CoreConnectivity, CacheFollowsMutations) {
    GraphStruct g("g", (INDEX) 3);
    EXPECT_FALSE(g.GetConnectivity());
    g.AddEdge(0, 1);
    g.AddEdge(1, 2);
    EXPECT_TRUE(g.GetConnectivity());
    g.RemoveEdge(1, 2);
    EXPECT_FALSE(g.GetConnectivity());
    g.AddEdge(1, 2);
    EXPECT_TRUE(g.GetConnectivity());
    g.AddNode();
    EXPECT_FALSE(g.GetConnectivity());
    EXPECT_TRUE(g.RemoveNode(3)); // used to keep the stale "not connected"
    EXPECT_TRUE(g.GetConnectivity());
    g.Reset(2);
    EXPECT_FALSE(g.GetConnectivity());
}

TEST(CoreConnectivity, EmptyGraph) {
    GraphStruct g; // used to read reachability[0] out of bounds
    EXPECT_FALSE(g.GetConnectivity());
    GraphStruct one("one", (INDEX) 1);
    EXPECT_TRUE(one.GetConnectivity());
}

TEST(CoreConnectivity, ResetClearsEverything) {
    GraphStruct g("g", 3, {1, 2, 3});
    g.AddEdge(0, 1);
    g.Reset(4);
    EXPECT_EQ(g.nodes(), 4);
    EXPECT_EQ(g.edges(), 0);
    EXPECT_TRUE(g.labels().empty());
    EXPECT_EQ(g.labelType, LABEL_TYPE::UNLABELED);
    EXPECT_EQ(g.maxDegree, 0);
    DGraphStruct d("d", (INDEX) 2);
    d.AddEdge(0, 1);
    d.Reset(3);
    EXPECT_EQ(d.in_degree(1), 0);
    EXPECT_TRUE(d.AddEdge(2, 1));
}

// ---------------------------------------------------------------- P-16: AddEdge / RemoveEdge robustness

TEST(CoreEdges, OutOfRangeIdsThrow) {
    GraphStruct g("g", (INDEX) 3);
    EXPECT_THROW(g.AddEdge(5, 0), std::out_of_range); // used to corrupt the heap
    EXPECT_THROW(g.RemoveEdge(0, 3), std::out_of_range);
    EXPECT_FALSE(g.IsEdge(0, 7));
    DGraphStruct d("d", (INDEX) 2);
    EXPECT_THROW(d.AddEdge(0, 2), std::out_of_range);
    EXPECT_FALSE(d.IsEdge(4, 0));
    EXPECT_EQ(g.edges(), 0);
}

TEST(CoreEdges, SelfLoopsAreStoredAndCountedOnce) {
    GraphStruct g("g", (INDEX) 2);
    EXPECT_TRUE(g.AddEdge(1, 1));
    EXPECT_FALSE(g.AddEdge(1, 1));
    EXPECT_EQ(g.edges(), 1);
    EXPECT_EQ(g.degree(1), 1);
    EXPECT_EQ(g.get_neighbors(1), Nodes({1}));
    g.AddEdge(0, 1);
    int iterated = 0;
    for (auto e = g.first_edge(); e != g.last_edge(); ++e) {
        ++iterated;
    }
    EXPECT_EQ(iterated, 2);
    EXPECT_TRUE(g.RemoveEdge(1, 1)); // used to erase through an invalidated iterator
    EXPECT_EQ(g.edges(), 1);
    EXPECT_EQ(g.get_neighbors(1), Nodes({0}));
}

TEST(CoreEdges, SelfLoopRoundTrip) {
    const std::string out = libgraph_test::OutDir("CoreEdges_SelfLoopRoundTrip");
    GraphStruct g("loops", (INDEX) 3);
    g.AddEdge(0, 0);
    g.AddEdge(0, 1);
    g.AddEdge(2, 2);
    for (const auto format : {GraphFormat::BGF, GraphFormat::BGFS, GraphFormat::BINARY}) {
        g.Save({.graphPath = out, .Name = "loops", .Format = format});
    }
    for (const std::string ext : {".bgf", ".bgfs", ".bin"}) {
        const GraphStruct loaded(out + "loops" + ext);
        EXPECT_EQ(loaded.edges(), 3) << ext;
        for (NodeId v = 0; v < 3; ++v) {
            EXPECT_EQ(loaded.get_neighbors(v), g.get_neighbors(v)) << ext << " node " << v;
        }
    }
}

TEST(CoreEdges, DataGraphDuplicateKeepsDataAndHonoursCheckFlag) {
    UDataGraph g("u", (INDEX) 2);
    EXPECT_TRUE(g.AddEdge(0, 1, std::vector<double>{1.0}));
    // used to overwrite the stored data although the edge was not added (C2-17)
    EXPECT_FALSE(g.AddEdge(0, 1, std::vector<double>{2.0}));
    EXPECT_EQ(g.GetEdgeData(EDGE{1, 0}), std::vector<double>({1.0}));
    EXPECT_EQ(g.edges(), 1);
    DDataGraph d("d", 2, {0, 0});
    EXPECT_TRUE(d.AddEdge(0, 1, std::vector<double>{1.0}, true));
    EXPECT_FALSE(d.AddEdge(0, 1, std::vector<double>{2.0}, true));
    EXPECT_EQ(d.GetEdgeData(EDGE{0, 1}), std::vector<double>({1.0}));
    // RelabelEdge on a missing edge does not create phantom data
    g.RelabelEdge(0, 0, std::vector<double>{9.0});
    EXPECT_THROW(g.GetEdgeData(EDGE{0, 0}), std::out_of_range);
}

// ---------------------------------------------------------------- P-26: random neighbor order

TEST(CoreNeighbors, RandomNeighborOrderIsAPermutationAndKeepsRowsSorted) {
    const GraphStruct star = SimplePatterns::StarGraph(6); // node 0 with 5 leaves
    for (int seed = 0; seed < 200; ++seed) {
        GraphStruct g = star;
        std::mt19937_64 gen(seed);
        std::vector<NodeId> seen;
        for (auto it = g.beginN(0, &gen); it != g.endN(0); ++it) {
            seen.push_back(*it);
        }
        std::sort(seen.begin(), seen.end());
        // used to return duplicates and skip neighbours (196 of 200 seeds)
        ASSERT_EQ(seen, Nodes({1, 2, 3, 4, 5})) << "seed " << seed;
        ASSERT_EQ(g.get_neighbors(0), Nodes({1, 2, 3, 4, 5}));
        ASSERT_TRUE(g.IsEdge(0, 5));
    }
    GraphStruct isolated("i", (INDEX) 1);
    std::mt19937_64 gen(0);
    EXPECT_THROW(isolated.random_neighbor_in_range(0, 0, gen), std::out_of_range); // degree 0 used to underflow
    EXPECT_EQ(isolated.beginN(0, &gen), isolated.endN(0));
}

// ---------------------------------------------------------------- P-12 / P-11 stage 2: label-aware queries

namespace {
GraphStruct RandomLabeledGraph(INDEX n, INDEX m, const Labels& label_values, unsigned seed) {
    std::mt19937_64 gen(seed);
    Labels labels(n);
    for (auto& l : labels) {
        l = label_values[std::uniform_int_distribution<size_t>(0, label_values.size() - 1)(gen)];
    }
    GraphStruct g("random", n, labels);
    while (g.edges() < m) {
        const NodeId u = std::uniform_int_distribution<NodeId>(0, n - 1)(gen);
        const NodeId v = std::uniform_int_distribution<NodeId>(0, n - 1)(gen);
        if (u != v) {
            g.AddEdge(u, v);
        }
    }
    return g;
}

void ExpectLabeledQueriesMatchBruteForce(const GraphStruct& g, const Labels& label_values) {
    for (NodeId v = 0; v < g.nodes(); ++v) {
        for (const Label label : label_values) {
            Nodes expected;
            for (const NodeId w : g.get_neighbors(v)) {
                if (g.label(w) == label) {
                    expected.push_back(w);
                }
            }
            ASSERT_EQ(g.degree(v, label), expected.size()) << "node " << v << " label " << label;
            ASSERT_EQ(g.has_neighbor_label(v, label), !expected.empty());
            for (INDEX i = 0; i < expected.size(); ++i) {
                ASSERT_EQ(g.neighbor(v, i, label), expected[i]);
            }
            EXPECT_THROW(g.neighbor(v, expected.size(), label), std::out_of_range);
            const INDEX index = g.GetLabelIndex(label);
            ASSERT_NE(index, GraphStruct::NO_LABEL_INDEX);
            ASSERT_EQ(g.GetLabelByIndex(index), label);
            ASSERT_EQ(g.degreeByLabel(v).at(index), expected.size());
        }
        // a label no node has
        ASSERT_EQ(g.degree(v, 1000), 0);
        ASSERT_FALSE(g.has_neighbor_label(v, 1000));
    }
}
}

TEST(CoreLabelQueries, SparseCompactLabels) {
    const Labels values{0, 1, 2};
    const GraphStruct g = RandomLabeledGraph(40, 120, values, 1);
    EXPECT_EQ(g.labelType, LABEL_TYPE::LABELED_SPARSE);
    ExpectLabeledQueriesMatchBruteForce(g, values);
}

TEST(CoreLabelQueries, SparseRawLabels) {
    // raw labels used to index the storage directly (C1-05): degree(n, 9) was out of bounds
    const Labels values{5, 7, 9};
    const GraphStruct g = RandomLabeledGraph(40, 120, values, 2);
    ExpectLabeledQueriesMatchBruteForce(g, values);
}

TEST(CoreLabelQueries, DenseLabels) {
    // ten or more labels: the vector API used to read out of bounds (C1-04)
    Labels values;
    for (Label l = 0; l < 14; ++l) {
        values.push_back(3 * l + 1);
    }
    const GraphStruct g = RandomLabeledGraph(60, 300, values, 3);
    EXPECT_EQ(g.labelType, LABEL_TYPE::LABELED_DENSE);
    ExpectLabeledQueriesMatchBruteForce(g, values);
}

TEST(CoreLabelQueries, UnlabeledGraphActsAsLabelZero) {
    GraphStruct g = SimplePatterns::StarGraph(4);
    EXPECT_EQ(g.degree(0, 0), 3);
    EXPECT_EQ(g.degree(0, 1), 0);
    EXPECT_EQ(g.neighbor(0, 2, 0), 3);
    EXPECT_EQ(g.degreeByLabel(0), std::vector<INDEX>({3}));
}

TEST(CoreLabelQueries, IndexFollowsEdgeAndNodeChanges) {
    GraphStruct g("g", 3, {4, 5, 4});
    g.AddEdge(0, 1);
    EXPECT_EQ(g.degree(1, 4), 1);
    g.AddEdge(1, 2); // the labelled adjacency used to ignore AddEdge/RemoveEdge
    EXPECT_EQ(g.degree(1, 4), 2);
    g.RemoveEdge(0, 1);
    EXPECT_EQ(g.degree(1, 4), 1);
    g.RelabelNode(2, 5);
    EXPECT_EQ(g.degree(1, 4), 0);
    EXPECT_EQ(g.degree(1, 5), 1);
    g.AddNode(4);
    g.AddEdge(3, 1);
    EXPECT_EQ(g.degree(1, 4), 1);
    EXPECT_EQ(g.neighbor(1, 0, 4), 3);
}

TEST(CoreLabelQueries, EqualityIgnoresTheCache) {
    GraphStruct a("g", 3, {1, 2, 1});
    a.AddEdge(0, 1);
    GraphStruct b = a;
    EXPECT_EQ(a.degree(0, 2), 1); // builds a's cache only
    EXPECT_TRUE(a == b);
}

TEST(CoreLabelQueries, IsBiggerComparesRawLabels) {
    // pattern: center with two neighbors of label 7; graph node with one 7 and two 3
    GraphStruct pattern("p", 3, {1, 7, 7});
    pattern.AddEdge(0, 1);
    pattern.AddEdge(0, 2);
    GraphStruct graph("g", 4, {1, 7, 3, 3});
    graph.AddEdge(0, 1);
    graph.AddEdge(0, 2);
    graph.AddEdge(0, 3);
    EXPECT_TRUE(pattern.isBigger(graph, 0, 0));
    graph.RelabelNode(2, 7);
    EXPECT_FALSE(pattern.isBigger(graph, 0, 0));
    EXPECT_FALSE(pattern.isBigger(pattern.degreeByLabel(0), 0));
}

TEST(CoreLabelQueries, ConcurrentFirstQueriesAreSafe) {
    const Labels values{2, 4, 6, 8};
    GraphStruct g = RandomLabeledGraph(200, 800, values, 4);
    std::vector<INDEX> totals(4, 0);
    std::vector<std::thread> threads;
    for (int t = 0; t < 4; ++t) {
        threads.emplace_back([&g, &totals, &values, t] {
            for (NodeId v = 0; v < g.nodes(); ++v) {
                for (const Label l : values) {
                    totals[t] += g.degree(v, l);
                }
            }
        });
    }
    for (auto& thread : threads) {
        thread.join();
    }
    for (int t = 0; t < 4; ++t) {
        EXPECT_EQ(totals[t], 2 * g.edges());
    }
}

// ---------------------------------------------------------------- P-15: GraphExtended search state

TEST(CoreGraphExtended, ResetAfterGrowthMarksNothingVisited) {
    GraphExtended g;
    g.AddNodes(3);
    g.AddEdge(0, 1);
    g.ResetSearchInformation();
    ASSERT_EQ(g._visited.size(), 3);
    ASSERT_EQ(g._parents.size(), 3); // was never resized
    for (NodeId v = 0; v < 3; ++v) {
        EXPECT_NE(g._visited[v], g._visited_id) << v; // used to count every node as visited
        EXPECT_EQ(g._distances[v], static_cast<NodeId>(-1));
    }
    g._visited[1] = g._visited_id;
    g.ResetSearchInformation();
    EXPECT_NE(g._visited[1], g._visited_id);
    std::vector<std::vector<NodeId>> components;
    EXPECT_EQ(GraphAlgorithms::GetConnectedComponents(g, components), 2);
}

// ---------------------------------------------------------------- P-30: CheckTree

TEST(CoreCheckTree, ClassifiesSmallGraphs) {
    EXPECT_FALSE(GraphFunctions::CheckTree(GraphStruct()));
    EXPECT_TRUE(GraphFunctions::CheckTree(GraphStruct("k1", (INDEX) 1))); // K1 used to be "not a tree"
    GraphStruct triangle_plus_edge = SimplePatterns::Triangle();
    triangle_plus_edge.AddNodes(2);
    triangle_plus_edge.AddEdge(3, 4);
    EXPECT_FALSE(GraphFunctions::CheckTree(triangle_plus_edge)); // n=5, m=4 used to be "a tree"
    EXPECT_TRUE(GraphFunctions::CheckTree(SimplePatterns::Path(4)));
    EXPECT_TRUE(GraphFunctions::CheckTree(SimplePatterns::StarGraph(5)));
    EXPECT_FALSE(GraphFunctions::CheckTree(SimplePatterns::Circle(4)));
    DGraphStruct directed("d", (INDEX) 3);
    directed.AddEdge(0, 1);
    directed.AddEdge(0, 2);
    EXPECT_TRUE(GraphFunctions::CheckTree(directed)); // the leaves have out-degree 0
    directed.AddEdge(1, 2);
    EXPECT_FALSE(GraphFunctions::CheckTree(directed));
    GraphStruct loop("loop", (INDEX) 2);
    loop.AddEdge(0, 0);
    EXPECT_FALSE(GraphFunctions::CheckTree(loop));
}

// ---------------------------------------------------------------- P-20 / P-32: SubGraph and OuterplanarGraphData

TEST(CoreSubGraph, MapsNewToOriginalAndKeepsLabels) {
    GraphStruct g("g", 5, {10, 11, 12, 13, 14});
    g.AddEdge(0, 1);
    g.AddEdge(1, 3);
    g.AddEdge(3, 4);
    g.AddEdge(4, 4);
    const GraphStruct sub = GraphFunctions::SubGraph(g, Nodes{4, 1, 3});
    EXPECT_EQ(sub.nodes(), 3);
    EXPECT_EQ(sub.edges(), 3); // 1-3, 3-4 and the self-loop at 4
    EXPECT_TRUE(sub.IsEdge(0, 2));
    EXPECT_TRUE(sub.IsEdge(1, 2));
    EXPECT_TRUE(sub.IsEdge(0, 0));
    EXPECT_EQ(sub.labels(), Labels({14, 11, 13})); // used to be dropped
    EXPECT_EQ(sub.IdsToOriginalIds.at(0), 4);      // used to be stored original -> new
    EXPECT_THROW(GraphFunctions::SubGraph(g, Nodes{1, 1}), std::invalid_argument);
    EXPECT_THROW(GraphFunctions::SubGraph(g, Nodes{9}), std::out_of_range);
    DGraphStruct d("d", (INDEX) 3);
    d.AddEdge(0, 1);
    d.AddEdge(1, 0);
    d.AddEdge(2, 1);
    const DGraphStruct dsub = GraphFunctions::SubGraph(d, Nodes{0, 1});
    EXPECT_EQ(dsub.edges(), 2);
}

TEST(CoreSubGraph, OuterplanarGraphDataOfTriangleWithPendant) {
    GraphStruct g = SimplePatterns::Triangle();
    g.AddNode();
    g.AddEdge(2, 3);
    OuterplanarGraphData data(g); // used to abort in the sized constructor (C2-25)
    EXPECT_EQ(data.Components.size(), 1);
    EXPECT_EQ(data.Components[0].component.nodes(), 3);
    EXPECT_EQ(data.get_bbTree().nodes(), 3); // cut vertex 2, leaf 3 and the triangle
    EXPECT_EQ(data.get_bbTree().edges(), 2);
    EXPECT_TRUE(GraphFunctions::CheckTree(data.get_bbTree()));
}

// ---------------------------------------------------------------- P-31: Dijkstra

namespace {
double EdgeWeight(const UDataGraph& g, EDGE e) { return g.GetEdgeData(e, "weight"); }
double ArcWeight(const DDataGraph& g, EDGE e) { return g.GetEdgeData(e, "weight"); }

template <typename G>
std::vector<double> BellmanFord(const G& g, NodeId src, double (*weight)(const G&, EDGE)) {
    std::vector<double> d(g.nodes(), std::numeric_limits<double>::max());
    d[src] = 0;
    for (INDEX round = 0; round < g.nodes(); ++round) {
        for (NodeId u = 0; u < g.nodes(); ++u) {
            if (d[u] == std::numeric_limits<double>::max()) {
                continue;
            }
            for (const NodeId v : g.get_neighbors(u)) {
                d[v] = std::min(d[v], d[u] + weight(g, EDGE(u, v)));
            }
        }
    }
    return d;
}

template <typename G>
G RandomWeighted(INDEX n, INDEX m, unsigned seed) {
    std::mt19937_64 gen(seed);
    G g("w", n);
    g.set_edge_data_names({{"weight", 0}});
    while (g.edges() < m) {
        const NodeId u = std::uniform_int_distribution<NodeId>(0, n - 1)(gen);
        const NodeId v = std::uniform_int_distribution<NodeId>(0, n - 1)(gen);
        if (u != v) {
            g.AddEdge(u, v, std::vector<double>{static_cast<double>(std::uniform_int_distribution<int>(1, 20)(gen))});
        }
    }
    return g;
}
}

TEST(CoreDijkstra, MatchesBellmanFordAndReturnsFullPaths) {
    // the probe of the audit: 0-1 (10), 0-2 (1), 2-1 (1), 1-3 (1); distance 0 -> 3 used to be 11
    UDataGraph probe("probe", (INDEX) 4);
    probe.set_edge_data_names({{"weight", 0}});
    probe.AddEdge(0, 1, std::vector<double>{10});
    probe.AddEdge(0, 2, std::vector<double>{1});
    probe.AddEdge(2, 1, std::vector<double>{1});
    probe.AddEdge(1, 3, std::vector<double>{1});
    std::vector<double> distances;
    EXPECT_TRUE(UDataGraph::dijkstra(probe, 0, &EdgeWeight, distances));
    EXPECT_EQ(distances[3], 3);
    std::vector<NodeId> path;
    double length = 0;
    EXPECT_TRUE(UDataGraph::dijkstra(probe, 3, 2, &EdgeWeight, path, distances, length));
    EXPECT_EQ(path, Nodes({3, 1, 2})); // used to be [1 2] (the source was dropped)
    EXPECT_EQ(length, 2);
    for (unsigned seed = 0; seed < 20; ++seed) {
        const auto g = RandomWeighted<UDataGraph>(30, 60, seed);
        UDataGraph::dijkstra(g, seed % 30, &EdgeWeight, distances);
        EXPECT_EQ(distances, BellmanFord(g, seed % 30, &EdgeWeight)) << seed;
        const auto d = RandomWeighted<DDataGraph>(30, 80, seed);
        DDataGraph::dijkstra(d, 0, &ArcWeight, distances);
        EXPECT_EQ(distances, BellmanFord(d, 0, &ArcWeight)) << seed;
        // every returned path is a path in the graph with the reported length
        for (NodeId target = 1; target < d.nodes(); ++target) {
            if (DDataGraph::dijkstra(d, 0, target, &ArcWeight, path, distances, length)) {
                double total = 0;
                ASSERT_EQ(path.front(), 0);
                ASSERT_EQ(path.back(), target);
                for (std::size_t k = 1; k < path.size(); ++k) {
                    ASSERT_TRUE(d.IsEdge(path[k - 1], path[k]));
                    total += ArcWeight(d, EDGE(path[k - 1], path[k]));
                }
                EXPECT_EQ(total, length);
            } else {
                EXPECT_TRUE(path.empty());
            }
        }
    }
    UDataGraph isolated("i", (INDEX) 2);
    EXPECT_FALSE(UDataGraph::dijkstra(isolated, 0, 1, &EdgeWeight, path, distances, length));
    EXPECT_FALSE(UDataGraph::dijkstra(isolated, 0, &EdgeWeight, distances));
}

// ---------------------------------------------------------------- P-29 / C1-27: small helpers

TEST(CoreHelpers, NodePairHashSeparatesPairsWithTheSameXor) {
    const hashNodePair hash;
    // (0,3), (1,2), (4,7), (5,6) all hashed to 3 with h1 ^ h2
    std::set<std::size_t> values{hash(NodePair(0, 3)), hash(NodePair(1, 2)), hash(NodePair(4, 7)), hash(NodePair(5, 6))};
    EXPECT_EQ(values.size(), 4);
    EXPECT_EQ(hash(NodePair(2, 5)), hash(NodePair(5, 2))); // sorted pairs
    const NodePair empty;
    EXPECT_EQ(empty.first(), 0);
    EXPECT_EQ(empty.second(), 0);
}

TEST(CoreHelpers, PathHasOneMoreNodeThanEdges) {
    // Path(i) is the path with i edges (documented; Path(0) is a single node)
    EXPECT_EQ(SimplePatterns::Path(0).nodes(), 1);
    EXPECT_EQ(SimplePatterns::Path(5).nodes(), 6);
    EXPECT_EQ(SimplePatterns::Path(5).edges(), 5);
    EXPECT_TRUE(GraphFunctions::CheckTree(SimplePatterns::Path(5)));
}

// ---------------------------------------------------------------- requests of the GED/Hops implementer

TEST(CoreRequests, SizedDataGraphsHaveNodeDataForEveryNode) {
    // GetNodeData(i) used to read out of bounds for graphs built with T(name, size) (GED example)
    const UDataGraph circle = SimplePatterns::Circle<UDataGraph>(4);
    for (NodeId v = 0; v < circle.nodes(); ++v) {
        EXPECT_TRUE(circle.GetNodeData(v).empty());
    }
    UDataGraph labeled("l", 2, {1, 2});
    labeled.AddNodes(1, {3}, {{7.0}});
    EXPECT_TRUE(labeled.GetNodeData(1).empty());
    EXPECT_EQ(labeled.GetNodeData(2), std::vector<double>({7.0}));
    DDataGraph d("d", (INDEX) 2);
    d.AddNode(0, {1.5});
    EXPECT_TRUE(d.GetNodeData(0).empty());
    EXPECT_EQ(d.GetNodeData(2), std::vector<double>({1.5}));
    DDataGraph dl("dl", 2, {4, 5});
    EXPECT_TRUE(dl.GetNodeData(1).empty());
}

TEST(CoreRequests, RowsStaySortedAfterMutatorsAndLoaders) {
    std::mt19937_64 gen(7);
    GraphStruct g("g", (INDEX) 30);
    DGraphStruct d("d", (INDEX) 30);
    for (int i = 0; i < 400; ++i) {
        const NodeId u = std::uniform_int_distribution<NodeId>(0, 29)(gen);
        const NodeId v = std::uniform_int_distribution<NodeId>(0, 29)(gen);
        g.AddEdge(u, v, i % 3 == 0 ? CheckExistence(false) : CheckExistence(true));
        d.AddEdge(u, v);
        if (i % 5 == 0) {
            g.RemoveEdge(v, u);
            d.RemoveEdge(u, v);
        }
    }
    g.AddNodes(3);
    g.RemoveNode(31);
    for (const GraphStruct* graph : {static_cast<const GraphStruct*>(&g), static_cast<const GraphStruct*>(&d)}) {
        for (NodeId v = 0; v < graph->nodes(); ++v) {
            ASSERT_TRUE(std::is_sorted(graph->get_neighbors(v).begin(), graph->get_neighbors(v).end()));
        }
    }
}

TEST(CoreRequests, DirectedBFSTree) {
    GraphStruct g = SimplePatterns::Path(5);
    const DGraphStruct tree = DGraphStruct::GetBFSTree(g, 2);
    EXPECT_EQ(tree.edges(), 5);
    EXPECT_TRUE(tree.IsEdge(2, 1));
    EXPECT_TRUE(tree.IsEdge(2, 3));
    EXPECT_TRUE(tree.IsEdge(3, 4));
    EXPECT_FALSE(tree.IsEdge(1, 2));
    EXPECT_TRUE(GraphFunctions::CheckTree(tree));
    EXPECT_THROW(DGraphStruct::GetBFSTree(g, 9), std::out_of_range);
}

TEST(CoreRequests, GmlLabelsAreKeyedByNodeId) {
    const std::string out = libgraph_test::OutDir("CoreRequests_Gml");
    {
        std::ofstream gml(out + "g.gml");
        gml << "graph [\n  node [\n    id 7\n    label \"3\"\n  ]\n  node [ id 2 label \"5\" ]\n"
               "  edge [\n    source 7\n    target 2\n    label \"99\"\n  ]\n]\n";
    }
    labels_from_gml(out + "g.gml", out + "g.labels");
    std::ifstream labels(out + "g.labels");
    const std::string text((std::istreambuf_iterator<char>(labels)), std::istreambuf_iterator<char>());
    // the edge label used to be written as a node label, with a running counter instead of the id
    EXPECT_EQ(text, "7 3\n2 5\n");
    EXPECT_THROW(labels_from_gml(out + "missing.gml", out + "x.labels"), std::runtime_error);
}

// ---------------------------------------------------------------- P-25: move semantics

// every graph type is nothrow-movable (the user-declared destructors used to make them copy-only)
static_assert(std::is_nothrow_move_constructible_v<GraphStruct> && std::is_nothrow_move_assignable_v<GraphStruct>);
static_assert(std::is_nothrow_move_constructible_v<DGraphStruct> && std::is_nothrow_move_assignable_v<DGraphStruct>);
static_assert(std::is_nothrow_move_constructible_v<UDataGraph> && std::is_nothrow_move_assignable_v<UDataGraph>);
static_assert(std::is_nothrow_move_constructible_v<DDataGraph> && std::is_nothrow_move_assignable_v<DDataGraph>);
static_assert(std::is_nothrow_move_constructible_v<GraphExtended> && std::is_nothrow_move_assignable_v<GraphExtended>);
static_assert(std::is_nothrow_move_constructible_v<OuterplanarGraphData> && std::is_nothrow_move_assignable_v<OuterplanarGraphData>);
static_assert(std::is_nothrow_move_constructible_v<BBTree> && std::is_nothrow_move_assignable_v<BBTree>);
static_assert(std::is_copy_constructible_v<GraphStruct> && std::is_copy_assignable_v<UDataGraph>);

TEST(CoreMoves, MovingAGraphTransfersItsStorage) {
    UDataGraph g("g", (INDEX) 3);
    g.AddEdge(0, 1, std::vector<double>{2.0});
    const auto* row = g.get_neighbors(0).data();
    UDataGraph moved(std::move(g));
    EXPECT_EQ(moved.get_neighbors(0).data(), row); // no deep copy (it used to copy)
    EXPECT_EQ(moved.GetEdgeData(EDGE{1, 0}), std::vector<double>({2.0}));
    GraphData<UDataGraph> data;
    UDataGraph other = SimplePatterns::Circle<UDataGraph>(5);
    const auto* other_row = other.get_neighbors(2).data();
    data.add(std::move(other));
    EXPECT_EQ(data.graphData[0].get_neighbors(2).data(), other_row);
    // a moved-from graph can be assigned to again
    other = SimplePatterns::Circle<UDataGraph>(3);
    EXPECT_EQ(other.edges(), 3);
}

TEST(CoreMoves, GraphDataSortOrderIsUnchanged) {
    // the order std::sort produces for equal sizes is persisted (GED graph ids, K12); this golden order
    // was recorded before the moves were added and must not change (stable_sort would change it)
    const std::string out = libgraph_test::OutDir("CoreMoves_SortOrder");
    GraphData<GraphStruct> data;
    for (int i = 0; i < 40; ++i) {
        GraphStruct g = SimplePatterns::Circle(3 + (i * 7) % 4);
        g.SetName("g" + std::to_string(i));
        data.add(g);
    }
    data.Save({.graphPath = out, .Name = "order", .Format = GraphFormat::BGF});
    const GraphData<GraphStruct> loaded(GraphFormat::BGF, out + "order.bgf", "", true);
    std::string order;
    for (const auto& g : loaded.graphData) {
        order += g.GetName() + ",";
    }
    EXPECT_EQ(order, "g0,g36,g4,g32,g28,g8,g24,g12,g20,g16,g39,g35,g31,g27,g23,g19,g15,g7,g3,g11,g10,g6,g30,g34,g26,g2,"
                     "g22,g38,g14,g18,g1,g37,g33,g5,g29,g9,g25,g21,g13,g17,");
}
