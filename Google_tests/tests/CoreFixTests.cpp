// Regression tests for the Phase 1 core fixes of PLAN.md (GraphBase and the derived graph types).

#include <algorithm>
#include <random>
#include <set>
#include <stdexcept>
#include <string>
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
