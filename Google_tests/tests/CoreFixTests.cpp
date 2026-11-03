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
    constexpr bool kWithSelfLoops = false;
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
