// Regression tests for the Phase 2 fixes of PLAN.md: API signatures (P-09), directed graphs (P-22) and
// the save/load round trips (P-18 ... P-24, P-55).

#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "libGraph.h"
#include "test_utils.h"

// ---------------------------------------------------------------- P-09: overloads and signatures

// AddEdge(u, v, {x}) used to bind x to the bool check_existence flag; it must not compile any more
template <typename G>
concept BracedLabelBindsToFlag = requires(G& g, std::size_t x) { g.AddEdge(NodeId{0}, NodeId{1}, {x}); };
static_assert(!BracedLabelBindsToFlag<GraphStruct>);
static_assert(!BracedLabelBindsToFlag<DGraphStruct>);

// the two-argument AddEdge is visible in every graph type (it used to be hidden in DDataGraph/UDataGraph)
template <typename G>
concept HasPlainAddEdge = requires(G& g) { g.AddEdge(NodeId{0}, NodeId{1}); g.AddEdge(std::pair<NodeId, NodeId>{0, 1}, true); };
static_assert(HasPlainAddEdge<GraphStruct> && HasPlainAddEdge<DGraphStruct> && HasPlainAddEdge<UDataGraph> && HasPlainAddEdge<DDataGraph>);

// GraphData<T> instantiates for every graph type (GraphData<DGraphStruct/DDataGraph> did not compile)
template class GraphData<GraphStruct>;
template class GraphData<DGraphStruct>;
template class GraphData<UDataGraph>;
template class GraphData<DDataGraph>;

TEST(IOSignatures, SizedConstructorIsUnambiguous) {
    // GraphStruct("g", 5) used to be ambiguous with the file constructor (string, bool, ...)
    const GraphStruct g("g", 5);
    EXPECT_EQ(g.nodes(), 5);
    const DDataGraph d("d", 3); // DDataGraph had no (name, size) constructor
    EXPECT_EQ(d.nodes(), 3);
    EXPECT_EQ(SimplePatterns::Circle<DDataGraph>(4).edges(), 4);
}

TEST(IOSignatures, LoadThroughBaseReferenceUsesDerivedLoader) {
    const std::string out = libgraph_test::OutDir("IOSignatures_Load");
    {
        std::ofstream edges(out + "arcs.edges");
        edges << "0 1\n1 2\n";
    }
    DGraphStruct d;
    GraphStruct& base = d;
    base.Load(out + "arcs.edges", LoadOptions{});
    EXPECT_EQ(d.edges(), 2);
    EXPECT_TRUE(d.IsEdge(0, 1));
    EXPECT_FALSE(d.IsEdge(1, 0)); // the base loader used to store both directions
    EXPECT_EQ(d.out_degree(0), 1);
    EXPECT_EQ(d.in_degree(2), 1);
}

TEST(IOSignatures, DataGraphsGetEmptyDataForPlainEdges) {
    UDataGraph u("u", (INDEX) 2);
    EXPECT_TRUE(u.AddEdge(0, 1));
    EXPECT_TRUE(u.GetEdgeData(EDGE{1, 0}).empty());
    DDataGraph d("d", (INDEX) 2);
    EXPECT_TRUE(d.AddEdge(0, 1));
    EXPECT_TRUE(d.GetEdgeData(EDGE{0, 1}).empty());
    EXPECT_TRUE(d.AddEdge(1, 0, std::vector<double>{3.0}));
    EXPECT_EQ(d.GetEdgeData(EDGE{1, 0}), std::vector<double>({3.0}));
}

// ---------------------------------------------------------------- P-22: directed graphs

TEST(IODirected, PathConstructorLoadsArcsOneWay) {
    const std::string out = libgraph_test::OutDir("IODirected_Path");
    {
        std::ofstream edges(out + "d.edges");
        edges << "0 1\n2 1\n";
    }
    const DGraphStruct d(out + "d.edges");
    EXPECT_EQ(d.edges(), 2);
    EXPECT_TRUE(d.IsEdge(2, 1));
    EXPECT_FALSE(d.IsEdge(1, 2));
}

TEST(IODirected, BinaryRoundTripKeepsArcs) {
    const std::string out = libgraph_test::OutDir("IODirected_Bin");
    DGraphStruct d("d", (INDEX) 3);
    d.AddEdge(0, 1);
    d.AddEdge(2, 0);
    d.AddEdge(1, 1);
    d.Save({.graphPath = out, .Name = "d", .Format = GraphFormat::BINARY});
    const DGraphStruct loaded(out + "d.bin");
    EXPECT_EQ(loaded.edges(), 3); // a .bin round trip used to double the arcs
    EXPECT_TRUE(loaded.IsEdge(2, 0));
    EXPECT_FALSE(loaded.IsEdge(0, 2));
    EXPECT_TRUE(loaded == d);
}

TEST(IODirected, EdgeIteratorReportsEveryArc) {
    DGraphStruct d("d", (INDEX) 3);
    d.AddEdge(0, 1); // a single arc 0 -> 1 used to make first_edge read out of bounds
    std::vector<std::pair<NodeId, NodeId>> arcs;
    for (auto e = d.first_edge(); e != d.last_edge(); ++e) {
        arcs.push_back(*e);
    }
    EXPECT_EQ(arcs, (std::vector<std::pair<NodeId, NodeId>>{{0, 1}}));
    d.AddEdge(2, 0);
    d.AddEdge(0, 2);
    arcs.clear();
    for (auto e = d.first_edge(); e != d.last_edge(); ++e) {
        arcs.push_back(*e);
    }
    EXPECT_EQ(arcs, (std::vector<std::pair<NodeId, NodeId>>{{0, 1}, {0, 2}, {2, 0}}));
}

TEST(IODirected, GraphDataLoadsDirectedBgf) {
    const std::string out = libgraph_test::OutDir("IODirected_GraphData");
    DDataGraph d("d", 3, {1, 2, 3});
    d.AddEdge(0, 1, std::vector<double>{}, true);
    d.AddEdge(1, 2, std::vector<double>{}, true);
    d.Save({.graphPath = out, .Name = "d", .Format = GraphFormat::BGF});
    const GraphData<DGraphStruct> data(out + "d.bgf");
    ASSERT_EQ(data.graphData.size(), 1);
    EXPECT_EQ(data.graphData[0].edges(), 2);
    EXPECT_TRUE(data.graphData[0].IsEdge(1, 2));
    EXPECT_FALSE(data.graphData[0].IsEdge(2, 1));
}
