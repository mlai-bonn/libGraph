// Regression tests for the Phase 0 fixes of PLAN.md (P-01, P-02, P-10 C1-07 part, P-11 stage 1,
// P-17, P-54, the SimplePatterns rewrite of P-04 and the ExampleGraphs constructors).

#include <cstdint>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "libGraph.h"
#include "test_utils.h"

// ---------------------------------------------------------------- P-01: sized constructors

TEST(Phase0SizedConstructor, UnlabeledGraphStructHasNodesAndNoLabels) {
    GraphStruct g("g", (INDEX) 3);
    EXPECT_EQ(g.nodes(), 3);
    EXPECT_EQ(g.edges(), 0);
    EXPECT_TRUE(g.labels().empty());
    EXPECT_EQ(g.labelType, LABEL_TYPE::UNLABELED);
    EXPECT_EQ(g.GetName(), "g");
    for (NodeId i = 0; i < g.nodes(); ++i) {
        EXPECT_EQ(g.degree(i), 0);
        EXPECT_EQ(g.label(i), 0); // unlabeled graphs report the default label 0
    }
    EXPECT_TRUE(g.AddEdge(0, 2));
    EXPECT_TRUE(g.IsEdge(2, 0));
}

TEST(Phase0SizedConstructor, LabeledGraphStructKeepsLabels) {
    GraphStruct g("g", 3, {1, 2, 3});
    EXPECT_EQ(g.nodes(), 3);
    EXPECT_EQ(g.labels(), Labels({1, 2, 3}));
    EXPECT_EQ(g.labelType, LABEL_TYPE::LABELED_SPARSE);
    EXPECT_EQ(g.GetNumLabels(), 3);
}

TEST(Phase0SizedConstructor, LabelCountMismatchDropsLabels) {
    // P-10 will turn this into an exception; for now the labels are ignored and the graph is unlabeled
    GraphStruct g("g", 3, {1, 2});
    EXPECT_EQ(g.nodes(), 3);
    EXPECT_TRUE(g.labels().empty());
    EXPECT_EQ(g.labelType, LABEL_TYPE::UNLABELED);
}

TEST(Phase0SizedConstructor, DerivedTypes) {
    UDataGraph u("u", (INDEX) 4);
    EXPECT_EQ(u.nodes(), 4);
    EXPECT_EQ(u.labelType, LABEL_TYPE::UNLABELED);
    UDataGraph ul("ul", 2, {5, 7});
    EXPECT_EQ(ul.labels(), Labels({5, 7}));

    DGraphStruct d("d", (INDEX) 3);
    EXPECT_EQ(d.nodes(), 3);
    EXPECT_TRUE(d.labels().empty());
    EXPECT_TRUE(d.AddEdge(0, 1));
    EXPECT_TRUE(d.IsEdge(0, 1));
    EXPECT_FALSE(d.IsEdge(1, 0));

    GraphExtended e("e", (INDEX) 5);
    EXPECT_EQ(e.nodes(), 5);
    GraphExtended el("el", 2, {1, 1});
    EXPECT_EQ(el.labels(), Labels({1, 1}));
}

TEST(Phase0SizedConstructor, ExampleGraphs) {
    // used to resolve to the file-loading constructor GraphStruct(path, bool, bool) and crash
    const GraphStruct wiki = Bi_Conn_Wiki_Graph();
    EXPECT_EQ(wiki.nodes(), 14);
    EXPECT_EQ(wiki.edges(), 16);
    const GraphStruct chepoi = Chepoi_Outerplanar_Graph();
    EXPECT_EQ(chepoi.nodes(), 15);
    EXPECT_EQ(chepoi.edges(), 18);
}

// ---------------------------------------------------------------- P-10 (C1-07): _labels empty or full

TEST(Phase0LabelInvariant, AddNodeOnUnlabeledGraphStaysUnlabeled) {
    GraphStruct g("g", (INDEX) 3);
    EXPECT_EQ(g.AddNode(), 3);
    EXPECT_EQ(g.AddNodes(2), 5);
    EXPECT_EQ(g.nodes(), 6);
    EXPECT_TRUE(g.labels().empty());
    EXPECT_EQ(g.labelType, LABEL_TYPE::UNLABELED);

    GraphStruct empty;
    empty.AddNodes(4);
    EXPECT_EQ(empty.nodes(), 4);
    EXPECT_TRUE(empty.labels().empty());
    EXPECT_EQ(empty.labelType, LABEL_TYPE::UNLABELED);
}

TEST(Phase0LabelInvariant, AddLabeledNodeToUnlabeledGraph) {
    // used to write past the end of _labels
    GraphStruct g("g", (INDEX) 3);
    EXPECT_EQ(g.AddNode(7), 3);
    EXPECT_EQ(g.labels(), Labels({0, 0, 0, 7}));
    EXPECT_EQ(g.labelType, LABEL_TYPE::LABELED_SPARSE);
    g.AddNodes(2, {4, 5});
    EXPECT_EQ(g.labels(), Labels({0, 0, 0, 7, 4, 5}));
    g.AddNode();
    EXPECT_EQ(g.labels().size(), g.nodes());
    EXPECT_EQ(g.label(6), 0);
}

TEST(Phase0LabelInvariant, AddNodesWithMismatchedLabelsIgnoresThem) {
    GraphStruct g("g", (INDEX) 2);
    g.AddNodes(2, {1});
    EXPECT_EQ(g.nodes(), 4);
    EXPECT_TRUE(g.labels().empty());
}

TEST(Phase0LabelInvariant, RemoveNodeUnlabeledAndLabeled) {
    // used to erase from an empty _labels vector (UB)
    GraphStruct u("u", (INDEX) 3);
    u.RemoveNode(2);
    EXPECT_EQ(u.nodes(), 2);
    EXPECT_TRUE(u.labels().empty());

    GraphStruct l("l", 4, {10, 11, 12, 13});
    l.RemoveNode(1);
    EXPECT_EQ(l.nodes(), 3);
    EXPECT_EQ(l.labels(), Labels({10, 12, 13}));
}

TEST(Phase0LabelInvariant, RelabelNodeOnUnlabeledGraph) {
    GraphStruct g("g", (INDEX) 3);
    g.RelabelNode(1, 4);
    EXPECT_EQ(g.labels(), Labels({0, 4, 0}));
    EXPECT_EQ(g.labelType, LABEL_TYPE::LABELED_SPARSE);
}

// ---------------------------------------------------------------- P-11 stage 1: rebuild, not append

TEST(Phase0LabelIndex, SetLabelsTwiceIsIdempotent) {
    // path 0 - 1 - 2 with labels {0, 1, 0}: node 1 has two neighbours with label 0
    GraphStruct g("g", 3, {0, 1, 0});
    g.AddEdge(0, 1);
    g.AddEdge(1, 2);
    const Labels labels{0, 1, 0};
    g.SetLabels(&labels);
    EXPECT_EQ(g.degree(1, 0), 2);
    EXPECT_EQ(g.degreeByLabel(1).size(), 2);
    g.SetLabels(&labels); // used to double the labelled degrees
    EXPECT_EQ(g.degree(1, 0), 2);
    EXPECT_EQ(g.degree(0, 1), 1);
    EXPECT_EQ(g.degreeByLabel(1).size(), 2);
}

TEST(Phase0LabelIndex, NodeEditsDoNotAccumulate) {
    GraphStruct g("g", 3, {0, 1, 0});
    g.AddEdge(0, 1);
    g.AddEdge(1, 2);
    const Labels labels{0, 1, 0};
    g.SetLabels(&labels);
    g.AddNode(1);        // rebuilds the label index
    g.RelabelNode(3, 1); // and again
    EXPECT_EQ(g.degree(1, 0), 2);
    EXPECT_EQ(g.degree(0, 1), 1);
    EXPECT_EQ(g.degree(3, 0), 0);
}

TEST(Phase0LabelIndex, DenseLabelsSwitchClearsSparseIndex) {
    GraphStruct g("g", 12, {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11});
    EXPECT_EQ(g.labelType, LABEL_TYPE::LABELED_DENSE);
    const Labels few{0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1};
    g.AddEdge(0, 1);
    g.SetLabels(&few);
    EXPECT_EQ(g.labelType, LABEL_TYPE::LABELED_SPARSE);
    EXPECT_EQ(g.degree(0, 1), 1);
}

// ---------------------------------------------------------------- P-02: BINARY save

namespace {
GraphStruct BinaryTestGraph(bool labeled) {
    GraphStruct g = labeled ? GraphStruct("bin_graph", 5, {3, 1, 3, 2, 2}) : GraphStruct("bin_graph", (INDEX) 5);
    g.AddEdge(0, 1);
    g.AddEdge(1, 2);
    g.AddEdge(2, 3);
    g.AddEdge(0, 3);
    g.AddEdge(3, 4);
    return g;
}
}

TEST(Phase0BinarySave, LabeledRoundTrip) {
    const std::string out = libgraph_test::OutDir("Phase0BinarySave_Labeled");
    const GraphStruct g = BinaryTestGraph(true);
    GraphStruct copy = g; // Save is non-const
    copy.Save({.graphPath = out, .Name = "labeled", .Format = GraphFormat::BINARY, .Labeled = true});
    ASSERT_TRUE(std::filesystem::exists(out + "labeled.bin"));

    const GraphStruct loaded(out + "labeled.bin", true, true);
    EXPECT_EQ(loaded.GetName(), "bin_graph");
    EXPECT_EQ(loaded.nodes(), g.nodes());
    EXPECT_EQ(loaded.edges(), g.edges());
    EXPECT_EQ(loaded.labels(), g.labels());
    for (NodeId i = 0; i < g.nodes(); ++i) {
        EXPECT_EQ(loaded.get_neighbors(i), g.get_neighbors(i)) << "node " << i;
    }
}

TEST(Phase0BinarySave, UnlabeledRoundTrip) {
    const std::string out = libgraph_test::OutDir("Phase0BinarySave_Unlabeled");
    GraphStruct g = BinaryTestGraph(false);
    g.Save({.graphPath = out, .Name = "unlabeled", .Format = GraphFormat::BINARY});
    const GraphStruct loaded(out + "unlabeled.bin");
    EXPECT_EQ(loaded.nodes(), g.nodes());
    EXPECT_EQ(loaded.edges(), g.edges());
    for (NodeId i = 0; i < g.nodes(); ++i) {
        EXPECT_EQ(loaded.get_neighbors(i), g.get_neighbors(i)) << "node " << i;
    }
}

TEST(Phase0BinarySave, DirectedWriterEndsWithOnlyGraphFlag) {
    const std::string out = libgraph_test::OutDir("Phase0BinarySave_Directed");
    DGraphStruct d("directed", (INDEX) 3);
    d.AddEdge(0, 1);
    d.AddEdge(1, 2);
    d.Save({.graphPath = out, .Name = "directed", .Format = GraphFormat::BINARY});
    std::ifstream in(out + "directed.bin", std::ios::binary);
    ASSERT_TRUE(in.good());
    const std::vector<char> bytes((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    // name length + name + type + nodes + edges + one (src, dst) pair per stored edge + labeled flag + only-graph flag
    const std::size_t expected = sizeof(unsigned int) + std::string("directed").size() + sizeof(GraphType)
                                 + 2 * sizeof(INDEX) + 2 * 2 * sizeof(INDEX) + 2 * sizeof(bool);
    ASSERT_EQ(bytes.size(), expected);
    EXPECT_EQ(bytes.back(), static_cast<char>(true));
}

// ---------------------------------------------------------------- P-54: default node/edge data

TEST(Phase0DefaultData, BaseGetNodeAndEdgeDataReturnStableDefaults) {
    const GraphStruct g("g", (INDEX) 2);
    const std::vector<double>& node_data = g.GetNodeData(0);
    const std::vector<double>& edge_data = g.GetEdgeData(EDGE{0, 1});
    EXPECT_EQ(node_data, std::vector<double>({0.0}));
    EXPECT_EQ(edge_data, std::vector<double>({0.0}));
    // used to be a reference to a destroyed temporary (ASan: stack-use-after-scope)
    EXPECT_EQ(&g.GetNodeData(1), &node_data);
    EXPECT_EQ(g.GetNodeData(1).size(), 1);
}

// ---------------------------------------------------------------- P-17: symmetric RelabelEdge

TEST(Phase0EdgeData, UDataGraphRelabelEdgeIsSymmetric) {
    UDataGraph g;
    g.AddNodes(2, {}, {{1.0}, {2.0}});
    ASSERT_TRUE(g.AddEdge(0, 1, std::vector<double>{5.0}));
    g.RelabelEdge(1, 0, std::vector<double>{7.0});
    EXPECT_EQ(g.GetEdgeData(EDGE{0, 1}), std::vector<double>({7.0}));
    EXPECT_EQ(g.GetEdgeData(EDGE{1, 0}), std::vector<double>({7.0}));
}

// ---------------------------------------------------------------- P-04: SimplePatterns on T(name, n)

TEST(Phase0SimplePatterns, DefaultTypeIsGraphStruct) {
    const GraphStruct circle = SimplePatterns::Circle(5);
    EXPECT_EQ(circle.nodes(), 5);
    EXPECT_EQ(circle.edges(), 5);
    EXPECT_EQ(circle.GetName(), "circle_5");
    EXPECT_EQ(circle.labelType, LABEL_TYPE::UNLABELED);
    EXPECT_EQ(SimplePatterns::Path(4).edges(), 4);
    EXPECT_EQ(SimplePatterns::StarGraph(4).edges(), 3);
    EXPECT_EQ(SimplePatterns::Triangle().edges(), 3);
    EXPECT_EQ(SimplePatterns::DoubleTriangle().edges(), 5);
    EXPECT_EQ(SimplePatterns::FullyConnected(5).edges(), 10);
    EXPECT_EQ(SimplePatterns::FullyBipartite(2, 3).edges(), 6);
    EXPECT_EQ(SimplePatterns::MaxPreClosure(1).edges(), 8);
    GraphStruct er = SimplePatterns::ErdosRenyi(30, 60, 1, true);
    EXPECT_EQ(er.nodes(), 30);
    EXPECT_EQ(er.edges(), 60);
    EXPECT_TRUE(er.GetConnectivity());
}

TEST(Phase0SimplePatterns, LabeledPatterns) {
    Labels labels{1, 2, 1};
    const GraphStruct triangle = SimplePatterns::Triangle(&labels);
    EXPECT_EQ(triangle.labels(), labels);
    EXPECT_EQ(triangle.labelType, LABEL_TYPE::LABELED_SPARSE);
    Labels path_labels{0, 1, 0};
    const GraphStruct path = SimplePatterns::Path(2, &path_labels);
    EXPECT_EQ(path.labels(), path_labels);
}

TEST(Phase0SimplePatterns, OtherGraphTypes) {
    const UDataGraph data_circle = SimplePatterns::Circle<UDataGraph>(3);
    EXPECT_EQ(data_circle.nodes(), 3);
    EXPECT_EQ(data_circle.edges(), 3);
    EXPECT_TRUE(data_circle.GetEdgeData(EDGE{0, 1}).empty()); // data graphs get edges with empty data

    const DGraphStruct directed_circle = SimplePatterns::Circle<DGraphStruct>(4);
    EXPECT_EQ(directed_circle.nodes(), 4);
    EXPECT_EQ(directed_circle.edges(), 4);
    EXPECT_TRUE(directed_circle.IsEdge(0, 1));

    const GraphExtended extended = SimplePatterns::FullyConnected<GraphExtended>(4);
    EXPECT_EQ(extended.edges(), 6);
}
