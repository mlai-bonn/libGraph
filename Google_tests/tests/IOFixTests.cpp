// Regression tests for the Phase 2 fixes of PLAN.md: API signatures (P-09), directed graphs (P-22) and
// the save/load round trips (P-18 ... P-24, P-55).

#include <filesystem>
#include <fstream>
#include <iterator>
#include <sstream>
#include <type_traits>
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

// ---------------------------------------------------------------- P-18 / P-21: writers and the BGF reader

namespace {
template <typename G>
constexpr bool kIsDataGraph = std::is_base_of_v<UDataGraph, G> || std::is_base_of_v<DDataGraph, G>;

// 5 nodes: edges 0-1, 1-2, 2-0, 0-3, optionally a self-loop at 1 and an isolated node 4
template <typename G>
G MakeRoundTripGraph(bool labeled, bool selfLoop) {
    G g;
    g.SetName("round_trip");
    std::vector<std::vector<double>> nodeData;
    if constexpr (kIsDataGraph<G>) {
        g.set_node_data_names({{"weight", 0}});
        g.set_edge_data_names({{"strength", 0}});
        for (int i = 0; i < 5; ++i) {
            nodeData.push_back({static_cast<double>(10 + i)});
        }
    }
    g.AddNodes(5, labeled ? Labels{3, 1, 3, 2, 7} : Labels{}, nodeData);
    std::vector<std::pair<NodeId, NodeId>> edges{{0, 1}, {1, 2}, {2, 0}, {0, 3}};
    if (selfLoop) {
        edges.emplace_back(1, 1);
    }
    for (const auto& [u, v] : edges) {
        if constexpr (kIsDataGraph<G>) {
            g.AddEdge(u, v, std::vector<double>{static_cast<double>(u * 10 + v)}, true);
        } else {
            g.AddEdge(u, v);
        }
    }
    return g;
}

template <typename G>
void ExpectSameStructure(const G& expected, const G& actual, bool compareLabels, const std::string& what) {
    ASSERT_EQ(actual.nodes(), expected.nodes()) << what;
    EXPECT_EQ(actual.edges(), expected.edges()) << what;
    for (NodeId v = 0; v < expected.nodes(); ++v) {
        EXPECT_EQ(actual.get_neighbors(v), expected.get_neighbors(v)) << what << " node " << v;
    }
    if (compareLabels) {
        EXPECT_EQ(actual.labels(), expected.labels()) << what;
    }
}

template <typename G>
void RoundTripAllFormats(const std::string& dirName) {
    const std::string out = libgraph_test::OutDir(dirName);
    for (const bool labeled : {false, true}) {
        for (const bool selfLoop : {false, true}) {
            G g = MakeRoundTripGraph<G>(labeled, selfLoop);
            const std::string what = std::string(labeled ? "labeled" : "unlabeled") + (selfLoop ? "+loop" : "");
            const std::string name = "g_" + std::to_string(labeled) + std::to_string(selfLoop);
            for (const auto format : {GraphFormat::BGF, GraphFormat::BGFS}) {
                g.Save({.graphPath = out, .Name = name, .Format = format});
                const std::string file = out + name + (format == GraphFormat::BGF ? ".bgf" : ".bgfs");
                const G loaded(file);
                ExpectSameStructure(g, loaded, true, what + " " + file);
                if constexpr (kIsDataGraph<G>) {
                    for (NodeId v = 0; v < g.nodes(); ++v) {
                        ASSERT_FALSE(loaded.GetNodeData(v).empty()) << what;
                        EXPECT_EQ(loaded.GetNodeData(v)[0], g.GetNodeData(v)[0]) << what << " " << file;
                    }
                    EXPECT_EQ(loaded.GetEdgeData(EDGE{0, 3}), g.GetEdgeData(EDGE{0, 3})) << what << " " << file;
                    if (selfLoop) {
                        EXPECT_EQ(loaded.GetEdgeData(EDGE{1, 1}), g.GetEdgeData(EDGE{1, 1})) << what << " " << file;
                    }
                }
                const auto data = GraphData<G>(file);
                ASSERT_EQ(data.graphData.size(), 1);
                ExpectSameStructure(g, data.graphData[0], true, what + " GraphData " + file);
            }
            g.Save({.graphPath = out, .Name = name, .Format = GraphFormat::BINARY, .Labeled = true});
            const G binary(out + name + ".bin", LoadOptions{.withLabels = true});
            ExpectSameStructure(g, binary, true, what + " .bin");
            const G binaryNoLabels(out + name + ".bin");
            ExpectSameStructure(g, binaryNoLabels, false, what + " .bin without labels");
            EXPECT_TRUE(binaryNoLabels.labels().empty());
            if (!selfLoop) {
                // .edges keeps the structure only (node ids are compacted, so no isolated nodes here)
                g.Save({.graphPath = out, .Name = name, .Format = GraphFormat::EDGES});
                const G edges(out + name + ".edges");
                EXPECT_EQ(edges.edges(), g.edges()) << what << " .edges";
            }
        }
    }
}
}

TEST(IORoundTrip, GraphStruct) { RoundTripAllFormats<GraphStruct>("IORoundTrip_GraphStruct"); }
TEST(IORoundTrip, DGraphStruct) { RoundTripAllFormats<DGraphStruct>("IORoundTrip_DGraphStruct"); }
TEST(IORoundTrip, UDataGraph) { RoundTripAllFormats<UDataGraph>("IORoundTrip_UDataGraph"); }
TEST(IORoundTrip, DDataGraph) { RoundTripAllFormats<DDataGraph>("IORoundTrip_DDataGraph"); }

TEST(IOBgf, MultiGraphFileReadsTheRequestedGraph) {
    const std::string out = libgraph_test::OutDir("IOBgf_Multi");
    GraphData<GraphStruct> data;
    data.add(SimplePatterns::Path(4));
    data.add(SimplePatterns::Circle(6));
    data.add(SimplePatterns::FullyConnected(3));
    data.Save({.graphPath = out, .Name = "three", .Format = GraphFormat::BGF});
    for (int id = 0; id < 3; ++id) {
        GraphStruct g;
        LoadSave::ReadBGFGraph(out + "three.bgf", ".bgf", g, id);
        // graph 1 used to be read with graph 0's edge count and ended with edges() == 0
        EXPECT_EQ(g.nodes(), data.graphData[id].nodes()) << id;
        EXPECT_EQ(g.edges(), data.graphData[id].edges()) << id;
        EXPECT_TRUE(g == data.graphData[id]) << id;
    }
    const GraphData<GraphStruct> all(out + "three.bgf");
    EXPECT_EQ(all.size(), 3);
    EXPECT_TRUE(GraphStruct(out + "three.bgf") == data.graphData[0]); // the path constructor reads graph 0
}

TEST(IOBgf, MalformedFilesThrowInsteadOfCrashing) {
    const std::string out = libgraph_test::OutDir("IOBgf_Malformed");
    GraphStruct g = SimplePatterns::Circle(4);
    g.Save({.graphPath = out, .Name = "ok", .Format = GraphFormat::BGF});
    std::ifstream in(out + "ok.bgf", std::ios::binary);
    const std::string bytes((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    auto write = [&out](const std::string& name, const std::string& content) {
        std::ofstream file(out + name, std::ios::binary);
        file << content;
        return out + name;
    };
    // truncated at every length
    for (std::size_t length = 0; length < bytes.size(); length += 3) {
        const std::string file = write("trunc.bgf", bytes.substr(0, length));
        EXPECT_THROW(GraphStruct{file}, std::runtime_error) << "length " << length;
    }
    // an edge pointing outside the graph
    std::string corrupt = bytes;
    corrupt[corrupt.size() - 8] = static_cast<char>(100);
    EXPECT_THROW(GraphStruct{write("corrupt.bgf", corrupt)}, std::runtime_error);
    // a huge name length
    std::string huge = bytes;
    huge[8] = static_cast<char>(0xff);
    huge[9] = static_cast<char>(0xff);
    huge[10] = static_cast<char>(0xff);
    EXPECT_THROW(GraphStruct{write("huge.bgf", huge)}, std::runtime_error);
}

TEST(IOWriters, LabeledFlagWithoutLabelsDoesNotAdvertiseLabels) {
    const std::string out = libgraph_test::OutDir("IOWriters_Labeled");
    GraphStruct g = SimplePatterns::Path(2);
    // Labeled = true on an unlabeled graph used to advertise a label feature and read labels()[j] out of bounds
    g.Save({.graphPath = out, .Name = "p", .Format = GraphFormat::BGF, .Labeled = true});
    g.Save({.graphPath = out, .Name = "p", .Format = GraphFormat::BINARY, .Labeled = true});
    const GraphStruct bgf(out + "p.bgf");
    EXPECT_TRUE(bgf.labels().empty());
    const GraphStruct bin(out + "p.bin", LoadOptions{.withLabels = true});
    EXPECT_TRUE(bin.labels().empty());
    EXPECT_EQ(bin.edges(), 2);
}

TEST(IOWriters, PeregrineOutput) {
    const std::string out = libgraph_test::OutDir("IOWriters_Peregrine");
    GraphStruct g("p", 3, {12, 3, 4});
    g.AddEdge(0, 1);
    g.AddEdge(1, 2);
    g.Save({.graphPath = out, .Name = "small", .Format = GraphFormat::PEREGRINE_SMALL});
    std::ifstream small(out + "small.peregrine");
    const std::string small_text((std::istreambuf_iterator<char>(small)), std::istreambuf_iterator<char>());
    EXPECT_EQ(small_text, "0 12 1 3\n1 3 2 4");
    g.Save({.graphPath = out, .Name = "data", .Format = GraphFormat::PEREGRINE_DATA});
    std::ifstream labels(out + "data.peregrine_label"); // used to be written next to graphPath + _name, without separator
    const std::string label_text((std::istreambuf_iterator<char>(labels)), std::istreambuf_iterator<char>());
    EXPECT_EQ(label_text, "0 12\n1 3\n2 4\n");
    GraphStruct unlabeled = SimplePatterns::Path(2);
    unlabeled.Save({.graphPath = out, .Name = "plain", .Format = GraphFormat::PEREGRINE_SMALL});
    std::ifstream plain(out + "plain.peregrine");
    const std::string plain_text((std::istreambuf_iterator<char>(plain)), std::istreambuf_iterator<char>());
    EXPECT_EQ(plain_text, "0 1\n1 2"); // used to contain blank lines
    EXPECT_THROW(g.Save({.graphPath = out, .Name = "x", .Format = GraphFormat::DIMACS}), std::invalid_argument);
}

TEST(IOWriters, GraphFormatPrintsEveryName) {
    std::ostringstream os;
    os << GraphFormat::EDGES << "," << GraphFormat::GRAPHLIST << "," << GraphFormat::PEREGRINE_DATA;
    EXPECT_EQ(os.str(), "EDGES,GRAPHLIST,PEREGRINE_DATA"); // EDGES used to print "EDGESUNKNOWN"
}
