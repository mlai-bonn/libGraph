// Regression tests for the Phase 2 fixes of PLAN.md: API signatures (P-09), directed graphs (P-22) and
// the save/load round trips (P-18 ... P-24, P-55).

#include <algorithm>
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
    EXPECT_EQ(small_text, "0 12 1 3\n1 3 2 4\n"); // ChoPS-D2: every line ends with a newline
    g.Save({.graphPath = out, .Name = "data", .Format = GraphFormat::PEREGRINE_DATA});
    std::ifstream labels(out + "data.peregrine_label"); // used to be written next to graphPath + _name, without separator
    const std::string label_text((std::istreambuf_iterator<char>(labels)), std::istreambuf_iterator<char>());
    EXPECT_EQ(label_text, "0 12\n1 3\n2 4\n");
    GraphStruct unlabeled = SimplePatterns::Path(2);
    unlabeled.Save({.graphPath = out, .Name = "plain", .Format = GraphFormat::PEREGRINE_SMALL});
    std::ifstream plain(out + "plain.peregrine");
    const std::string plain_text((std::istreambuf_iterator<char>(plain)), std::istreambuf_iterator<char>());
    EXPECT_EQ(plain_text, "0 1\n1 2\n"); // used to contain blank lines (and, ChoPS-D2, no final newline)
    EXPECT_THROW(g.Save({.graphPath = out, .Name = "x", .Format = GraphFormat::DIMACS}), std::invalid_argument);
}

TEST(IOWriters, GraphFormatPrintsEveryName) {
    std::ostringstream os;
    os << GraphFormat::EDGES << "," << GraphFormat::GRAPHLIST << "," << GraphFormat::PEREGRINE_DATA;
    EXPECT_EQ(os.str(), "EDGES,GRAPHLIST,PEREGRINE_DATA"); // EDGES used to print "EDGESUNKNOWN"
}

// ---------------------------------------------------------------- P-19: text loaders

namespace {
std::string WriteFile(const std::string& dir, const std::string& name, const std::string& content) {
    std::ofstream file(dir + name);
    file << content;
    return dir + name;
}
}

TEST(IOText, EdgesWithCommentsBlankLinesAndHeaderCount) {
    const std::string out = libgraph_test::OutDir("IOText_Edges");
    // blank lines used to repeat the previous edge, '%' and '#comment' lines threw, isolated nodes were lost
    const std::string file = WriteFile(out, "g.edges", "% konect header\n#comment\n6\n0 1\n\n\n1 2\n  \n2 0\nc note\n1 0\n");
    const GraphStruct g(file);
    EXPECT_EQ(g.nodes(), 6);
    EXPECT_EQ(g.edges(), 3);
    EXPECT_EQ(g.degree(5), 0);
    EXPECT_TRUE(g.IsEdge(0, 2));
}

TEST(IOText, IdsAreCompactedAndLabelsKeyedById) {
    const std::string out = libgraph_test::OutDir("IOText_Labels");
    const std::string file = WriteFile(out, "g.edges", "10 30\n30 20\n");
    const std::string labelFile = WriteFile(out, "g.labels", "30 3\n10 1\n20 2\n");
    const GraphStruct g(file, LoadOptions{.withLabels = true, .labelPath = labelFile});
    ASSERT_EQ(g.nodes(), 3);
    EXPECT_EQ(g.labels(), Labels({1, 2, 3})); // used to be assigned in file order
    EXPECT_EQ(g.IdsToOriginalIds.at(2), 30);  // new id -> original id
    EXPECT_TRUE(g.IsEdge(0, 2));
    const std::string shortLabels = WriteFile(out, "short.labels", "30 3\n10 1\n");
    EXPECT_THROW(GraphStruct(file, LoadOptions{.withLabels = true, .labelPath = shortLabels}), std::runtime_error);
    const std::string unknown = WriteFile(out, "unknown.labels", "30 3\n10 1\n99 2\n");
    EXPECT_THROW(GraphStruct(file, LoadOptions{.withLabels = true, .labelPath = unknown}), std::runtime_error);
    // write_graph_nodes prints original ids (used to print 0 for ids loaded by the base class)
    GraphStruct copy = g;
    copy.write_graph_nodes(out, "nodes", Nodes{0, 2});
    std::ifstream nodes(out + "nodes.nodes");
    const std::string text((std::istreambuf_iterator<char>(nodes)), std::istreambuf_iterator<char>());
    EXPECT_EQ(text, "10 30");
}

TEST(IOText, RelabelingFalseKeepsIds) {
    const std::string out = libgraph_test::OutDir("IOText_NoRelabel");
    const std::string file = WriteFile(out, "g.edges", "1 3\n3 2\n");
    const GraphStruct kept(file, LoadOptions{.relabeling = false});
    EXPECT_EQ(kept.nodes(), 4);
    EXPECT_TRUE(kept.IsEdge(1, 3));
    const GraphStruct compacted(file);
    EXPECT_EQ(compacted.nodes(), 3);
    EXPECT_TRUE(compacted.IsEdge(0, 2));
}

TEST(IOText, DimacsCommentsAndOneBasedIds) {
    const std::string out = libgraph_test::OutDir("IOText_Dimacs");
    // a "c comment" line used to reach std::stoull and terminate the program
    const std::string file = WriteFile(out, "g.dimacs", "c a comment\np edge 4 2\ne 1 2\ne 2 3\n");
    const GraphStruct g(file, LoadOptions{.format = "dimacs"});
    EXPECT_EQ(g.nodes(), 4);
    EXPECT_EQ(g.edges(), 2);
    EXPECT_TRUE(g.IsEdge(0, 1));
    EXPECT_TRUE(g.IsEdge(1, 2));
}

TEST(IOText, MalformedLinesThrow) {
    const std::string out = libgraph_test::OutDir("IOText_Malformed");
    EXPECT_THROW(GraphStruct(WriteFile(out, "a.edges", "0 1\nx 2\n")), std::runtime_error);
    EXPECT_THROW(GraphStruct(WriteFile(out, "b.edges", "0 -1\n")), std::runtime_error);
    EXPECT_THROW(GraphStruct(out + "missing.edges"), std::runtime_error);
    EXPECT_THROW(GraphStruct(WriteFile(out, "c.unknown", "0 1\n")), std::invalid_argument);
}

TEST(IOText, DataGraphFeaturesAreParsedAsDoubles) {
    const std::string out = libgraph_test::OutDir("IOText_Data");
    const std::string edges = WriteFile(out, "g.edges", "# a b weight sign\n0 1 0.75 -1\n1 2 2.5 1\n");
    const std::string data = WriteFile(out, "g.data", "# id label size\n0 4 1.5\n1 5 2\n2 4 -3\n");
    const UDataGraph g(edges, LoadOptions{.withLabels = true, .labelPath = data});
    // "0.75" used to become 0 and "-1" 18446744073709551615 (stoull)
    EXPECT_EQ(g.GetEdgeData(EDGE{1, 0}), std::vector<double>({0.75, -1.0}));
    EXPECT_EQ(g.GetEdgeData(EDGE{0, 1}, "sign"), -1.0);
    EXPECT_EQ(g.GetNodeData(2), std::vector<double>({4.0, -3.0}));
    EXPECT_EQ(g.labels(), Labels({4, 5, 4}));
    const DDataGraph d(edges, LoadOptions{.withLabels = true, .labelPath = data});
    EXPECT_EQ(d.GetEdgeData(EDGE{1, 2}), std::vector<double>({2.5, 1.0}));
    EXPECT_FALSE(d.IsEdge(1, 0));
    EXPECT_EQ(d.GetNodeData(0, "size"), 1.5);
}

TEST(IOText, BulkLoadOfAHubKeepsRowsSorted) {
    const std::string out = libgraph_test::OutDir("IOText_Hub");
    std::string content;
    // a hub with 20000 leaves in descending order (quadratic with sorted insertion)
    for (int leaf = 20000; leaf >= 1; --leaf) {
        content += "0 " + std::to_string(leaf) + "\n";
    }
    content += "5 0\n"; // duplicate in the other direction
    const GraphStruct g(WriteFile(out, "hub.edges", content));
    EXPECT_EQ(g.edges(), 20000);
    EXPECT_EQ(g.degree(0), 20000);
    EXPECT_TRUE(std::is_sorted(g.get_neighbors(0).begin(), g.get_neighbors(0).end()));
    EXPECT_EQ(g.maxDegree, 20000);
}

// ---------------------------------------------------------------- P-23 / P-24 / P-55: GraphData loading

TEST(IOGraphData, GraphListStateMachine) {
    const std::string out = libgraph_test::OutDir("IOGraphData_GraphList");
    // blank lines between and after graphs used to drop or misparse graphs
    const std::string file = WriteFile(out, "list.txt", "2\n3\n1 2 1\n0 1 5\n1 2 6\n\n2\n\n4 4\n0 1 7\n\n\n");
    std::vector<UDataGraph> graphs;
    GraphData<UDataGraph> data;
    data.LoadGRAPHLIST(graphs, file, "list");
    ASSERT_EQ(graphs.size(), 2);
    EXPECT_EQ(graphs[0].nodes(), 3);
    EXPECT_EQ(graphs[0].edges(), 2);
    EXPECT_EQ(graphs[0].labels(), Labels({1, 2, 1}));
    EXPECT_EQ(graphs[0].GetEdgeData(EDGE{2, 1}), std::vector<double>({6.0})); // edge labels are edge data
    EXPECT_EQ(graphs[1].edges(), 1);
    EXPECT_EQ(graphs[1].GetNodeData(0), std::vector<double>({4.0}));
    std::vector<GraphStruct> plain;
    GraphData<GraphStruct> plain_data;
    plain_data.LoadGRAPHLIST(plain, file, "list");
    EXPECT_EQ(plain[0].edges(), 2); // label 0 used to disable the duplicate check, labels were lost
    std::vector<UDataGraph> broken;
    EXPECT_THROW(data.LoadGRAPHLIST(broken, WriteFile(out, "short.txt", "1\n2\n0 0\n0 1\n"), "x"), std::runtime_error);
}

TEST(IOGraphData, DirectoryWithMatchingFilesLoadsEachOnce) {
    const std::string out = libgraph_test::OutDir("IOGraphData_Directory");
    WriteFile(out, "foo_a.edges", "0 1\n");
    WriteFile(out, "foo_b.edges", "0 1\n1 2\n");
    WriteFile(out, "FOO_c.edges", "0 1\n1 2\n2 3\n");
    WriteFile(out, "bar.edges", "0 1\n");
    WriteFile(out, "notes.md", "not a graph");
    // used to yield 9 graphs (the directory was reloaded once per matching file)
    const GraphData<GraphStruct> data(out, "", "foo", ".edges");
    ASSERT_EQ(data.size(), 3);
    const GraphData<GraphStruct> all(out);
    EXPECT_EQ(all.size(), 4); // only graph files, no exception for notes.md
}

TEST(IOGraphData, LabelsArePairedByStem) {
    const std::string out = libgraph_test::OutDir("IOGraphData_Labels");
    const std::string graphs = out + "graphs/";
    const std::string labels = out + "labels/";
    std::filesystem::create_directories(graphs);
    std::filesystem::create_directories(labels);
    WriteFile(graphs, "a.edges", "0 1\n");
    WriteFile(graphs, "b.edges", "0 1\n1 2\n");
    WriteFile(labels, "a.labels", "0 5\n1 6\n");
    WriteFile(labels, "b.labels", "0 7\n1 8\n2 9\n");
    const GraphData<GraphStruct> data(graphs, labels);
    ASSERT_EQ(data.size(), 2);
    EXPECT_EQ(data.graphData[0].labels(), Labels({5, 6}));
    EXPECT_EQ(data.graphData[1].labels(), Labels({7, 8, 9}));
    // one label file for several graphs used to be applied to all of them
    EXPECT_THROW(GraphData<GraphStruct>(graphs, labels + "a.labels"), std::invalid_argument);
}

TEST(IOGraphData, SingleNonBgfFile) {
    const std::string out = libgraph_test::OutDir("IOGraphData_Single");
    // used to throw "Not a directory" (A-M1), which broke convert_graphs on its default input
    const GraphData<GraphStruct> data(WriteFile(out, "one.edges", "0 1\n1 2\n"));
    ASSERT_EQ(data.size(), 1);
    EXPECT_EQ(data.graphData[0].edges(), 2);
}

TEST(IOGraphData, SaveNeverOverwritesTheInput) {
    const std::string out = libgraph_test::OutDir("IOGraphData_Save");
    GraphData<GraphStruct> data;
    data.add(SimplePatterns::Circle(3));
    data.Save({.graphPath = out, .Name = "MUTAG", .Format = GraphFormat::BGFS});
    GraphData<GraphStruct> loaded(out + "MUTAG.bgfs");
    ASSERT_EQ(loaded.size(), 1);
    // the default Save() used to write MUTAG.bgfs again (the extension of the input path was stripped)
    loaded.Save();
    EXPECT_TRUE(std::filesystem::exists(out + "GraphData.bgfs"));
    EXPECT_THROW(loaded.Save({.Name = "MUTAG"}), std::runtime_error);
    // a dotted directory is kept (results/v1.2/X used to become results/v1)
    const std::string dotted = out + "v1.2/";
    std::filesystem::create_directories(dotted);
    data.Save({.graphPath = dotted, .Name = "X", .Format = GraphFormat::BGF});
    EXPECT_TRUE(std::filesystem::exists(dotted + "X.bgf"));
}
