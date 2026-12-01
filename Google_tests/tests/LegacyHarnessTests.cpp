// Ports of the self-contained checks of the old manual harness executables/test (PLAN.md P-05).
// The harness compared save/load round trips with `x = x || ...` (which masked every earlier failure)
// and rewrote the git-tracked files in executables/test/TestData. Here every comparison is its own
// assertion and the data files are copied to a temporary directory first.
// The remaining harness functions need external data sets or APIs that no longer exist; they stay in
// executables/test (not built, see executables/test/CMakeLists.txt).

#include <filesystem>
#include <string>

#include <gtest/gtest.h>

#include "libGraph.h"
#include "test_utils.h"

namespace {
// copies executables/test/TestData into a fresh temporary directory and returns it (with '/')
std::string CopyHarnessTestData(const std::string& name) {
    const std::string out = libgraph_test::OutDir(name);
    const std::filesystem::path src = std::filesystem::path(LIBGRAPH_SOURCE_DIR) / "executables" / "test" / "TestData";
    for (const auto& entry : std::filesystem::directory_iterator(src)) {
        std::filesystem::copy_file(entry.path(), std::filesystem::path(out) / entry.path().filename(),
                                   std::filesystem::copy_options::overwrite_existing);
    }
    return out;
}
}

TEST(LegacyHarness, DDataGraphRoundTrip) {
    const std::string dir = CopyHarnessTestData("LegacyHarness_DDataGraphRoundTrip");
    DDataGraph dataGraph = DDataGraph(dir + "DGraph.edges", LoadOptions{.withLabels = true, .labelPath = dir + "DGraph.data"});
    // the harness saved with the default format (.bgfs) but reloaded the tracked DGraph.bgf
    for (const auto format : {GraphFormat::BGF, GraphFormat::BGFS}) {
        dataGraph.Save({dir, "DGraph_out", format});
        const DDataGraph loadGraph = DDataGraph(dir + (format == GraphFormat::BGF ? "DGraph_out.bgf" : "DGraph_out.bgfs"));
        EXPECT_TRUE(dataGraph == loadGraph) << format;
        const auto graphData = GraphData<DDataGraph>(dir + (format == GraphFormat::BGF ? "DGraph_out.bgf" : "DGraph_out.bgfs"));
        ASSERT_EQ(graphData.graphData.size(), 1);
        EXPECT_TRUE(dataGraph == graphData.graphData[0]) << format;
    }
}

TEST(LegacyHarness, DGraphStructBgfBgfsRoundTrip) {
    const std::string dir = CopyHarnessTestData("LegacyHarness_DGraphStructRoundTrip");
    DGraphStruct dgraphStruct = DGraphStruct(dir + "DGraph.bgf");
    // the harness also compared with GraphData<DGraphStruct>(...), which does not compile until P-09

    dgraphStruct.Save({dir, "DGraph_out", GraphFormat::BGF});
    dgraphStruct.Save({dir, "DGraph_out", GraphFormat::BGFS});
    const DGraphStruct dbgf = DGraphStruct(dir + "DGraph_out.bgf");
    const DGraphStruct dbgfs = DGraphStruct(dir + "DGraph_out.bgfs");
    EXPECT_TRUE(dgraphStruct == dbgf);
    EXPECT_TRUE(dbgf == dbgfs);
}

TEST(LegacyHarness, GraphStructBgfBgfsRoundTrip) {
    const std::string dir = CopyHarnessTestData("LegacyHarness_GraphStructRoundTrip");
    GraphStruct graphStruct = GraphStruct(dir + "DGraph.bgf");
    graphStruct.Save({dir, "Graph_out", GraphFormat::BGF});
    graphStruct.Save({dir, "Graph_out", GraphFormat::BGFS});
    const GraphStruct bgf = GraphStruct(dir + "Graph_out.bgf");
    const GraphStruct bgfs = GraphStruct(dir + "Graph_out.bgfs");
    EXPECT_TRUE(graphStruct == bgf);
    EXPECT_TRUE(bgf == bgfs);
}
