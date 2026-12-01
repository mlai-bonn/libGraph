// Regression tests for the library fixes of the ChoPS code review (ChoPS/paper/notes/code_errors.md: D1a, D2, D6;
// sampler bug hunt: L1-L5, L2 being the seeding).

#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iterator>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "libGraphHops.h"
#include "test_utils.h"

#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

GraphStruct Make(const std::string& name, INDEX n, const std::vector<std::pair<NodeId, NodeId>>& edges) {
    GraphStruct g(name, n);
    for (const auto& [u, v] : edges) g.AddEdge(u, v);
    return g;
}

GraphData<GraphStruct> Data(GraphStruct g) {
    GraphData<GraphStruct> data;
    data.add(std::move(g));
    return data;
}

RunParameters Iterations(std::vector<int> iterations, int threads = 2, int seed = 0) {
    RunParameters p;
    p.thread_num = threads;
    p.iteration_per_node = std::move(iterations);
    p.seed = seed;
    p.print = false;
    return p;
}

std::string ReadAll(const std::string& file) {
    std::ifstream in(file, std::ios::binary);
    return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
}

std::vector<char*> Argv(std::vector<std::string>& storage) {
    std::vector<char*> argv;
    for (auto& s : storage) argv.push_back(s.data());
    return argv;
}

/// the first values of the stream SeedStream gives for (seed, index, tag)
std::vector<UInt64> Stream(int seed, UInt64 index, std::uint32_t tag) {
    std::mt19937_64 gen;
    hops_detail::SeedStream(gen, seed, index, tag);
    std::vector<UInt64> values(8);
    for (auto& value : values) value = gen();
    return values;
}

} // namespace

// ---------------------------------------------------------------- D1a / D2: binary graphs and Peregrine export

TEST(ChoPSGraphFiles, BgfsWithSelfLoopsRoundTripsExactly) {
    // D1a: the 2023 writer counted self-loops in the header but did not write them; the reader then read past the
    // end of the file and invented an edge at vertex 0. Header and body must agree, also with self-loops.
    const std::string out = libgraph_test::OutDir("ChoPS_bgfs_loops");
    GraphStruct g = Make("loops", 5, {{0, 1}, {1, 2}, {2, 2}, {3, 3}, {0, 3}});
    ASSERT_EQ(g.edges(), 5u);
    g.Save({.graphPath = out, .Name = "loops", .Format = GraphFormat::BGFS});
    const GraphStruct loaded(out + "loops.bgfs");
    EXPECT_TRUE(loaded == g);
    EXPECT_EQ(loaded.nodes(), 5u);
    EXPECT_EQ(loaded.edges(), 5u);
    EXPECT_TRUE(loaded.IsEdge(2, 2));
    EXPECT_TRUE(loaded.IsEdge(3, 3));
    EXPECT_EQ(loaded.degree(0), 2u);
    EXPECT_EQ(loaded.degree(4), 0u); // isolated nodes are kept
}

TEST(ChoPSGraphFiles, TruncatedBgfsThrows) {
    // D1a: a short read must throw instead of adding an edge from an uninitialised value
    const std::string out = libgraph_test::OutDir("ChoPS_bgfs_truncated");
    GraphStruct g = Make("loops", 4, {{0, 1}, {1, 2}, {2, 2}, {3, 3}, {0, 3}});
    g.Save({.graphPath = out, .Name = "loops", .Format = GraphFormat::BGFS});
    const std::string bytes = ReadAll(out + "loops.bgfs");
    for (const std::size_t missing : {std::size_t{1}, std::size_t{4}, std::size_t{8}, std::size_t{16}}) {
        const std::string file = out + "short.bgfs";
        {
            std::ofstream shorter(file, std::ios::binary);
            shorter << bytes.substr(0, bytes.size() - missing);
        }
        EXPECT_THROW(GraphStruct{file}, std::runtime_error) << missing << " bytes missing";
        EXPECT_THROW(GraphData<GraphStruct>{file}, std::runtime_error) << missing << " bytes missing";
    }
}

TEST(ChoPSGraphFiles, PeregrineEdgeListEndsWithNewline) {
    // D2: Peregrine's converter drops an unterminated last line, i.e. the last edge. Self-loops are written as stored.
    const std::string out = libgraph_test::OutDir("ChoPS_peregrine");
    GraphStruct g = Make("p", 4, {{0, 1}, {1, 2}, {2, 2}, {3, 3}, {0, 3}});
    g.Save({.graphPath = out, .Name = "data", .Format = GraphFormat::PEREGRINE_DATA});
    EXPECT_EQ(ReadAll(out + "data.peregrine"), "0 1\n0 3\n1 2\n2 2\n3 3\n");
    GraphStruct empty("e", 2);
    empty.Save({.graphPath = out, .Name = "empty", .Format = GraphFormat::PEREGRINE_DATA});
    EXPECT_EQ(ReadAll(out + "empty.peregrine"), "");
}

// ---------------------------------------------------------------- D6: command-line numbers and ranges

TEST(ChoPSArguments, IntegersMustBeComplete) {
    EXPECT_EQ(ParseIntArgument("1000000000"), 1000000000);
    EXPECT_EQ(ParseIntArgument("1e9"), 1000000000); // std::stoi gave 1
    EXPECT_EQ(ParseIntArgument("-3"), -3);
    EXPECT_EQ(ParseIntArgument("2.0"), 2);
    for (const std::string bad : {"", "abc", "10x", "1.5", "1e10", "3000000000", "-3000000000", "nan", "inf", "1e400"}) {
        EXPECT_THROW(ParseIntArgument(bad), std::invalid_argument) << bad;
    }
}

TEST(ChoPSArguments, RangesAreArithmeticAndOverflowFree) {
    std::vector<std::string> storage = {"prog", "--n", "1", "..", "10000", "..", "1000"};
    auto argv = Argv(storage);
    std::vector<int> out;
    ArgumentRange(argv.data(), static_cast<int>(argv.size()), 1, out);
    EXPECT_EQ(out, (std::vector<int>{1, 1001, 2001, 3001, 4001, 5001, 6001, 7001, 8001, 9001}));
    storage = {"prog", "--n", "1000", "..", "1e4", "..", "1000"};
    argv = Argv(storage);
    ArgumentRange(argv.data(), static_cast<int>(argv.size()), 1, out);
    EXPECT_EQ(out, (std::vector<int>{1000, 2000, 3000, 4000, 5000, 6000, 7000, 8000, 9000, 10000}));
    const int top = std::numeric_limits<int>::max();
    storage = {"prog", "--n", std::to_string(top - 1), "..", std::to_string(top), "..", "5"};
    argv = Argv(storage);
    ArgumentRange(argv.data(), static_cast<int>(argv.size()), 1, out);
    EXPECT_EQ(out, (std::vector<int>{top - 1}));
    storage = {"prog", "--n", "1e9", "2e9", "--x"};
    argv = Argv(storage);
    ArgumentRange(argv.data(), static_cast<int>(argv.size()), 1, out);
    EXPECT_EQ(out, (std::vector<int>{1000000000, 2000000000}));
    storage = {"prog", "--n", "1e9x"};
    argv = Argv(storage);
    EXPECT_THROW(ArgumentRange(argv.data(), static_cast<int>(argv.size()), 1, out), std::invalid_argument);
    EXPECT_THROW(ArgumentList(argv.data(), static_cast<int>(argv.size()), 1, out), std::invalid_argument);
}

// ---------------------------------------------------------------- L2: independent random streams

TEST(ChoPSSeeding, ConsecutiveSeedsDoNotShareStreams) {
    // The old seeding gen.seed(seed + root) gave (seed s + 1, root v) the stream of (seed s, root v + 1), and RandomRun's
    // gen.seed(seed + thread) gave (s + 1, thread t) the stream of (s, thread t + 1).
    for (int s = 0; s < 10; ++s) {
        for (UInt64 v = 0; v < 20; ++v) {
            EXPECT_NE(Stream(s + 1, v, hops_detail::fast_run_stream), Stream(s, v + 1, hops_detail::fast_run_stream)) << s << " " << v;
            EXPECT_NE(Stream(s + 1, v, hops_detail::random_run_stream), Stream(s, v + 1, hops_detail::random_run_stream)) << s << " " << v;
            EXPECT_NE(Stream(s, v, hops_detail::fast_run_stream), Stream(s, v, hops_detail::random_run_stream)) << s << " " << v;
        }
    }
    EXPECT_NE(Stream(0, UInt64{1} << 32, hops_detail::fast_run_stream), Stream(0, 0, hops_detail::fast_run_stream));
    EXPECT_EQ(Stream(3, 5, hops_detail::fast_run_stream), Stream(3, 5, hops_detail::fast_run_stream));
}

TEST(ChoPSSeeding, FastRunIsReproducibleForAnyThreadCount) {
    GraphStruct g = Make("g", 8, {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 4}, {2, 5}, {3, 4}, {3, 6}, {4, 5}, {4, 7}, {5, 6}, {6, 7}, {2, 7}, {1, 6}});
    Hops hops(Data(g));
    GraphStruct square = Make("square", 4, {{0, 1}, {1, 2}, {2, 3}, {3, 0}});
    hops.Run(0, square, Iterations({50}, 1, 7));
    const long double one = hops.hopsEvaluation.hopsEstimation;
    hops.Run(0, square, Iterations({50}, 3, 7));
    EXPECT_NEAR(hops.hopsEvaluation.hopsEstimation, one, 1e-9 * one);
    hops.Run(0, square, Iterations({50}, 1, 8));
    EXPECT_NE(hops.hopsEvaluation.hopsEstimation, one); // another seed, another stream
}

// ---------------------------------------------------------------- L1: user spanning trees

TEST(ChoPSSpanningTree, MisorientedTreeThrows) {
    Hops hops(Data(Make("P6", 6, {{0, 1}, {1, 2}, {2, 3}, {3, 4}, {4, 5}})));
    GraphStruct p4 = Make("P4", 4, {{0, 1}, {1, 2}, {2, 3}});
    RunParameters p = Iterations({20000});
    DGraphStruct wrong("tree", 4, Labels{});
    wrong.AddEdge(0, 1);
    wrong.AddEdge(2, 1);
    wrong.AddEdge(2, 3);
    p.spanningTree = wrong;
    EXPECT_THROW(hops.Run(0, p4, p), std::invalid_argument); // it estimated 7.97 instead of 6
    GraphStruct c4 = Make("C4", 4, {{0, 1}, {1, 2}, {2, 3}, {3, 0}});
    EXPECT_THROW(hops.Run(0, c4, p), std::invalid_argument);
    DGraphStruct right("tree", 4, Labels{});
    right.AddEdge(1, 0);
    right.AddEdge(1, 2);
    right.AddEdge(2, 3);
    p.spanningTree = right;
    hops.Run(0, p4, p);
    EXPECT_NEAR(hops.hopsEvaluation.hopsEstimation, 6.0, 0.3); // 6 embeddings of P4 in P6
}

// ---------------------------------------------------------------- L3: histogram keys above 2^64

TEST(ChoPSHistogram, HugeSampleValuesAreClamped) {
    const NodeId leaves = 100000;
    GraphStruct star("star", leaves + 1);
    for (NodeId i = 1; i <= leaves; ++i) star.AddEdge(0, i, CheckExistence(false));
    Hops hops(Data(std::move(star)));
    GraphStruct star5 = Make("star5", 6, {{0, 1}, {0, 2}, {0, 3}, {0, 4}, {0, 5}});
    RunParameters p = Iterations({3}, 1);
    p.single_number = false;
    hops.Run(0, star5, p);
    // every sample is 1e5 * (1e5 - 1) * ... * (1e5 - 4) ~ 1e25 > 2^64 (the cast to size_t was undefined, it gave key 0)
    ASSERT_EQ(hops.hopsEvaluation.estimationMap.size(), 1u);
    EXPECT_EQ(hops.hopsEvaluation.estimationMap.begin()->first, std::numeric_limits<size_t>::max());
    EXPECT_EQ(hops.hopsEvaluation.estimationMap.begin()->second, 3u);
    const long double exact = 100000.0L * 99999.0L * 99998.0L * 99997.0L * 99996.0L;
    EXPECT_NEAR(hops.hopsEvaluation.hopsEstimation / exact, 1.0L, 1e-6);
}

// ---------------------------------------------------------------- L4: reported thread count

#ifdef _OPENMP
TEST(ChoPSThreads, ReportedThreadCountIsTheTeamThatRan) {
    Hops hops(Data(Make("C6", 6, {{0, 1}, {1, 2}, {2, 3}, {3, 4}, {4, 5}, {5, 0}})));
    GraphStruct p3 = Make("P3", 3, {{0, 1}, {1, 2}});
    RunParameters timed = Iterations({1}, 4);
    timed.runtime = {0.01};
    const int levels = omp_get_max_active_levels();
    omp_set_max_active_levels(1);
    int fast = -1;
    int random = -1;
    int fast_parameters = -1;
#pragma omp parallel num_threads(2) default(none) shared(hops, p3, timed, fast, random, fast_parameters)
    {
#pragma omp single
        {
            // nested parallelism is off: the regions of Run get one thread although 4 are requested
            hops.Run(0, p3, Iterations({10}, 4));
            fast = hops.hopsEvaluation.threads;
            fast_parameters = hops.hopsEvaluation.parameters.thread_num;
            hops.Run(0, p3, timed);
            random = hops.hopsEvaluation.threads;
        }
    }
    omp_set_max_active_levels(levels);
    EXPECT_EQ(fast, 1);
    EXPECT_EQ(fast_parameters, 1);
    EXPECT_EQ(random, 1);
    hops.Run(0, p3, Iterations({10}, 3));
    EXPECT_EQ(hops.hopsEvaluation.threads, std::min(3, omp_get_thread_limit()));
}
#endif

// ---------------------------------------------------------------- L5: snapshot iterations

TEST(ChoPSSnapshots, IterationsAreTheSamplesThatRan) {
    Hops hops(Data(Make("K4", 4, {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}})));
    GraphStruct triangle = Make("triangle", 3, {{0, 1}, {1, 2}, {0, 2}});
    RunParameters estimation = Iterations({10, 20}, 2);
    hops.Run(0, triangle, estimation);
    EXPECT_EQ(hops.hopsEvaluation.snapshotIterations, (std::vector<UInt64>{40, 80})); // 4 root images
    RunParameters ged = Iterations({10, 100, 1000}, 1);
    ged.hops_type = HOPS_TYPE::GRAPH_EDIT_DISTANCE;
    hops.Run(0, triangle, ged);
    EXPECT_EQ(hops.hopsEvaluation.hopsEstimation, 0);
    // the exact match stops the run early; it used to report 1000 x 4 samples for the last snapshot
    ASSERT_EQ(hops.hopsEvaluation.snapshotIterations.size(), 3u);
    EXPECT_EQ(hops.hopsEvaluation.snapshotIterations.back(), hops.hopsEvaluation.hopsIterations);
    EXPECT_LT(hops.hopsEvaluation.hopsIterations, 4000u);
}
