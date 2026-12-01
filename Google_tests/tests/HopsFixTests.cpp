// Regression tests for the Hops fixes of PLAN.md Phase 5 (P-46, P-47, P-48; P-12 and R-02 on the Hops side).

#include <cmath>
#include <filesystem>
#include <functional>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "libGraphHops.h"
#include "test_utils.h"

namespace {

GraphStruct Complete(INDEX n, const Labels& labels = {}) {
    GraphStruct g("K" + std::to_string(n), n, labels);
    for (NodeId i = 0; i < n; ++i)
        for (NodeId j = i + 1; j < n; ++j) g.AddEdge(i, j);
    return g;
}

GraphStruct Pattern(const std::string& name, INDEX n, const std::vector<std::pair<NodeId, NodeId>>& edges,
                    const Labels& labels = {}) {
    GraphStruct g(name, n, labels);
    for (const auto& [u, v] : edges) g.AddEdge(u, v);
    return g;
}

/// number of injective maps V(P) -> V(G) that map edges to edges (and labels to equal labels if labelled)
UInt64 BruteForceEmbeddings(const GraphStruct& graph, const GraphStruct& pattern, bool labelled) {
    const INDEX k = pattern.nodes();
    std::vector<NodeId> image(k);
    std::vector<bool> used(graph.nodes(), false);
    UInt64 count = 0;
    std::function<void(INDEX)> extend = [&](INDEX i) {
        if (i == k) {
            ++count;
            return;
        }
        for (NodeId v = 0; v < graph.nodes(); ++v) {
            if (used[v] || (labelled && graph.label(v) != pattern.label(i))) continue;
            bool ok = true;
            for (NodeId j = 0; j < i && ok; ++j) {
                if (pattern.IsEdge(i, j) && !graph.IsEdge(v, image[j])) ok = false;
            }
            if (!ok) continue;
            used[v] = true;
            image[i] = v;
            extend(i + 1);
            used[v] = false;
        }
    };
    extend(0);
    return count;
}

RunParameters Iterations(std::vector<int> iterations, LABEL_TYPE label_type = LABEL_TYPE::UNLABELED, int threads = 2) {
    RunParameters p;
    p.labelType = label_type;
    p.thread_num = threads;
    p.iteration_per_node = std::move(iterations);
    p.print = false;
    return p;
}

GraphData<GraphStruct> Data(GraphStruct g) {
    GraphData<GraphStruct> data;
    data.add(std::move(g));
    return data;
}

} // namespace

// ---------------------------------------------------------------- P-46 / P-12: estimates

TEST(HopsEstimate, UnlabeledCountsMatchBruteForce) {
    GraphStruct k5 = Complete(5);
    k5.RemoveEdge(0, 1); // not every sample is the same
    Hops hops(Data(k5));
    std::vector<GraphStruct> patterns = {
        Pattern("edge", 2, {{0, 1}}),
        Pattern("triangle", 3, {{0, 1}, {1, 2}, {0, 2}}),
        Pattern("path3", 3, {{0, 1}, {1, 2}}),
        Pattern("square", 4, {{0, 1}, {1, 2}, {2, 3}, {3, 0}}),
    };
    for (auto& pattern : patterns) {
        const double expected = BruteForceEmbeddings(k5, pattern, false);
        hops.Run(0, pattern, Iterations({3000}));
        EXPECT_NEAR(hops.hopsEvaluation.hopsEstimation, expected, 0.05 * expected) << pattern.GetName();
    }
}

TEST(HopsEstimate, LabeledSparseWithNonContiguousLabels) {
    // C5-11: labelled Hops read out of bounds; the sparse storage is indexed by the MAPPED label, so the
    // labels {5, 7} must be translated (they used to be used as indices directly)
    GraphStruct k4 = Complete(4, {5, 7, 5, 7});
    ASSERT_EQ(k4.labelType, LABEL_TYPE::LABELED_SPARSE);
    Hops hops(Data(k4));
    std::vector<GraphStruct> patterns = {
        Pattern("edge57", 2, {{0, 1}}, {5, 7}),
        Pattern("edge55", 2, {{0, 1}}, {5, 5}),
        Pattern("triangle575", 3, {{0, 1}, {1, 2}, {0, 2}}, {5, 7, 5}),
        Pattern("path757", 3, {{0, 1}, {1, 2}}, {7, 5, 7}),
    };
    for (auto& pattern : patterns) {
        const double expected = BruteForceEmbeddings(k4, pattern, true);
        ASSERT_GT(expected, 0);
        hops.Run(0, pattern, Iterations({2000}, LABEL_TYPE::LABELED_SPARSE));
        EXPECT_EQ(hops.hopsEvaluation.parameters.labelType, LABEL_TYPE::LABELED_SPARSE);
        EXPECT_NEAR(hops.hopsEvaluation.hopsEstimation, expected, 0.05 * expected) << pattern.GetName();
    }
}

TEST(HopsEstimate, LabeledDenseGraph) {
    // >= 10 labels: LABELED_DENSE (degreeByLabel only covers the sparse storage)
    Labels labels;
    for (Label l = 0; l < 12; ++l) labels.push_back(100 + l % 6);
    GraphStruct k12 = Complete(12, labels);
    ASSERT_EQ(k12.GetNumLabels(), 6u); // 6 labels: sparse
    Labels many;
    for (Label l = 0; l < 12; ++l) many.push_back(3 * l + 1);
    GraphStruct dense = Complete(12, many);
    ASSERT_EQ(dense.labelType, LABEL_TYPE::LABELED_DENSE);
    Hops hops(Data(dense));
    GraphStruct triangle = Pattern("triangle", 3, {{0, 1}, {1, 2}, {0, 2}}, {4, 7, 10});
    // the run asks for LABELED_SPARSE; the graph's own storage type is used (it used to fall back to UNLABELED)
    hops.Run(0, triangle, Iterations({200}, LABEL_TYPE::LABELED_SPARSE));
    EXPECT_EQ(hops.hopsEvaluation.parameters.labelType, LABEL_TYPE::LABELED_DENSE);
    EXPECT_NEAR(hops.hopsEvaluation.hopsEstimation, 1.0, 1e-6);
    Hops sparse_hops(Data(k12));
    GraphStruct edge = Pattern("edge", 2, {{0, 1}}, {100, 101});
    hops.Run(0, edge, Iterations({200}, LABEL_TYPE::LABELED_DENSE));
    EXPECT_NEAR(hops.hopsEvaluation.hopsEstimation, 0.0, 1e-9); // no node has label 100 in `dense`
    sparse_hops.Run(0, edge, Iterations({500}, LABEL_TYPE::LABELED_SPARSE));
    const double expected = BruteForceEmbeddings(k12, edge, true);
    EXPECT_NEAR(sparse_hops.hopsEvaluation.hopsEstimation, expected, 0.05 * expected);
}

TEST(HopsEstimate, LabelMissingInGraphGivesZero) {
    GraphStruct k4 = Complete(4, {5, 7, 5, 7});
    Hops hops(Data(k4));
    GraphStruct edge = Pattern("edge59", 2, {{0, 1}}, {5, 9});
    hops.Run(0, edge, Iterations({100}, LABEL_TYPE::LABELED_SPARSE));
    EXPECT_EQ(hops.hopsEvaluation.hopsEstimation, 0);
    GraphStruct root_missing = Pattern("edge95", 2, {{0, 1}}, {9, 9});
    hops.Run(0, root_missing, Iterations({100}, LABEL_TYPE::LABELED_SPARSE));
    EXPECT_EQ(hops.hopsEvaluation.hopsEstimation, 0);
}

TEST(HopsEstimate, DeterministicEstimatorHasVarianceZero) {
    // C5-17: "HopsVariance" was the second moment (576 for a triangle in K4)
    Hops hops(Data(Complete(4)));
    GraphStruct triangle = Pattern("triangle", 3, {{0, 1}, {1, 2}, {0, 2}});
    for (bool single : {true, false}) {
        RunParameters p = Iterations({50});
        p.single_number = single;
        hops.Run(0, triangle, p);
        EXPECT_NEAR(hops.hopsEvaluation.hopsEstimation, 24.0, 1e-6);
        EXPECT_NEAR(hops.hopsEvaluation.hopsStd, 0.0, 1e-6) << "single_number " << single;
    }
    // a non-deterministic estimator has a positive variance
    GraphStruct k5 = Complete(5);
    k5.RemoveEdge(0, 1);
    Hops other(Data(k5));
    GraphStruct path = Pattern("path3", 3, {{0, 1}, {1, 2}});
    other.Run(0, path, Iterations({200}));
    EXPECT_GT(other.hopsEvaluation.hopsStd, 0);
}

TEST(HopsEstimate, SnapshotsAreNotEmpty) {
    // C5-15: the vector mode never assigned the snapshots, and one snapshot step was never filled
    Hops hops(Data(Complete(4)));
    GraphStruct triangle = Pattern("triangle", 3, {{0, 1}, {1, 2}, {0, 2}});
    for (bool single : {true, false}) {
        RunParameters p = Iterations({10, 20});
        p.single_number = single;
        hops.Run(0, triangle, p);
        ASSERT_EQ(hops.hopsEvaluation.snapshots.size(), 2u);
        for (const auto s : hops.hopsEvaluation.snapshots) EXPECT_NEAR(s, 24.0, 1e-6);
        ASSERT_EQ(hops.hopsEvaluation.snapShotErrors.size(), 1u);
        EXPECT_NEAR(hops.hopsEvaluation.snapShotErrors[0], 0.0, 1e-9);
        if (!single) {
            EXPECT_FALSE(hops.hopsEvaluation.estimationMap.empty());
        }
    }
    RunParameters timed = Iterations({1});
    timed.runtime = {0.02, 0.04};
    for (bool single : {true, false}) {
        timed.single_number = single;
        hops.Run(0, triangle, timed);
        ASSERT_EQ(hops.hopsEvaluation.snapshots.size(), 2u);
        for (const auto s : hops.hopsEvaluation.snapshots) EXPECT_NEAR(s, 24.0, 1e-6);
        EXPECT_NEAR(hops.hopsEvaluation.hopsEstimation, 24.0, 1e-6);
        EXPECT_GT(hops.hopsEvaluation.hopsIterations, 0u);
    }
}

// ---------------------------------------------------------------- P-46: GED mode

TEST(HopsGED, TriangleInK4IsZeroWithDefaultParameters) {
    // C5-13: with the default single_number/snapshot_time the min-merge was skipped and -1 was reported
    Hops hops(Data(Complete(4)));
    GraphStruct triangle = Pattern("triangle", 3, {{0, 1}, {1, 2}, {0, 2}});
    RunParameters p = Iterations({20});
    p.hops_type = HOPS_TYPE::GRAPH_EDIT_DISTANCE;
    hops.Run(0, triangle, p);
    EXPECT_EQ(hops.hopsEvaluation.hopsEstimation, 0);
    p.runtime = {0.02};
    hops.Run(0, triangle, p);
    EXPECT_EQ(hops.hopsEvaluation.hopsEstimation, 0);
}

TEST(HopsGED, NonEmbeddablePatternHasPositiveDistance) {
    // a 4-cycle plus chord in a path: at least the missing edges
    GraphStruct path = Pattern("path4", 4, {{0, 1}, {1, 2}, {2, 3}});
    Hops hops(Data(path));
    GraphStruct triangle = Pattern("triangle", 3, {{0, 1}, {1, 2}, {0, 2}});
    RunParameters p = Iterations({50});
    p.hops_type = HOPS_TYPE::GRAPH_EDIT_DISTANCE;
    hops.Run(0, triangle, p);
    EXPECT_EQ(hops.hopsEvaluation.hopsEstimation, 1); // one edge of the triangle cannot be embedded
}

TEST(HopsGED, LabelsAreUsed) {
    // C5-14: the label type was reset to UNLABELED, so a label mismatch cost nothing
    GraphStruct k3 = Complete(3, {1, 1, 2});
    Hops hops(Data(k3));
    GraphStruct same = Pattern("t112", 3, {{0, 1}, {1, 2}, {0, 2}}, {1, 1, 2});
    GraphStruct different = Pattern("t333", 3, {{0, 1}, {1, 2}, {0, 2}}, {1, 1, 3});
    RunParameters p = Iterations({50}, LABEL_TYPE::LABELED_SPARSE);
    p.hops_type = HOPS_TYPE::GRAPH_EDIT_DISTANCE;
    hops.Run(0, same, p);
    EXPECT_EQ(hops.hopsEvaluation.hopsEstimation, 0);
    hops.Run(0, different, p);
    EXPECT_GT(hops.hopsEvaluation.hopsEstimation, 0);
}

// ---------------------------------------------------------------- P-46: input validation

TEST(HopsValidation, DisconnectedPatternThrows) {
    // R-01: triangle + disjoint edge wrote nonTreeEdges[SIZE_MAX]
    Hops hops(Data(Complete(6)));
    GraphStruct pattern = Pattern("tri+edge", 5, {{0, 1}, {1, 2}, {0, 2}, {3, 4}});
    EXPECT_THROW(hops.Run(0, pattern, Iterations({10})), std::invalid_argument);
}

TEST(HopsValidation, InvalidParametersThrow) {
    Hops hops(Data(Complete(4)));
    GraphStruct edge = Pattern("edge", 2, {{0, 1}});
    RunParameters defaults; // iteration_per_node {0} and no runtime: nothing would be sampled (NaN before)
    defaults.print = false;
    EXPECT_THROW(hops.Run(0, edge, defaults), std::invalid_argument);
    EXPECT_THROW(hops.Run(0, edge, Iterations({20, 10})), std::invalid_argument);
    EXPECT_THROW(hops.Run(0, edge, Iterations({})), std::invalid_argument);
    RunParameters bad_runtime = Iterations({1});
    bad_runtime.runtime = {0.2, 0.1};
    EXPECT_THROW(hops.Run(0, edge, bad_runtime), std::invalid_argument);
    EXPECT_THROW(hops.Run(1, edge, Iterations({10})), std::out_of_range);
    GraphStruct empty("empty", (INDEX) 0);
    EXPECT_THROW(hops.Run(0, empty, Iterations({10})), std::invalid_argument);
}

TEST(HopsValidation, NoRootImageGivesZeroWithoutCrashing) {
    // C5-12: a 7-leaf star against K4 has no root image; uniform(0, size-1) with size 0 then read out of bounds
    Hops hops(Data(Complete(4)));
    std::vector<std::pair<NodeId, NodeId>> star_edges;
    for (NodeId i = 1; i <= 7; ++i) star_edges.emplace_back(0, i);
    GraphStruct star = Pattern("star7", 8, star_edges);
    RunParameters timed = Iterations({1});
    timed.runtime = {0.05};
    hops.Run(0, star, timed);
    EXPECT_EQ(hops.hopsEvaluation.hopsEstimation, 0);
    EXPECT_EQ(hops.hopsEvaluation.hopsIterations, 0u);
    hops.Run(0, star, Iterations({10}));
    EXPECT_EQ(hops.hopsEvaluation.hopsEstimation, 0);
    EXPECT_FALSE(std::isnan((double) hops.hopsEvaluation.hopsEstimation));
}

// ---------------------------------------------------------------- P-47: evaluation

TEST(HopsEvaluation, AutomorphismsAndPrintAfterwards) {
    // C5-16: hopsEvaluation kept a pointer to a local copy of the pattern (stack-use-after-return in print)
    Hops hops(Data(Complete(4)));
    RunParameters p = Iterations({20});
    hops.Automorphisms(0, p);
    EXPECT_NEAR(hops.hopsEvaluation.hopsEstimation, 24.0, 1e-6);
    testing::internal::CaptureStdout();
    hops.hopsEvaluation.print();
    const std::string out = testing::internal::GetCapturedStdout();
    EXPECT_NE(out.find("Pattern: K4"), std::string::npos);
    EXPECT_EQ(hops.hopsEvaluation.patternNodes, 4u);
}

TEST(HopsEvaluation, SaveIsHonoured) {
    const std::string dir = libgraph_test::OutDir("hops_save");
    Hops hops(Data(Complete(4)), dir);
    GraphStruct edge = Pattern("edge", 2, {{0, 1}});
    RunParameters p = Iterations({5});
    p.save = false;
    hops.Run(0, edge, p);
    EXPECT_FALSE(std::filesystem::exists(dir + "K4.hops"));
    p.save = true;
    hops.Run(0, edge, p);
    EXPECT_TRUE(std::filesystem::exists(dir + "K4.hops"));
}
