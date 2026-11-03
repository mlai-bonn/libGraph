// Regression tests for the GED fixes of PLAN.md Phase 4 (P-41..P-45, P-27).
//
// The edit-path property test is the GoogleTest port of the audit's scratchpad/t/ep.cpp: random graph pairs
// with random partial node maps (GEDLIB's sentinel for "not mapped"), every strategy list, and the check that
// the last graph of the path equals the target graph under target_to_current.

#include <algorithm>
#include <cstdint>
#include <filesystem>
#include <limits>
#include <map>
#include <numeric>
#include <random>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "libGraphGED.h"
#include "test_utils.h"

namespace {

// GEDLIB marks unmapped nodes with ged::GEDGraph::dummy_node() == SIZE_MAX - 1
const NodeId DUMMY = std::numeric_limits<NodeId>::max() - 1;

enum class LabelMode { Labeled, Unlabeled };

/// A random UDataGraph on n nodes: labels in [0, nl), edge labels in [0, el). With feat2 the nodes carry
/// two features {l, 2l + 0.5}, otherwise one {l}. Unlabeled graphs are UNLABELED (no labels passed).
UDataGraph RandomDataGraph(int n, std::mt19937& r, double p, int nl, int el, bool feat2, LabelMode mode) {
    UDataGraph g;
    g.set_edge_data_names({{"label", 0}});
    if (feat2) {
        g.set_node_data_names({{"label", 0}, {"f", 1}});
    } else {
        g.set_node_data_names({{"label", 0}});
    }
    if (mode == LabelMode::Labeled) {
        Labels labels;
        std::vector<std::vector<double>> data;
        for (int i = 0; i < n; ++i) {
            const Label l = r() % nl;
            labels.push_back(l);
            data.push_back(feat2 ? std::vector<double>{double(l), 2.0 * l + 0.5} : std::vector<double>{double(l)});
        }
        if (n) g.AddNodes(n, labels, data);
    } else if (n) {
        // no labels; the features are those of label 0, so that "same label" still implies "same features"
        // (GED only looks at labels, a relabel is what copies the features)
        const std::vector<double> zero = feat2 ? std::vector<double>{0.0, 0.5} : std::vector<double>{0.0};
        g.AddNodes(n, Labels{}, std::vector<std::vector<double>>(n, zero));
    }
    std::bernoulli_distribution b(p);
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j)
            if (b(r)) g.AddEdge(i, j, std::vector<double>{double(r() % el)}, true);
    return g;
}

GraphStruct RandomGraphStruct(int n, std::mt19937& r, double p, int nl, LabelMode mode) {
    Labels labels;
    if (mode == LabelMode::Labeled) {
        for (int i = 0; i < n; ++i) labels.push_back(r() % nl);
    }
    GraphStruct g("g", (INDEX) n, labels);
    std::bernoulli_distribution b(p);
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j)
            if (b(r)) g.AddEdge(i, j);
    return g;
}

/// A random partial bijection between n1 source and n2 target nodes, in GEDLIB's format.
std::pair<Nodes, Nodes> RandomNodeMap(int n1, int n2, std::mt19937& r) {
    std::vector<NodeId> perm(n2);
    std::iota(perm.begin(), perm.end(), 0);
    std::shuffle(perm.begin(), perm.end(), r);
    Nodes forward(n1, DUMMY), backward(n2, DUMMY);
    const int k = std::min(n1, n2);
    const int m = k ? static_cast<int>(r() % (k + 1)) : 0;
    std::vector<NodeId> src(n1);
    std::iota(src.begin(), src.end(), 0);
    std::shuffle(src.begin(), src.end(), r);
    for (int i = 0; i < m; ++i) {
        forward[src[i]] = perm[i];
        backward[perm[i]] = src[i];
    }
    return {forward, backward};
}

std::vector<std::vector<EditPathStrategy>> StrategyLists() {
    using S = EditPathStrategy;
    std::vector<std::vector<EditPathStrategy>> lists = {
        {S::Random},
        {S::Random, S::DeleteIsolatedNodes},
        {S::DeleteEdges, S::DeleteNodes, S::InsertNodes, S::InsertEdges, S::RelabelEdges, S::RelabelNodes},
        {S::InsertEdges, S::InsertNodes, S::DeleteEdges, S::DeleteNodes, S::RelabelEdges, S::RelabelNodes},
        {S::DeleteNodes},
        {S::InsertEdges},
        {S::DeleteIsolatedNodes},
    };
    for (auto& s : lists) {
        EXPECT_TRUE(GetValidStrategy(s));
    }
    return lists;
}

/// Empty when the path is correct, otherwise a comma-separated list of the failed checks.
template<typename T>
std::string CheckEditPath(const EditPath<T>& path, size_t number_of_operations, const T& target) {
    std::string err;
    auto add = [&](const std::string& e) { if (err.find(e) == std::string::npos) err += e + ","; };
    const T& fin = path.edit_path_graphs.back();
    if (path.sequence_of_operations.size() > number_of_operations) add("len>ops");
    if (path.sequence_of_operations.size() < number_of_operations) add("len<ops");
    if (path.edit_path_graphs.size() != path.sequence_of_operations.size() + 1) add("graphs!=ops+1");
    if (path.sequence_of_operations_current.size() != path.sequence_of_operations.size()) add("current!=ops");
    if (fin.nodes() != target.nodes()) add("nodes");
    if (fin.edges() != target.edges()) add("edges");
    if (fin.nodes() == target.nodes()) {
        for (NodeId t = 0; t < target.nodes(); ++t) {
            const NodeId c = path.target_to_current[t];
            if (c >= fin.nodes()) { add("t2c"); break; }
            if (fin.label(c) != target.label(t)) add("nodelabel");
            if (fin.GetNodeData(c) != target.GetNodeData(t)) add("nodedata");
            for (NodeId u = 0; u < target.nodes(); ++u) {
                if (u == t) continue;
                const NodeId cu = path.target_to_current[u];
                if (cu >= fin.nodes()) continue;
                if (fin.IsEdge(c, cu) != target.IsEdge(t, u)) add("adj");
                else if (target.IsEdge(t, u) && fin.GetEdgeData({c, cu}) != target.GetEdgeData({t, u})) add("edgedata");
            }
        }
    }
    return err;
}

struct PropertyResult {
    int fails = 0;
    int total = 0;
    std::map<std::string, int> why;
};

template<typename MakeGraph>
PropertyResult RunEditPathProperty(int iterations, MakeGraph make) {
    PropertyResult result;
    const auto lists = StrategyLists();
    for (int it = 0; it < iterations; ++it) {
        std::mt19937 r(it);
        const int n1 = 1 + r() % 6, n2 = 1 + r() % 6;
        auto g1 = make(n1, r, 0);
        auto g2 = make(n2, r, 1);
        using T = decltype(g1);
        g1.SetName("A");
        g2.SetName("B");
        GEDEvaluation<T> ev;
        ev.graphs = {&g1, &g2};
        ev.node_mapping = RandomNodeMap(n1, n2, r);
        ev.distance = 0;
        for (size_t si = 0; si < lists.size(); ++si) {
            ++result.total;
            std::unordered_set<EditOperation, EditOperationHash> ops;
            ev.get_edit_operations(ops);
            EditPath<T> path;
            std::string err;
            try {
                ev.get_edit_path(path, it, false, lists[si]);
                err = CheckEditPath(path, ops.size(), g2);
            } catch (const std::exception& e) {
                err = std::string("throw:") + e.what();
            }
            if (!err.empty()) {
                ++result.fails;
                ++result.why[std::to_string(si) + ":" + err];
            }
        }
    }
    return result;
}

std::string Describe(const PropertyResult& r) {
    std::string s = std::to_string(r.fails) + "/" + std::to_string(r.total) + " wrong\n";
    for (const auto& [k, v] : r.why) s += "  strategy " + k + " x" + std::to_string(v) + "\n";
    return s;
}

constexpr int kQuickIterations = 300;
constexpr int kFullIterations = 3000;

auto DataGraphMaker(bool feat2, LabelMode mode1, LabelMode mode2) {
    return [=](int n, std::mt19937& r, int which) {
        return RandomDataGraph(n, r, 0.4, 3, 2, feat2, which == 0 ? mode1 : mode2);
    };
}

} // namespace

// ---------------------------------------------------------------- P-41: edit-path construction

TEST(GEDEditPathProperty, OneFeature) {
    const auto r = RunEditPathProperty(kQuickIterations, DataGraphMaker(false, LabelMode::Labeled, LabelMode::Labeled));
    EXPECT_EQ(r.fails, 0) << Describe(r);
}

TEST(GEDEditPathProperty, TwoFeatures) {
    // C4-03: inserted nodes used to get {label} as their features
    const auto r = RunEditPathProperty(kQuickIterations, DataGraphMaker(true, LabelMode::Labeled, LabelMode::Labeled));
    EXPECT_EQ(r.fails, 0) << Describe(r);
}

TEST(GEDEditPathProperty, UnlabeledSourceLabeledTarget) {
    // K6: graphs built with AddNodes(n) are UNLABELED; GEDLIB treats them as label 0 everywhere
    const auto r = RunEditPathProperty(kQuickIterations, DataGraphMaker(false, LabelMode::Unlabeled, LabelMode::Labeled));
    EXPECT_EQ(r.fails, 0) << Describe(r);
}

TEST(GEDEditPathProperty, LabeledSourceUnlabeledTarget) {
    const auto r = RunEditPathProperty(kQuickIterations, DataGraphMaker(false, LabelMode::Labeled, LabelMode::Unlabeled));
    EXPECT_EQ(r.fails, 0) << Describe(r);
}

TEST(GEDEditPathProperty, BothUnlabeled) {
    const auto r = RunEditPathProperty(kQuickIterations, DataGraphMaker(false, LabelMode::Unlabeled, LabelMode::Unlabeled));
    EXPECT_EQ(r.fails, 0) << Describe(r);
}

TEST(GEDEditPathProperty, GraphStructLabeledAndUnlabeled) {
    const auto r = RunEditPathProperty(kQuickIterations, [](int n, std::mt19937& g, int which) {
        return RandomGraphStruct(n, g, 0.4, 3, which == 0 ? LabelMode::Unlabeled : LabelMode::Labeled);
    });
    EXPECT_EQ(r.fails, 0) << Describe(r);
}

// The full 3000 pairs x 7 strategies of the audit (ep.cpp). Run with --gtest_also_run_disabled_tests.
TEST(GEDEditPathProperty, DISABLED_FullAuditRun) {
    for (bool feat2 : {false, true}) {
        const auto r = RunEditPathProperty(kFullIterations, DataGraphMaker(feat2, LabelMode::Labeled, LabelMode::Labeled));
        EXPECT_EQ(r.fails, 0) << (feat2 ? "two features: " : "one feature: ") << Describe(r);
    }
}

TEST(GEDEditPath, InsertionsBeforeDeletionsDoNotDuplicateNodes) {
    // C4-01: the current graph grows beyond max(n1, n2) when insertions run first
    UDataGraph g1;
    g1.set_edge_data_names({{"label", 0}});
    g1.set_node_data_names({{"label", 0}});
    g1.AddNodes(3, {0, 1, 2}, {{0}, {1}, {2}});
    UDataGraph g2;
    g2.set_edge_data_names({{"label", 0}});
    g2.set_node_data_names({{"label", 0}});
    g2.AddNodes(3, {5, 6, 7}, {{5}, {6}, {7}});
    g2.AddEdge(0, 1, std::vector<double>{1}, true);
    g2.AddEdge(1, 2, std::vector<double>{1}, true);
    GEDEvaluation<UDataGraph> ev;
    ev.graphs = {&g1, &g2};
    ev.node_mapping = {Nodes(3, DUMMY), Nodes(3, DUMMY)}; // delete everything, insert everything
    std::unordered_set<EditOperation, EditOperationHash> ops;
    ev.get_edit_operations(ops);
    EXPECT_EQ(ops.size(), 3u + 3u + 2u);
    EditPath<UDataGraph> path;
    ev.get_edit_path(path, 1, false, {EditPathStrategy::InsertEdges, EditPathStrategy::InsertNodes,
                                      EditPathStrategy::DeleteEdges, EditPathStrategy::DeleteNodes});
    EXPECT_EQ(CheckEditPath(path, ops.size(), g2), "");
    EXPECT_EQ(path.edit_path_graphs.back().nodes(), 3u);
}

TEST(GEDEditPath, UnlabeledToLabeledRelabelsLikeGEDLIB) {
    // K6: GEDLIB charges a relabel for a mapped node whose labels differ, with label 0 for unlabelled nodes
    GraphStruct g1("A", (INDEX) 3);
    g1.AddEdge(0, 1);
    GraphStruct g2("B", (INDEX) 3, Labels{0, 4, 4});
    g2.AddEdge(0, 1);
    GEDEvaluation<GraphStruct> ev;
    ev.graphs = {&g1, &g2};
    ev.node_mapping = {Nodes{0, 1, 2}, Nodes{0, 1, 2}};
    std::unordered_set<EditOperation, EditOperationHash> ops;
    ev.get_edit_operations(ops);
    EXPECT_EQ(ops.size(), 2u); // nodes 1 and 2: 0 -> 4
    for (const auto& op : ops) {
        EXPECT_EQ(op.type, EditType::RELABEL);
        EXPECT_EQ(op.operationObject, OperationObject::NODE);
    }
    EditPath<GraphStruct> path;
    ev.get_edit_path(path);
    EXPECT_EQ(CheckEditPath(path, ops.size(), g2), "");
    EXPECT_EQ(path.edit_path_graphs.back().labels(), (Labels{0, 4, 4}));

    // both unlabelled: nothing to relabel
    GraphStruct g3("C", (INDEX) 3);
    g3.AddEdge(0, 1);
    ev.graphs = {&g1, &g3};
    ev.get_edit_operations(ops);
    EXPECT_TRUE(ops.empty());
}

TEST(GEDEditPath, EmptySourceGraph) {
    // C4-14: an empty source graph used to crash in GetConnectivity
    GraphStruct g1("A", (INDEX) 0);
    GraphStruct g2("B", (INDEX) 2);
    g2.AddEdge(0, 1);
    GEDEvaluation<GraphStruct> ev;
    ev.graphs = {&g1, &g2};
    ev.node_mapping = {Nodes{}, Nodes{DUMMY, DUMMY}};
    EditPath<GraphStruct> path;
    ev.get_edit_path(path);
    EXPECT_EQ(path.edit_path_graphs.size(), 4u); // 2 node insertions, 1 edge insertion
    EditPath<GraphStruct> path_connected;
    ev.get_edit_path(path_connected, 42, true);
    EXPECT_EQ(path_connected.edit_path_graphs.size(), 4u);
}

// ---------------------------------------------------------------- P-42: strategy validation

TEST(GEDStrategies, NormalisationTable) {
    using S = EditPathStrategy;
    struct Case {
        std::vector<S> input;
        bool valid;
        std::vector<S> expected;
    };
    const std::vector<Case> cases = {
        {{}, true, {S::Random}},
        {{S::Random, S::Random}, true, {S::Random}},
        {{S::Random, S::DeleteIsolatedNodes}, true, {S::Random, S::DeleteIsolatedNodes}},
        // used to be rejected: the size check ran before the duplicates were removed
        {{S::Random, S::DeleteIsolatedNodes, S::DeleteIsolatedNodes}, true, {S::Random, S::DeleteIsolatedNodes}},
        // used to be accepted (the size-2 check could never fire), DeleteEdges was then ignored
        {{S::Random, S::DeleteEdges}, false, {}},
        {{S::DeleteEdges, S::RandomDeleteEdges}, false, {}},
        {{S::RandomRelabelNodes, S::RelabelNodes}, false, {}},
        // used to append RandomInsertEdges a second time
        {{S::RandomInsertEdges, S::DeleteNodes}, true,
         {S::RandomInsertEdges, S::DeleteNodes, S::RandomDeleteEdges, S::RandomInsertNodes, S::RandomRelabelEdges,
          S::RandomRelabelNodes}},
        {{S::DeleteIsolatedNodes}, true,
         {S::DeleteIsolatedNodes, S::RandomDeleteEdges, S::RandomInsertEdges, S::RandomDeleteNodes,
          S::RandomInsertNodes, S::RandomRelabelEdges, S::RandomRelabelNodes}},
        {{S::DeleteEdges, S::DeleteEdges, S::InsertNodes}, true,
         {S::DeleteEdges, S::InsertNodes, S::RandomInsertEdges, S::RandomDeleteNodes, S::RandomRelabelEdges,
          S::RandomRelabelNodes}},
    };
    for (const auto& c : cases) {
        auto s = c.input;
        const std::string name = ::testing::PrintToString(EditPathStrategiesToString(c.input));
        EXPECT_EQ(GetValidStrategy(s), c.valid) << name;
        if (c.valid) {
            EXPECT_EQ(s, c.expected) << name;
        } else {
            EXPECT_EQ(s, c.input) << name; // unchanged on failure
        }
    }
}

TEST(GEDStrategies, GetEditPathRejectsInvalidLists) {
    GraphStruct g1("A", (INDEX) 2);
    GraphStruct g2("B", (INDEX) 2);
    g2.AddEdge(0, 1);
    GEDEvaluation<GraphStruct> ev;
    ev.graphs = {&g1, &g2};
    ev.node_mapping = {Nodes{0, 1}, Nodes{0, 1}};
    EditPath<GraphStruct> path;
    EXPECT_THROW(ev.get_edit_path(path, 1, false, {EditPathStrategy::Random, EditPathStrategy::DeleteEdges}),
                 std::invalid_argument);
    // a raw {DeleteNodes} list is completed (it used to produce a path with node deletions only)
    EXPECT_NO_THROW(ev.get_edit_path(path, 1, false, {EditPathStrategy::DeleteNodes}));
    EXPECT_EQ(CheckEditPath(path, 1, g2), "");
}

TEST(GEDStrategies, ShortNames) {
    using S = EditPathStrategy;
    EXPECT_EQ(EditPathStrategiesToStringShort({}), ""); // used to call back() on an empty string
    EXPECT_EQ(EditPathStrategiesToStringShort({S::RandomDeleteEdges}), "rd-E");
    EXPECT_EQ(EditPathStrategiesToStringShort({S::DeleteEdges, S::RandomInsertNodes, S::DeleteIsolatedNodes}),
              "d-E_ri-N_d-IsoN");
    EXPECT_EQ(EditPathStrategiesToStringShort({S::Random}), "Rnd");
}

// ---------------------------------------------------------------- P-41 / K9: ordering

namespace {
template<typename Check>
void ForRandomPaths(const std::vector<EditPathStrategy>& strategies, int iterations, Check check) {
    for (int it = 0; it < iterations; ++it) {
        std::mt19937 r(1000 + it);
        const int n1 = 1 + r() % 6, n2 = 1 + r() % 6;
        UDataGraph g1 = RandomDataGraph(n1, r, 0.5, 3, 2, false, LabelMode::Labeled);
        UDataGraph g2 = RandomDataGraph(n2, r, 0.5, 3, 2, false, LabelMode::Labeled);
        GEDEvaluation<UDataGraph> ev;
        ev.graphs = {&g1, &g2};
        ev.node_mapping = RandomNodeMap(n1, n2, r);
        EditPath<UDataGraph> path;
        ev.get_edit_path(path, it, false, strategies);
        check(path);
    }
}

bool Is(const EditOperation& op, OperationObject object, EditType type) {
    return op.operationObject == object && op.type == type;
}
} // namespace

TEST(GEDEditPathOrder, MissingBreakAfterRandomInsertEdges) {
    // RandomInsertEdges fell through into RandomDeleteNodes, scattering node deletions before InsertNodes
    using S = EditPathStrategy;
    ForRandomPaths({S::RandomInsertEdges, S::InsertNodes, S::DeleteNodes}, 200, [](const EditPath<UDataGraph>& p) {
        const auto& seq = p.sequence_of_operations;
        size_t last_insert = 0, first_delete = seq.size();
        bool any_insert = false;
        for (size_t i = 0; i < seq.size(); ++i) {
            if (Is(seq[i], OperationObject::NODE, EditType::INSERT)) { last_insert = i; any_insert = true; }
            if (Is(seq[i], OperationObject::NODE, EditType::DELETE) && first_delete == seq.size()) first_delete = i;
        }
        if (any_insert) {
            EXPECT_LT(last_insert, first_delete);
        }
    });
}

TEST(GEDEditPathOrder, RelabelsAreFixedOperations) {
    // fixed_operations ignored RelabelEdges/RelabelNodes, so Random* operations landed inside the relabel
    // block, and RandomRelabel* used the lower bound 0
    using S = EditPathStrategy;
    ForRandomPaths({S::RelabelNodes, S::RelabelEdges, S::RandomDeleteEdges}, 200, [](const EditPath<UDataGraph>& p) {
        const auto& seq = p.sequence_of_operations;
        size_t relabels = 0;
        for (const auto& op : seq) relabels += op.type == EditType::RELABEL;
        for (size_t i = 0; i < relabels; ++i) {
            EXPECT_EQ(seq[i].type, EditType::RELABEL) << "position " << i;
        }
        // node relabels first, then edge relabels
        for (size_t i = 1; i < relabels; ++i) {
            EXPECT_FALSE(seq[i - 1].operationObject == OperationObject::EDGE &&
                         seq[i].operationObject == OperationObject::NODE);
        }
    });
}

TEST(GEDEditPathOrder, SameSeedSamePath) {
    std::vector<std::vector<EditOperation>> first, second;
    ForRandomPaths({EditPathStrategy::Random}, 50,
                   [&](const EditPath<UDataGraph>& p) { first.push_back(p.sequence_of_operations); });
    ForRandomPaths({EditPathStrategy::Random}, 50,
                   [&](const EditPath<UDataGraph>& p) { second.push_back(p.sequence_of_operations); });
    EXPECT_EQ(first, second);
}

TEST(GEDEditPathOrder, GoldenOrderForSeed42) {
    // P-27/K9: the order depends only on the seed (sorted before a portable shuffle), not on the hash or on
    // the standard library. If this changes, generated edit-path datasets change: bump their version.
    GraphStruct g1("A", (INDEX) 4, Labels{0, 1, 2, 0});
    g1.AddEdge(0, 1);
    g1.AddEdge(1, 2);
    g1.AddEdge(2, 3);
    GraphStruct g2("B", (INDEX) 3, Labels{1, 1, 2});
    g2.AddEdge(0, 2);
    g2.AddEdge(1, 2);
    GEDEvaluation<GraphStruct> ev;
    ev.graphs = {&g1, &g2};
    ev.node_mapping = {Nodes{0, DUMMY, 1, 2}, Nodes{0, 2, 3}};
    EditPath<GraphStruct> path;
    ev.get_edit_path(path, 42);
    std::ostringstream os;
    for (const auto& op : path.sequence_of_operations) os << op;
    EXPECT_EQ(os.str(), "NODE 3 RELABEL\n"
                        "EDGE 0--2 INSERT\n"
                        "EDGE 0--1 DELETE\n"
                        "EDGE 1--2 DELETE\n"
                        "NODE 1 DELETE\n"
                        "NODE 2 RELABEL\n"
                        "NODE 0 RELABEL\n");
    EXPECT_EQ(CheckEditPath(path, path.edit_operations.size(), g2), "");
}

// ---------------------------------------------------------------- P-43: result validity

namespace {
GraphData<UDataGraph> SmallDataset() {
    GraphData<UDataGraph> data;
    data.SetName("TOY");
    std::mt19937 r(7);
    for (int i = 0; i < 3; ++i) {
        UDataGraph g = RandomDataGraph(3 + i, r, 0.6, 2, 2, false, LabelMode::Labeled);
        g.SetName("g" + std::to_string(i));
        data.add(g);
    }
    return data;
}

GEDEvaluation<UDataGraph> Result(GraphData<UDataGraph>& data, INDEX i, INDEX j, std::pair<Nodes, Nodes> map,
                                 double distance) {
    GEDEvaluation<UDataGraph> ev;
    ev.graphs = {&data.graphData[i], &data.graphData[j]};
    ev.graph_ids = {i, j};
    ev.node_mapping = std::move(map);
    ev.distance = distance;
    ev.graph_data_name = data.GetName();
    ev.time = 0.5;
    CheckNodeMapping(ev);
    return ev;
}
} // namespace

TEST(GEDResultValidity, InconsistentMapsAreRejected) {
    auto data = SmallDataset(); // 3, 4 and 5 nodes
    // consistent: 0->1, 1->0, 2 deleted; target 2 and 3 inserted
    auto ok = Result(data, 0, 1, {Nodes{1, 0, DUMMY}, Nodes{1, 0, DUMMY, DUMMY}}, 1);
    EXPECT_TRUE(ok.valid);
    ok.valid = false;
    EXPECT_TRUE(CheckNodeMapping(ok));
    EXPECT_TRUE(ok.valid); // set both ways

    // forward and backward disagree (C4-10): 0->1 but 1->2
    auto bad = Result(data, 0, 1, {Nodes{1, 0, DUMMY}, Nodes{1, 2, DUMMY, DUMMY}}, 1);
    std::string reason;
    EXPECT_FALSE(bad.consistent_node_mapping(&reason));
    EXPECT_FALSE(reason.empty());
    EXPECT_FALSE(bad.valid);
    // two sources mapped to the same target (what the old duplicate heuristic looked for)
    auto dup = Result(data, 0, 1, {Nodes{1, 1, DUMMY}, Nodes{DUMMY, 0, DUMMY, DUMMY}}, 1);
    EXPECT_FALSE(dup.valid);
    // wrong sizes
    auto size = Result(data, 0, 1, {Nodes{1, 0}, Nodes{1, 0, DUMMY, DUMMY}}, 1);
    EXPECT_FALSE(size.valid);
    EXPECT_EQ(CheckResultsValidity(std::vector<GEDEvaluation<UDataGraph>>{ok, bad, dup, size}),
              (std::vector<int>{1, 2, 3}));

    EditPath<UDataGraph> path;
    EXPECT_THROW(bad.get_edit_path(path), std::invalid_argument);
    EXPECT_NO_THROW(ok.get_edit_path(path));
}

TEST(GEDResultValidity, CreateAllEditPathsSkipsInvalidAndAcceptsNonUnitCosts) {
    auto data = SmallDataset();
    const std::string out = libgraph_test::OutDir("ged_create_all");
    std::vector<GEDEvaluation<UDataGraph>> results;
    // distance 2.5 (a non-unit cost model) used to throw "Edit path length does not match the distance"
    results.push_back(Result(data, 0, 1, {Nodes{1, 0, DUMMY}, Nodes{1, 0, DUMMY, DUMMY}}, 2.5));
    results.push_back(Result(data, 0, 2, {Nodes{1, 0, 2}, Nodes{1, 2, 2, DUMMY, DUMMY}}, 1)); // invalid
    results.push_back(Result(data, 1, 2, {Nodes{0, 1, 2, 3}, Nodes{0, 1, 2, 3, DUMMY}}, 7.25));
    ASSERT_TRUE(results[0].valid);
    ASSERT_FALSE(results[1].valid);
    ASSERT_TRUE(results[2].valid);
    EXPECT_NO_THROW(CreateAllEditPaths(results, data, out, 3));

    // the info file lists the two valid pairs only, one line per operation
    std::vector<std::tuple<INDEX, INDEX, INDEX, EditOperation>> info;
    std::string info_path = out + "TOY_edit_paths_data.bin";
    ReadEditPathInfo(info_path, info);
    size_t expected = 0;
    for (const auto& r : {results[0], results[2]}) {
        std::unordered_set<EditOperation, EditOperationHash> ops;
        r.get_edit_operations(ops);
        expected += ops.size();
    }
    EXPECT_EQ(info.size(), expected);
    for (const auto& [source, step, target, op] : info) {
        EXPECT_FALSE(source == 0 && target == 2) << "invalid result was used";
    }
    GraphData<UDataGraph> paths(GraphFormat::BGF, out + "TOY_edit_paths.bgf");
    EXPECT_EQ(paths.size(), expected + 2); // ops + 1 graphs per path
}

TEST(GEDResultValidity, ConnectedOnlyKeepsGraphsAfterIsolatedNodeDeletion) {
    // C4-05: after "delete edge (1,2)" the cache said "disconnected" and kept saying so after node 2 was
    // deleted, so connected_only dropped the connected graph; K8 (core) invalidates it on every mutator
    GraphData<UDataGraph> data;
    data.SetName("CONN");
    UDataGraph path;
    path.set_edge_data_names({{"label", 0}});
    path.set_node_data_names({{"label", 0}});
    path.AddNodes(3, {0, 0, 0}, {{0}, {0}, {0}});
    path.AddEdge(0, 1, std::vector<double>{0}, true);
    path.AddEdge(1, 2, std::vector<double>{0}, true);
    UDataGraph edge;
    edge.set_edge_data_names({{"label", 0}});
    edge.set_node_data_names({{"label", 0}});
    edge.AddNodes(2, {0, 0}, {{0}, {0}});
    edge.AddEdge(0, 1, std::vector<double>{0}, true);
    data.add(path);
    data.add(edge);
    auto result = Result(data, 0, 1, {Nodes{0, 1, DUMMY}, Nodes{0, 1}}, 2);
    ASSERT_TRUE(result.valid);
    const std::string out = libgraph_test::OutDir("ged_connected_only");
    CreateAllEditPaths(std::vector<GEDEvaluation<UDataGraph>>{result}, data, out, 1, true,
                       {EditPathStrategy::DeleteEdges, EditPathStrategy::DeleteNodes});
    GraphData<UDataGraph> written(GraphFormat::BGF, out + "CONN_edit_paths.bgf");
    ASSERT_EQ(written.size(), 2u); // step 0 (the path) and step 2 (the edge); step 1 is disconnected
    // (GraphData sorts the loaded graphs, so compare without order)
    std::vector<INDEX> sizes{written.graphData[0].nodes(), written.graphData[1].nodes()};
    std::sort(sizes.begin(), sizes.end());
    EXPECT_EQ(sizes, (std::vector<INDEX>{2, 3}));
    std::vector<std::string> names{written.graphData[0].GetName(), written.graphData[1].GetName()};
    std::sort(names.begin(), names.end());
    EXPECT_EQ(names, (std::vector<std::string>{"CONN_0_1_0", "CONN_0_1_2"})); // step-indexed names (C4-06)
}

// ---------------------------------------------------------------- P-44: result files

TEST(GEDResultFiles, PairFileNamesMatchExactly) {
    using ged_detail::IsPairResultFile;
    EXPECT_TRUE(IsPairResultFile("/x/PTC_0_1_ged_mapping.bin", "PTC"));
    EXPECT_TRUE(IsPairResultFile("PTC_12_345_ged_mapping.bin", "PTC"));
    EXPECT_FALSE(IsPairResultFile("PTC_MR_0_1_ged_mapping.bin", "PTC"));
    EXPECT_TRUE(IsPairResultFile("PTC_MR_0_1_ged_mapping.bin", "PTC_MR"));
    EXPECT_FALSE(IsPairResultFile("PTC_ged_mapping.bin", "PTC")); // the merged file
    EXPECT_FALSE(IsPairResultFile("/data/PTC_tmp/other.bin", "PTC"));
    EXPECT_FALSE(IsPairResultFile("PTC_0__ged_mapping.bin", "PTC"));
    EXPECT_FALSE(IsPairResultFile("PTC_0_1_ged_mapping.bin.bak", "PTC"));
}

TEST(GEDResultFiles, MergeKeepsOtherDatasetsWithACommonPrefix) {
    // C4-11: merging PTC used to ingest and then delete the PTC_MR files
    auto ptc = SmallDataset();
    ptc.SetName("PTC");
    auto ptc_mr = SmallDataset();
    ptc_mr.SetName("PTC_MR");
    const std::string tmp = libgraph_test::OutDir("ged_merge_prefix/PTC_tmp");
    const std::string out = libgraph_test::OutDir("ged_merge_prefix_out");
    auto a = Result(ptc, 0, 1, {Nodes{1, 0, DUMMY}, Nodes{1, 0, DUMMY, DUMMY}}, 1);
    auto b = Result(ptc, 1, 2, {Nodes{0, 1, 2, 3}, Nodes{0, 1, 2, 3, DUMMY}}, 2);
    auto c = Result(ptc_mr, 0, 2, {Nodes{0, 1, 2}, Nodes{0, 1, 2, DUMMY, DUMMY}}, 3);
    GEDResultToBinary(tmp, a);
    GEDResultToBinary(tmp, b);
    GEDResultToBinary(tmp, c);
    MergeGEDResults(tmp, out, "PTC", ptc);
    EXPECT_TRUE(std::filesystem::exists(tmp + "PTC_MR_0_2_ged_mapping.bin"));
    EXPECT_FALSE(std::filesystem::exists(tmp + "PTC_0_1_ged_mapping.bin"));
    std::vector<GEDEvaluation<UDataGraph>> merged;
    BinaryToGEDResult(out + "PTC_ged_mapping.bin", ptc, merged);
    ASSERT_EQ(merged.size(), 2u);
    EXPECT_EQ(merged[0].graph_ids, (std::pair<INDEX, INDEX>{0, 1}));
    EXPECT_EQ(merged[1].graph_ids, (std::pair<INDEX, INDEX>{1, 2}));
    EXPECT_EQ(merged[1].node_mapping, b.node_mapping);
    EXPECT_TRUE(merged[1].valid);
}

TEST(GEDResultFiles, RerunAfterCrashGivesNoDuplicates) {
    // C4-12: per-pair files were opened in append mode and the merge kept the first (stale) record
    auto data = SmallDataset();
    const std::string tmp = libgraph_test::OutDir("ged_rerun_tmp");
    const std::string out = libgraph_test::OutDir("ged_rerun_out");
    auto old_result = Result(data, 0, 1, {Nodes{1, 0, DUMMY}, Nodes{1, 0, DUMMY, DUMMY}}, 5);
    GEDResultToBinary(tmp, old_result);
    MergeGEDResults(tmp, out, "TOY", data);
    // a rerun recomputes the pair (twice, as after a crash) and another one
    auto new_result = old_result;
    new_result.distance = 4;
    GEDResultToBinary(tmp, new_result);
    GEDResultToBinary(tmp, new_result);
    std::vector<GEDEvaluation<UDataGraph>> single;
    BinaryToGEDResult(tmp + "TOY_0_1_ged_mapping.bin", data, single);
    EXPECT_EQ(single.size(), 1u);
    auto other = Result(data, 0, 2, {Nodes{0, 1, 2}, Nodes{0, 1, 2, DUMMY, DUMMY}}, 2);
    GEDResultToBinary(tmp, other);
    MergeGEDResults(tmp, out, "TOY", data);
    std::vector<GEDEvaluation<UDataGraph>> merged;
    BinaryToGEDResult(out + "TOY_ged_mapping.bin", data, merged);
    ASSERT_EQ(merged.size(), 2u);
    EXPECT_EQ(merged[0].graph_ids, (std::pair<INDEX, INDEX>{0, 1}));
    EXPECT_EQ(merged[0].distance, 4); // the recomputed result wins
    EXPECT_EQ(merged[1].graph_ids, (std::pair<INDEX, INDEX>{0, 2}));
}

TEST(GEDResultFiles, CorruptFilesThrow) {
    auto data = SmallDataset();
    const std::string tmp = libgraph_test::OutDir("ged_corrupt");
    auto r = Result(data, 0, 1, {Nodes{1, 0, DUMMY}, Nodes{1, 0, DUMMY, DUMMY}}, 1);
    GEDResultToBinary(tmp, r);
    const std::string file = tmp + "TOY_0_1_ged_mapping.bin";
    std::vector<GEDEvaluation<UDataGraph>> results;
    ASSERT_NO_THROW(BinaryToGEDResult(file, data, results));
    // truncated
    std::filesystem::resize_file(file, std::filesystem::file_size(file) - 3);
    results.clear();
    EXPECT_THROW(BinaryToGEDResult(file, data, results), std::runtime_error);
    // ids of another (bigger) dataset
    auto big = SmallDataset();
    const UDataGraph extra = big.graphData[2]; // a copy: add() may reallocate graphData
    big.add(extra);
    big.add(extra);
    auto foreign = Result(big, 0, 4, {Nodes{0, 1, 2}, Nodes{0, 1, 2, DUMMY, DUMMY}}, 1);
    GEDResultToBinary(tmp, foreign);
    EXPECT_THROW(BinaryToGEDResult(tmp + "TOY_0_4_ged_mapping.bin", data, results), std::runtime_error);
    EXPECT_THROW(BinaryToGEDResult(tmp + "missing.bin", data, results), std::runtime_error);
}

TEST(GEDResultFiles, CsvHeaderAndValidColumn) {
    auto data = SmallDataset();
    const std::string out = libgraph_test::OutDir("ged_csv");
    std::vector<GEDEvaluation<UDataGraph>> results{
        Result(data, 0, 1, {Nodes{1, 0, DUMMY}, Nodes{1, 0, DUMMY, DUMMY}}, 1),
        Result(data, 0, 2, {Nodes{1, 1, 2}, Nodes{1, 2, 2, DUMMY, DUMMY}}, 2)};
    CSVFromGEDResults(out + "d.csv", results);
    std::ifstream in(out + "d.csv");
    std::string header, row1, row2;
    std::getline(in, header);
    std::getline(in, row1);
    std::getline(in, row2);
    EXPECT_EQ(header, "source_id,target_id,lower_bound,upper_bound,approximated_distance,time,valid");
    EXPECT_EQ(row1.substr(row1.rfind(',') + 1), "1");
    EXPECT_EQ(row2.substr(row2.rfind(',') + 1), "0");
}

// ---------------------------------------------------------------- P-27: hash

TEST(GEDHash, EdgesThatUsedToCollide) {
    // (a<<3)^(b<<4): (2,0) and (0,1) both gave 16
    const EditOperation a{.operationObject = OperationObject::EDGE, .type = EditType::DELETE, .edge = {2, 0}};
    const EditOperation b{.operationObject = OperationObject::EDGE, .type = EditType::DELETE, .edge = {0, 1}};
    EXPECT_NE(EditOperationHash()(a), EditOperationHash()(b));
}
