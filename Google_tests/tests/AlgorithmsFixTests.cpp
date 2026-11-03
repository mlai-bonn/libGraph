//
// Regression tests for the Phase 3 algorithm fixes of PLAN.md (P-32 .. P-36, P-40).
//

#include <algorithm>
#include <filesystem>
#include <functional>
#include <map>
#include <memory>
#include <type_traits>
#include <numeric>
#include <random>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "libGraph.h"
#include "test_utils.h"

namespace {

    GraphStruct RandomGraph(INDEX n, INDEX m, std::mt19937_64 &gen) {
        GraphStruct g("random", n);
        if (n < 2) {
            return g;
        }
        const INDEX max_edges = n * (n - 1) / 2;
        m = std::min(m, max_edges);
        while (g.edges() < m) {
            const NodeId a = std::uniform_int_distribution<NodeId>(0, n - 1)(gen);
            const NodeId b = std::uniform_int_distribution<NodeId>(0, n - 1)(gen);
            if (a != b) {
                g.AddEdge(a, b);
            }
        }
        return g;
    }

    std::vector<std::pair<NodeId, NodeId>> EdgeList(const GraphStruct &g) {
        std::vector<std::pair<NodeId, NodeId>> edges;
        for (NodeId u = 0; u < g.nodes(); ++u) {
            for (NodeId v: g.get_neighbors(u)) {
                if (u < v) {
                    edges.emplace_back(u, v);
                }
            }
        }
        return edges;
    }

    // Blocks by brute force: two edges are in the same block iff they lie on a common simple cycle.
    // Enumerates all simple cycles, so it is meant for graphs with at most ~9 nodes.
    std::set<std::set<NodeId>> BruteForceBlocks(const GraphStruct &g) {
        const auto edges = EdgeList(g);
        std::vector<int> parent(edges.size());
        std::iota(parent.begin(), parent.end(), 0);
        std::function<int(int)> find = [&](int x) { return parent[x] == x ? x : parent[x] = find(parent[x]); };
        auto edge_index = [&](NodeId a, NodeId b) {
            if (a > b) std::swap(a, b);
            return (int) (std::find(edges.begin(), edges.end(), std::make_pair(a, b)) - edges.begin());
        };
        // cycles through their smallest node s: walk simple paths from s over nodes > s and close back to s
        std::vector<NodeId> path;
        std::vector<bool> on_path(g.nodes(), false);
        std::function<void(NodeId, NodeId)> dfs = [&](NodeId s, NodeId u) {
            for (NodeId v: g.get_neighbors(u)) {
                if (v == s && path.size() >= 3) {
                    // cycle path[0..k] + back to s: union all its edges
                    int first = edge_index(path.back(), s);
                    for (size_t i = 0; i + 1 < path.size(); ++i) {
                        parent[find(edge_index(path[i], path[i + 1]))] = find(first);
                    }
                } else if (v > s && !on_path[v]) {
                    on_path[v] = true;
                    path.push_back(v);
                    dfs(s, v);
                    path.pop_back();
                    on_path[v] = false;
                }
            }
        };
        for (NodeId s = 0; s < g.nodes(); ++s) {
            path = {s};
            on_path[s] = true;
            dfs(s, s);
            on_path[s] = false;
        }
        std::map<int, std::set<NodeId>> blocks;
        for (size_t i = 0; i < edges.size(); ++i) {
            blocks[find((int) i)].insert(edges[i].first);
            blocks[find((int) i)].insert(edges[i].second);
        }
        std::set<std::set<NodeId>> result;
        for (auto &[id, nodes]: blocks) {
            result.insert(nodes);
        }
        return result;
    }

    std::set<std::set<NodeId>> AsSetOfSets(const std::vector<std::vector<NodeId>> &components) {
        std::set<std::set<NodeId>> result;
        for (const auto &c: components) {
            result.insert(std::set<NodeId>(c.begin(), c.end()));
        }
        return result;
    }

    // Is every edge of sub an edge of g, and does sub have the node count of g?
    bool IsSpanningSubgraph(const GraphStruct &g, const GraphStruct &sub) {
        if (sub.nodes() != g.nodes()) {
            return false;
        }
        for (auto [u, v]: EdgeList(sub)) {
            if (!g.IsEdge(u, v)) {
                return false;
            }
        }
        return true;
    }
}

// ---------------------------------------------------------------------------------------------------------
// P-34: iterative biconnected components
// ---------------------------------------------------------------------------------------------------------

TEST(P34Bcc, LongPathDoesNotOverflowTheStack) {
    const INDEX n = 200000;
    GraphStruct path("path", n);
    for (NodeId i = 0; i + 1 < n; ++i) {
        path.AddEdge(i, i + 1);
    }
    std::vector<std::vector<NodeId>> components;
    GraphAlgorithms::GetBiconnectedComponents(path, components);
    ASSERT_EQ(components.size(), n - 1);
    for (const auto &c: components) {
        EXPECT_EQ(c.size(), 2u);
    }
    // the same through GraphExtended
    GraphExtended extended(path);
    GraphAlgorithms::GetBiconnectedComponents(extended, components);
    EXPECT_EQ(components.size(), n - 1);
}

TEST(P34Bcc, LongCycleIsOneBlock) {
    const INDEX n = 200000;
    GraphStruct cycle("cycle", n);
    for (NodeId i = 0; i < n; ++i) {
        cycle.AddEdge(i, (i + 1) % n);
    }
    std::vector<std::vector<NodeId>> components;
    GraphAlgorithms::GetBiconnectedComponents(cycle, components);
    ASSERT_EQ(components.size(), 1u);
    EXPECT_EQ(components[0].size(), n);
    // SubGraph is linear now, so the outerplanarity test of one 200k-node block is cheap too
    EXPECT_TRUE(GraphAlgorithms::IsOuterPlanar(cycle));
    cycle.AddEdge(0, n / 2);
    cycle.AddEdge(n / 4, 3 * n / 4);
    EXPECT_FALSE(GraphAlgorithms::IsOuterPlanar(cycle)) << "two crossing chords";
}

TEST(P34Bcc, MatchesBruteForceOnRandomGraphs) {
    std::mt19937_64 gen(42);
    for (int trial = 0; trial < 400; ++trial) {
        const INDEX n = std::uniform_int_distribution<INDEX>(0, 9)(gen);
        const INDEX m = n < 2 ? 0 : std::uniform_int_distribution<INDEX>(0, std::min<INDEX>(14, n * (n - 1) / 2))(gen);
        GraphStruct g = RandomGraph(n, m, gen);
        const auto expected = BruteForceBlocks(g);

        std::vector<std::vector<NodeId>> components;
        GraphAlgorithms::GetBiconnectedComponents(g, components);
        EXPECT_EQ(AsSetOfSets(components), expected) << "trial " << trial << " n=" << n << " m=" << m;
        EXPECT_EQ(components.size(), expected.size()) << "a block was reported twice, trial " << trial;

        GraphExtended extended(g);
        GraphAlgorithms::GetBiconnectedComponents(extended, components);
        EXPECT_EQ(AsSetOfSets(components), expected) << "GraphExtended, trial " << trial;
        // a second call on the same GraphExtended must give the same answer
        std::vector<std::vector<NodeId>> again;
        GraphAlgorithms::GetBiconnectedComponents(extended, again);
        EXPECT_EQ(AsSetOfSets(again), expected) << "GraphExtended reuse, trial " << trial;
    }
}

// ---------------------------------------------------------------------------------------------------------
// P-35: degenerate-input guards
// ---------------------------------------------------------------------------------------------------------

TEST(P35Guards, AddRandomEdgesUpToCompleteGraphTerminates) {
    for (INDEX n: {INDEX(2), INDEX(3), INDEX(10), INDEX(40)}) {
        GraphStruct g("g", n);
        GraphAlgorithms::AddRandomEdges(g, n * (n - 1) / 2, 7);
        EXPECT_EQ(g.edges(), n * (n - 1) / 2);
        EXPECT_THROW(GraphAlgorithms::AddRandomEdges(g, 1, 7), std::range_error);
    }
    // the old guard (n*n-1)/2 accepted 4 edges on 3 nodes and then spun forever
    GraphStruct three("three", (INDEX) 3);
    EXPECT_THROW(GraphAlgorithms::AddRandomEdges(three, 4, 0), std::range_error);
    // partly filled graph: fill exactly the rest
    GraphStruct partial("partial", (INDEX) 6);
    partial.AddEdge(0, 1);
    partial.AddEdge(2, 3);
    GraphAlgorithms::AddRandomEdges(partial, 13, 3);
    EXPECT_EQ(partial.edges(), 15u);
    // same seed, same graph
    GraphStruct a("a", (INDEX) 50), b("b", (INDEX) 50);
    GraphAlgorithms::AddRandomEdges(a, 100, 11);
    GraphAlgorithms::AddRandomEdges(b, 100, 11);
    EXPECT_EQ(EdgeList(a), EdgeList(b));
    EXPECT_EQ(a.edges(), 100u);
}

TEST(P35Guards, AddRandomEdgesOnTinyGraphs) {
    GraphStruct empty;
    EXPECT_NO_THROW(GraphAlgorithms::AddRandomEdges(empty, 0, 0));
    EXPECT_THROW(GraphAlgorithms::AddRandomEdges(empty, 1, 0), std::range_error);
    GraphStruct single("single", (INDEX) 1);
    EXPECT_THROW(GraphAlgorithms::AddRandomEdges(single, 1, 0), std::range_error);
}

TEST(P35Guards, LargestConnectedComponentOfEmptyGraph) {
    GraphStruct empty;
    std::vector<bool> visited;
    std::vector<NodeId> nodes = {1, 2, 3};
    GraphAlgorithms::GetLargestConnectedComponent(empty, nodes, visited);
    EXPECT_TRUE(nodes.empty());
    GraphStruct component("x", (INDEX) 4);
    GraphAlgorithms::GetLargestConnectedComponent(empty, component, visited);
    EXPECT_EQ(component.nodes(), 0u);

    GraphExtended extended;
    nodes = {1, 2, 3};
    GraphAlgorithms::GetLargestConnectedComponent(extended, nodes);
    EXPECT_TRUE(nodes.empty());
}

TEST(P35Guards, LayeringOnDisconnectedGraph) {
    // {0-1-2} and {3-4}: the partition covers the component of the root only
    GraphStruct g("g", (INDEX) 5);
    g.AddEdge(0, 1);
    g.AddEdge(1, 2);
    g.AddEdge(3, 4);
    LayeringPartition partition(g, 0);
    EXPECT_EQ(partition.root_node_id(), 0u);
    EXPECT_EQ(partition.partitions.size(), 3u);
    EXPECT_EQ(partition.distances[3], static_cast<INDEX>(-1));
    LayeringTree tree(g, 0, 0);
    EXPECT_EQ(tree.tree.nodes(), 5u);
    EXPECT_EQ(tree.tree.edges(), 2u);
    // a forest must not claim to be a tree: GraphClosure takes a one-BFS shortcut on TREE graphs
    EXPECT_NE(tree.tree.GetType(), GraphType::TREE);
    GraphStruct circle = SimplePatterns::Circle(7);
    LayeringTree circle_tree(circle);
    EXPECT_TRUE(GraphFunctions::CheckTree(circle_tree.tree));
    EXPECT_EQ(circle_tree.tree.GetType(), GraphType::TREE);
    EXPECT_THROW(LayeringPartition(g, 17), std::out_of_range);
}

TEST(P35Guards, LayeringOnEmptyGraph) {
    GraphStruct empty;
    LayeringPartition partition(empty, static_cast<NodeId>(-1));
    EXPECT_TRUE(partition.partitions.empty());
    EXPECT_EQ(partition.root_node_id(), static_cast<NodeId>(-1));
    LayeringTree tree(empty);
    EXPECT_EQ(tree.tree.nodes(), 0u);
}

TEST(P35Guards, EvaluationRejectsUnimplementedTypeAndWritesNoFileByDefault) {
    GraphStruct g = SimplePatterns::Circle(6);
    EvaluateApproximations evaluation(g);
    ParametersEvaluation params;
    params.approximationType = ApproximationType::OUTERPLANAR_SPANNING_GRAPHS;
    EXPECT_THROW(evaluation.Evaluation(params), std::invalid_argument);

    // no output path: nothing is written (the old code wrote to ../out/ relative to the CWD)
    params.approximationType = ApproximationType::RANDOM_SPANNING_TREES;
    params.tree_number = 3;
    EXPECT_NO_THROW(evaluation.Evaluation(params));
    EXPECT_EQ(params.false_distances + params.correct_distances, 30u);

    // an output path that does not exist yet is created
    const std::string out = libgraph_test::OutDir("P35Evaluation") + "/nested/dir";
    params.output_path = out;
    params.store_all = true;
    params.approximationType = ApproximationType::LAYERING_TREE;
    evaluation.Evaluation(params);
    EXPECT_TRUE(std::filesystem::exists(out + "/layering_tree_evaluation.csv"));
    EXPECT_TRUE(std::filesystem::exists(out + "/layering_tree_distance_matrix.csv"));
}

TEST(P35Guards, EvaluationOnDegenerateGraphs) {
    for (INDEX n: {INDEX(0), INDEX(1)}) {
        GraphStruct g("g", n);
        EvaluateApproximations evaluation(g);
        for (auto type: {ApproximationType::RANDOM_SPANNING_TREES, ApproximationType::LAYERING_TREE}) {
            ParametersEvaluation params;
            params.approximationType = type;
            EXPECT_NO_THROW(evaluation.Evaluation(params));
            EXPECT_EQ(params.false_distances + params.correct_distances, 0u);
            EXPECT_EQ(params.mean_error, 0.0);
        }
    }
    // disconnected: unreachable pairs are skipped, pairs outside the layering root's component are reported
    GraphStruct g("g", (INDEX) 5);
    g.AddEdge(0, 1);
    g.AddEdge(1, 2);
    g.AddEdge(3, 4);
    EvaluateApproximations evaluation(g);
    ParametersEvaluation params;
    params.root_node_id = 0;
    evaluation.Evaluation(params);
    EXPECT_EQ(params.correct_distances + params.false_distances, 6u);
    EXPECT_EQ(params.unreachable_in_approximation, 2u);
    params.approximationType = ApproximationType::RANDOM_SPANNING_TREES;
    evaluation.Evaluation(params);
    EXPECT_EQ(params.correct_distances, 8u);
    EXPECT_EQ(params.unreachable_in_approximation, 0u);
}

// ---------------------------------------------------------------------------------------------------------
// P-36: DFSSpanningTree is a depth first search tree
// ---------------------------------------------------------------------------------------------------------

namespace {
    // Checks that tree is a spanning forest of g whose non-tree edges are all back edges (ancestor-descendant).
    void ExpectDfsForest(const GraphStruct &g, const GraphStruct &tree, const std::vector<INDEX> &depth, int components,
                         const std::string &context) {
        ASSERT_TRUE(IsSpanningSubgraph(g, tree)) << context;
        std::vector<bool> visited;
        std::vector<std::vector<NodeId>> cc;
        GraphAlgorithms::GetConnectedComponents(g, cc, visited);
        EXPECT_EQ((INDEX) components, cc.size()) << context;
        EXPECT_EQ(tree.edges(), g.nodes() - cc.size()) << context;
        // parent of each node: its tree neighbour with depth - 1
        std::vector<NodeId> parent(g.nodes(), static_cast<NodeId>(-1));
        for (NodeId u = 0; u < g.nodes(); ++u) {
            for (NodeId v: tree.get_neighbors(u)) {
                if (depth[v] + 1 == depth[u]) {
                    ASSERT_EQ(parent[u], static_cast<NodeId>(-1)) << context << ": two parents for " << u;
                    parent[u] = v;
                }
            }
            if (depth[u] != 0) {
                ASSERT_NE(parent[u], static_cast<NodeId>(-1)) << context << ": no parent for " << u;
            }
        }
        auto is_ancestor = [&](NodeId a, NodeId b) {
            while (b != static_cast<NodeId>(-1)) {
                if (a == b) return true;
                b = parent[b];
            }
            return false;
        };
        for (auto [u, v]: EdgeList(g)) {
            EXPECT_TRUE(is_ancestor(u, v) || is_ancestor(v, u)) << context << ": cross edge " << u << "-" << v;
        }
    }
}

TEST(P36DfsTree, TriangleGivesAPath) {
    GraphStruct triangle = SimplePatterns::Circle(3);
    GraphStruct tree;
    std::vector<bool> visited;
    std::vector<INDEX> distances;
    EXPECT_EQ(DFSSpanningTree(triangle, tree, 0, visited, distances), 1);
    std::vector<INDEX> degrees = {tree.degree(0), tree.degree(1), tree.degree(2)};
    std::sort(degrees.begin(), degrees.end());
    EXPECT_EQ(degrees, (std::vector<INDEX>{1, 1, 2}));
    EXPECT_EQ(tree.GetType(), GraphType::TREE);
}

TEST(P36DfsTree, OnlyBackEdgesOnRandomGraphs) {
    std::mt19937_64 gen(5);
    for (int trial = 0; trial < 300; ++trial) {
        const INDEX n = std::uniform_int_distribution<INDEX>(1, 30)(gen);
        const INDEX m = std::uniform_int_distribution<INDEX>(0, 3 * n)(gen);
        GraphStruct g = RandomGraph(n, m, gen);
        const bool deterministic = trial % 2 == 0;
        const NodeId root = trial % 3 == 0 ? static_cast<NodeId>(-1) : std::uniform_int_distribution<NodeId>(0, n - 1)(gen);
        GraphStruct tree;
        std::vector<bool> visited;
        std::vector<INDEX> distances;
        int components = DFSSpanningTree(g, tree, root, visited, distances, deterministic, trial);
        ExpectDfsForest(g, tree, distances, components, "GraphStruct trial " + std::to_string(trial));
        EXPECT_TRUE(std::all_of(visited.begin(), visited.end(), [](bool b) { return b; }));
        if (root != static_cast<NodeId>(-1)) {
            EXPECT_EQ(distances[root], 0u);
        }

        GraphExtended extended(g);
        GraphStruct tree2;
        int components2 = DFSSpanningTree(extended, tree2, root, deterministic, trial);
        ExpectDfsForest(g, tree2, extended._distances, components2, "GraphExtended trial " + std::to_string(trial));
        EXPECT_EQ(EdgeList(tree), EdgeList(tree2)) << "both overloads agree, trial " << trial;
    }
}

TEST(P36DfsTree, RandomRootAndInvalidRoot) {
    GraphStruct path = SimplePatterns::Path(9); // 10 nodes
    GraphStruct tree;
    std::vector<bool> visited;
    std::vector<INDEX> distances;
    // root -1 picks a random root (it used to write distances[-1])
    EXPECT_EQ(DFSSpanningTree(path, tree, static_cast<NodeId>(-1), visited, distances, false, 3), 1);
    EXPECT_EQ(tree.edges(), 9u);
    EXPECT_THROW(DFSSpanningTree(path, tree, 10, visited, distances), std::out_of_range);
    EXPECT_THROW(BFSSpanningTree(path, tree, 10, visited, distances), std::out_of_range);
    GraphExtended extended(path);
    EXPECT_THROW(DFSSpanningTree(extended, tree, 10), std::out_of_range);
    // an empty graph accepts any root
    GraphStruct empty;
    EXPECT_EQ(DFSSpanningTree(empty, tree, 0, visited, distances), 0);
    EXPECT_EQ(tree.nodes(), 0u);
}

TEST(P36DfsTree, GraphExtendedAfterAddNode) {
    // after AddNode the search tables of a GraphExtended are resized with _visited_id == 0 (P-15)
    GraphExtended g(SimplePatterns::Path(3)); // 4 nodes
    NodeId x = g.AddNode();
    g.AddEdge(3, x);
    GraphStruct tree;
    EXPECT_EQ(DFSSpanningTree(g, tree, 0), 1);
    EXPECT_EQ(tree.edges(), 4u);
    EXPECT_EQ(BFSSpanningTree(g, tree, 0), 1);
    EXPECT_EQ(tree.edges(), 4u);
}

TEST(P36DfsTree, SpanningTreesOnEmptyGraphAndForeignFiles) {
    GraphStruct empty;
    std::vector<GraphStruct> trees;
    BFSSpanningTrees(empty, trees, 3, 0);
    ASSERT_EQ(trees.size(), 3u);
    EXPECT_EQ(trees[0].nodes(), 0u);

    const std::string out = libgraph_test::OutDir("P36SpanningTrees") + "/sub";
    std::filesystem::create_directories(out);
    GraphStruct foreign = SimplePatterns::Path(3);
    foreign.Save({.graphPath = out + "/", .Name = "dataset", .Format = GraphFormat::BGFS});
    ASSERT_TRUE(std::filesystem::exists(out + "/dataset.bgfs"));
    GraphStruct g = SimplePatterns::Circle(5);
    BFSSpanningTrees(g, trees, 2, 0, out + "/");
    EXPECT_TRUE(std::filesystem::exists(out + "/dataset.bgfs"));
    EXPECT_TRUE(std::filesystem::exists(out + "/tree_0.bgfs"));
    EXPECT_TRUE(std::filesystem::exists(out + "/tree_1.bgfs"));
}

// ---------------------------------------------------------------------------------------------------------
// P-32 (algorithm part): IsOuterPlanar and IsMaximalOuterplanarSubgraph
// ---------------------------------------------------------------------------------------------------------

namespace {
    GraphStruct FromEdges(INDEX n, const std::vector<std::pair<NodeId, NodeId>> &edges) {
        GraphStruct g("g", n);
        for (auto [u, v]: edges) g.AddEdge(u, v);
        return g;
    }

    std::vector<NodePair> ReferenceMissingEdges(const GraphStruct &graph, const GraphStruct &subgraph) {
        // the pre-P-32 loop: re-test the whole graph for every candidate edge
        std::vector<NodePair> missing;
        GraphStruct check = subgraph;
        for (auto edge = graph.first_edge(); edge != graph.last_edge(); ++edge) {
            if ((*edge).first == (*edge).second || check.IsEdge(*edge)) continue;
            check.AddEdge(*edge);
            if (GraphAlgorithms::IsOuterPlanar(check)) {
                missing.emplace_back(*edge, false);
            } else {
                check.RemoveEdge(*edge);
            }
        }
        return missing;
    }
}

TEST(P32Outerplanarity, KnownGraphs) {
    GraphStruct k4 = FromEdges(4, {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}});
    EXPECT_FALSE(GraphAlgorithms::IsOuterPlanar(k4));
    GraphStruct k23 = FromEdges(5, {{0, 2}, {0, 3}, {0, 4}, {1, 2}, {1, 3}, {1, 4}});
    EXPECT_FALSE(GraphAlgorithms::IsOuterPlanar(k23));
    // fan / maximal outerplanar 6-cycle with chords 0-2, 0-3, 0-4
    GraphStruct fan = FromEdges(6, {{0, 1}, {1, 2}, {2, 3}, {3, 4}, {4, 5}, {5, 0}, {0, 2}, {0, 3}, {0, 4}});
    EXPECT_TRUE(GraphAlgorithms::IsOuterPlanar(fan));
    std::vector<NodePair> missing;
    EXPECT_TRUE(GraphAlgorithms::IsMaximalOuterplanarSubgraph(fan, fan, missing));
    EXPECT_TRUE(missing.empty());
    // K4 attached at an articulation point to a triangle: src/dst select the K4 block only
    GraphStruct both = FromEdges(6, {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}, {3, 4}, {4, 5}, {5, 3}});
    EXPECT_FALSE(GraphAlgorithms::IsOuterPlanar(both));
    EXPECT_FALSE(GraphAlgorithms::IsOuterPlanar(both, 0, 1));
    EXPECT_TRUE(GraphAlgorithms::IsOuterPlanar(both, 4, 5)) << "the triangle block is outerplanar";
}

TEST(P32Outerplanarity, MaximalityMatchesTheWholeGraphRecheck) {
    std::mt19937_64 gen(17);
    for (int trial = 0; trial < 150; ++trial) {
        const INDEX n = std::uniform_int_distribution<INDEX>(2, 14)(gen);
        GraphStruct g = RandomGraph(n, std::uniform_int_distribution<INDEX>(0, 3 * n)(gen), gen);
        OuterplanarSubgraphDFS dfs(g);
        GraphStruct sub;
        dfs.generate(sub, trial, false);
        // start from a sparser subgraph too, so that many edges are missing
        GraphStruct sparse = sub;
        for (auto [u, v]: EdgeList(sub)) {
            if (std::uniform_int_distribution<int>(0, 1)(gen) == 0) sparse.RemoveEdge(u, v);
        }
        for (GraphStruct *s: {&sub, &sparse}) {
            std::vector<NodePair> missing;
            const bool maximal = GraphAlgorithms::IsMaximalOuterplanarSubgraph(g, *s, missing);
            const auto expected = ReferenceMissingEdges(g, *s);
            ASSERT_EQ(missing.size(), expected.size()) << "trial " << trial;
            for (size_t i = 0; i < missing.size(); ++i) {
                EXPECT_EQ(missing[i].first(), expected[i].first()) << "trial " << trial;
                EXPECT_EQ(missing[i].second(), expected[i].second()) << "trial " << trial;
            }
            EXPECT_EQ(maximal, expected.empty() && GraphAlgorithms::IsOuterPlanar(*s)) << "trial " << trial;
        }
    }
    GraphStruct a("a", (INDEX) 3), b("b", (INDEX) 4);
    std::vector<NodePair> missing;
    EXPECT_THROW(GraphAlgorithms::IsMaximalOuterplanarSubgraph(a, b, missing), std::invalid_argument);
}

// ---------------------------------------------------------------------------------------------------------
// P-40: outerplanar statistics and the DFS outerplanar subgraph
// ---------------------------------------------------------------------------------------------------------

TEST(P40Statistics, TreesForestsAndEmptyGraphs) {
    for (GraphStruct g: {SimplePatterns::Path(2), SimplePatterns::StarGraph(6), GraphStruct("isolated", (INDEX) 4),
                         GraphStruct()}) {
        OuterplanarGraphStatistics stats(g);
        ASSERT_EQ(stats.ComponentNumber.size(), 1u);
        EXPECT_EQ(stats.ComponentNumber[0], 0.0);
        EXPECT_EQ(stats.BiggestComponent[0], 0.0);
        EXPECT_EQ(stats.FaceNumbers[0], 0.0);
        std::vector<std::string> headers, values;
        stats.evaluate(headers, values);
        EXPECT_EQ(headers.size(), values.size());
    }
}

TEST(P40Statistics, AccumulatesConsistently) {
    // triangle + square sharing node 2, plus a pendant edge
    GraphStruct g = FromEdges(7, {{0, 1}, {1, 2}, {2, 0}, {2, 3}, {3, 4}, {4, 5}, {5, 2}, {5, 6}});
    OuterplanarGraphStatistics stats(g);
    EXPECT_EQ(stats.ComponentNumber[0], 2.0);
    EXPECT_EQ(stats.BiggestComponent[0], 4.0);
    EXPECT_EQ(stats.FaceNumbers[0], 1.0);
    stats.getStatistics(SimplePatterns::Path(3));
    // every vector has one entry per graph
    EXPECT_EQ(stats.ComponentSizes.size(), 2u);
    EXPECT_EQ(stats.ComponentFaces.size(), 2u);
    EXPECT_EQ(stats.ComponentNumber.size(), 2u);
    OuterplanarGraphStatistics other(SimplePatterns::Circle(5));
    stats += other;
    EXPECT_EQ(stats.ComponentSizes.size(), 3u);
    EXPECT_EQ(stats.ComponentFaces.size(), 3u) << "+= used to drop ComponentFaces";
    EXPECT_EQ(stats.FaceNumbers.size(), 3u);
}

TEST(P40DfsSubgraph, CoversEveryComponent) {
    // three components: K4, a 5-cycle with a chord, and a path
    GraphStruct g = FromEdges(14, {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3},
                                   {4, 5}, {5, 6}, {6, 7}, {7, 8}, {8, 4}, {4, 6},
                                   {9, 10}, {10, 11}, {11, 12}, {12, 13}});
    OuterplanarSubgraphDFS dfs(g);
    for (int seed = 0; seed < 20; ++seed) {
        GraphStruct sub;
        dfs.generate(sub, seed, false);
        EXPECT_TRUE(IsSpanningSubgraph(g, sub));
        EXPECT_TRUE(GraphAlgorithms::IsOuterPlanar(sub));
        // a spanning forest at least: 14 nodes, 3 components
        EXPECT_GE(sub.edges(), 11u) << "seed " << seed;
        // the cycle with chord and the path are outerplanar, so they are kept completely
        EXPECT_TRUE(sub.IsEdge(4, 6) && sub.IsEdge(8, 4) && sub.IsEdge(12, 13)) << "seed " << seed;
        std::vector<NodePair> missing;
        EXPECT_TRUE(GraphAlgorithms::IsMaximalOuterplanarSubgraph(g, sub, missing)) << "seed " << seed;
    }
}

TEST(P40DfsSubgraph, RandomGraphsGiveOuterplanarSubgraphs) {
    std::mt19937_64 gen(23);
    for (int trial = 0; trial < 200; ++trial) {
        const INDEX n = std::uniform_int_distribution<INDEX>(1, 25)(gen);
        GraphStruct g = RandomGraph(n, std::uniform_int_distribution<INDEX>(0, 3 * n)(gen), gen);
        OuterplanarSubgraphDFS dfs(g);
        GraphStruct sub;
        dfs.generate(sub, trial, false);
        ASSERT_TRUE(IsSpanningSubgraph(g, sub)) << "trial " << trial;
        EXPECT_TRUE(GraphAlgorithms::IsOuterPlanar(sub)) << "trial " << trial;
        std::vector<bool> visited;
        std::vector<std::vector<NodeId>> cc;
        GraphAlgorithms::GetConnectedComponents(g, cc, visited);
        EXPECT_GE(sub.edges(), n - cc.size()) << "trial " << trial;
    }
}

TEST(P40DfsSubgraph, EmptyGraph) {
    GraphStruct empty;
    OuterplanarSubgraphDFS dfs(empty);
    GraphStruct sub("x", (INDEX) 3);
    dfs.generate(sub, 0, false);
    EXPECT_EQ(sub.nodes(), 0u);
    std::vector<GraphStruct> subgraphs;
    dfs.subgraphs(2, subgraphs, 0);
    EXPECT_EQ(subgraphs.size(), 2u);
}

TEST(P40DfsSubgraph, SubgraphsLeaveForeignFilesAlone) {
    const std::string out = libgraph_test::OutDir("P40Subgraphs") + "/data";
    std::filesystem::create_directories(out);
    GraphStruct foreign = SimplePatterns::Path(3);
    foreign.Save({.graphPath = out + "/", .Name = "my_dataset", .Format = GraphFormat::BGFS});
    foreign.Save({.graphPath = out + "/", .Name = "subgraph_7", .Format = GraphFormat::BGFS});
    foreign.Save({.graphPath = out + "/", .Name = "subgraph_x", .Format = GraphFormat::BGFS});
    GraphStruct g = SimplePatterns::ErdosRenyi(20, 40, 1, true);
    OuterplanarSubgraphDFS dfs(g);
    std::vector<GraphStruct> unused;
    dfs.subgraphs(2, unused, 0, out + "/");
    EXPECT_TRUE(std::filesystem::exists(out + "/my_dataset.bgfs"));
    EXPECT_TRUE(std::filesystem::exists(out + "/subgraph_x.bgfs"));
    EXPECT_FALSE(std::filesystem::exists(out + "/subgraph_7.bgfs")) << "an earlier run's output is replaced";
    EXPECT_TRUE(std::filesystem::exists(out + "/subgraph_0.bgfs"));
    EXPECT_TRUE(std::filesystem::exists(out + "/subgraph_1.bgfs"));
    // a directory that does not exist yet is created
    dfs.subgraphs(1, unused, 0, out + "/new/");
    EXPECT_TRUE(std::filesystem::exists(out + "/new/subgraph_0.bgfs"));
}

TEST(P40DfsSubgraph, DeleteThroughBasePointer) {
    static_assert(std::has_virtual_destructor_v<OuterplanarSubgraph>);
    GraphStruct g = SimplePatterns::Circle(5);
    std::unique_ptr<OuterplanarSubgraph> generator = std::make_unique<OuterplanarSubgraphDFS>(g);
    GraphStruct sub;
    generator->generate(sub, 0, false);
    EXPECT_EQ(sub.edges(), 5u);
}

// ---------------------------------------------------------------------------------------------------------
// P-33: OuterPlanarSubgraphMitchell
// ---------------------------------------------------------------------------------------------------------

TEST(P33Mitchell, OuterplanarInputsAreKeptCompletely) {
    // the two reported cases: a maximal outerplanar fan (kept 4 of 9 edges, two not in G) and two triangles joined
    // by a bridge (kept 1 of 7 edges)
    GraphStruct fan = FromEdges(6, {{0, 1}, {1, 2}, {2, 3}, {3, 4}, {4, 5}, {5, 0}, {0, 2}, {0, 3}, {0, 4}});
    GraphStruct triangles = FromEdges(6, {{0, 1}, {1, 2}, {2, 0}, {2, 3}, {3, 4}, {4, 5}, {5, 3}});
    for (GraphStruct *g: {&fan, &triangles}) {
        OuterPlanarSubgraphMitchell mitchell(*g);
        for (int seed = 0; seed < 10; ++seed) {
            GraphStruct sub;
            mitchell.generate(sub, seed, false);
            EXPECT_EQ(EdgeList(sub), EdgeList(*g)) << "seed " << seed;
        }
    }
}

TEST(P33Mitchell, RandomGraphsGiveMaximalOuterplanarSubgraphs) {
    std::mt19937_64 gen(77);
    for (int trial = 0; trial < 150; ++trial) {
        const INDEX n = std::uniform_int_distribution<INDEX>(1, 20)(gen);
        GraphStruct g = RandomGraph(n, std::uniform_int_distribution<INDEX>(0, 4 * n)(gen), gen);
        OuterPlanarSubgraphMitchell mitchell(g);
        GraphStruct sub;
        mitchell.generate(sub, trial, false);
        ASSERT_TRUE(IsSpanningSubgraph(g, sub)) << "edges not in G, trial " << trial;
        EXPECT_TRUE(GraphAlgorithms::IsOuterPlanar(sub)) << "trial " << trial;
        std::vector<NodePair> missing;
        EXPECT_TRUE(GraphAlgorithms::IsMaximalOuterplanarSubgraph(g, sub, missing)) << "trial " << trial;
        // same components as G: a spanning forest is always kept
        std::vector<bool> visited;
        std::vector<std::vector<NodeId>> cc;
        GraphAlgorithms::GetConnectedComponents(g, cc, visited);
        EXPECT_GE(sub.edges(), n - cc.size()) << "trial " << trial;
    }
}

TEST(P33Mitchell, RepeatedCallsAreIndependentAndDeterministic) {
    GraphStruct g = SimplePatterns::ErdosRenyi(30, 80, 2, true);
    OuterPlanarSubgraphMitchell mitchell(g);
    GraphStruct a, b, c;
    mitchell.generate(a, 5, false);
    mitchell.generate(c, 6, false);
    mitchell.generate(b, 5, false);
    EXPECT_EQ(EdgeList(a), EdgeList(b));
    OuterPlanarSubgraphMitchell other(g);
    GraphStruct d;
    other.generate(d, 5, false);
    EXPECT_EQ(EdgeList(a), EdgeList(d));
    // a non-empty output graph is reset
    GraphStruct dirty = SimplePatterns::Circle(30);
    mitchell.generate(dirty, 5, false);
    EXPECT_EQ(EdgeList(dirty), EdgeList(a));
    // through the base class interface
    std::vector<GraphStruct> subgraphs;
    mitchell.subgraphs(3, subgraphs, 1);
    ASSERT_EQ(subgraphs.size(), 3u);
    for (auto &s: subgraphs) {
        EXPECT_TRUE(IsSpanningSubgraph(g, s));
        EXPECT_TRUE(GraphAlgorithms::IsOuterPlanar(s));
    }
}

TEST(P33Mitchell, EmptyAndDisconnectedGraphs) {
    GraphStruct empty;
    OuterPlanarSubgraphMitchell mitchell(empty);
    GraphStruct sub("x", (INDEX) 4);
    mitchell.generate(sub, 0, false);
    EXPECT_EQ(sub.nodes(), 0u);
    // K4 + an isolated node + a triangle
    GraphStruct g = FromEdges(8, {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}, {5, 6}, {6, 7}, {7, 5}});
    OuterPlanarSubgraphMitchell m2(g);
    m2.generate(sub, 0, false);
    EXPECT_EQ(sub.nodes(), 8u);
    EXPECT_EQ(sub.edges(), 5u + 3u) << "K4 minus one edge is maximal outerplanar; the triangle is kept";
    EXPECT_TRUE(GraphAlgorithms::IsOuterPlanar(sub));
}

// ---------------------------------------------------------------------------------------------------------
// P-35: every entry point accepts a graph without nodes
// ---------------------------------------------------------------------------------------------------------

TEST(P35Guards, EveryEntryPointAcceptsAnEmptyGraph) {
    GraphStruct empty;
    std::vector<bool> visited;
    std::vector<INDEX> distances;
    std::vector<std::vector<NodeId>> components;
    std::vector<GraphStruct> graphs;
    GraphStruct tree;
    GraphExtended extended;
    EXPECT_NO_THROW(GraphAlgorithms::GetBiconnectedComponents(empty, components));
    EXPECT_TRUE(components.empty());
    EXPECT_NO_THROW(GraphAlgorithms::GetBiconnectedComponents(empty, graphs));
    EXPECT_NO_THROW(GraphAlgorithms::GetBiconnectedComponents(extended, components));
    EXPECT_EQ(GraphAlgorithms::GetConnectedComponents(empty, components, visited), 0u);
    EXPECT_EQ(GraphAlgorithms::GetConnectedComponents(extended, components), 0u);
    EXPECT_TRUE(GraphAlgorithms::IsOuterPlanar(empty));
    std::vector<NodePair> missing;
    EXPECT_TRUE(GraphAlgorithms::IsMaximalOuterplanarSubgraph(empty, empty, missing));
    EXPECT_EQ(BFSSpanningTree(empty, tree, static_cast<NodeId>(-1), visited, distances), 0);
    EXPECT_EQ(BFSSpanningTree(extended, tree, static_cast<NodeId>(-1)), 0);
    EXPECT_EQ(DFSSpanningTree(empty, tree, static_cast<NodeId>(-1), visited, distances), 0);
    EXPECT_EQ(DFSSpanningTree(extended, tree, static_cast<NodeId>(-1)), 0);
    BFSSpanningTrees(extended, graphs, 2, 0);
    EXPECT_EQ(graphs.size(), 2u);
    OuterplanarGraphStatistics stats(empty);
    EXPECT_EQ(stats.ComponentNumber.size(), 1u);
    OuterplanarGraphData data(empty);
    EXPECT_TRUE(data.Components.empty());

    GraphClosure closure(empty);
    GraphClosureParameters params;
    EXPECT_NO_THROW(closure.closure(params));
    EXPECT_TRUE(params.closed_set.empty());
    params.input_set = {0};
    EXPECT_THROW(closure.closure(params), std::out_of_range);

    CoreAlgorithmParameters random_params;
    EXPECT_NO_THROW(CoreRandomAlgorithm(empty).Run(random_params));
    CoreGrowAlgorithmParameters grow_params;
    EXPECT_NO_THROW(CoreGrowAlgorithm(empty).Run(grow_params));
}
