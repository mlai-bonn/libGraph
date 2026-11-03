//
// Regression tests for the Phase 3 algorithm fixes of PLAN.md (P-32 .. P-36, P-40).
//

#include <algorithm>
#include <functional>
#include <map>
#include <numeric>
#include <random>
#include <set>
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
