//
// ChoPS extensions of Hops: plans (root + spanning tree of the pattern), their validation, and the weight
// w_pi(phi) of an arbitrary embedding phi under an arbitrary plan (eq. (weight) of the ChoPS paper).
//
// A plan is an out-arborescence T of the pattern (arcs directed away from the root). The sampler processes T in the
// BFS order of RootedPattern: for every inner vertex u (in BFS order) the children of u are drawn as one block
// (labelled runs: one block per child label), uniformly without replacement among the a free neighbours of phi(u),
// and the sample is multiplied by the falling factorial a^(c). Here
//     a = d(phi(u)) - |{x placed before the block : phi(x) adjacent to phi(u)}|
// (labelled: neighbours with the label of the block only). Plan::Product reproduces exactly this rule, so
// w_pi(phi) = InverseRootProbability(phi(r)) * Plan::Product(phi) is the inverse of the probability with which the
// sampler returns phi (Theorem "exact moments").
//

#ifndef HOPS_HOPSPLAN_H
#define HOPS_HOPSPLAN_H

#include <algorithm>
#include <bit>
#include <cstdint>
#include <deque>
#include <functional>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
#include "GraphDataStructures/GraphBase.h"
#include "GraphDataStructures/GraphDirectedBase.h"
#include "HopsOptions.h"
#include "RootedPattern.h"

namespace hops_plan {

    /// patterns with more vertices are rejected by Plan / ImageAdjacency (64-bit vertex masks)
    inline constexpr INDEX max_pattern_size = 64;
    inline constexpr NodeId no_node = std::numeric_limits<NodeId>::max();

    /// falling factorial a (a-1) ... (a-c+1) as long double (0 if a < c)
    inline long double FallingFactorial(const long double a, const INDEX c) {
        long double result = 1;
        for (INDEX i = 0; i < c; ++i) {
            const long double factor = a - (long double) i;
            if (factor <= 0) {
                return 0;
            }
            result *= factor;
        }
        return result;
    }

    /// number of entries of v in the sorted row (counts multi-edges and self-loops like the sampler's scan)
    inline INDEX RowCount(const Nodes& row, const NodeId v) {
        const auto range = std::equal_range(row.begin(), row.end(), v);
        return static_cast<INDEX>(range.second - range.first);
    }

    /// true if x and y are adjacent (binary search in the shorter sorted row)
    inline bool Adjacent(const GraphStruct& graph, const NodeId x, const NodeId y) {
        const Nodes& rx = graph.get_neighbors(x);
        const Nodes& ry = graph.get_neighbors(y);
        return rx.size() <= ry.size() ? std::binary_search(rx.begin(), rx.end(), y) : std::binary_search(ry.begin(), ry.end(), x);
    }

    // ------------------------------------------------------------------------------------------------ plan trees

    /// the root of the plain sampler (MAX_DEGREE): the first pattern vertex of maximum degree
    inline NodeId DefaultRoot(const GraphStruct& pattern) {
        NodeId root = 0;
        INDEX best = 0;
        for (NodeId u = 0; u < pattern.nodes(); ++u) {
            if (pattern.degree(u) > best) {
                best = pattern.degree(u);
                root = u;
            }
        }
        return root;
    }

    /// the first pattern vertex of minimum degree (a leaf if the pattern is a tree with at least two vertices)
    inline NodeId LeafRoot(const GraphStruct& pattern) {
        NodeId root = 0;
        INDEX best = std::numeric_limits<INDEX>::max();
        for (NodeId u = 0; u < pattern.nodes(); ++u) {
            if (pattern.degree(u) < best) {
                best = pattern.degree(u);
                root = u;
            }
        }
        return root;
    }

    inline DGraphStruct EmptyTree(const GraphStruct& pattern, const std::string& suffix) {
        return DGraphStruct(pattern.GetName() + suffix, pattern.nodes(), pattern.labels());
    }

    /// BFS tree of the pattern from root (the tree of the plain sampler)
    inline DGraphStruct BfsTree(const GraphStruct& pattern, const NodeId root) {
        return DGraphStruct::GetBFSTree(pattern, root);
    }

    /// DFS tree of the pattern from root, neighbours visited in ascending order
    inline DGraphStruct DfsTree(const GraphStruct& pattern, const NodeId root) {
        if (root >= pattern.nodes()) {
            throw std::out_of_range("DfsTree: root is not a pattern vertex");
        }
        DGraphStruct tree = EmptyTree(pattern, "_DFS_Tree");
        std::vector<char> seen(pattern.nodes(), 0);
        // explicit stack of (vertex, next neighbour position)
        std::vector<std::pair<NodeId, INDEX>> stack{{root, 0}};
        seen[root] = 1;
        while (!stack.empty()) {
            auto& [u, next] = stack.back();
            const Nodes& row = pattern.get_neighbors(u);
            while (next < row.size() && seen[row[next]]) {
                ++next;
            }
            if (next == row.size()) {
                stack.pop_back();
                continue;
            }
            const NodeId v = row[next];
            ++next;
            seen[v] = 1;
            tree.AddEdge(u, v, CheckExistence(false));
            stack.emplace_back(v, 0);
        }
        return tree;
    }

    /// a Hamiltonian path of the pattern starting at root (backtracking, neighbours ascending); false if none exists
    inline bool HamiltonianPath(const GraphStruct& pattern, const NodeId root, std::vector<NodeId>& path) {
        const INDEX k = pattern.nodes();
        path.assign(1, root);
        std::vector<char> used(k, 0);
        used[root] = 1;
        std::function<bool()> extend = [&]() {
            if (path.size() == k) {
                return true;
            }
            for (const NodeId v : pattern.get_neighbors(path.back())) {
                if (used[v]) continue;
                used[v] = 1;
                path.push_back(v);
                if (extend()) return true;
                path.pop_back();
                used[v] = 0;
            }
            return false;
        };
        return extend();
    }

    /// the Hamiltonian path plan: from root if given (throws if no Hamiltonian path starts there), otherwise from the
    /// first vertex of minimum degree that starts one (for K_k: vertex 0); throws if the pattern has none
    inline DGraphStruct HamiltonianPathTree(const GraphStruct& pattern, const NodeId root = no_node) {
        std::vector<NodeId> starts;
        if (root != no_node) {
            if (root >= pattern.nodes()) throw std::out_of_range("HamiltonianPathTree: root is not a pattern vertex");
            starts.push_back(root);
        } else {
            for (NodeId u = 0; u < pattern.nodes(); ++u) starts.push_back(u);
            std::stable_sort(starts.begin(), starts.end(), [&pattern](NodeId a, NodeId b) { return pattern.degree(a) < pattern.degree(b); });
        }
        std::vector<NodeId> path;
        for (const NodeId start : starts) {
            if (HamiltonianPath(pattern, start, path)) {
                DGraphStruct tree = EmptyTree(pattern, "_Path_Tree");
                for (size_t i = 1; i < path.size(); ++i) {
                    tree.AddEdge(path[i - 1], path[i], CheckExistence(false));
                }
                return tree;
            }
        }
        throw std::invalid_argument("HamiltonianPathTree: the pattern has no Hamiltonian path" +
                                    std::string(root != no_node ? " starting at the given root" : ""));
    }

    /// orients an undirected spanning tree (given by its edge list) away from root
    inline DGraphStruct OrientTree(const GraphStruct& pattern, const std::vector<std::pair<NodeId, NodeId>>& edges, const NodeId root, const std::string& suffix) {
        const INDEX k = pattern.nodes();
        std::vector<std::vector<NodeId>> adj(k);
        for (const auto& [a, b] : edges) {
            adj[a].push_back(b);
            adj[b].push_back(a);
        }
        DGraphStruct tree = EmptyTree(pattern, suffix);
        std::vector<char> seen(k, 0);
        std::deque<NodeId> queue{root};
        seen[root] = 1;
        while (!queue.empty()) {
            const NodeId u = queue.front();
            queue.pop_front();
            std::sort(adj[u].begin(), adj[u].end());
            for (const NodeId v : adj[u]) {
                if (!seen[v]) {
                    seen[v] = 1;
                    tree.AddEdge(u, v, CheckExistence(false));
                    queue.push_back(v);
                }
            }
        }
        return tree;
    }

    /// a uniformly random spanning tree of the (connected) pattern by Wilson's algorithm, oriented away from root;
    /// root == no_node: a uniformly random root. Deterministic for a given seed.
    inline DGraphStruct RandomSpanningTree(const GraphStruct& pattern, NodeId root, const UInt64 seed) {
        const INDEX k = pattern.nodes();
        if (k == 0) throw std::invalid_argument("RandomSpanningTree: empty pattern");
        std::mt19937_64 gen(seed);
        if (root == no_node) {
            root = std::uniform_int_distribution<NodeId>(0, k - 1)(gen);
        } else if (root >= k) {
            throw std::out_of_range("RandomSpanningTree: root is not a pattern vertex");
        }
        std::vector<char> inTree(k, 0);
        std::vector<NodeId> next(k, no_node);
        inTree[root] = 1;
        std::vector<std::pair<NodeId, NodeId>> edges;
        for (NodeId start = 0; start < k; ++start) {
            // loop-erased random walk from start until the tree is hit (the last exit of every vertex is kept)
            NodeId u = start;
            while (!inTree[u]) {
                const Nodes& row = pattern.get_neighbors(u);
                if (row.empty()) throw std::invalid_argument("RandomSpanningTree: the pattern is not connected");
                next[u] = row[std::uniform_int_distribution<size_t>(0, row.size() - 1)(gen)];
                u = next[u];
            }
            u = start;
            while (!inTree[u]) {
                inTree[u] = 1;
                edges.emplace_back(u, next[u]);
                u = next[u];
            }
        }
        return OrientTree(pattern, edges, root, "_Random_Tree");
    }

    /// The root of an out-arborescence (the vertex of in-degree 0), no_node if there is none or more than one.
    inline NodeId TreeRoot(const DGraphStruct& tree) {
        std::vector<INDEX> in(tree.nodes(), 0);
        for (NodeId u = 0; u < tree.nodes(); ++u) {
            for (const NodeId v : tree.get_neighbors(u)) ++in[v];
        }
        NodeId root = no_node;
        for (NodeId u = 0; u < tree.nodes(); ++u) {
            if (in[u] == 0) {
                if (root != no_node) return no_node;
                root = u;
            }
        }
        return root;
    }

    /// Checks that tree is a plan for pattern: same vertex set, k - 1 arcs, every arc an edge of the pattern, one
    /// vertex (the root) of in-degree 0 and in-degree 1 everywhere else, every vertex reachable from the root. Then the
    /// BFS order of the tree (the order the sampler uses) has every vertex after its parent. Returns "" if valid,
    /// otherwise the reason.
    inline std::string ValidatePlanTree(const GraphStruct& pattern, const DGraphStruct& tree) {
        const INDEX k = pattern.nodes();
        if (tree.nodes() != k) return "the tree has " + std::to_string(tree.nodes()) + " vertices, the pattern " + std::to_string(k);
        INDEX arcs = 0;
        std::vector<INDEX> in(k, 0);
        for (NodeId u = 0; u < k; ++u) {
            for (const NodeId v : tree.get_neighbors(u)) {
                ++arcs;
                ++in[v];
                if (u == v) return "the tree has a loop at " + std::to_string(u);
                if (!pattern.IsEdge(u, v)) return "the arc " + std::to_string(u) + "->" + std::to_string(v) + " is not a pattern edge";
            }
        }
        if (arcs + 1 != k) return "the tree has " + std::to_string(arcs) + " arcs, a spanning tree needs " + std::to_string(k - 1);
        const NodeId root = TreeRoot(tree);
        if (root == no_node) return "the tree needs exactly one vertex of in-degree 0 (the root)";
        for (NodeId u = 0; u < k; ++u) {
            if (u != root && in[u] != 1) return "vertex " + std::to_string(u) + " has in-degree " + std::to_string(in[u]) + " (arcs must point away from the root)";
        }
        std::vector<char> seen(k, 0);
        std::deque<NodeId> queue{root};
        seen[root] = 1;
        INDEX reached = 1;
        while (!queue.empty()) {
            const NodeId u = queue.front();
            queue.pop_front();
            for (const NodeId v : tree.get_neighbors(u)) {
                if (!seen[v]) {
                    seen[v] = 1;
                    ++reached;
                    queue.push_back(v);
                }
            }
        }
        if (reached != k) return "not every vertex is reachable from the root";
        return "";
    }

    /// Checks an explicit vertex order for a tree: a permutation of the vertices that starts at the root and has every
    /// vertex after its parent. (Hops itself always uses the BFS order of the tree, which satisfies this.)
    inline std::string ValidatePlanOrder(const DGraphStruct& tree, const std::vector<NodeId>& order) {
        const INDEX k = tree.nodes();
        if (order.size() != k) return "the order has the wrong length";
        std::vector<INDEX> position(k, no_node);
        for (INDEX i = 0; i < k; ++i) {
            if (order[i] >= k || position[order[i]] != no_node) return "the order is not a permutation";
            position[order[i]] = i;
        }
        if (order.empty() || order[0] != TreeRoot(tree)) return "the order must start at the root";
        for (NodeId u = 0; u < k; ++u) {
            for (const NodeId v : tree.get_neighbors(u)) {
                if (position[u] >= position[v]) return "vertex " + std::to_string(v) + " comes before its parent " + std::to_string(u);
            }
        }
        return "";
    }

    /// Builds the tree of a plan type. root: the requested root (no_node: the rule of the type). DEFAULT gives the
    /// BFS tree from root or from DefaultRoot (the unlabelled rule; Hops applies its labelled rule itself).
    inline DGraphStruct BuildPlanTree(const GraphStruct& pattern, const PLAN_TYPE type, const NodeId root = no_node, const UInt64 seed = 0) {
        if (pattern.nodes() == 0) throw std::invalid_argument("BuildPlanTree: empty pattern");
        if (root != no_node && root >= pattern.nodes()) throw std::out_of_range("BuildPlanTree: root is not a pattern vertex");
        switch (type) {
            case PLAN_TYPE::DEFAULT:
                return BfsTree(pattern, root == no_node ? DefaultRoot(pattern) : root);
            case PLAN_TYPE::LEAF_ROOT:
                return BfsTree(pattern, root == no_node ? LeafRoot(pattern) : root);
            case PLAN_TYPE::DFS:
                return DfsTree(pattern, root == no_node ? DefaultRoot(pattern) : root);
            case PLAN_TYPE::HAMILTONIAN_PATH:
                return HamiltonianPathTree(pattern, root);
            case PLAN_TYPE::RANDOM_TREE:
                return RandomSpanningTree(pattern, root, seed);
        }
        throw std::invalid_argument("BuildPlanTree: unknown plan type");
    }

    // ------------------------------------------------------------------------------------------------ root candidates

    /// The root candidates R of a plan with pattern root `root`, by the rule of Hops::PatternPreprocessing: unlabelled,
    /// host degree >= pattern degree of the root; labelled, the label of the root and no label with fewer neighbours
    /// than the root has in the pattern. Every root image of an embedding of the pattern lies in R, for every plan.
    inline Nodes RootCandidates(const GraphStruct& graph, const GraphStruct& pattern, const NodeId root, const LABEL_TYPE labelType) {
        Nodes candidates;
        if (labelType == LABEL_TYPE::UNLABELED) {
            for (NodeId v = 0; v < graph.nodes(); ++v) {
                if (graph.degree(v) >= pattern.degree(root)) candidates.push_back(v);
            }
        } else {
            const auto it = graph.labelMap.find(pattern.label(root));
            if (it != graph.labelMap.end()) {
                for (const NodeId v : it->second) {
                    if (!pattern.isBigger(graph, v, root)) candidates.push_back(v);
                }
            }
        }
        return candidates;
    }

    // ------------------------------------------------------------------------------------------------ weights

    /// The degrees, labels and the adjacency matrix (bit masks) of the images of a map phi: V(H) -> V(G), indexed by
    /// pattern vertex. adjacency[i] bit j: phi(i) and phi(j) adjacent in G (bit i of row i: self-loop at phi(i)).
    /// Building it costs at most k(k+1)/2 adjacency tests by binary search (O(k^2 log Delta)); pattern edges are
    /// assumed present (pass knownEdges = nullptr to test them too).
    struct ImageAdjacency {
        INDEX k = 0;
        std::vector<NodeId> image;
        std::vector<INDEX> degree;
        std::vector<Label> label;
        std::vector<std::uint64_t> adjacency;

        void Build(const GraphStruct& graph, const NodeId* phi, const INDEX size, const GraphStruct* knownEdges = nullptr, const bool labelled = false) {
            if (size > max_pattern_size) throw std::invalid_argument("ImageAdjacency: patterns with more than 64 vertices are not supported");
            k = size;
            image.assign(phi, phi + size);
            degree.resize(size);
            adjacency.assign(size, 0);
            if (labelled) label.resize(size);
            for (INDEX i = 0; i < size; ++i) {
                degree[i] = graph.degree(image[i]);
                if (labelled) label[i] = graph.label(image[i]);
                if (RowCount(graph.get_neighbors(image[i]), image[i]) > 0) adjacency[i] |= std::uint64_t{1} << i;
                for (INDEX j = i + 1; j < size; ++j) {
                    const bool edge = (knownEdges != nullptr && knownEdges->IsEdge(i, j)) || Adjacent(graph, image[i], image[j]);
                    if (edge) {
                        adjacency[i] |= std::uint64_t{1} << j;
                        adjacency[j] |= std::uint64_t{1} << i;
                    }
                }
            }
        }
    };

    /// A plan as the sampler processes it (built from the same RootedPattern as Hops, so the order is identical).
    class Plan {
    public:
        struct Group {
            NodeId parent = 0;       ///< pattern vertex whose children are drawn
            Label label = 0;         ///< label of the children (labelled plans only)
            INDEX count = 0;         ///< number of children c
            INDEX placedBefore = 0;  ///< number of pattern vertices placed before the block (a prefix of order)
            std::uint64_t placedMask = 0; ///< these vertices as a mask over pattern vertices
        };

        Plan() = default;
        /// tree: an out-arborescence of the pattern (see ValidatePlanTree); labelled: children grouped by label as in
        /// Hops::LabeledEmbeddings
        Plan(const GraphStruct& pattern, const DGraphStruct& tree, const bool labelled = false) : labelled(labelled) {
            const std::string error = ValidatePlanTree(pattern, tree);
            if (!error.empty()) throw std::invalid_argument("Plan: invalid spanning tree: " + error);
            k = pattern.nodes();
            if (k > max_pattern_size) throw std::invalid_argument("Plan: patterns with more than 64 vertices are not supported");
            root = TreeRoot(tree);
            DGraphStruct copy(tree);
            const RootedPattern rooted(copy, root, labelled ? LABEL_TYPE::LABELED_SPARSE : LABEL_TYPE::UNLABELED, pattern.labels());
            order.assign(k, 0);
            position.assign(k, 0);
            parent.assign(k, no_node);
            for (NodeId u = 0; u < k; ++u) {
                position[u] = rooted.GetBFSOrderIndexByNodeId(u);
                order[position[u]] = u;
            }
            for (size_t i = 0; i < rooted.BFSOrder.size(); ++i) {
                const auto& [p, children] = rooted.BFSOrder[i];
                for (const NodeId c : children) parent[c] = p;
                const INDEX before = position[children.front()];
                std::uint64_t mask = 0;
                for (INDEX j = 0; j < before; ++j) mask |= std::uint64_t{1} << order[j];
                if (!labelled) {
                    groups.push_back({p, 0, children.size(), before, mask});
                } else {
                    for (const auto& [label, nodes] : rooted.BFSOrderLabelMap[i]) {
                        groups.push_back({p, label, nodes.size(), before, mask});
                    }
                }
                if (p == root) rootChildren = children.size();
            }
        }

        /// prod over the blocks of a^(c) for the map u -> image index perm[u] of img (perm == nullptr: identity, i.e.
        /// the map phi of img itself; perm = g: phi o g). 0 if some block has fewer free neighbours than children
        /// (then the map is not in the support of the plan). Labelled plans need graph for the labelled degrees and an
        /// img built with labels.
        long double Product(const ImageAdjacency& img, const NodeId* perm = nullptr, const GraphStruct* graph = nullptr) const {
            long double product = 1;
            for (const Group& group : groups) {
                const INDEX p = perm == nullptr ? group.parent : perm[group.parent];
                std::uint64_t placed = group.placedMask;
                if (perm != nullptr) {
                    placed = 0;
                    for (INDEX j = 0; j < group.placedBefore; ++j) placed |= std::uint64_t{1} << perm[order[j]];
                }
                long double a = 0;
                if (!labelled) {
                    a = (long double) img.degree[p] - (long double) std::popcount(img.adjacency[p] & placed);
                } else {
                    std::uint64_t sameLabel = 0;
                    for (INDEX j = 0; j < img.k; ++j) {
                        if (img.label[j] == group.label) sameLabel |= std::uint64_t{1} << j;
                    }
                    a = (long double) graph->degree(img.image[p], group.label) - (long double) std::popcount(img.adjacency[p] & placed & sameLabel);
                }
                if (a < (long double) group.count) return 0;
                product *= FallingFactorial(a, group.count);
            }
            return product;
        }

        /// the factor of the root block(s) for root image v, nothing else placed: the weight of v under the root
        /// distribution DEGREE (exact falling factorials; Hops itself uses its log table)
        long double RootBlockWeight(const GraphStruct& graph, const NodeId v) const {
            long double product = 1;
            const INDEX loop = RowCount(graph.get_neighbors(v), v);
            for (const Group& group : groups) {
                if (group.parent != root) continue;
                long double a = labelled ? (long double) graph.degree(v, group.label) - (graph.label(v) == group.label ? (long double) loop : 0)
                                         : (long double) graph.degree(v) - (long double) loop;
                product *= FallingFactorial(a, group.count);
            }
            return product;
        }

        INDEX k = 0;
        NodeId root = 0;
        bool labelled = false;
        INDEX rootChildren = 0;
        std::vector<NodeId> order;     ///< pattern vertices in the order of the sampler (BFS order of the tree)
        std::vector<INDEX> position;   ///< position[u]: index of u in order (= RootedPattern::BFSOrderIndex)
        std::vector<NodeId> parent;    ///< parent in the tree (no_node for the root)
        std::vector<Group> groups;     ///< the blocks in processing order
    };

} // namespace hops_plan

#endif //HOPS_HOPSPLAN_H
