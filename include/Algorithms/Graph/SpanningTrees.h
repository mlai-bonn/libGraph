//
// Created by florian on 23.10.23.
//

#ifndef TESTGRAPHLIB_SPANNINGTREES_H
#define TESTGRAPHLIB_SPANNINGTREES_H


#include <algorithm>
#include <deque>
#include <filesystem>
#include <limits>
#include <numeric>
#include <queue>
#include <random>
#include <regex>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include "GraphDataStructures/GraphBase.h"
#include "GraphDataStructures/GraphExtended.h"

/**
 * @brief Generates a breadth first search spanning tree of the given _graph.
 * @param graph The _graph to generate the spanning tree from.
 * @param tree The resulting spanning tree.
 * @param root_node_id The root node of the spanning tree.
 * @param deterministic If true, the algorithm will use the neighbors in the order they are stored in the _graph, otherwise it will use a random order. The random order is a little bit slower. If the order does not play a role deterministic = true should be used.
 * @param seed The _seed for the random number generator. Only used if deterministic = false.
 * @return The number of components in the _graph.
 */
inline int BFSSpanningTree(const GraphStruct& graph, GraphStruct& tree, NodeId root_node_id, std::vector<bool>& visited, std::vector<INDEX>& distances, bool deterministic = true, int seed = 0);

/**
 * @brief Generates a depth first search spanning tree of the given _graph.
 * @param graph The _graph to generate the spanning tree from.
 * @param tree The resulting spanning tree.
 * @param root_node_id The root node of the spanning tree.
 * @param deterministic If true, the algorithm will use the neighbors in the order they are stored in the _graph, otherwise it will use a random order. The random order is a little bit slower. If the order does not play a role deterministic = true should be used.
 * @param seed The _seed for the random number generator. Only used if deterministic = false.
  * @return The number of components in the _graph.
 */
inline int DFSSpanningTree(const GraphStruct& graph, GraphStruct& tree, NodeId root_node_id, std::vector<bool>& visited, std::vector<INDEX>& distances, bool deterministic = true, int seed = 0);

/**
 * @brief Generates a breadth first search spanning tree of the given _graph.
 * @param graph The _graph to generate the spanning tree from.
 * @param tree The resulting spanning tree.
 * @param root_node_id The root node of the spanning tree.
 * @param deterministic If true, the algorithm will use the neighbors in the order they are stored in the _graph, otherwise it will use a random order. The random order is a little bit slower. If the order does not play a role deterministic = true should be used.
 * @param seed The _seed for the random number generator. Only used if deterministic = false.
 * @return The number of components in the _graph.
 */
inline int BFSSpanningTree(GraphExtended& graph, GraphStruct& tree, NodeId root_node_id, bool deterministic = true, int seed = 0);

/**
 * @brief Generates a depth first search spanning tree of the given _graph.
 * @param graph The _graph to generate the spanning tree from.
 * @param tree The resulting spanning tree.
 * @param root_node_id The root node of the spanning tree.
 * @param deterministic If true, the algorithm will use the neighbors in the order they are stored in the _graph, otherwise it will use a random order. The random order is a little bit slower. If the order does not play a role deterministic = true should be used.
 * @param seed The _seed for the random number generator. Only used if deterministic = false.
  * @return The number of components in the _graph.
 */
inline int DFSSpanningTree(GraphExtended& graph, GraphStruct& tree, NodeId root_node_id, bool deterministic = true, int seed = 0);

inline void BFSSpanningTrees(const GraphStruct& graph, std::vector<GraphStruct>& trees, int tree_number, int seed, const std::string& output_path = "");

inline void BFSSpanningTrees(GraphExtended& graph, std::vector<GraphStruct>& trees, int tree_number, int seed, const std::string& output_path = "");

namespace spanning_tree_detail {
    // GraphExtended::ResetSearchInformation leaves _visited_id == 0 with every _visited entry 0 after a resize,
    // which marks all nodes as visited (P-15). Bump the id in that case.
    inline void ResetSearch(GraphExtended &graph) {
        graph.ResetSearchInformation();
        if (graph._visited_id == 0) {
            ++graph._visited_id;
        }
    }

    inline void CheckRoot(const GraphStruct &graph, NodeId root_node_id, const std::string &where) {
        if (root_node_id != static_cast<NodeId>(-1) && root_node_id >= graph.nodes()) {
            throw std::out_of_range(where + ": root node " + std::to_string(root_node_id) + " is not a node of the graph");
        }
    }

    // Removes the files <prefix><number>.bgfs written by an earlier run, and nothing else; creates the directory.
    inline void PrepareOutputDirectory(const std::string &out_path, const std::string &prefix) {
        std::filesystem::create_directories(out_path);
        const std::regex own_file(prefix + "[0-9]+\\.bgfs");
        for (const auto &entry : std::filesystem::directory_iterator(out_path)) {
            if (entry.is_regular_file() && std::regex_match(entry.path().filename().string(), own_file)) {
                std::filesystem::remove(entry.path());
            }
        }
    }
}


inline int BFSSpanningTree(const GraphStruct& graph, GraphStruct& tree, NodeId root_node_id, std::vector<bool>& visited, std::vector<INDEX>& distances, bool deterministic, int seed){
    int components = 0;
    tree = GraphStruct("Tree", graph.nodes());
    if (graph.nodes() > 0) {
        ++components;
        spanning_tree_detail::CheckRoot(graph, root_node_id, "BFSSpanningTree");

        if (visited.size() != graph.nodes()) {
            visited.resize(graph.nodes(), false);
            std::fill(visited.begin(), visited.end(), false);
        } else {
            std::fill(visited.begin(), visited.end(), false);
        }
        if (distances.size() != graph.nodes()) {
            distances.resize(graph.nodes(), -1);
            std::fill(distances.begin(), distances.end(), -1);
        } else {
            std::fill(distances.begin(), distances.end(), -1);
        }


        std::mt19937_64 generator(seed);
        if (root_node_id == static_cast<NodeId>(-1)){
            root_node_id = std::uniform_int_distribution<NodeId>(0, graph.nodes() - 1)(generator);
        }
        std::queue<NodeId> queue;
        INDEX number_nodes_visited = 0;
        std::vector<NodeId> unvisited_nodes;
        queue.push(root_node_id);
        distances[root_node_id] = 0;
        visited[root_node_id] = true;


        std::vector<NodeId> non_deterministic = std::vector<NodeId>();
        std::deque<std::pair<NodeId, NodeId>> swap_pairs;
        if (!deterministic) {
            non_deterministic.resize(graph.maxDegree, 0);
            std::iota(non_deterministic.begin(), non_deterministic.end(), 0);
        }

        while (!queue.empty() || number_nodes_visited < graph.nodes()) {
            if (queue.empty()) {
                if (components == 1) {
                    for (NodeId i = 0; i < graph.nodes(); ++i) {
                        if (!visited[i]) {
                            unvisited_nodes.push_back(i);
                        }
                    }
                }
                ++components;
                while (visited[unvisited_nodes.back()]) {
                    unvisited_nodes.pop_back();
                }
                if (!unvisited_nodes.empty()) {
                    queue.push(unvisited_nodes.back());
                    distances[unvisited_nodes.back()] = 0;
                    visited[unvisited_nodes.back()] = true;
                } else {
                    break;
                }
            } else {
                NodeId current_node = queue.front();
                if (visited[current_node]) {
                    ++number_nodes_visited;
                }
                queue.pop();
                if (deterministic) {
                    for (auto neighbor: graph.get_neighbors(current_node)) {
                        if (!visited[neighbor]) {
                            visited[neighbor] = true;
                            queue.push(neighbor);
                            distances[neighbor] = distances[current_node] + 1;
                            tree.AddEdge(current_node, neighbor, false);
                        }
                    }
                } else {
                    // iterate randomly over the neighbors of the current node
                    INDEX degree = graph.degree(current_node);
                    for (NodeId i = 0; i < degree; ++i) {
                        NodeId rand_idx = std::uniform_int_distribution<NodeId>(i, degree - 1)(generator);
                        NodeId neighbor = graph.get_neighbors(current_node)[non_deterministic[rand_idx]];
                        std::swap(non_deterministic[rand_idx], non_deterministic[i]);
                        swap_pairs.emplace_back(rand_idx, i);
                        if (!visited[neighbor]) {
                            visited[neighbor] = true;
                            queue.push(neighbor);
                            distances[neighbor] = distances[current_node] + 1;
                            tree.AddEdge(current_node, neighbor, false);
                        }
                    }
                    // undo the swaps
                    while (!swap_pairs.empty()) {
                        std::pair<NodeId, NodeId> swap_pair = swap_pairs.back();
                        std::swap(non_deterministic[swap_pair.first], non_deterministic[swap_pair.second]);
                        swap_pairs.pop_back();
                    }
                }
            }
        }
    }
    if (components == 1) {
        tree.SetType(GraphType::TREE);
    }
    return components;
}

inline int BFSSpanningTree(GraphExtended& graph, GraphStruct& tree, NodeId root_node_id, bool deterministic, int seed){
    int components = 0;
    tree = GraphStruct("Tree", graph.nodes());
    if (graph.nodes() > 0) {
        ++components;
        spanning_tree_detail::CheckRoot(graph, root_node_id, "BFSSpanningTree");
        spanning_tree_detail::ResetSearch(graph);

        std::mt19937_64 generator(seed);
        if (root_node_id == static_cast<NodeId>(-1)){
            root_node_id = std::uniform_int_distribution<NodeId>(0, graph.nodes() - 1)(generator);
        }
        std::queue<NodeId> queue;
        INDEX number_nodes_visited = 0;
        std::vector<NodeId> unvisited_nodes;
        queue.push(root_node_id);
        graph._distances[root_node_id] = 0;
        graph._visited[root_node_id] = graph._visited_id;


        std::vector<NodeId> non_deterministic = std::vector<NodeId>();
        std::deque<std::pair<NodeId, NodeId>> swap_pairs;
        if (!deterministic) {
            non_deterministic.resize(graph.maxDegree, 0);
            std::iota(non_deterministic.begin(), non_deterministic.end(), 0);
        }

        while (!queue.empty() || number_nodes_visited < graph.nodes()) {
            if (queue.empty()) {
                if (components == 1) {
                    for (NodeId i = 0; i < graph.nodes(); ++i) {
                        if (graph._visited[i] != graph._visited_id) {
                            unvisited_nodes.push_back(i);
                        }
                    }
                }
                ++components;
                while (graph._visited[unvisited_nodes.back()] == graph._visited_id) {
                    unvisited_nodes.pop_back();
                }
                if (!unvisited_nodes.empty()) {
                    queue.push(unvisited_nodes.back());
                    graph._distances[unvisited_nodes.back()] = 0;
                    graph._visited[unvisited_nodes.back()] = graph._visited_id;
                } else {
                    break;
                }
            } else {
                NodeId current_node = queue.front();
                if (graph._visited[current_node] == graph._visited_id) {
                    ++number_nodes_visited;
                }
                queue.pop();
                if (deterministic) {
                    for (auto neighbor: graph.get_neighbors(current_node)) {
                        if (graph._visited[neighbor] != graph._visited_id) {
                            graph._visited[neighbor] = graph._visited_id;
                            queue.push(neighbor);
                            graph._distances[neighbor] = graph._distances[current_node] + 1;
                            tree.AddEdge(current_node, neighbor, false);
                        }
                    }
                } else {
                    // iterate randomly over the neighbors of the current node
                    INDEX degree = graph.degree(current_node);
                    for (NodeId i = 0; i < degree; ++i) {
                        NodeId rand_idx = std::uniform_int_distribution<NodeId>(i, degree - 1)(generator);
                        NodeId neighbor = graph.get_neighbors(current_node)[non_deterministic[rand_idx]];
                        std::swap(non_deterministic[rand_idx], non_deterministic[i]);
                        swap_pairs.emplace_back(rand_idx, i);
                        if (graph._visited[neighbor] != graph._visited_id) {
                            graph._visited[neighbor] = graph._visited_id;
                            queue.push(neighbor);
                            graph._distances[neighbor] = graph._distances[current_node] + 1;
                            tree.AddEdge(current_node, neighbor, false);
                        }
                    }
                    // undo the swaps
                    while (!swap_pairs.empty()) {
                        std::pair<NodeId, NodeId> swap_pair = swap_pairs.back();
                        std::swap(non_deterministic[swap_pair.first], non_deterministic[swap_pair.second]);
                        swap_pairs.pop_back();
                    }
                }
            }
        }
    }
    if (components == 1) {
        tree.SetType(GraphType::TREE);
    }
    return components;
}


namespace spanning_tree_detail {
    /**
     * @brief Depth first search spanning forest (one tree per connected component).
     * @details A node is marked visited, and its tree edge is added, when it is *popped* from the stack, so the
     * result is a real DFS tree: every non-tree edge joins a node and one of its ancestors (a back edge).
     * The stack holds (node, parent) frames; a node can be pushed more than once, and stale copies are skipped.
     * The root component is searched first, the other components from their smallest unvisited node.
     * @return the number of connected components
     */
    template<typename IsVisited, typename MarkVisited>
    inline int DFSForest(const GraphStruct &graph, GraphStruct &tree, NodeId root_node_id, IsVisited is_visited,
                         MarkVisited mark_visited, std::vector<INDEX> &distances, bool deterministic, int seed) {
        constexpr NodeId no_parent = static_cast<NodeId>(-1);
        const INDEX n = graph.nodes();
        std::mt19937_64 generator(seed);
        std::vector<std::pair<NodeId, NodeId>> stack;
        std::vector<INDEX> order;
        int components = 0;
        auto search = [&](NodeId start) {
            ++components;
            stack.emplace_back(start, no_parent);
            while (!stack.empty()) {
                const auto [current_node, parent] = stack.back();
                stack.pop_back();
                if (is_visited(current_node)) {
                    continue;
                }
                mark_visited(current_node);
                if (parent == no_parent) {
                    distances[current_node] = 0;
                } else {
                    distances[current_node] = distances[parent] + 1;
                    tree.AddEdge(parent, current_node, false);
                }
                // push the unvisited neighbours so that they are explored in adjacency (or shuffled) order
                const INDEX degree = graph.degree(current_node);
                order.resize(degree);
                std::iota(order.begin(), order.end(), 0);
                if (!deterministic) {
                    for (INDEX i = 0; i + 1 < degree; ++i) {
                        std::swap(order[i], order[std::uniform_int_distribution<INDEX>(i, degree - 1)(generator)]);
                    }
                }
                for (INDEX i = degree; i-- > 0;) {
                    const NodeId neighbor = graph.neighbor(current_node, order[i]);
                    if (!is_visited(neighbor)) {
                        stack.emplace_back(neighbor, current_node);
                    }
                }
            }
        };
        if (n > 0) {
            if (root_node_id == static_cast<NodeId>(-1)) {
                root_node_id = std::uniform_int_distribution<NodeId>(0, n - 1)(generator);
            }
            if (root_node_id >= n) {
                throw std::out_of_range("DFSSpanningTree: root node " + std::to_string(root_node_id) + " is not a node of the graph");
            }
            search(root_node_id);
            for (NodeId node = 0; node < n; ++node) {
                if (!is_visited(node)) {
                    search(node);
                }
            }
        }
        if (components == 1) {
            tree.SetType(GraphType::TREE);
        }
        return components;
    }
}

inline int DFSSpanningTree(const GraphStruct& graph, GraphStruct& tree, NodeId root_node_id, std::vector<bool>& visited, std::vector<INDEX>& distances, bool deterministic, int seed){
    const std::string graph_name = graph.GetName() + "_DFSSpanningTree" + "_Component_" + std::to_string(graph.nodes() > 0 ? 1 : 0);
    tree = GraphStruct(graph_name, graph.nodes());
    visited.assign(graph.nodes(), false);
    distances.assign(graph.nodes(), static_cast<INDEX>(-1));
    return spanning_tree_detail::DFSForest(graph, tree, root_node_id,
                                           [&](NodeId node) { return static_cast<bool>(visited[node]); },
                                           [&](NodeId node) { visited[node] = true; },
                                           distances, deterministic, seed);
}

inline int DFSSpanningTree(GraphExtended& graph, GraphStruct& tree, NodeId root_node_id, bool deterministic, int seed){
    const std::string graph_name = graph.GetName() + "_DFSSpanningTree" + "_Component_" + std::to_string(graph.nodes() > 0 ? 1 : 0);
    tree = GraphStruct(graph_name, graph.nodes());
    if (graph.nodes() == 0) {
        return 0;
    }
    spanning_tree_detail::ResetSearch(graph);
    return spanning_tree_detail::DFSForest(static_cast<const GraphStruct &>(graph), tree, root_node_id,
                                           [&](NodeId node) { return graph._visited[node] == graph._visited_id; },
                                           [&](NodeId node) { graph._visited[node] = graph._visited_id; },
                                           graph._distances, deterministic, seed);
}

inline void BFSSpanningTrees(GraphExtended &graph, std::vector<GraphStruct> &subtrees, int tree_number, int seed, const std::string& out_path) {

    std::mt19937_64 gen(seed);
    // on a graph without nodes every tree is empty (the distribution below needs nodes() >= 1)
    std::uniform_int_distribution<NodeId> root_node_dist(0, graph.nodes() == 0 ? 0 : graph.nodes() - 1);
    std::uniform_int_distribution<int> dist(0, std::numeric_limits<int>::max());

    if (out_path.empty()) {
        subtrees.clear();
        // generate 100 random subtrees of the graph
        for (int i = 0; i < tree_number; ++i) {
            subtrees.emplace_back();
            NodeId root = graph.nodes() == 0 ? static_cast<NodeId>(-1) : root_node_dist(gen);
            BFSSpanningTree(graph, subtrees.back(), root, false, dist(gen));
        }
    }
    else{
        // delete the trees of an earlier run (tree_<i>.bgfs), but no other file
        spanning_tree_detail::PrepareOutputDirectory(out_path, "tree_");
        // generate 100 random subtrees of the graph and save them to the output directory
        GraphStruct tree;
        for (int i = 0; i < tree_number; ++i) {
            NodeId root = graph.nodes() == 0 ? static_cast<NodeId>(-1) : root_node_dist(gen);
            SaveParams saveParams = {.graphPath = out_path, .Name = "tree_" + std::to_string(i), .Format = GraphFormat::BGFS};
            BFSSpanningTree(graph, tree, root, false, dist(gen));
            tree.Save(saveParams);
        }
    }
}

inline void BFSSpanningTrees(const GraphStruct &graph, std::vector<GraphStruct> &subtrees, int tree_number, int seed, const std::string& output_path) {

    std::mt19937_64 gen(seed);
    // on a graph without nodes every tree is empty (the distribution below needs nodes() >= 1)
    std::uniform_int_distribution<NodeId> root_node_dist(0, graph.nodes() == 0 ? 0 : graph.nodes() - 1);
    std::uniform_int_distribution<int> dist(0, std::numeric_limits<int>::max());
    std::vector<bool> visited;
    std::vector<INDEX> distances;

    if (output_path.empty()) {
        subtrees.clear();
        // generate 100 random subtrees of the graph
        for (int i = 0; i < tree_number; ++i) {
            subtrees.emplace_back();
            NodeId root = graph.nodes() == 0 ? static_cast<NodeId>(-1) : root_node_dist(gen);
            BFSSpanningTree(graph, subtrees.back(), root, visited, distances, false, dist(gen));
        }
    }
    else{
        // delete the trees of an earlier run (tree_<i>.bgfs), but no other file
        spanning_tree_detail::PrepareOutputDirectory(output_path, "tree_");
        // generate 100 random subtrees of the graph and save them to the output directory
        GraphStruct tree;

        for (int i = 0; i < tree_number; ++i) {
            SaveParams saveParams = {.graphPath = output_path, .Name = "tree_" + std::to_string(i), .Format = GraphFormat::BGFS};
            NodeId root = graph.nodes() == 0 ? static_cast<NodeId>(-1) : root_node_dist(gen);
            BFSSpanningTree(graph, tree, root, visited, distances, false, dist(gen));
            tree.Save(saveParams);
        }
    }
}


#endif //TESTGRAPHLIB_SPANNINGTREES_H
