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
#include <stack>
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




inline int BFSSpanningTree(const GraphStruct& graph, GraphStruct& tree, NodeId root_node_id, std::vector<bool>& visited, std::vector<INDEX>& distances, bool deterministic, int seed){
    int components = 0;
    tree.Reset(graph.nodes());
    if (graph.nodes() > 0) {
        ++components;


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
        tree = GraphStruct("Tree", graph.nodes());
        if (root_node_id == -1){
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
                    for (int i = 0; i < graph.nodes(); ++i) {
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
    tree.Reset(graph.nodes());
    if (graph.nodes() > 0) {
        ++components;
        graph.ResetSearchInformation();

        std::mt19937_64 generator(seed);
        tree = GraphStruct("Tree", graph.nodes());
        if (root_node_id == -1){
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
                    for (int i = 0; i < graph.nodes(); ++i) {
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


inline int DFSSpanningTree(const GraphStruct& graph, GraphStruct& tree, NodeId root_node_id, std::vector<bool>& visited, std::vector<INDEX>& distances, bool deterministic, int seed){
    int components = 0;
    std::string graph_name = graph.GetName() + "_DFSSpanningTree" + "_Component_0";
    tree = GraphStruct(graph_name, graph.nodes());
    if (graph.nodes() > 0) {
        ++components;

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
        graph_name = graph.GetName() + "_DFSSpanningTree" + "_Component_" + std::to_string(components);
        tree = GraphStruct(graph_name, graph.nodes());
        std::stack<NodeId> stack;
        INDEX number_nodes_visited = 0;
        std::vector<NodeId> unvisited_nodes;
        stack.push(root_node_id);
        distances[root_node_id] = 0;
        visited[root_node_id] = true;

        std::vector<NodeId> non_deterministic = std::vector<NodeId>();
        std::deque<std::pair<NodeId, NodeId>> swap_pairs;
        if (!deterministic) {
            non_deterministic.resize(graph.maxDegree, 0);
            std::iota(non_deterministic.begin(), non_deterministic.end(), 0);
        }

        while (!stack.empty() || number_nodes_visited < graph.nodes()) {
            if (stack.empty()) {
                if (components == 1) {
                    for (int i = 0; i < graph.nodes(); ++i) {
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
                    stack.push(unvisited_nodes.back());
                    distances[unvisited_nodes.back()] = 0;
                    visited[unvisited_nodes.back()] = true;
                } else {
                    break;
                }
            } else {
                NodeId current_node = stack.top();
                stack.pop();
                if (visited[current_node]) {
                    ++number_nodes_visited;
                }
                if (deterministic) {
                    for (auto neighbor: graph.get_neighbors(current_node)) {
                        if (!visited[neighbor]) {
                            stack.push(neighbor);
                            visited[neighbor] = true;
                            tree.AddEdge(current_node, neighbor, false);
                            distances[neighbor] = distances[current_node] + 1;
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
                            stack.push(neighbor);
                            visited[neighbor] = true;
                            tree.AddEdge(current_node, neighbor, false);
                            distances[neighbor] = distances[current_node] + 1;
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

inline int DFSSpanningTree(GraphExtended& graph, GraphStruct& tree, NodeId root_node_id, bool deterministic, int seed){
    int components = 0;
    std::string graph_name = graph.GetName() + "_DFSSpanningTree" + "_Component_0";
    tree = GraphStruct(graph_name, graph.nodes());
    if (graph.nodes() > 0) {
        ++components;
        graph.ResetSearchInformation();

        std::mt19937_64 generator(seed);
        graph_name = graph.GetName() + "_DFSSpanningTree" + "_Component_" + std::to_string(components);
        tree = GraphStruct(graph_name, graph.nodes());
        std::stack<NodeId> stack;
        INDEX number_nodes_visited = 0;
        std::vector<NodeId> unvisited_nodes;
        stack.push(root_node_id);
        graph._distances[root_node_id] = 0;
        graph._visited[root_node_id] = graph._visited_id;

        std::vector<NodeId> non_deterministic = std::vector<NodeId>();
        std::deque<std::pair<NodeId, NodeId>> swap_pairs;
        if (!deterministic) {
            non_deterministic.resize(graph.maxDegree, 0);
            std::iota(non_deterministic.begin(), non_deterministic.end(), 0);
        }

        while (!stack.empty() || number_nodes_visited < graph.nodes()) {
            if (stack.empty()) {
                if (components == 1) {
                    for (int i = 0; i < graph.nodes(); ++i) {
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
                    stack.push(unvisited_nodes.back());
                    graph._distances[unvisited_nodes.back()] = 0;
                    graph._visited[unvisited_nodes.back()] = graph._visited_id;
                } else {
                    break;
                }
            } else {
                NodeId current_node = stack.top();
                stack.pop();
                if (graph._visited[current_node] == graph._visited_id) {
                    ++number_nodes_visited;
                }
                if (deterministic) {
                    for (auto neighbor: graph.get_neighbors(current_node)) {
                        if (graph._visited[neighbor] != graph._visited_id) {
                            stack.push(neighbor);
                            graph._visited[neighbor] = graph._visited_id;
                            tree.AddEdge(current_node, neighbor, false);
                            graph._distances[neighbor] = graph._distances[current_node] + 1;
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
                            stack.push(neighbor);
                            graph._visited[neighbor] = graph._visited_id;
                            tree.AddEdge(current_node, neighbor, false);
                            graph._distances[neighbor] = graph._distances[current_node] + 1;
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

inline void BFSSpanningTrees(GraphExtended &graph, std::vector<GraphStruct> &subtrees, int tree_number, int seed, const std::string& out_path) {

    std::mt19937_64 gen(seed);
    std::uniform_int_distribution<NodeId> root_node_dist(0, graph.nodes() - 1);
    std::uniform_int_distribution<int> dist(0, std::numeric_limits<int>::max());

    if (out_path.empty()) {
        subtrees.clear();
        // generate 100 random subtrees of the graph
        for (int i = 0; i < tree_number; ++i) {
            subtrees.emplace_back();
            NodeId root = root_node_dist(gen);
            BFSSpanningTree(graph, subtrees.back(), root, false, dist(gen));
        }
    }
    else{
        // delete all .bgfs files in the output directory
        for (const auto &entry : std::filesystem::directory_iterator(out_path)) {
            if (entry.path().extension() == ".bgfs") {
                std::filesystem::remove(entry.path());
            }
        }
        // generate 100 random subtrees of the graph and save them to the output directory
        GraphStruct tree;
        for (int i = 0; i < tree_number; ++i) {
            NodeId root = root_node_dist(gen);
            SaveParams saveParams = {.graphPath = out_path, .Name = "tree_" + std::to_string(i), .Format = GraphFormat::BGFS};
            BFSSpanningTree(graph, tree, root, false, dist(gen));
            tree.Save(saveParams);
        }
    }
}

inline void BFSSpanningTrees(const GraphStruct &graph, std::vector<GraphStruct> &subtrees, int tree_number, int seed, const std::string& output_path) {

    std::mt19937_64 gen(seed);
    std::uniform_int_distribution<NodeId> root_node_dist(0, graph.nodes() - 1);
    std::uniform_int_distribution<int> dist(0, std::numeric_limits<int>::max());
    std::vector<bool> visited;
    std::vector<INDEX> distances;

    if (output_path.empty()) {
        subtrees.clear();
        // generate 100 random subtrees of the graph
        for (int i = 0; i < tree_number; ++i) {
            subtrees.emplace_back();
            NodeId root = root_node_dist(gen);
            BFSSpanningTree(graph, subtrees.back(), root, visited, distances, false, dist(gen));
        }
    }
    else{
        // delete all .bgfs files in the output directory
        for (const auto &entry : std::filesystem::directory_iterator(output_path)) {
            if (entry.path().extension() == ".bgfs") {
                std::filesystem::remove(entry.path());
            }
        }
        // generate 100 random subtrees of the graph and save them to the output directory
        GraphStruct tree;

        for (int i = 0; i < tree_number; ++i) {
            SaveParams saveParams = {.graphPath = output_path, .Name = "tree_" + std::to_string(i), .Format = GraphFormat::BGFS};
            NodeId root = root_node_dist(gen);
            BFSSpanningTree(graph, tree, root, visited, distances, false, dist(gen));
            tree.Save(saveParams);
        }
    }
}


#endif //TESTGRAPHLIB_SPANNINGTREES_H
