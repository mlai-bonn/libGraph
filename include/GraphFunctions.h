//
// Created by Florian on 09.03.2021.
//

#ifndef HOPS_GRAPHFUNCTIONS_H
#define HOPS_GRAPHFUNCTIONS_H

#include <random>
#include <functional>
#include <limits>
#include <stdexcept>
#include <string>
#include <numeric>
#include <algorithm>
#include <set>
#include <vector>
#include <unordered_map>
#include <unordered_set>
#include <deque>
#include <queue>
#include "GraphDataStructures/GraphStructs.h"


class GraphFunctions {
public:
    static std::unordered_map<Label, INDEX> GetLabelFrequency(std::unordered_map<Label, Nodes>& labelMap);
    static std::unordered_map<Label, Nodes> GetGraphLabelMap(Labels& nodeLabels);
    static std::pair<std::unordered_map<Label, Label>, std::unordered_map<Label, Label>> GetLabelMappingPair(Labels& nodeLabels);
    static void GetNodesByLabel(Labels& nodeLabels, Label label, Nodes& nodesByLabel);
    static Labels GetLabelsByNodes(Nodes& nodeIds, const Labels& graphLabels);
    static std::unordered_set<Label> GetUniqueLabelsByNodes(Nodes& nodeIds, const Labels& GraphLabels);

    template<typename T>
    static void GetComponents(T &graph, std::vector<INDEX> &components);

    template<typename T>
    static void GetComponents(T &graph, std::vector<Nodes> &components);

    template<typename T>
    static void GetLargestComponent(T &graph, Nodes &nodes);

    template<typename T>
    static T SubGraph(const T &graph, const Nodes &nodeIds);

    template<typename T>
    static T GetLargestComponent(T &graph);

    template <typename T>
    static bool ReachableNodes(T& graph, NodeId root, std::vector<INDEX>& reachability, INDEX Id, INDEX& number);

    template<typename T>
    static void BFSDistances(const T &graph, INDEX root, std::vector<INDEX> &distances);
    template<typename T>
    static void DFS(const T &graph, T &tree, Nodes& nodeOrder, NodeId rootNodeId = -1, int seed = 0);
    template<typename T>
    static void OptOrdering(const T &graph, Nodes& nodeOrder);
    template<typename T>
    static void ReorderGraph(T &graph, const Nodes& nodeOrder);

    template<typename T1, typename T2>
    static bool CheckSpanningTree(const T1 &graph, T2 &spanningTree);
    template<typename T>
    static bool CheckTree(const T& graph);

    template<typename T, typename W>
    static INDEX Dijkstra(const T& graph, NodeId src, W&& weight, std::vector<double>& distances, std::vector<NodeId>* predecessors = nullptr);
    template<typename T, typename W>
    static std::vector<NodeId> ShortestPath(const T& graph, NodeId src, NodeId dest, W&& weight, std::vector<double>& distances, double& length);

    
};

template<typename T>
bool GraphFunctions::ReachableNodes(T &graph, const NodeId root, std::vector<INDEX>& reachability, const INDEX Id, INDEX& number){
    number = 1;
    reachability[root] = Id;
    std::deque<NodeId> nodes;
    nodes.push_back(root);
    while (!nodes.empty()){
        NodeId currentNode = nodes.back();
        nodes.pop_back();
        for (NodeId i = 0; i < graph.degree(currentNode); ++i) {
            NodeId neighbor = graph.neighbor(currentNode, i);
            if (reachability[neighbor] != Id){
                reachability[neighbor] = Id;
                nodes.push_front(neighbor);
                ++number;
            }
        }
    }
    return number == graph.nodes();
}

template<typename T>
 void GraphFunctions::GetComponents(T &graph, std::vector<INDEX> & components){
    components.clear();
    components.resize(graph.nodes(), -1);
    INDEX number = 0;
    INDEX pos = 0;
    INDEX Id = 0;
    while (number < graph.nodes()){
        INDEX compSize = 0;
        while(components[pos] != -1){
            ++pos;
        }
        ReachableNodes(graph, pos, components, Id, compSize);
        number += compSize;
        ++Id;
        ++pos;
    }

}

template<typename T>
 void GraphFunctions::GetComponents(T &graph, std::vector<Nodes> & components){
    std::vector<INDEX> com;
    GraphFunctions::GetComponents(graph, com);
    for (INDEX i = 0; i < com.size(); ++i) {
        INDEX componentId = com[i];
        if (components.empty() || components.size() <= componentId){
            components.resize(componentId + 1, Nodes());
        }
        components[componentId].emplace_back(i);
    }
}

template<typename T>
 void GraphFunctions::GetLargestComponent(T &graph, Nodes &nodes) {
    std::vector<Nodes> components;
    GetComponents(graph, components);
    INDEX maxSize = 0;
    INDEX maxIndex = 0;
    for (INDEX i = 0; i < components.size(); ++i) {
        if (const auto compSize = (INDEX) components[i].size(); compSize > maxSize){
            maxSize = compSize;
            maxIndex = i;
        }
    }
    nodes = components[maxIndex];
}

/// Induced subgraph on nodeIds: node i of the result is nodeIds[i] (IdsToOriginalIds[i] == nodeIds[i]),
/// labels are copied. Edge and node data of data graphs are not copied.
template<typename T>
 T GraphFunctions::SubGraph(const T &graph, const Nodes& nodeIds){
    constexpr NodeId npos = std::numeric_limits<NodeId>::max();
    T g = T(graph.GetName() + "_subgraph", static_cast<INDEX>(nodeIds.size()));
    // old -> new id in one vector (it used to be a linear search per adjacency entry, C2-28)
    std::vector<NodeId> old2new(graph.nodes(), npos);
    for (INDEX i = 0; i < nodeIds.size(); ++i) {
        if (nodeIds[i] >= graph.nodes()) {
            throw std::out_of_range("SubGraph: node " + std::to_string(nodeIds[i]) + " does not exist");
        }
        if (old2new[nodeIds[i]] != npos) {
            throw std::invalid_argument("SubGraph: node " + std::to_string(nodeIds[i]) + " is listed twice");
        }
        old2new[nodeIds[i]] = i;
        // new -> original, like the loaders (it used to be stored the other way round, C2-24)
        g.IdsToOriginalIds[i] = nodeIds[i];
    }
    const bool directed = graph.IsDirected();
    for (INDEX i = 0; i < nodeIds.size(); ++i) {
        for (const NodeId dst : graph.get_neighbors(nodeIds[i])) {
            const NodeId j = old2new[dst];
            // undirected edges are visited from both ends: add them once (self-loops once as well)
            if (j != npos && (directed || i <= j)) {
                g.AddEdge(static_cast<NodeId>(i), j, CheckExistence(false));
            }
        }
    }
    if (graph.labelType != LABEL_TYPE::UNLABELED) {
        Labels labels(nodeIds.size());
        for (INDEX i = 0; i < nodeIds.size(); ++i) {
            labels[i] = graph.label(nodeIds[i]);
        }
        g.SetLabels(&labels); // the labels used to be dropped
    }
    return g;
}

template<typename T>
 T GraphFunctions::GetLargestComponent(T &graph){
    Nodes nodes;
    GraphFunctions::GetLargestComponent(graph, nodes);
    return SubGraph(graph, nodes);
}

template<typename T>
inline void GraphFunctions::BFSDistances(const T &graph, INDEX root, std::vector<INDEX> &distances) {
    if (distances.size() != graph.nodes()){
        distances.clear();
        distances.resize(graph.nodes(), -1);
    }
    else{
        std::fill(distances.begin(), distances.end(), -1);
    }
    std::vector<bool> visitedNodes = std::vector<bool>(graph.nodes(), false);
    visitedNodes[root] = true;
    distances[root] = 0;
    std::deque<NodeId> nodes = std::deque<NodeId>();
    nodes.push_back(root);
    while (!nodes.empty()){
        NodeId currentNode = nodes.back();
        nodes.pop_back();
        for (NodeId i = 0; i < graph.degree(currentNode); ++i) {
            NodeId neighbor = graph.neighbor(currentNode, i);
            if (!visitedNodes[neighbor]){
                visitedNodes[neighbor] = true;
                distances[neighbor] = distances[currentNode] + 1;
                nodes.push_front(neighbor);
            }
        }
    }
}





template<typename T>
inline void GraphFunctions::DFS(const T &graph, T &tree, Nodes &nodeOrder, NodeId rootNodeId, const int seed) {
    std::mt19937_64 gen(seed);
    NodeId max = -1;
    if (rootNodeId == max) {
        rootNodeId = std::uniform_int_distribution<INDEX>(0, graph.nodes() - 1)(gen);
    }
    std::deque<std::pair<INDEX, INDEX>> swappedIds;
    std::vector<NodeId> neighborIds = std::vector<NodeId>(graph.maxDegree, 0);
    std::iota(neighborIds.begin(), neighborIds.end(), 0);
    for (int i = 0; i < graph.nodes(); ++i) {
        tree.AddNodes(1);
    }
    tree.graphType = GraphType::TREE;
    std::unordered_set<INDEX> visitedNodes;
    std::vector<NodeId> CurrentNodes;
    CurrentNodes.emplace_back(rootNodeId);
    nodeOrder.emplace_back(rootNodeId);
    while (!CurrentNodes.empty()) {
        NodeId NextNodeId = CurrentNodes.back();
        CurrentNodes.pop_back();
        if (visitedNodes.find(NextNodeId) == visitedNodes.end()) {
            visitedNodes.insert(NextNodeId);
            nodeOrder.emplace_back(NextNodeId);
            INDEX degree = graph.get_neighbors(NextNodeId).size();
            for (INDEX i = 0; i < degree; ++i) {
                //Get random neighbor
                INDEX idx = std::uniform_int_distribution<INDEX>(i, degree - 1)(gen);
                NodeId NeighborNodeId = graph.get_neighbors(NextNodeId)[neighborIds[idx]];
                std::swap(neighborIds[idx], neighborIds[i]);
                swappedIds.emplace_front(std::pair<int, int>{idx, i});
                if (visitedNodes.find(NeighborNodeId) == visitedNodes.end()) {
                    CurrentNodes.emplace_back(NeighborNodeId);
                }
            }
            tree.AddEdge(NextNodeId, CurrentNodes.back(), true);
            for (auto const &[a, b]: swappedIds) {
                std::swap(neighborIds[b], neighborIds[a]);
            }
            swappedIds.clear();
        }
    }
}

template<typename T>
inline void GraphFunctions::OptOrdering(const T &graph, Nodes &nodeOrder) {
    NodeId rootNodeId;
    NodeId max_degree = 0;
    for (int i = 0; i < graph.nodes(); ++i) {
        if (graph.degree(i) > max_degree){
            max_degree = graph.degree(i);
            rootNodeId = i;
        }
    }
    std::unordered_set<INDEX> visitedNodes = {rootNodeId};
    std::vector<NodeId> CurrentNodes;
    CurrentNodes.emplace_back(rootNodeId);
    nodeOrder.emplace_back(rootNodeId);
    while (!CurrentNodes.empty()){
        NodeId NextNodeId = CurrentNodes.back();
        CurrentNodes.pop_back();
        std::vector<std::pair<NodeId, INDEX>> node_degrees;
        for(auto n : graph.get_neighbors(NextNodeId)){
            node_degrees.emplace_back(n, graph.degree(n));
        }
        std::sort(node_degrees.begin(), node_degrees.end(), [&](const auto& a, const auto& b)
        {
            return a.second > b.second;
        });
        for (auto [n, d] : node_degrees) {
            if (visitedNodes.find(n) == visitedNodes.end()){
                CurrentNodes.emplace_back(n);
                nodeOrder.emplace_back(n);
                visitedNodes.insert(n);
            }
        }
    }
}

template<typename T>
inline void GraphFunctions::ReorderGraph(T &graph, const Nodes &nodeOrder) {

    std::unordered_map<NodeId, NodeId> nodeMap;
    int counter = 0;
    for (auto node : nodeOrder) {
        nodeMap.insert({node, counter});
        ++counter;
    }
    std::vector<Nodes> newNodes = std::vector<Nodes>(graph.nodes());
    counter = 0;
    for (auto node : nodeOrder) {
        const Nodes& neighbors = graph.get_neighbors(node);
        for (auto n : neighbors) {
            newNodes[counter].emplace_back(nodeMap[n]);
        }
        ++counter;
    }
    graph.set_graph(newNodes);

}

template<typename T1, typename T2>
inline bool GraphFunctions::CheckSpanningTree(const T1& graph, T2 &spanningTree) {
    if (spanningTree.nodes() != graph.nodes() || !GraphFunctions::CheckTree(spanningTree))
    {
        return false;
    }
    NodeId Counter = 0;
    for (auto const & Nodes : spanningTree.graph()) {
        for (auto Node : Nodes) {
            if (!graph.IsEdge(Counter, Node)) {
                return false;
            }
        }
        ++Counter;
    }
    return true;
}

/// A graph is a tree iff it has n >= 1 nodes, n-1 edges and is connected. For directed graphs the
/// underlying undirected graph is checked (every stored arc counts as an edge).
template<typename T>
inline bool GraphFunctions::CheckTree(const T& graph) {
    const INDEX n = graph.nodes();
    if (n == 0 || graph.edges() != n - 1) {
        return false;
    }
    // connectivity of the underlying undirected graph with a union-find over all stored adjacencies
    std::vector<INDEX> parent(n);
    std::iota(parent.begin(), parent.end(), 0);
    auto find = [&parent](INDEX x) {
        while (parent[x] != x) {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        return x;
    };
    INDEX components = n;
    for (NodeId u = 0; u < n; ++u) {
        for (const NodeId v : graph.get_neighbors(u)) {
            const INDEX ru = find(u);
            const INDEX rv = find(v);
            if (ru != rv) {
                parent[ru] = rv;
                --components;
            }
        }
    }
    return components == 1;
}






/**
 * Single-source shortest paths (Dijkstra with lazy deletion) along the stored adjacency (out-neighbors
 * for directed graphs). weight(u, v) must return a non-negative, finite weight (else
 * std::invalid_argument). distances is resized to nodes(); unreachable nodes get
 * std::numeric_limits<double>::max(). predecessors (if given) gets the previous node on a shortest path,
 * or std::numeric_limits<NodeId>::max() for src and unreachable nodes.
 * @return the number of nodes reached from src (src included)
 */
template<typename T, typename W>
inline INDEX GraphFunctions::Dijkstra(const T& graph, const NodeId src, W&& weight, std::vector<double>& distances,
                                      std::vector<NodeId>* predecessors) {
    constexpr double infinity = std::numeric_limits<double>::max();
    constexpr NodeId none = std::numeric_limits<NodeId>::max();
    if (src >= graph.nodes()) {
        throw std::out_of_range("Dijkstra: node " + std::to_string(src) + " does not exist");
    }
    distances.assign(graph.nodes(), infinity);
    if (predecessors != nullptr) {
        predecessors->assign(graph.nodes(), none);
    }
    using Entry = std::pair<double, NodeId>;
    std::priority_queue<Entry, std::vector<Entry>, std::greater<>> queue;
    distances[src] = 0;
    queue.emplace(0.0, src);
    INDEX reached = 0;
    while (!queue.empty()) {
        const auto [distance, node] = queue.top();
        queue.pop();
        if (distance > distances[node]) {
            continue; // stale entry: node was settled with a shorter distance (lazy deletion)
        }
        ++reached;
        for (const NodeId neighbor : graph.get_neighbors(node)) {
            const double w = weight(node, neighbor);
            if (!(w >= 0) || w == infinity) {
                throw std::invalid_argument("Dijkstra: negative or invalid edge weight");
            }
            const double candidate = distance + w;
            if (candidate < distances[neighbor]) {
                // push on every improvement (the old code only pushed on first discovery)
                distances[neighbor] = candidate;
                if (predecessors != nullptr) {
                    (*predecessors)[neighbor] = node;
                }
                queue.emplace(candidate, neighbor);
            }
        }
    }
    return reached;
}

/// Shortest path from src to dest as a node sequence (src first, dest last); empty if dest is unreachable.
template<typename T, typename W>
inline std::vector<NodeId> GraphFunctions::ShortestPath(const T& graph, const NodeId src, const NodeId dest, W&& weight,
                                                        std::vector<double>& distances, double& length) {
    if (dest >= graph.nodes()) {
        throw std::out_of_range("ShortestPath: node " + std::to_string(dest) + " does not exist");
    }
    std::vector<NodeId> predecessors;
    Dijkstra(graph, src, weight, distances, &predecessors);
    std::vector<NodeId> path;
    if (distances[dest] == std::numeric_limits<double>::max()) {
        length = std::numeric_limits<double>::max();
        return path;
    }
    length = distances[dest];
    // walk back from dest to src (the old code started at the wrong predecessor and lost src)
    for (NodeId node = dest; node != src; node = predecessors[node]) {
        path.push_back(node);
    }
    path.push_back(src);
    std::reverse(path.begin(), path.end());
    return path;
}

inline std::unordered_map<Label, Nodes> GraphFunctions::GetGraphLabelMap(Labels& nodeLabels) {
    std::unordered_map<Label, Nodes> graphLabelMap;
    for (NodeId i = 0; i < nodeLabels.size(); ++i) {
        if (graphLabelMap.find(nodeLabels[i]) == graphLabelMap.end()){
            graphLabelMap.insert(std::pair<Label, Nodes>(nodeLabels[i], std::vector<NodeId>{i}));
        }
        else{
            graphLabelMap.at(nodeLabels[i]).push_back(i);
        }
    }
    return graphLabelMap;
}

inline std::unordered_map<Label, INDEX> GraphFunctions::GetLabelFrequency(std::unordered_map<Label, Nodes> &labelMap) {
    std::unordered_map<Label, INDEX> labelFrequencyMap;
    for (auto const& [label, nodes] : labelMap){
        labelFrequencyMap.insert(std::pair<Label, INDEX>(label, nodes.size()));
    }
    return labelFrequencyMap;
}

inline std::pair<std::unordered_map<Label, Label>, std::unordered_map<Label, Label>> GraphFunctions::GetLabelMappingPair(Labels& nodeLabels) {
    std::unordered_map<Label, Label> labelMapping;
    std::unordered_map<Label, Label> reverseLabelMapping;
    std::set<Label> uniqueLabels = std::set<Label>{};
    for (auto label : nodeLabels) {
        uniqueLabels.insert(label);
    }
    for (auto label : uniqueLabels) {
        // capture the index before inserting (the reverse map used to be shifted by one)
        const Label id = static_cast<Label>(labelMapping.size());
        labelMapping.emplace(label, id);
        reverseLabelMapping.emplace(id, label);
    }
    return std::make_pair(labelMapping, reverseLabelMapping);
}

inline void GraphFunctions::GetNodesByLabel(Labels& nodeLabels, Label label, Nodes& nodesByLabel) {
    nodesByLabel.clear();
    for (Label i = 0; i < nodeLabels.size(); ++i) {
        if (nodeLabels[i] == label){
            nodesByLabel.push_back(i);
        }
    }
}

inline Labels GraphFunctions::GetLabelsByNodes(Nodes &nodeIds, const Labels &graphLabels) {
    Labels LabelsByNodes(nodeIds.size(), 0);
    for (INDEX i = 0; i < nodeIds.size(); ++i) {
        LabelsByNodes[i] = graphLabels[nodeIds[i]];
    }
    return LabelsByNodes;
}

inline std::unordered_set<Label> GraphFunctions::GetUniqueLabelsByNodes(Nodes &nodeIds, const Labels &GraphLabels) {
    std::unordered_set<Label> UniqueLabels = std::unordered_set<Label>{};
    Labels LabelsByNodes(nodeIds.size(), 0);
    for (auto nodeId : nodeIds) {
        UniqueLabels.insert(GraphLabels[nodeId]);
    }
    return UniqueLabels;
}



#endif //HOPS_GRAPHFUNCTIONS_H
