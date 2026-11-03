//
// Created by florian on 17.10.23.
//

#ifndef LIBGRAPH_GRAPHALGORITHMS_H
#define LIBGRAPH_GRAPHALGORITHMS_H

#include <algorithm>
#include <iostream>
#include <queue>
#include <random>
#include <stack>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
#include "GraphDataStructures/GraphStructs.h"
#include "GraphDataStructures/GraphBase.h"
#include "GraphDataStructures/GraphExtended.h"
#include "GraphDataStructures/OuterplanarStructs.h"
#include "GraphFunctions.h"

class GraphAlgorithms {
public:

    /**
     * @brief Computes the connected components of a _graph
     * @param graph The input _graph
     * @param connected_components The output components (each component is a vector of node ids)
     * @return The number of connected components
     */
    static INDEX GetConnectedComponents(const GraphStruct &graph, std::vector<std::vector<NodeId>> &connected_components, std::vector<bool>& visited);
    /**
     * @brief Computes the connected components of a _graph
     * @param graph The input _graph
     * @param connected_components The output components (each component is graph)
     * @return The number of connected components
     */
    static INDEX GetConnectedComponents(const GraphStruct &graph, std::vector<GraphStruct> &connected_components, std::vector<bool>& visited);
    /**
     * @brief Computes the largest connected components of a _graph
     * @param graph The input _graph
     * @param largest_connected_component The node ids of the largest connected component of the input _graph
     */
    static void GetLargestConnectedComponent(const GraphStruct &graph, std::vector<NodeId> &largest_connected_component, std::vector<bool>& visited);
    /**
     * @brief Computes the largest connected components of a _graph
     * @param graph The input _graph
     * @param largest_connected_component The largest connected component (as graph) of the input _graph
     */
    static void GetLargestConnectedComponent(const GraphStruct &graph, GraphStruct &largest_connected_component, std::vector<bool>& visited);

    /**
     * @brief Computes the connected components of a _graph
     * @param graph The input _graph
     * @param connected_components The output components (each component is a vector of node ids)
     * @return The number of connected components
     */
    static INDEX GetConnectedComponents(GraphExtended &graph, std::vector<std::vector<NodeId>> &connected_components);
    /**
     * @brief Computes the connected components of a _graph
     * @param graph The input _graph
     * @param connected_components The output components (each component is graph)
     * @return The number of connected components
     */
    static INDEX GetConnectedComponents(GraphExtended &graph, std::vector<GraphExtended> &connected_components);
    /**
     * @brief Computes the largest connected components of a _graph
     * @param graph The input _graph
     * @param largest_connected_component The node ids of the largest connected component of the input _graph
     */
    static void GetLargestConnectedComponent(GraphExtended &graph, std::vector<NodeId> &largest_connected_component);
    /**
     * @brief Computes the largest connected components of a _graph
     * @param graph The input _graph
     * @param largest_connected_component The largest connected component (as graph) of the input _graph
     */
    static void GetLargestConnectedComponent(GraphExtended &graph, GraphExtended &largest_connected_component);



    /**
     * @brief Computes the bi-connected components of a _graph
     * @param graph The input _graph
     * @param components The output components (each component is a vector of node ids)
     */
    static void GetBiconnectedComponents(GraphExtended &graph, std::vector<std::vector<NodeId>> &components);

    /**
     * @brief Computes the bi-connected components of a _graph
     * @param graph The input _graph
     * @param components The output components (each component is a graph)
     */
    static void GetBiconnectedComponents(GraphExtended &graph, std::vector<GraphExtended> &components);

    /**
     * @brief Computes the bi-connected components of a _graph
     * @param graph The input _graph
     * @param components The output components (each component is a vector of node ids)
     */
    static void GetBiconnectedComponents(const GraphStruct &graph, std::vector<std::vector<NodeId>> &components);

    /**
     * @brief Computes the bi-connected components of a _graph
     * @param graph The input _graph
     * @param components The output components (each component is a graph)
     */
    static void GetBiconnectedComponents(const GraphStruct &graph, std::vector<GraphStruct> &components);

    static void GetBiconnectedOuterplanarFaces(const GraphStruct &component, OuterplanarComponent &outerplanarComponent);

    static void GetBiconnectedOuterplanarFaceNum(GraphStruct &component, int &face_num);

    static void CheckingOuterpanarity(const GraphStruct &graph, const GraphStruct &outerplanarSubgraph,
                                      int &notOuterplanarSubgraphs,
                                      int &notMaximalSubgraphs, std::vector<int> &nonOuterplanarSeeds,
                                      std::vector<int> &nonMaximalSeeds, std::vector<double> &algorithmMissingEdges,
                                      std::vector<double> &maximalEdges, int seed = 0);

    static bool IsOuterPlanar(const GraphStruct &graph, NodeId src = -1, NodeId dst = -1);

    static bool IsMaximalOuterplanarSubgraph(const GraphStruct &graph, const GraphStruct &subgraph,
                                             std::vector<NodePair> &missingEdges);

    static void BCCUtil(const GraphStruct &graph, std::vector<std::vector<NodeId>> &components, NodeId u, std::vector<NodeId> &disc,
                 std::vector<NodeId> &low, std::vector<std::pair<NodeId, NodeId>> &edges, std::vector<NodeId> &parents,
                 std::vector<NodeId> &visitedId, int &discovery_time);

    static void AddRandomEdges(GraphStruct &graph, INDEX edgeNum, int seed);

    static void BCCUtil(GraphExtended &graph, std::vector<std::vector<NodeId>> &components, NodeId u, std::vector<NodeId> &low,
                 std::vector<std::pair<NodeId, NodeId>> &edges);
};

inline void GraphAlgorithms::GetBiconnectedComponents(const GraphStruct &graph, std::vector<GraphStruct> &components) {
    std::vector<std::vector<NodeId>> component_nodes;
    GraphAlgorithms::GetBiconnectedComponents(graph, component_nodes);
    components.clear();
    for (const auto& component : component_nodes){
            components.emplace_back(GraphFunctions::SubGraph(graph, component));
    }
}

inline void GraphAlgorithms::GetBiconnectedOuterplanarFaces(const GraphStruct &component, OuterplanarComponent &outerplanarComponent) {
    std::vector<std::vector<NodeId>> neighbors = std::vector<std::vector<NodeId>>(component.nodes());
    std::vector<GraphStruct> currentFace;
    int face_num = 0;
    Nodes degree2Nodes;
    std::vector<int> degrees = std::vector<int>(component.nodes(), 0);
    //Preprocessing on get_node degrees
    for (NodeId id = 0; id < component.nodes(); ++id) {
        INDEX degree = component.degree(id);
        if (degree == 2) {
            degree2Nodes.emplace_back(id);
        }
        neighbors[id] = {component.neighbor(id, 0), component.neighbor(id, 1)};
        degrees[id] = degree;
    }
    outerplanarComponent.faces.emplace_back();
    currentFace.emplace_back(outerplanarComponent.faces.back());
    while (!degree2Nodes.empty() && component.edges() > 2){
        NodeId currentNodeId = degree2Nodes.back();
        degree2Nodes.pop_back();
        if (degrees[currentNodeId] > 0) {
            degrees[currentNodeId] = 0;
            NodeId n1 = neighbors[currentNodeId][0];
            NodeId n2 = neighbors[currentNodeId][1];

            int near_degree = degrees[n1];
            int next_degree = degrees[n2];
            if (component.IsEdge(n1, n2)) {
                NodeId newNode1 = currentFace.back().AddNode();
                NodeId newNode2 = currentFace.back().AddNode();
                currentFace.back().AddEdge(newNode1, newNode2, false);
                ++face_num;
                currentFace.pop_back();
                //Update degreeTwo nodes
                --degrees[n1];
                --degrees[n2];
            } else {
                NodeId newCurrent = currentFace.back().AddNode();
                NodeId newNode1 = currentFace.back().AddNode();
                NodeId newNode2 = currentFace.back().AddNode();

                currentFace.back().AddEdge(newCurrent, newNode1, false);
                currentFace.back().AddEdge(newCurrent, newNode2, false);
            }
            if (degrees[n1] == 2 || degrees[n2] == 2) {
                if (degrees[n1] == 2) {
                    degree2Nodes.emplace_back(n1);
                    for (int i = 0; i < component.degree(n1); ++i) {
                        NodeId neighbor = component.neighbor(n1, i);
                        if (i > 0) {
                            neighbors[n1].emplace_back(neighbor);
                        }
                        if (neighbors[n1].size() == 2) {
                            break;
                        }
                    }
                } else {
                    degree2Nodes.emplace_back(n2);
                    for (int i = 0; i < component.degree(n2); ++i) {
                        NodeId neighbor = component.neighbor(n2, i);
                        if (i > 0) {
                            neighbors[n2].emplace_back(neighbor);
                        }
                        if (neighbors[n2].size() == 2) {
                            break;
                        }
                    }
                }
            }
            else {
                outerplanarComponent.faces.emplace_back();
                currentFace.emplace_back(outerplanarComponent.faces.back());
            }
        }
    }
}

inline void GraphAlgorithms::GetBiconnectedOuterplanarFaceNum(GraphStruct &component, int &face_num) {
    face_num = 0;
    Nodes degree2Nodes;
    //Preprocessing on get_node degrees
    for (NodeId id = 0; id < component.nodes(); ++id) {
        INDEX degree = component.degree(id);
        if (degree == 2) {
            degree2Nodes.emplace_back(id);
        }
    }
    while (!degree2Nodes.empty() && component.edges() > 2){
        NodeId currentNodeId = degree2Nodes.back();
        degree2Nodes.pop_back();
        NodeId n1 = component.neighbor(currentNodeId,0);
        NodeId n2 = component.neighbor(currentNodeId,1);
        //Delete possibleEdges from component
        component.RemoveEdge(currentNodeId, n1);
        component.RemoveEdge(currentNodeId, n2);
        if (component.IsEdge(n1, n2)) {
            ++face_num;
            //Update degreeTwo nodes
            INDEX deg1 = component.degree(n1);
            INDEX deg2 = component.degree(n2);
            if (deg1 == 2){
                degree2Nodes.emplace_back(n1);
            }
            if (deg2 == 2){
                degree2Nodes.emplace_back(n2);
            }
        }
        else{
            component.AddEdge(n1, n2);
        }
    }
}

inline void GraphAlgorithms::CheckingOuterpanarity(const GraphStruct &graph, const GraphStruct &outerplanarSubgraph, int &notOuterplanarSubgraphs,
                           int &notMaximalSubgraphs, std::vector<int> &nonOuterplanarSeeds,
                           std::vector<int> &nonMaximalSeeds, std::vector<double> &algorithmMissingEdges,
                           std::vector<double> &maximalEdges, int seed) {
//GraphFunctions::print(_subgraph);
    bool outerplanar = IsOuterPlanar(outerplanarSubgraph);
    std::vector<NodePair> missingEdges;
    bool maximalOuterplanar = IsMaximalOuterplanarSubgraph(graph, outerplanarSubgraph, missingEdges);
    std::string answer;
    std::string maximalAnswer;
    if (outerplanar) {
        answer = "Yes";
    } else {
        ++notOuterplanarSubgraphs;
        nonOuterplanarSeeds.emplace_back(seed);
        answer = "No";
    }
    if (maximalOuterplanar) {
        maximalAnswer = "Yes";

    } else {
        ++notMaximalSubgraphs;
        nonMaximalSeeds.emplace_back(seed);
        maximalAnswer = "No";
    }
    algorithmMissingEdges.emplace_back(missingEdges.size());
//    if (printLevel == PrintLevel::ALL) {
//        std::cout << "Outerplanar: " << answer << ", maximal: " << maximalAnswer << std::endl;
//
//        if (!maximalOuterplanar) {
//            std::cout << "Missing Edges ";
//            for (auto const &edge: missingEdges) {
//                std::cout << "(" << edge.first() << ", " << edge.second() << ")";
//            }
//            std::cout << std::endl;
//        }
//        std::cout << "//////////////////////////////////////" << std::endl;
//    }
    maximalEdges.emplace_back(outerplanarSubgraph.edges() + missingEdges.size());
}

inline bool GraphAlgorithms::IsOuterPlanar(const GraphStruct &graph, NodeId src, NodeId dst) {
    std::vector<std::vector<NodeId>> components;
    GetBiconnectedComponents(graph, components);
    for (const auto& component : components) {
        if (component.size() > 2) {
            // with src and dst given, only the biconnected component that contains both of them is tested
            if (src == static_cast<NodeId>(-1) || dst == static_cast<NodeId>(-1) || (std::find(component.begin(), component.end(), src) != component.end() && std::find(component.begin(), component.end(), dst) != component.end())) {
                GraphStruct componentGraph = GraphFunctions::SubGraph(graph, component);
                if (componentGraph.edges() > 2 * componentGraph.nodes() - 3) {
                    return false;
                } else {
                    GraphStruct algorithmGraph;
                    Nodes degree2Nodes;
                    std::unordered_map<NodePair, int, hashNodePair> triangulationCount;
                    std::vector<NodePair> pairs;
                    std::vector<NodePair> edges;
                    //Preprocessing on get_node degrees
                    for (auto node : componentGraph) {
                        algorithmGraph.AddNode();
                        INDEX degree = componentGraph.degree(node);
                        if (degree == 2) {
                            degree2Nodes.emplace_back(node);
                        }
                    }
                    for (auto edge = componentGraph.first_edge(); edge != componentGraph.last_edge(); ++edge) {
                        algorithmGraph.AddEdge(*edge);
                        triangulationCount[NodePair(*edge, false)] = 0;
                    }
                    while (!degree2Nodes.empty()) {
                        NodeId cNode = degree2Nodes.back();
                        degree2Nodes.pop_back();
                        if (algorithmGraph.degree(cNode) == 2) {
                            NodeId near = algorithmGraph[cNode][0];
                            NodeId next = algorithmGraph[cNode][1];
                            NodePair nodePair = NodePair(near, next);
                            algorithmGraph.RemoveEdge(cNode, near);
                            algorithmGraph.RemoveEdge(cNode, next);
                            if (!algorithmGraph.IsEdge(near, next)) {
                                algorithmGraph.AddEdge(near, next);
                                triangulationCount[nodePair] = std::max(1, std::max(
                                        triangulationCount[NodePair(cNode, near)],
                                        triangulationCount[NodePair(cNode, next)]));
                                if (triangulationCount[nodePair] > 2) {
                                    return false;
                                }
                            } else {
                                triangulationCount[nodePair] += 1;
                                if (triangulationCount[nodePair] > 2 ||
                                    triangulationCount[NodePair(cNode, near)] == 2 ||
                                    triangulationCount[NodePair(cNode, next)] == 2) {
                                    return false;
                                }
                                if (algorithmGraph.degree(near) == 2) {
                                    degree2Nodes.emplace_back(near);
                                }
                                if (algorithmGraph.degree(next) == 2) {
                                    degree2Nodes.emplace_back(next);
                                }
                            }
                        }
                    }
                    if (algorithmGraph.edges() > 1) {
                        return false;
                    }
                }
            }
        }
    }
    return true;
}

inline bool GraphAlgorithms::IsMaximalOuterplanarSubgraph(const GraphStruct &graph, const GraphStruct & subgraph, std::vector<NodePair>& missingEdges) {
    bool outerplanar = IsOuterPlanar(subgraph);
    if (!outerplanar){
        return false;
    }
    missingEdges.clear();
    if (subgraph.nodes() != graph.nodes()) {
        throw std::invalid_argument("IsMaximalOuterplanarSubgraph: the subgraph must have the nodes of the graph");
    }

    GraphStruct check_graph = subgraph;
    // connected components of check_graph (edges are only ever added to it): an edge between two components is a
    // bridge, which never breaks outerplanarity, so the biconnected component test is only needed inside a component
    std::vector<NodeId> component_of(check_graph.nodes());
    for (NodeId i = 0; i < check_graph.nodes(); ++i) {
        component_of[i] = i;
    }
    auto find = [&](NodeId x) {
        while (component_of[x] != x) {
            component_of[x] = component_of[component_of[x]];
            x = component_of[x];
        }
        return x;
    };
    for (NodeId u = 0; u < check_graph.nodes(); ++u) {
        for (NodeId v : check_graph.get_neighbors(u)) {
            component_of[find(u)] = find(v);
        }
    }

    for (auto edge = graph.first_edge(); edge != graph.last_edge(); ++edge) {
        const NodeId src = (*edge).first;
        const NodeId dst = (*edge).second;
        if (src == dst || check_graph.IsEdge(*edge)) {
            continue;
        }
        check_graph.AddEdge(*edge);
        bool additionalEdge = find(src) != find(dst) || IsOuterPlanar(check_graph, src, dst);
        if (additionalEdge){
            missingEdges.emplace_back(*edge, false);
            component_of[find(src)] = find(dst);
        }
        else{
            check_graph.RemoveEdge(*edge);
        }
    }
    if (missingEdges.empty()){
        return true;
    }
    return false;
}


namespace graph_algorithms_detail {
    /**
     * @brief Iterative Hopcroft-Tarjan biconnected components, one DFS tree rooted at root.
     * @details This is a faithful iterative transformation of the former recursive BCCUtil: it visits the
     * neighbours in the same order, and pops the components in the same order, so the output is unchanged.
     * The explicit stack of (node, next neighbour index, children) frames removes the recursion depth limit
     * (a 50k-node path overflowed the 8 MB stack before).
     * @param disc discovery time per node, NodeId(-1) if unvisited
     * @param visitedId stamp per node, used to add each node once per component
     * @param time the running discovery time; incremented on discovery and after each popped component
     */
    template<typename TimeT>
    inline void BCCIterative(const GraphStruct &graph, std::vector<std::vector<NodeId>> &components, NodeId root,
                             std::vector<NodeId> &disc, std::vector<NodeId> &low,
                             std::vector<std::pair<NodeId, NodeId>> &edges, std::vector<NodeId> &parents,
                             std::vector<NodeId> &visitedId, TimeT &time) {
        struct Frame {
            NodeId node;
            INDEX next;
            int children;
        };
        constexpr NodeId unvisited = static_cast<NodeId>(-1);
        auto add_once = [&](NodeId node) {
            if (visitedId[node] != static_cast<NodeId>(time)) {
                components.back().emplace_back(node);
                visitedId[node] = static_cast<NodeId>(time);
            }
        };
        std::vector<Frame> stack;
        disc[root] = low[root] = static_cast<NodeId>(++time);
        stack.push_back({root, 0, 0});
        while (!stack.empty()) {
            Frame &frame = stack.back();
            const NodeId u = frame.node;
            if (frame.next < graph.degree(u)) {
                const NodeId v = graph.neighbor(u, frame.next);
                ++frame.next;
                if (disc[v] == unvisited) {
                    // tree edge: descend into v (frame is not used after the push_back)
                    ++frame.children;
                    parents[v] = u;
                    edges.emplace_back(u, v);
                    disc[v] = low[v] = static_cast<NodeId>(++time);
                    stack.push_back({v, 0, 0});
                } else if (v != parents[u]) {
                    // back edge (or the second direction of an edge to a descendant)
                    low[u] = std::min(low[u], disc[v]);
                    if (disc[v] < disc[u]) {
                        edges.emplace_back(u, v);
                    }
                }
                continue;
            }
            // all neighbours of u are done: return to the parent
            stack.pop_back();
            if (stack.empty()) {
                break;
            }
            const Frame &parentFrame = stack.back();
            const NodeId p = parentFrame.node;
            low[p] = std::min(low[p], low[u]);
            // If p is an articulation point (or the root with more than one child), pop the edges up to p -- u
            if ((disc[p] == 1 && parentFrame.children > 1) || (disc[p] > 1 && low[u] >= disc[p])) {
                components.emplace_back();
                while (edges.back().first != p || edges.back().second != u) {
                    add_once(edges.back().first);
                    add_once(edges.back().second);
                    edges.pop_back();
                }
                add_once(edges.back().first);
                add_once(edges.back().second);
                edges.pop_back();
                ++time;
            }
        }
    }
}

// Biconnected components of the DFS tree rooted at u (iterative, see graph_algorithms_detail::BCCIterative)
inline void GraphAlgorithms::BCCUtil(const GraphStruct& graph, std::vector<std::vector<NodeId>>& components, NodeId u, std::vector<NodeId>& disc, std::vector<NodeId>& low, std::vector<std::pair<NodeId, NodeId>>& edges, std::vector<NodeId>& parents, std::vector<NodeId>& visitedId, int& discovery_time)
{
    graph_algorithms_detail::BCCIterative(graph, components, u, disc, low, edges, parents, visitedId, discovery_time);
}

// Biconnected components of the DFS tree rooted at u, using the search tables of the GraphExtended
inline void GraphAlgorithms::BCCUtil(GraphExtended& graph, std::vector<std::vector<NodeId>>& components, NodeId u, std::vector<NodeId>& low, std::vector<std::pair<NodeId, NodeId>>& edges)
{
    // GraphExtended::ResetSearchInformation does not resize _parents (P-15), so make sure it fits here
    if (graph._parents.size() != graph.nodes()) {
        graph._parents.resize(graph.nodes(), static_cast<NodeId>(-1));
    }
    graph_algorithms_detail::BCCIterative(static_cast<const GraphStruct &>(graph), components, u, graph._distances, low, edges,
                                          graph._parents, graph._visited, graph._visited_id);
}


// The function to do DFS traversal. It uses BCCUtil()
inline void GraphAlgorithms::GetBiconnectedComponents(const GraphStruct& graph, std::vector<std::vector<NodeId>>& components)
{
    components.clear();
    std::vector<NodeId> disc = std::vector<NodeId>(graph.nodes(), -1);
    std::vector<NodeId> low = std::vector<NodeId>(graph.nodes(), -1);
    std::vector<NodeId> parents = std::vector<NodeId>(graph.nodes(), -1);
    std::vector<std::pair<NodeId, NodeId>> edges;
    std::vector<NodeId> visitedId = std::vector<NodeId>(graph.nodes(), -1);
    int discovery_time = 0;

    for (int i = 0; i < graph.nodes(); i++) {
        if (disc[i] == -1) {
            GraphAlgorithms::BCCUtil(graph, components, i, disc, low, edges, parents, visitedId, discovery_time);
        }
        if (!edges.empty()) {
            int j = 0;
            components.emplace_back();
            // If stack is not empty, pop all edges from stack
            while (!edges.empty()) {
                j = 1;
                if (visitedId[edges.back().first] != discovery_time) {
                    components.back().emplace_back(edges.back().first);
                    visitedId[edges.back().first] = discovery_time;
                }
                if (visitedId[edges.back().second] != discovery_time) {
                    components.back().emplace_back(edges.back().second);
                    visitedId[edges.back().second] = discovery_time;
                }
                edges.pop_back();
            }
            if (j == 1) {
                discovery_time++;
            }
        }
    }
}

inline void GraphAlgorithms::AddRandomEdges(GraphStruct &graph, INDEX edgeNum, int seed) {
    if (edgeNum == 0) {
        return;
    }
    std::mt19937_64 gen(seed);
    const INDEX n = graph.nodes();
    // number of node pairs {u, v} with u != v that are not yet an edge
    INDEX existing = 0;
    for (NodeId u = 0; u < n; ++u) {
        for (NodeId v : graph.get_neighbors(u)) {
            if (u < v) {
                ++existing;
            }
        }
    }
    const INDEX capacity = n < 2 ? 0 : n * (n - 1) / 2 - existing;
    if (edgeNum > capacity) {
        throw std::range_error("Cannot add " + std::to_string(edgeNum) + " edges! At most " + std::to_string(capacity) + " node pairs are free");
    }
    if (2 * edgeNum <= capacity) {
        // at least half of the free pairs stay free, so rejection sampling needs at most 2 draws per edge on average
        for (INDEX added = 0; added < edgeNum;) {
            NodeId src = std::uniform_int_distribution<NodeId>(0, n - 1)(gen);
            NodeId dst = std::uniform_int_distribution<NodeId>(0, n - 1)(gen);
            if (src != dst && graph.AddEdge(src, dst)) {
                ++added;
            }
        }
    } else {
        // dense request: list the free pairs and pick edgeNum of them uniformly (partial Fisher-Yates)
        std::vector<std::pair<NodeId, NodeId>> free_pairs;
        free_pairs.reserve(capacity);
        for (NodeId u = 0; u < n; ++u) {
            for (NodeId v = u + 1; v < n; ++v) {
                if (!graph.IsEdge(u, v)) {
                    free_pairs.emplace_back(u, v);
                }
            }
        }
        for (INDEX i = 0; i < edgeNum; ++i) {
            INDEX j = std::uniform_int_distribution<INDEX>(i, free_pairs.size() - 1)(gen);
            std::swap(free_pairs[i], free_pairs[j]);
            graph.AddEdge(free_pairs[i].first, free_pairs[i].second);
        }
    }
}

inline INDEX GraphAlgorithms::GetConnectedComponents(GraphExtended &graph, std::vector<std::vector<NodeId>> &connected_components) {
    connected_components.clear();
    if (graph.nodes() > 0) {
        connected_components.emplace_back();
        graph.ResetSearchInformation();
        int root_node_id = 0;
        std::queue<NodeId> queue;
        INDEX number_nodes_visited = 0;
        std::vector<NodeId> unvisited_nodes;
        queue.push(root_node_id);
        graph._visited[root_node_id] = graph._visited_id;
        connected_components.back().emplace_back(root_node_id);

        while (!queue.empty() || number_nodes_visited < graph.nodes()) {
            if (queue.empty()) {
                if (connected_components.size() == 1) {
                    for (int i = 0; i < graph.nodes(); ++i) {
                        if (graph._visited[i] != graph._visited_id) {
                            unvisited_nodes.push_back(i);
                        }
                    }
                }
                connected_components.emplace_back();
                while (graph._visited[unvisited_nodes.back()] == graph._visited_id) {
                    unvisited_nodes.pop_back();
                }
                if (!unvisited_nodes.empty()) {
                    queue.push(unvisited_nodes.back());
                    graph._visited[unvisited_nodes.back()] = graph._visited_id;
                    connected_components.back().emplace_back(unvisited_nodes.back());
                } else {
                    break;
                }
            } else {
                NodeId current_node = queue.front();
                if (graph._visited[current_node] == graph._visited_id) {
                    ++number_nodes_visited;
                }
                queue.pop();
                    for (auto neighbor: graph.get_neighbors(current_node)) {
                        if (graph._visited[neighbor] != graph._visited_id) {
                            graph._visited[neighbor] = graph._visited_id;
                            connected_components.back().emplace_back(neighbor);
                            queue.push(neighbor);
                        }
                    }
            }
        }
    }
    return connected_components.size();
}

inline INDEX GraphAlgorithms::GetConnectedComponents(GraphExtended &graph, std::vector<GraphExtended> &connected_components) {
    connected_components.clear();
    std::vector<std::vector<NodeId>> cmp_vector;
    GetConnectedComponents(graph, cmp_vector);
    for (const auto& cmp : cmp_vector){
        connected_components.emplace_back(GraphFunctions::SubGraph(graph, cmp));
    }
    return connected_components.size();
}

inline void GraphAlgorithms::GetLargestConnectedComponent(GraphExtended &graph, std::vector<NodeId> &largest_connected_component)
{
    std::vector<std::vector<NodeId>> connected_components;
    GraphAlgorithms::GetConnectedComponents(graph, connected_components);
    largest_connected_component.clear();
    if (connected_components.empty()) {
        return;
    }
    INDEX index_of_largest_connected_component = 0;
    NodeId size_of_largest_connected_component = 0;
    for (INDEX i = 0; i < connected_components.size(); ++i){
        if (connected_components[i].size() > size_of_largest_connected_component){
            index_of_largest_connected_component = i;
            size_of_largest_connected_component = connected_components[i].size();
        }
    }
    largest_connected_component = std::move(connected_components[index_of_largest_connected_component]);
}
inline void GraphAlgorithms::GetLargestConnectedComponent(GraphExtended &graph, GraphExtended &largest_connected_component){
    std::vector<NodeId> largest_connected_component_nodes;
    GetLargestConnectedComponent(graph, largest_connected_component_nodes);
    if (largest_connected_component_nodes.size() == graph.nodes()){
        largest_connected_component = graph;
    }
    else {
        largest_connected_component = GraphExtended(GraphFunctions::SubGraph(graph, largest_connected_component_nodes));
    }

}

inline INDEX GraphAlgorithms::GetConnectedComponents(const GraphStruct &graph, std::vector<std::vector<NodeId>> &connected_components, std::vector<bool>& visited) {
    connected_components.clear();
    if (visited.size() != graph.nodes()){
        visited.resize(graph.nodes(), false);
    }
    std::fill(visited.begin(), visited.end(), false);
    if (graph.nodes() > 0) {
        connected_components.emplace_back();
        int root_node_id = 0;
        std::queue<NodeId> queue;
        INDEX number_nodes_visited = 0;
        std::vector<NodeId> unvisited_nodes;
        queue.push(root_node_id);
        visited[root_node_id] = true;
        connected_components.back().emplace_back(root_node_id);

        while (!queue.empty() || number_nodes_visited < graph.nodes()) {
            if (queue.empty()) {
                if (connected_components.size() == 1) {
                    for (int i = 0; i < graph.nodes(); ++i) {
                        if (!visited[i]) {
                            unvisited_nodes.push_back(i);
                        }
                    }
                }
                connected_components.emplace_back();
                while (visited[unvisited_nodes.back()]) {
                    unvisited_nodes.pop_back();
                }
                if (!unvisited_nodes.empty()) {
                    queue.push(unvisited_nodes.back());
                    visited[unvisited_nodes.back()] = true;
                    connected_components.back().emplace_back(unvisited_nodes.back());
                } else {
                    break;
                }
            } else {
                NodeId current_node = queue.front();
                if (visited[current_node]) {
                    ++number_nodes_visited;
                }
                queue.pop();
                for (auto neighbor: graph.get_neighbors(current_node)) {
                    if (!visited[neighbor]) {
                        visited[neighbor] = true;
                        connected_components.back().emplace_back(neighbor);
                        queue.push(neighbor);
                    }
                }
            }
        }
    }
    return connected_components.size();
}

inline INDEX GraphAlgorithms::GetConnectedComponents(const GraphStruct &graph, std::vector<GraphStruct> &connected_components, std::vector<bool>& visited) {
    connected_components.clear();
    std::vector<std::vector<NodeId>> cmp_vector;
    GetConnectedComponents(graph, cmp_vector, visited);
    for (const auto& cmp : cmp_vector){
        connected_components.emplace_back(GraphFunctions::SubGraph(graph, cmp));
    }
    return connected_components.size();
}

inline void GraphAlgorithms::GetLargestConnectedComponent(const GraphStruct &graph, std::vector<NodeId> &largest_connected_component, std::vector<bool>& visited)
{
    std::vector<std::vector<NodeId>> connected_components;
    GraphAlgorithms::GetConnectedComponents(graph, connected_components, visited);
    largest_connected_component.clear();
    if (connected_components.empty()) {
        return;
    }
    INDEX index_of_largest_connected_component = 0;
    NodeId size_of_largest_connected_component = 0;
    for (INDEX i = 0; i < connected_components.size(); ++i){
        if (connected_components[i].size() > size_of_largest_connected_component){
            index_of_largest_connected_component = i;
            size_of_largest_connected_component = connected_components[i].size();
        }
    }
    largest_connected_component = std::move(connected_components[index_of_largest_connected_component]);
}
inline void GraphAlgorithms::GetLargestConnectedComponent(const GraphStruct &graph, GraphStruct &largest_connected_component, std::vector<bool>& visited){
    std::vector<NodeId> largest_connected_component_nodes;
    GetLargestConnectedComponent(graph, largest_connected_component_nodes, visited);
    if (largest_connected_component_nodes.size() == graph.nodes()){
        largest_connected_component = graph;
    }
    else {
        largest_connected_component = GraphFunctions::SubGraph(graph, largest_connected_component_nodes);
    }

}


inline void GraphAlgorithms::GetBiconnectedComponents(GraphExtended &graph, std::vector<std::vector<NodeId>> &components) {
    components.clear();
    graph.ResetSearchInformation();
    std::vector<NodeId> low = std::vector<NodeId>(graph.nodes(), -1);
    std::vector<std::pair<NodeId, NodeId>> edges;

    for (int i = 0; i < graph.nodes(); i++) {
        if (graph._distances[i] == -1) {
            GraphAlgorithms::BCCUtil(graph, components, i, low, edges);
        }
        if (!edges.empty()) {
            int j = 0;
            components.emplace_back();
            // If stack is not empty, pop all edges from stack
            while (!edges.empty()) {
                j = 1;
                if (graph._visited[edges.back().first] != graph._visited_id) {
                    components.back().emplace_back(edges.back().first);
                    graph._visited[edges.back().first] = graph._visited_id;
                }
                if (graph._visited[edges.back().second] != graph._visited_id) {
                    components.back().emplace_back(edges.back().second);
                    graph._visited[edges.back().second] = graph._visited_id;
                }
                edges.pop_back();
            }
            if (j == 1) {
                graph._visited_id++;
            }
        }
    }

}

inline void GraphAlgorithms::GetBiconnectedComponents(GraphExtended &graph, std::vector<GraphExtended> &components) {
    std::vector<std::vector<NodeId>> component_nodes;
    GraphAlgorithms::GetBiconnectedComponents(graph, component_nodes);
    components.clear();
    for (const auto& component : component_nodes){
        components.emplace_back(GraphFunctions::SubGraph(graph, component));
    }
}

#endif //LIBGRAPH_GRAPHALGORITHMS_H
