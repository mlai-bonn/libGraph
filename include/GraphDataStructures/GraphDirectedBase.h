//
// Created by florian on 23.10.23.
//

#ifndef GRAPH_DIRECTED_BASE_H
#define GRAPH_DIRECTED_BASE_H

#include <deque>
#include "GraphBase.h"

struct DGraphStruct : public GraphStruct {
    //Constructors
    DGraphStruct()= default;
    explicit DGraphStruct(const std::filesystem::path& graphPath, const LoadOptions& options = {});
    explicit DGraphStruct(GraphStruct& graph);
    explicit DGraphStruct(const std::string& name, INDEX size);
    explicit DGraphStruct(const std::string&name, INDEX size, const Labels& labels);



    //Load and save
    bool IsDirected() const override { return true; }

    void Init(const std::string& name, int size, int edges, int nodeFeatures, int edgeFeatures, const std::vector<std::string>& nodeFeatureNames, const std::vector<std::string>& edgeFeatureNames) override;


    // Graph manipulation (functions that change the underlying graph data)
    // change behaviour of adding edges because of directedness
    // Edges (the other AddEdge/RemoveEdge overloads of GraphStruct forward to these two)
    using GraphStruct::AddEdge;
    using GraphStruct::RemoveEdge;
    bool AddEdge(NodeId source, NodeId destination, CheckExistence check_existence) override;
    bool RemoveEdge(NodeId source, NodeId destination) override;


    void ReadNodeFeatures(double value, INDEX pos, const std::string& nodeFeatureName) override;
    void Reset(INDEX size) override;


    using GraphStruct::IsEdge;
    bool IsEdge(NodeId source, NodeId destination) const override;
    bool edge(NodeId source, NodeId destination, bool directed) const;
    static DGraphStruct GetBFSTree(const GraphStruct& graph, NodeId rootNodeId);
    INDEX out_degree(NodeId node);
    INDEX in_degree(NodeId node);

    bool operator==(const DGraphStruct &rhs) const {
        if (static_cast<const GraphStruct&>(*this) != static_cast<const GraphStruct&>(rhs)){
            return false;
        }
        if (_in_degrees != rhs._in_degrees){
            return false;
        }
        if (_out_degrees != rhs._out_degrees){
            return false;
        }
        return true;
    }

    // in/out degree per node (size nodes(), kept in sync by the node hooks)
    std::vector<NodeId> _in_degrees;
    std::vector<NodeId> _out_degrees;

protected:
    void on_nodes_added(INDEX number, const std::vector<std::vector<double>>& nodeData) override;
    void on_node_removed(NodeId nodeId) override;
    void on_edges_rebuilt() override;
};


/// Construct a directed graph from an undirected graph
/// \param graph
inline DGraphStruct::DGraphStruct(GraphStruct & graph) : GraphStruct(graph){
    for (INDEX i = 0; i < graph.nodes(); ++i) {
        this->_in_degrees.emplace_back(graph.degree(i));
        this->_out_degrees.emplace_back(graph.degree(i));
    }
}

/// Construct a directed graph by certain size
/// \param name
/// \param size
inline DGraphStruct::DGraphStruct(const std::string& name, const INDEX size) : GraphStruct(name, size, Labels()){
    this->_in_degrees.resize(size, 0);
    this->_out_degrees.resize(size, 0);
}

/// Constructor of directed graph with certain size and given labels
/// \param name
/// \param size
/// \param labels
inline DGraphStruct::DGraphStruct(const std::string& name, const INDEX size, const Labels &labels) : GraphStruct(name, size, labels) {
    this->_in_degrees.resize(size, 0);
    this->_out_degrees.resize(size, 0);
}

/// Read directed graph from file
/// \param graphPath
/// \param relabeling
/// \param withLabels
/// \param labelPath
inline DGraphStruct::DGraphStruct(const std::filesystem::path & graphPath, const LoadOptions& options){
    // the loaders add arcs one-way for directed types (IsDirected); in/out degrees via the node hooks
    GraphStruct::Load(graphPath.string(), options);
}

inline INDEX DGraphStruct::out_degree(NodeId node) {
    return this->_out_degrees[node];
}



/// Ad an edge to a directed graph
/// \param source
/// \param destination
/// \param check_existence
/// \return
inline bool DGraphStruct::AddEdge(const NodeId source, NodeId destination, const CheckExistence check_existence) {
    check_node(source, "AddEdge");
    check_node(destination, "AddEdge");
    if (check_existence && IsEdge(source, destination)) {
        return false;
    }
    insert_sorted(this->_graph[source], destination);
    ++this->_edges;
    ++this->_in_degrees[destination];
    ++this->_out_degrees[source];
    // _degrees counts in- plus out-arcs (a loop counts twice, like in- and out-degree)
    ++this->_degrees[destination];
    ++this->_degrees[source];
    this->maxDegree = std::max(this->maxDegree, static_cast<int>(std::max(this->degree(source), this->degree(destination))));
    this->invalidate_derived();
    return true;
}

inline bool DGraphStruct::RemoveEdge(const NodeId source, const NodeId destination) {
    check_node(source, "RemoveEdge");
    check_node(destination, "RemoveEdge");
    Nodes& out = this->_graph[source];
    const auto it_source = std::lower_bound(out.begin(), out.end(), destination);
    if (it_source == out.end() || *it_source != destination) {
        return false;
    }
    out.erase(it_source);
    --_degrees[source];
    --_degrees[destination];
    --this->_in_degrees[destination];
    --this->_out_degrees[source];
    --this->_edges;
    this->invalidate_derived();
    return true;
}

/// Check if edge in directed graph exists
/// \param source
/// \param destination
/// \return
inline bool DGraphStruct::IsEdge(NodeId source, NodeId destination) const {
    return DGraphStruct::edge(source, destination, true);
}

/// Check if edge in directed graph exists
/// \param source
/// \param destination
/// \param directed
/// \return
inline bool DGraphStruct::edge(NodeId source, NodeId destination, bool directed) const {
    if (source >= this->nodes() || destination >= this->nodes()) {
        return false;
    }
    if (directed){
        return std::binary_search(this->_graph[source].begin(), this->_graph[source].end(), destination);
    }
    else{
        if (std::binary_search(this->_graph[source].begin(), this->_graph[source].end(), destination)){
            return true;
        }
        return std::binary_search(this->_graph[destination].begin(), this->_graph[destination].end(), source);
    }
}

inline INDEX DGraphStruct::in_degree(NodeId node) {
    return _in_degrees[node];
}
///
/// \param graph
/// \param rootNodeId
/// \return
inline DGraphStruct DGraphStruct::GetBFSTree(const GraphStruct &graph, const NodeId rootNodeId) {
    DGraphStruct BFSTree = DGraphStruct(graph.GetName() + "BFS_Tree", graph.nodes(), graph.labels());
    if (rootNodeId >= graph.nodes()) {
        throw std::out_of_range("GetBFSTree: node " + std::to_string(rootNodeId) + " does not exist");
    }
    std::vector<bool> VisitedNodes = std::vector<bool>(graph.nodes(), false);
    VisitedNodes[rootNodeId] = true;
    // FIFO queue (vector::insert(begin()) made the BFS quadratic, C2-31/C5-20)
    std::deque<NodeId> CurrentNodes;
    CurrentNodes.push_back(rootNodeId);
    while (!CurrentNodes.empty()){
        const NodeId NextNodeId = CurrentNodes.front();
        CurrentNodes.pop_front();
        for (NodeId neighborId : graph.get_neighbors(NextNodeId)) {
            if (!VisitedNodes[neighborId]){
                VisitedNodes[neighborId] = true;
                CurrentNodes.push_back(neighborId);
                BFSTree.AddEdge(NextNodeId, neighborId, CheckExistence(false));
            }
        }
    }
    return BFSTree;
}

inline void DGraphStruct::Init(const std::string &name, int size, int edges, int nodeFeatures, int edgeFeatures,
                        const std::vector<std::string> &nodeFeatureNames,
                        const std::vector<std::string> &edgeFeatureNames) {
    GraphStruct::Init(name, size, edges, nodeFeatures, edgeFeatures, nodeFeatureNames, edgeFeatureNames);
    //Create graph
    this->_in_degrees.resize(_nodes);
    this->_out_degrees.resize(_nodes);
}

inline void DGraphStruct::Reset(const INDEX size) {
    GraphStruct::Reset(size);
    this->_in_degrees.assign(size, 0);
    this->_out_degrees.assign(size, 0);
}

inline void DGraphStruct::on_edges_rebuilt() {
    this->_in_degrees.assign(this->nodes(), 0);
    this->_out_degrees.assign(this->nodes(), 0);
    for (NodeId source = 0; source < this->nodes(); ++source) {
        this->_out_degrees[source] = this->_graph[source].size();
        for (const NodeId destination : this->_graph[source]) {
            ++this->_in_degrees[destination];
        }
    }
}

inline void DGraphStruct::on_nodes_added(INDEX, const std::vector<std::vector<double>>&) {
    this->_in_degrees.resize(this->nodes(), 0);
    this->_out_degrees.resize(this->nodes(), 0);
}

inline void DGraphStruct::on_node_removed(const NodeId nodeId) {
    if (nodeId < this->_in_degrees.size()) {
        this->_in_degrees.erase(this->_in_degrees.begin() + static_cast<std::ptrdiff_t>(nodeId));
    }
    if (nodeId < this->_out_degrees.size()) {
        this->_out_degrees.erase(this->_out_degrees.begin() + static_cast<std::ptrdiff_t>(nodeId));
    }
}

inline void DGraphStruct::ReadNodeFeatures(double value, INDEX pos, const std::string &nodeFeatureName) {
    GraphStruct::ReadNodeFeatures(value, pos, nodeFeatureName);
}

#endif //GRAPH_DIRECTED_BASE_H
