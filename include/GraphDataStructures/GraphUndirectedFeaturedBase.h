//
// Created by florian on 23.10.23.
//

#ifndef GRAPHUNDIRECTEDFEATUREBASE
#define GRAPHUNDIRECTEDFEATUREBASE

#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
#include "GraphBase.h"


struct UDataGraph : GraphStruct{
    /**
     * Default constructor
     */
    UDataGraph();
    /**
     * Default destructor
     */
    ~UDataGraph() override = default;

    /**
     *
     * @param name name of the graph
     * @param size size of the graph, i.e., number of nodes
     */
    UDataGraph(const std::string& name, INDEX size);

    /**
     *
     * @param name name of the graph
     * @param size size of the graph, i.e., number of nodes
     * @param labels labels of the nodes
     */
    UDataGraph(const std::string& name, INDEX size, const Labels& labels);

    /**
     *
     * @param graphPath
     * @param relabeling
     * @param withLabels
     * @param labelPath
     */
    explicit UDataGraph(const std::filesystem::path& graphPath, const LoadOptions& options = {});



    void Init(const std::string& name, int size, int edges, int nodeFeatures, int edgeFeatures, const std::vector<std::string>& nodeFeatureNames, const std::vector<std::string>& edgeFeatureNames) override;
    void ReadNodeFeatures(double value, INDEX pos, const std::string& nodeFeatureName) override;

    // writers: the node data (plus "label" for labeled graphs without a label column) and the edge data
    std::vector<std::string> node_feature_names() const override;
    void node_features(NodeId node, std::vector<double>& values) const override;
    std::vector<std::string> edge_feature_names() const override;
    void edge_features(NodeId source, NodeId destination, std::vector<double>& values) const override;

    // Graph Manipulation
    // Graph manipulation (functions that change the underlying graph data)
    // Nodes
    void RelabelNode(NodeId nodeId, Label newLabel) override;
    void Reset(INDEX size) override;
    void RelabelNode(NodeId nodeId, Label newLabel, const std::vector<double>& nodeData) override;

    // Edges (edges added without data get empty edge data)
    using GraphStruct::AddEdge;
    using GraphStruct::RemoveEdge;
    bool AddEdge(NodeId source, NodeId destination, CheckExistence check_existence) override;
    bool AddEdge(NodeId source, NodeId destination, const std::vector<double>& edgeData) override;
    bool AddEdge(NodeId source, NodeId destination, const std::vector<double>& edgeData, bool check_existence) override;
    bool AddEdge(const std::pair<NodeId, NodeId>& edge, const std::vector<double>& edgeData, bool check_existence) override;

    bool RemoveEdge(NodeId source, NodeId destination) override;
    bool RemoveEdge(const std::pair<NodeId, NodeId>& edge) override;

    void RelabelEdge(NodeId source, NodeId destination, const std::vector<double>& edgeData) override;
    void RelabelEdge(const std::pair<NodeId, NodeId>& edge, const std::vector<double>& newEdgeData) override;

    // Data access (const functions that do not change the underlying graph data)
    double GetNodeData(NodeId node, const std::string& type) const override;
    double GetNodeData(NodeId node, int index) const override;
    const std::vector<double>& GetNodeData(NodeId node) const override;

    double GetEdgeData(const EDGE & edge, const std::string& type) const override;
    double GetEdgeData(const EDGE & edge, int index) const override;
    const std::vector<double>& GetEdgeData(const EDGE& edge) const override;


    void add_edge_data(const EDGE & edge, const std::string& type, double data);
    void add_edge_data(const EDGE & edge, int index, double data);
    void add_edge_data(const EDGE & edge, const std::vector<double>& data);

    // set node data names
    void set_node_data_names(const std::unordered_map<std::string, int>& nodeDataNames);
    // set edge data names
    void set_edge_data_names(const std::unordered_map<std::string, int>& edgeDataNames);


    static bool dijkstra(const UDataGraph& graph, NodeId src, double (*weight_function)(const UDataGraph&, EDGE), std::vector<double>& distances);
    static bool dijkstra(const UDataGraph& graph, NodeId src, NodeId dest, double (*weight_function)(const UDataGraph&, EDGE), std::vector<NodeId>& path, std::vector<double>& distances, double& length);

    bool operator==(const UDataGraph &rhs) const {
        if (static_cast<const GraphStruct&>(*this) != static_cast<const GraphStruct&>(rhs)){
            return false;
        }
        if (_edge_data_size != rhs._edge_data_size){
            return false;
        }
        if (_node_data_size != rhs._node_data_size){
            return false;
        }
        if (_node_data_names != rhs._node_data_names){
            return false;
        }
        if (_edge_data_names != rhs._edge_data_names){
            return false;
        }
        if (_node_data != rhs._node_data){
            return false;
        }
        if (_edge_data != rhs._edge_data){
            return false;
        }
        return true;
    }

protected:
    void on_nodes_added(INDEX number, const std::vector<std::vector<double>>& nodeData) override;
    void on_node_removed(NodeId nodeId) override;
    // loader hooks (text formats with edge features and .data node files)
    void set_loaded_edge_feature_names(const std::vector<std::string>& names) override;
    void set_loaded_edge_data(NodeId source, NodeId destination, const std::vector<double>& data) override;
    void set_loaded_node_data(const std::vector<std::string>& names, const std::vector<std::pair<NodeId, std::vector<double>>>& rows) override;

private:
    std::unordered_map<std::string, int> _node_data_names;
    std::unordered_map<std::string, int> _edge_data_names;
    std::vector<std::vector<double>> _node_data;
    std::unordered_map<INDEX, std::unordered_map<INDEX, std::vector<double>>> _edge_data;
    int _edge_data_size = 0;
    int _node_data_size = 0;
};




/// Default constructor
inline UDataGraph::UDataGraph() = default;

inline UDataGraph::UDataGraph(const std::string &name, const INDEX size) : GraphStruct(name, size) {
    this->_node_data.resize(size);
}

inline UDataGraph::UDataGraph(const std::string& name, const INDEX size, const Labels &labels) : GraphStruct(name, size, labels) {
    this->_node_data.resize(size);
}

/// Read directed data _graph from file TODO binary extension
/// \param graphPath path of the _graph file
/// \param relabeling if true node labels start with 0 and end with size-1, otherwise use original labels TODO check this
/// \param withLabels if considering node attributes
/// \param labelPath path to node data
inline UDataGraph::UDataGraph(const std::filesystem::path &graphPath, const LoadOptions& options){
    GraphStruct::Load(graphPath.string(), options);
}

inline void UDataGraph::set_loaded_edge_feature_names(const std::vector<std::string>& names) {
    std::unordered_map<std::string, int> edgeDataNames;
    for (std::size_t i = 0; i < names.size(); ++i) {
        edgeDataNames.emplace(names[i], static_cast<int>(i));
    }
    this->set_edge_data_names(edgeDataNames);
}

inline void UDataGraph::set_loaded_edge_data(const NodeId source, const NodeId destination, const std::vector<double>& data) {
    this->add_edge_data(EDGE{source, destination}, data);
}

inline void UDataGraph::set_loaded_node_data(const std::vector<std::string>& names, const std::vector<std::pair<NodeId, std::vector<double>>>& rows) {
    std::unordered_map<std::string, int> nodeDataNames;
    for (std::size_t i = 0; i < names.size(); ++i) {
        nodeDataNames.emplace(names[i], static_cast<int>(i));
    }
    this->set_node_data_names(nodeDataNames);
    this->_node_data.resize(this->nodes());
    for (const auto& [node, values] : rows) {
        this->_node_data[node] = values;
    }
}

/// Get the data of an edge using the data type
/// \param edge
/// \param type
/// \return
inline double UDataGraph::GetEdgeData(const EDGE & edge, const std::string& type) const {
    // ad a check if type exists o.w. return 0
    if (_edge_data_names.find(type) == _edge_data_names.end()) {
        return 0;
    }
    const int index = _edge_data_names.at(type);
    if (index == -1) {
        return 0;
    }
    return _edge_data.at(edge.first).at(edge.second)[index];
}

/// Get the data of an edge using the data index
/// \param edge
/// \param index
/// \return
inline double UDataGraph::GetEdgeData(const EDGE &edge, const int index) const {
    return _edge_data.at(edge.first).at(edge.second)[index];
}

/// Get edge data for some edge in a directed data _graph
/// \param edge
/// \return
inline const std::vector<double>& UDataGraph::GetEdgeData(const EDGE & edge) const {
    return _edge_data.at(edge.first).at(edge.second);
}


/// Add the data of an edge using the type
/// \param edge
/// \param type
/// \param data
inline void UDataGraph::add_edge_data(const EDGE &edge, const std::string &type, double data) {
    add_edge_data(edge, _edge_data_names[type], data);
}

/// Add the data of an edge using the edge index
/// \param edge
/// \param index
/// \param data
inline void UDataGraph::add_edge_data(const EDGE &edge, int index, double data) {
    _edge_data[edge.first][edge.second].resize(this->_edge_data_size);
    _edge_data[edge.first][edge.second][index] = data;
    _edge_data[edge.second][edge.first].resize(this->_edge_data_size);
    _edge_data[edge.second][edge.first][index] = data;
}

/// Add the data of an edge
/// \param edge
/// \param data
inline void UDataGraph::add_edge_data(const EDGE &edge, const std::vector<double> &data) {
    _edge_data[edge.first][edge.second] = data;
    _edge_data[edge.second][edge.first] = data;
}


inline void UDataGraph::set_node_data_names(const std::unordered_map<std::string, int> &nodeDataNames) {
    this->_node_data_names = nodeDataNames;
    this->_node_data_size = (int) nodeDataNames.size();
}

inline void UDataGraph::set_edge_data_names(const std::unordered_map<std::string, int> &edgeDataNames) {
    this->_edge_data_names = edgeDataNames;
    this->_edge_data_size = (int) edgeDataNames.size();
}

inline void UDataGraph::Reset(const INDEX size) {
    GraphStruct::Reset(size);
    this->_node_data.assign(size, {});
    this->_edge_data.clear();
}

inline void UDataGraph::on_nodes_added(const INDEX number, const std::vector<std::vector<double>>& nodeData) {
    // node data: one entry per node (empty data for nodes added without data)
    this->_node_data.resize(this->nodes() - number);
    if (nodeData.empty()) {
        this->_node_data.resize(this->nodes());
    } else {
        this->_node_data.insert(this->_node_data.end(), nodeData.begin(), nodeData.end());
    }
}

inline void UDataGraph::on_node_removed(const NodeId nodeId) {
    if (nodeId < this->_node_data.size()) {
        this->_node_data.erase(this->_node_data.begin() + static_cast<std::ptrdiff_t>(nodeId));
    }
    libgraph_detail::shift_edge_data_after_node_removal(this->_edge_data, nodeId);
}

inline void UDataGraph::RelabelNode(const NodeId nodeId, const Label newLabel, const std::vector<double>& nodeData) {
    this->_node_data[nodeId] = nodeData;
    GraphStruct::RelabelNode(nodeId, newLabel, nodeData);
}

inline bool UDataGraph::AddEdge(const NodeId source, const NodeId destination, const CheckExistence check_existence) {
    return UDataGraph::AddEdge(source, destination, std::vector<double>{}, check_existence);
}

inline bool UDataGraph::AddEdge(const NodeId source, const NodeId destination, const std::vector<double> &edgeData) {
    return UDataGraph::AddEdge(source, destination, edgeData, true);
}

inline bool UDataGraph::AddEdge(NodeId source, NodeId destination, const std::vector<double>& edgeData,
                                bool check_existence) {
    // check first, so that a rejected (duplicate) edge keeps its data
    if (check_existence && this->IsEdge(source, destination)) {
        return false;
    }
    GraphStruct::AddEdge(source, destination, false);
    add_edge_data(EDGE{source, destination}, edgeData);
    return true;
}

inline bool UDataGraph::AddEdge(const std::pair<NodeId, NodeId> &edge, const std::vector<double> &edgeData,
    const bool check_existence) {
    return UDataGraph::AddEdge(edge.first, edge.second, edgeData, check_existence);
}

inline bool UDataGraph::RemoveEdge(const NodeId source, const NodeId destination) {
    if (!GraphStruct::RemoveEdge(source, destination)) {
        return false;
    }
    if (const auto it = this->_edge_data.find(source); it != this->_edge_data.end()) {
        it->second.erase(destination);
    }
    if (const auto it = this->_edge_data.find(destination); it != this->_edge_data.end()) {
        it->second.erase(source);
    }
    return true;
}

inline bool UDataGraph::RemoveEdge(const std::pair<NodeId, NodeId> &edge) {
    return UDataGraph::RemoveEdge(edge.first, edge.second);
}

inline void UDataGraph::RelabelEdge(const NodeId source, const NodeId destination, const std::vector<double> &edgeData) {
    if (!this->IsEdge(source, destination)) {
        return; // no phantom data for edges that do not exist
    }
    // undirected: the edge data is stored for both orientations
    add_edge_data(EDGE{source, destination}, edgeData);
    GraphStruct::RelabelEdge(source, destination, edgeData);
}

inline void UDataGraph::RelabelEdge(const std::pair<NodeId, NodeId> &edge, const std::vector<double> &newEdgeData) {
    UDataGraph::RelabelEdge(edge.first, edge.second, newEdgeData);
}

inline void UDataGraph::RelabelNode(const NodeId nodeId, const Label newLabel) {
    GraphStruct::RelabelNode(nodeId, newLabel);
}


/// Get the node data for some node in the directed data _graph (by type)
/// \param node
/// \param type
/// \return
inline double UDataGraph::GetNodeData(NodeId node, const std::string &type) const {
    return GetNodeData(node, _node_data_names.at(type));
}

/// Get the node data for some node in the directed data _graph (by index)
/// \param node
/// \param index
/// \return
inline double UDataGraph::GetNodeData(NodeId node, int index) const {
    return _node_data.at(node).at(static_cast<std::size_t>(index));
}

/// Get the node data for some node in the directed data _graph (all data)
/// \param node
/// \return
inline const std::vector<double> &UDataGraph::GetNodeData(NodeId node) const {
    if (node >= this->nodes()) {
        throw std::out_of_range("GetNodeData: node " + std::to_string(node) + " does not exist");
    }
    if (_node_data.empty()) {
        static const std::vector<double> no_data;
        return no_data;
    }
    return _node_data[node];
}

inline bool UDataGraph::dijkstra(const UDataGraph &graph, NodeId src, double (*weight_function)(const UDataGraph&, EDGE), std::vector<double>& distances) {
    std::priority_queue p_queue = std::priority_queue<std::pair<double, NodeId>, std::vector<std::pair<double, NodeId>>, std::greater<>>();
    //initialize distances
    for (NodeId i = 0; i < graph.nodes(); i++)
        distances[i] = std::numeric_limits<double>::max();
    distances[src] = 0;
    p_queue.emplace(0.0, src);
    NodeId nodesFound = 0;
    // Find the shortest paths
    while(!p_queue.empty()){
        const std::pair<double, NodeId>& distance_node_pair = p_queue.top();
        ++nodesFound;
        NodeId nodeId = distance_node_pair.second;
        double distance = distance_node_pair.first;
        p_queue.pop();
        for (NodeId x : graph.get_neighbors(nodeId)) {
            if (distances[x] == std::numeric_limits<double>::max()) {
                distances[x] = distance + weight_function(graph, EDGE(nodeId, x));
                p_queue.emplace(distances[x], x);
            }
            else{
                distances[x] = std::min(distances[x], distance + weight_function(graph, EDGE(nodeId, x)));
            }
        }
    }
    return nodesFound == graph.nodes();
}

inline bool UDataGraph::dijkstra(const UDataGraph &graph, NodeId src, NodeId dest,
                                 double (*weight_function)(const UDataGraph &, EDGE), std::vector<NodeId>& path, std::vector<double>& distances, double& length) {
    length = std::numeric_limits<double>::max();
    std::priority_queue p_queue = std::priority_queue<std::pair<double, NodeId>, std::vector<std::pair<double, NodeId>>, std::greater<>>();
    std::unordered_map<NodeId, std::pair<NodeId, int>> predecessors;
    //initialize distances
    for (NodeId i = 0; i < graph.nodes(); i++)
        distances[i] = std::numeric_limits<double>::max();
    distances[src] = 0;
    predecessors[0] = std::make_pair(0, 1);
    p_queue.emplace(0.0, src);
    // Find the shortest paths
    bool found = false;
    while(!p_queue.empty()){
        const std::pair<double, NodeId>& distance_node_pair = p_queue.top();
        NodeId nodeId = distance_node_pair.second;
        double distance = distance_node_pair.first;
        if (nodeId == dest){
            found = true;
            length = 0;
            break;
        }
        p_queue.pop();
        for (NodeId x : graph.get_neighbors(nodeId)) {
            if (distances[x] == std::numeric_limits<double>::max()) {
                distances[x] = distance + weight_function(graph, EDGE(nodeId, x));
                p_queue.emplace(distances[x], x);
                predecessors[x] = std::make_pair(nodeId, predecessors[nodeId].second + 1);
            }
            else{
                if (distances[x] > distance + weight_function(graph, EDGE(nodeId, x))){
                    distances[x] = distance + weight_function(graph, EDGE(nodeId, x));
                    predecessors[x] = std::make_pair(nodeId, predecessors[nodeId].second + 1);
                }
            }
        }
    }
    if (found){
        NodeId currentNode = dest;
        path.resize(predecessors[dest].second);
        path[0] = src;
        int index = predecessors[dest].second - 1;
        while (currentNode != src){
            path[index] = currentNode;
            length += weight_function(graph, EDGE(predecessors[currentNode].first, currentNode));
            currentNode = predecessors[currentNode].first;
            --index;
        }

    }
    return found;
}

inline void UDataGraph::Init(const std::string &name, int size, int edges, int nodeFeatures, int edgeFeatures,
                             const std::vector<std::string> &nodeFeatureNames,
                             const std::vector<std::string> &edgeFeatureNames) {
    GraphStruct::Init(name, size, edges, nodeFeatures, edgeFeatures, nodeFeatureNames, edgeFeatureNames);
    this->_node_data_size = (int) nodeFeatureNames.size();
    this->_edge_data_size = (int) edgeFeatureNames.size();

    for (int i = 0; i < this->_node_data_size; ++i) {
        this->_node_data_names.insert({nodeFeatureNames[i], i});
    }
    for (int i = 0; i < this->_edge_data_size; ++i) {
        this->_edge_data_names.insert({edgeFeatureNames[i], i});
    }
    this->_node_data.resize(nodes());
}

inline void UDataGraph::ReadNodeFeatures(double value, INDEX pos, const std::string &nodeFeatureName) {
    this->_node_data[pos].emplace_back(value);
    if (nodeFeatureName == "label") {
        this->_labels.emplace_back((int) value);
    }
}


inline std::vector<std::string> UDataGraph::node_feature_names() const {
    std::vector<std::string> names(static_cast<std::size_t>(this->_node_data_size));
    for (const auto& [name, id] : this->_node_data_names) {
        if (id >= 0 && static_cast<std::size_t>(id) < names.size()) {
            names[static_cast<std::size_t>(id)] = name;
        }
    }
    // labeled graphs whose node data has no label column also store their labels
    if (this->_labels.size() == this->nodes() && this->labelType != LABEL_TYPE::UNLABELED &&
        this->_node_data_names.find("label") == this->_node_data_names.end()) {
        names.emplace_back("label");
    }
    return names;
}

inline void UDataGraph::node_features(const NodeId node, std::vector<double>& values) const {
    values.assign(static_cast<std::size_t>(this->_node_data_size), 0.0);
    if (node < this->_node_data.size()) {
        const auto& data = this->_node_data[node];
        std::copy_n(data.begin(), std::min(data.size(), values.size()), values.begin());
    }
    if (this->_labels.size() == this->nodes() && this->labelType != LABEL_TYPE::UNLABELED &&
        this->_node_data_names.find("label") == this->_node_data_names.end()) {
        values.push_back(static_cast<double>(this->_labels[node]));
    }
}

inline std::vector<std::string> UDataGraph::edge_feature_names() const {
    std::vector<std::string> names(static_cast<std::size_t>(this->_edge_data_size));
    for (const auto& [name, id] : this->_edge_data_names) {
        if (id >= 0 && static_cast<std::size_t>(id) < names.size()) {
            names[static_cast<std::size_t>(id)] = name;
        }
    }
    return names;
}

inline void UDataGraph::edge_features(const NodeId source, const NodeId destination, std::vector<double>& values) const {
    // missing data (edges added without data) is written as zeros; it used to be read out of range
    values.assign(static_cast<std::size_t>(this->_edge_data_size), 0.0);
    if (const auto it = this->_edge_data.find(source); it != this->_edge_data.end()) {
        if (const auto jt = it->second.find(destination); jt != it->second.end()) {
            std::copy_n(jt->second.begin(), std::min(jt->second.size(), values.size()), values.begin());
        }
    }
}

#endif //GRAPHUNDIRECTEDFEATUREBASE
