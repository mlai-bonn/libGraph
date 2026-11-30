//
// Created by Florian on 15.04.2021.
//

#ifndef GRAPH_BASE_H
#define GRAPH_BASE_H
#include <vector>
#include <set>
#include <random>
#include <ranges>
#include <unordered_map>
#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <cstddef>
#include <atomic>
#include <functional>
#include <mutex>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include "typedefs.h"
#include "GraphFunctions.h"
#include "LoadSave.h"


struct EdgeIterator;

namespace libgraph_detail {
/// An atomic flag that can be copied (a copied graph copies the state of its caches).
struct CopyableFlag {
    std::atomic<bool> value;
    explicit CopyableFlag(bool v = true) noexcept : value(v) {}
    CopyableFlag(const CopyableFlag& other) noexcept : value(other.value.load(std::memory_order_acquire)) {}
    CopyableFlag& operator=(const CopyableFlag& other) noexcept {
        value.store(other.value.load(std::memory_order_acquire), std::memory_order_release);
        return *this;
    }
};

/// Serialises the (rare) lazy rebuilds of the label index across all graphs.
inline std::mutex& label_index_mutex() {
    static std::mutex mutex;
    return mutex;
}
} // namespace libgraph_detail

/** Base class for graphs
 *
 */
struct GraphStruct{

    /**
     * Default constructor
     */
    GraphStruct()= default;

    /**
     * Default destructor
     */
    virtual ~GraphStruct() = default;

    // Rule of five (P-25): the user-declared destructor suppressed the implicit moves, so every "move"
    // of a graph was a deep copy. A moved-from graph may only be assigned to or destroyed.
    GraphStruct(const GraphStruct&) = default;
    GraphStruct(GraphStruct&&) noexcept = default;
    GraphStruct& operator=(const GraphStruct&) = default;
    GraphStruct& operator=(GraphStruct&&) noexcept = default;

    /**
     * Constructor for creating a graph with the given name
     * @param name name of the graph
     * @param size number of nodes
     */
    explicit GraphStruct(const std::string& name, INDEX size);

    /**
     * Constructor for creating a graph with the given size and labels
     * @param name name of the graph
     * @param size number of nodes
     * @param labels labels of the nodes
     */
    GraphStruct(const std::string& name, NodeId size, const Labels& labels);

    /**
     * Constructor for loading a graph from a file
     * @param graphPath path to the graph file
     * @param relabeling if true the nodes will be relabeled from 0 to n-1
     * @param withLabels if true the graph will be loaded with labels
     * @param labelPath path to the label file
     * @param format format of the graph file
     * @param search_name if not empty only graphs with the given name will be loaded
     */
    explicit GraphStruct(const std::filesystem::path& graphPath, const LoadOptions& options = {});

    /**
     * Function for loading a graph from a file
     * @param graphPath path to the graph file
     * @param relabeling if true the nodes will be relabeled from 0 to n-1
     * @param withLabels if true the graph will be loaded with labels
     * @param labelPath path to the label file
     * @param format format of the graph file
     * @param search_name if not empty only graphs with the given name will be loaded
     */
    virtual void Load(const std::string &graphPath, const LoadOptions& options);
    /// Load with default options.
    void Load(const std::string &graphPath) { this->Load(graphPath, LoadOptions{}); }
    /// Deprecated spelling of Load(graphPath, LoadOptions{...}).
    void Load(const std::string &graphPath, bool relabeling, bool withLabels, const std::string &labelPath = "", const std::string& format = "", const std::string& search_name = "") {
        this->Load(graphPath, LoadOptions{relabeling, withLabels, labelPath, format, search_name});
    }

    /// True for directed graph types (DGraphStruct, DDataGraph): the adjacency then holds out-neighbors only.
    virtual bool IsDirected() const { return false; }

    /**
     * Function for saving the graph to a file
     * @param saveParams parameters for saving the graph
     */
    virtual void Save(const SaveParams& saveParams);

    /**
     * Function for initializing the graph
     * @param name
     * @param size
     * @param edges
     * @param nodeFeatures
     * @param edgeFeatures
     * @param nodeFeatureNames
     * @param edgeFeatureNames
     */
    virtual void Init(const std::string& name, int size, int edges, int nodeFeatures, int edgeFeatures, const std::vector<std::string>& nodeFeatureNames, const std::vector<std::string>& edgeFeatureNames);

    /**
     * Reset the graph to an empty graph with the given size
     * @param size
     */
    virtual void Reset(INDEX size);
    /**
     * Get the name of the graph
     * @return name of the graph
     */
    virtual std::string GetName() const{return _name;};

    // TODO check the following functions and comment them



    // Graph manipulation (functions that change the underlying graph data)
    // Nodes
    // All node mutators go through the base implementation. Derived graph types keep their per-node
    // tables (node data, in/out degrees, ...) in sync through the protected hooks on_nodes_added and
    // on_node_removed instead of overriding these functions.
    // Invariant: every per-node table is either empty or has exactly nodes() entries.
    /**
     * Adds nodes; the return value is the id of the last added node.
     * labels must be empty (an unlabeled graph stays unlabeled, a labeled one gives the new nodes label 0)
     * or have `number` entries (an unlabeled graph becomes labeled, the existing nodes get label 0).
     * nodeData must be empty or have `number` entries. Otherwise std::invalid_argument is thrown and the
     * graph is left unchanged.
     */
    virtual INDEX AddNode();
    virtual INDEX AddNode(Label label);
    virtual INDEX AddNode(Label label, const std::vector<double>& nodeData);
    virtual INDEX AddNodes(INDEX number);
    virtual INDEX AddNodes(INDEX number, const std::vector<Label>& labels);
    virtual INDEX AddNodes(INDEX number, const std::vector<Label>& labels, const std::vector<std::vector<double>>& nodeData);

    /**
     * Removes an isolated node; the ids of all nodes above it shift down by one.
     * @return false (and the graph is unchanged) if the node still has incident edges
     * @throws std::out_of_range if nodeId >= nodes()
     */
    virtual bool RemoveNode(NodeId nodeId);
    /**
     * Removes several isolated nodes, given by their ids before the removal (duplicates are ignored).
     * @return true if all of them were removed; nodes with incident edges are kept
     * @throws std::out_of_range if an id is >= nodes() (then nothing is removed)
     */
    virtual bool RemoveNodes(const std::vector<NodeId>& nodeIds);

    virtual void RelabelNode(NodeId nodeId, Label newLabel);
    virtual void RelabelNode(NodeId nodeId, Label newLabel, const std::vector<double>& nodeData);

    // Edges
    virtual bool AddEdge(NodeId source, NodeId destination);
    virtual bool AddEdge(const std::pair<NodeId, NodeId>& edge);
    virtual bool AddEdge(NodeId source, NodeId destination, CheckExistence check_existence);
    virtual bool AddEdge(const std::pair<NodeId, NodeId>& edge, CheckExistence check_existence);
    virtual bool AddEdge(NodeId source, NodeId destination, const std::vector<double>& edgeData);
    virtual bool AddEdge(NodeId source, NodeId destination, const std::vector<double>& edgeData, bool check_existence);
    virtual bool AddEdge(const std::pair<NodeId, NodeId>& edge, const std::vector<double>& edgeData, bool check_existence);

    virtual bool RemoveEdge(NodeId source, NodeId destination);
    virtual bool RemoveEdge(const std::pair<NodeId, NodeId>& edge);

    virtual void RelabelEdge(NodeId /*source*/, NodeId /*destination*/, const std::vector<double>& /*edgeData*/){};
    virtual void RelabelEdge(const std::pair<NodeId, NodeId>& /*edge*/, const std::vector<double>& /*newEdgeData*/){};

    /**
     * Resets the labels of the whole graph to the given labels
     * @param labels new labels for the graph
     */
    /// @throws std::invalid_argument if the number of labels is neither 0 (unlabeled) nor nodes()
    void SetLabels(const Labels *labels) ;

    /**
     * Set the name of the graph
     * @param name name of the graph
     */
    void SetName(const std::string& name) ;

    // Data access (const functions that do not change the underlying graph data)
    virtual double GetNodeData(NodeId /*node*/, const std::string& /*type*/) const {return 0.0;};
    virtual double GetNodeData(NodeId /*node*/, int /*index*/) const {return 0.0;};
    // the base graph has no node/edge data: return a reference to a shared default (never to a temporary)
    virtual const std::vector<double>& GetNodeData(NodeId /*node*/)const {static const std::vector<double> default_data{0.0}; return default_data;};

    virtual double GetEdgeData(const EDGE & /*edge*/, const std::string& /*type*/) const {return 0.0;};
    virtual double GetEdgeData(const EDGE & /*edge*/, int /*index*/) const {return 0.0;};
    virtual const std::vector<double>& GetEdgeData(const EDGE& /*edge*/) const {static const std::vector<double> default_data{0.0}; return default_data;};



    virtual void ReadNodeFeatures(double value, INDEX pos, const std::string& nodeFeatureName);

    // BGF/BGFS writer parts (header, node features, edges), shared by all graph types; the format is
    // taken from saveParams.Format. The layout is documented at LoadSave::ReadBGF.
    virtual void WriteGraph(std::ofstream& Out, const SaveParams& saveParams);
    virtual void WriteNodeFeatures(std::ofstream& Out,const SaveParams& saveParams);
    virtual void WriteEdges(std::ofstream& Out,const SaveParams& saveParams);

    /// Names of the node features the writers store: "label" for labeled graphs (data graphs: their node data).
    virtual std::vector<std::string> node_feature_names() const;
    /// Values of the node features of node, in the order of node_feature_names() (missing values are 0).
    virtual void node_features(NodeId node, std::vector<double>& values) const;
    /// Names of the edge features the writers store (none for the base graph).
    virtual std::vector<std::string> edge_feature_names() const { return {}; }
    /// Values of the edge features of (source, destination), in the order of edge_feature_names().
    virtual void edge_features(NodeId source, NodeId destination, std::vector<double>& values) const { (void) source; (void) destination; values.clear(); }
    /// Calls f(source, destination) for every stored edge once: undirected edges as source <= destination
    /// (self-loops once), directed graphs every arc. This is the edge order of all writers.
    template <typename F>
    void ForEachStoredEdge(F&& f) const {
        for (NodeId source = 0; source < this->nodes(); ++source) {
            for (const NodeId destination : this->_graph[source]) {
                if (this->IsDirected() || destination >= source) {
                    f(source, destination);
                }
            }
        }
    }

    bool GetConnectivity();




    // Setters and Getters
    INDEX GetNumLabels() const{return _labelSet.size();};

    void SetPath(const std::string& path){_path = path;};
    std::string GetPath() const {return _path;};

    void SetType(GraphType type);

    GraphType GetType() const;

    virtual void write_graph_nodes(const std::string& graphPath, const std::string& fileName, const Nodes& nodes);


    const std::vector<Nodes>& graph() const {return _graph;};

    INDEX nodes() const;

    INDEX edges() const;

    void set_edge_num(INDEX edges){ _edges=edges;};

    virtual INDEX degree(NodeId nodeId) const;

    // ---- label-aware queries (PLAN.md P-12) ----
    // All of them take *raw* labels (the values in labels()). A label that no node of the graph has is
    // valid and simply has no neighbors. Unlabeled graphs behave as if every node had label 0.
    // The labelled adjacency behind them is built lazily on the first query after a change; the build is
    // thread-safe, and BuildLabelIndex() builds it up front (e.g. before a parallel region).

    /// Number of neighbors of nodeId that have the given label.
    virtual INDEX degree(NodeId nodeId, Label label) const;

    /**
     * Labelled degrees of nodeId, indexed by label *index* (see GetLabelIndex), size GetNumLabels()
     * (size 1 for an unlabeled graph). For graphs with LABELED_DENSE storage the vector is assembled in a
     * thread-local buffer and stays valid until the next degreeByLabel call of the same thread.
     */
    virtual const std::vector<INDEX>& degreeByLabel(NodeId nodeId) const;

    virtual const std::vector<Label>& labels() const;

    virtual Label label(NodeId nodeId) const;

    virtual const Nodes& get_neighbors(NodeId nodeId) const;

    virtual Nodes& neighbors(NodeId nodeId);

    virtual NodeId neighbor(NodeId nodeId, INDEX neighborIdx) const;

    /// The neighborIdx-th neighbor (in id order) of nodeId that has the given label; throws std::out_of_range.
    virtual NodeId neighbor(NodeId nodeId, INDEX neighborIdx, Label label) const;

    /// No node has this label (returned by GetLabelIndex).
    static constexpr INDEX NO_LABEL_INDEX = std::numeric_limits<INDEX>::max();
    /// Index of a raw label among the graph's distinct labels (0 ... GetNumLabels()-1 in increasing label
    /// order), or NO_LABEL_INDEX if no node has it. Unlabeled graphs: label 0 has index 0.
    INDEX GetLabelIndex(Label label) const;
    /// Raw label of a label index (inverse of GetLabelIndex); throws std::out_of_range.
    Label GetLabelByIndex(INDEX index) const;
    /// Builds the labelled adjacency now if it is out of date (it is otherwise built on the first query).
    void BuildLabelIndex() const;

    virtual NodeId random_neighbor_in_range(NodeId nodeId, INDEX minIdx, std::mt19937_64& gen);

    virtual void InitLabels();




    //Static functions
    //compare the given labeled degree vector with the labeled degree vector of the node with Id:srcId of this graph
    /**
     * True if node nodeId of this graph (the pattern) has, for some label, more neighbors with that label
     * than node graphNode of graph. Labels are compared by their raw values, so the two graphs may have
     * different label sets.
     */
    bool isBigger(const GraphStruct& graph, NodeId graphNode, NodeId nodeId) const;
    /**
     * Deprecated: labeledDegree must be indexed by *this* graph's label indices (see GetLabelIndex).
     * Missing entries count as 0. Prefer isBigger(graph, graphNode, nodeId).
     */
    bool isBigger(const std::vector<INDEX>& labeledDegree, NodeId nodeId) const;

    // overload the << operator for printing the graph
    friend std::ostream& operator<<(std::ostream& os, const GraphStruct& graph) {
        // print all the nodes with labels "Nodes: // 1, 0, ... "
        // print all edges between nodes, one edge per line  "Edges: // start_id -- edge_label[optional] -- [>] (optional if directed) end_id"
        // Print graph name
        os << "Graph: " << graph._name << std::endl;
        os << "\tType: " << graph.GetType() << std::endl;
        os << "\tLabel Type: " << graph.labelType << std::endl;
        os << "\t" << "Nodes: " << graph.nodes() << std::endl;
        // print nodes if there are labels
        if (graph.labelType != LABEL_TYPE::UNLABELED) {
            os << "\t" << "Labels: " << std::endl;
            // check wheter there are labels
            if (graph.labelType != LABEL_TYPE::UNLABELED) {
                os << "\t\t";
                for (INDEX i = 0; i < graph.nodes(); ++i) {
                    os << graph.label(i) << " ";
                }
                os << std::endl;
            }
        }
        os << "\t" << "Edges: " << graph.edges() << std::endl;
        // iterate over all nodes
        for (INDEX i = 0; i < graph.nodes(); ++i) {
            for (INDEX j = 0; j < graph.degree(i); ++j) {
                os << "\t\t";
                // print the node id
                os << i;
                // TODO print the edge label if given
                // print directed or undirected edge
                os << " -- ";
                // print the neighbor
                os << graph.neighbor(i, j) << std::endl;
            }
        }
        os << std::endl;
        return os;
    }


    //Iterators
    struct NodeIterator{
        // Prefix increment
        void operator++() { ++nodeId;};
        NodeId operator*() const { return nodeId; }
        friend bool operator== (const NodeIterator& a, INDEX b) { return a.nodeId == b;};
        friend bool operator!= (const NodeIterator& a, INDEX b) { return a.nodeId != b;};

        const GraphStruct* _graph{};
        NodeId nodeId{};
    };
    [[nodiscard]] NodeIterator begin() const { return NodeIterator{this, 0}; }
    [[nodiscard]] INDEX end() const {
        return this->nodes();
    }

    /**
     * Iterates over every edge once. Undirected graphs: each edge {u, v} once, as (smaller id, larger id);
     * directed graphs: every arc, as (source, destination).
     */
    struct EdgeIterator{
        // Prefix increment
        void operator++() {
            ++neighborIdx;
            while(skip()){
                ++srcId;
                neighborIdx = 0;
                if (srcId >= this->_graph->nodes()){
                    return;
                }
            }
            dstId = this->_graph->_graph[srcId][neighborIdx];
        };

        // true if position (srcId, neighborIdx) is not an edge to report (reads the rows directly)
        [[nodiscard]] bool skip() const {
            const Nodes& row = _graph->_graph[srcId];
            return neighborIdx >= row.size() || (!directed && row[neighborIdx] > srcId);
        }

        std::pair<NodeId, NodeId> operator*() const {
            if (directed) {
                return {srcId, dstId};
            }
            return {dstId, srcId};
        }
        friend bool operator== (const EdgeIterator& a, std::pair<NodeId, INDEX> b) {
            return a.srcId == b.first && a.neighborIdx == b.second;
        };
        friend bool operator!= (const EdgeIterator& a, std::pair<NodeId, INDEX> b) {
            return a.srcId != b.first || a.neighborIdx != b.second;
        };
        friend bool operator!= (const EdgeIterator& a, NodeId b) {
            return a.srcId != b;
        };


        const GraphStruct* _graph{};
        NodeId srcId{};
        NodeId dstId{};
        NodeId neighborIdx{};
        bool directed = false;

    };

    [[nodiscard]] EdgeIterator first_edge() const {
        EdgeIterator it{this, 0, 0, 0, this->IsDirected()};
        if (edges() == 0 || nodes() == 0){
            it.srcId = this->nodes();
            return it;
        }
        while (it.skip()) {
            ++it.srcId;
            it.neighborIdx = 0;
            if (it.srcId >= this->nodes()) {
                return it; // no edge (used to read _graph[nodes()] out of bounds)
            }
        }
        it.dstId = this->_graph[it.srcId][it.neighborIdx];
        return it;
    }

    [[nodiscard]] NodeId last_edge() const {
        return this->nodes();
    }

    struct EdgeIteratorDirected{
        // Prefix increment
        void operator++() {
            ++neighborIdx;
            bool condition = neighborIdx >= _graph->degree(srcId);
            while(condition){
                ++srcId;
                neighborIdx = 0;
                if (srcId >= this->_graph->nodes()){
                    return;
                }
                condition = neighborIdx >= _graph->degree(srcId);
            }
            dstId = this->_graph->neighbor(srcId, neighborIdx);
        };

        std::pair<NodeId, NodeId> operator*() const {
            return {dstId, srcId};
        }
        friend bool operator== (const EdgeIteratorDirected& a, std::pair<NodeId, INDEX> b) {
            return a.srcId == b.first && a.neighborIdx == b.second;
        };
        friend bool operator!= (const EdgeIteratorDirected& a, std::pair<NodeId, INDEX> b) {
            return a.srcId != b.first || a.neighborIdx != b.second;
        };
        friend bool operator!= (const EdgeIteratorDirected& a, NodeId b) {
            return a.srcId != b;
        };



        const GraphStruct* _graph{};
        NodeId srcId{};
        NodeId dstId{};
        NodeId neighborIdx{};

    };

    [[nodiscard]] EdgeIteratorDirected first_edge_directed() const {
        if (edges() == 0){
            return EdgeIteratorDirected(this, this->nodes(), 0,0);
        }
        NodeId startNode = 0;
        INDEX neighborIdx = 0;
        bool condition = neighborIdx >= this->degree(startNode);
        while(condition){
            ++startNode;
            neighborIdx = 0;
            if (startNode >= this->nodes()){
                return EdgeIteratorDirected{this, this->nodes(), 0, 0};
            }
            condition = neighborIdx >= this->degree(startNode);
        }
        return EdgeIteratorDirected{this,startNode, this->_graph[startNode][neighborIdx],  0};
    }

    [[nodiscard]] NodeId last_edge_directed() const {
        return this->nodes();
    }

    /**
     * Iterates over the neighbors of a node: in id order, or (with a generator) in a random order.
     * The random order is a partial Fisher-Yates shuffle of a copy of the neighbor list, so every
     * neighbor is returned exactly once and the adjacency list itself stays sorted.
     */
    struct NeighborIterator{
        // Prefix increment
        void operator++() { ++_idx; draw();};
        NodeId operator*() const {
            if (gen == nullptr) {
                return _graph->neighbor(_nodeId, _idx);
            }
            return _scratch[_idx];
        }
        friend bool operator== (const NeighborIterator& a, INDEX b) { return a._idx == b;};
        friend bool operator!= (const NeighborIterator& a, INDEX b) { return a._idx != b;};

        // picks the neighbor at position _idx uniformly from the ones not returned yet
        void draw() {
            if (gen != nullptr && _idx < _scratch.size()) {
                const INDEX r = std::uniform_int_distribution<INDEX>(_idx, _scratch.size() - 1)(*gen);
                std::swap(_scratch[_idx], _scratch[r]);
            }
        }

        GraphStruct* _graph;
        std::mt19937_64* gen;
        NodeId _nodeId;
        INDEX _idx;
        Nodes _scratch{}; // shuffled copy of the neighbor list (random order only)
    };

    NeighborIterator beginN(NodeId nodeId, std::mt19937_64* gen = nullptr) {
        NeighborIterator it{this, gen, nodeId, 0};
        if (gen != nullptr) {
            it._scratch = this->get_neighbors(nodeId);
            it.draw();
        }
        return it;
    }
    [[nodiscard]] INDEX endN(NodeId nodeId, int maxIdx = -1) const   {
        if (maxIdx == -1) {
            return this->degree(nodeId);
        }
        else{
            return maxIdx;
        }
    }

    struct sort_by_name
    {
        inline bool operator() (const GraphStruct& struct1, const GraphStruct& struct2)
        {
            return (struct1._name < struct2._name);
        }
    };

    struct sort_by_size
    {
        inline bool operator() (const GraphStruct& struct1, const GraphStruct& struct2)
        {
            return (struct1.nodes() < struct2.nodes());
        }
    };

    bool operator==(const GraphStruct &rhs) const {
        if (_name != rhs._name){
            return false;
        }
        if (graphType != rhs.graphType){
            return false;
        }
        if (maxDegree != rhs.maxDegree){
            return false;
        }
        if (labelType != rhs.labelType){
            return false;
        }
        if (GetNumLabels() != rhs.GetNumLabels()){
            return false;
        }
        if (labelMap != rhs.labelMap){
            return false;
        }
        if (labelFrequencyMap != rhs.labelFrequencyMap){
            return false;
        }
        if (_nodes != rhs._nodes){
            return false;
        }
        if (_edges != rhs._edges){
            return false;
        }
        if (_graph != rhs._graph){
            return false;
        }
        if (_degrees != rhs._degrees){
            return false;
        }
        if (_labels != rhs._labels){
            return false;
        }
        // the labelled adjacency is a cache derived from _graph and _labels, so it is not compared
        return true;
    }

public:
    //Graph attributes for faster access
    int maxDegree = 0;
    LABEL_TYPE labelType = LABEL_TYPE::UNLABELED;

    //for labels
    std::unordered_map<Label, Nodes> labelMap{};
    std::unordered_map<Label, INDEX> labelFrequencyMap{};
    std::pair<std::unordered_map<Label, Label>, std::unordered_map<Label, Label>> labelMappingPair{};

    //store original node Ids
    std::unordered_map<INDEX ,INDEX> IdsToOriginalIds;

    virtual bool IsEdge(NodeId source, NodeId destination) const;
    virtual bool IsEdge(const std::pair<NodeId, NodeId>& edge) const;
    virtual bool IsEdge(const EdgeIterator& edge) const;
    virtual bool AddEdge(const EdgeIterator& edge);
    virtual bool AddEdge(const EdgeIterator& edge, CheckExistence check_existence);
    virtual bool RemoveEdge(const EdgeIterator& edge);

    //Get get_neighbors by []
    const Nodes& operator[](const NodeId nodeId){return _graph[nodeId];};
    void sortNeighborIds();
    /// True if nodeId has at least one neighbor with the given (raw) label.
    bool has_neighbor_label(NodeId nodeId, Label label) const;

    bool comp_degree(NodeId i, NodeId j) const{
        return this->degree(i) < this->degree(j);
    };

    void degree_sort(Nodes& nodes) const {
        std::ranges::sort(nodes, [this](const NodeId l, const NodeId r){return comp_degree(l,r);});
    }







protected:
    // General variables
    std::string _name;
    std::string _path;
    GraphType graphType = GraphType::GENERAL;

    // Changing under graph manipulation
    INDEX _nodes = 0;
    INDEX _edges = 0;
    std::vector<Nodes> _graph;
    std::vector<INDEX> _degrees;

    bool _checked_connected = false;
    bool _is_connected = false;



    //for labels
    Labels _labels = Labels();
    std::set<Label> _labelSet;
    // Labelled adjacency (lazy cache, rebuilt by build_label_index when _label_index_dirty is set).
    // Keys/indices are label *indices* (see GetLabelIndex). LABELED_SPARSE uses the vectors,
    // LABELED_DENSE (10 or more labels) the maps.
    mutable std::vector<std::unordered_map<Label, INDEX>> labeledDegreeMap{};
    mutable std::vector<std::vector<INDEX>> labeledDegreeVector{};
    mutable std::vector<std::vector<Nodes>> labeledVectorGraph{};
    mutable std::vector<std::unordered_map<Label, Nodes>> labeledMapGraph{};
    mutable libgraph_detail::CopyableFlag _label_index_dirty{true};

    void mark_label_index_dirty() { this->_label_index_dirty.value.store(true, std::memory_order_release); }
    void ensure_label_index() const {
        if (this->_label_index_dirty.value.load(std::memory_order_acquire)) {
            this->build_label_index();
        }
    }
    void build_label_index() const;

    // protected functions


    /**
     * Creates a new graph from name size and labels (TODO merge with Init)
     * @param name name of the graph
     * @param size number of nodes
     * @param labels labels of the nodes
     */
    void create_graph(const std::string& name, NodeId size, const Labels& labels);

    /**
     * Updates the graph structure after adding or removing nodes or edges
     */
    virtual void update_graph_struct();

    /**
     * Updates the graph node labels after adding or removing nodes or relabeling nodes
     */
    void update_node_label_information();



    void set_graph(const std::vector<Nodes>& nodes);

    /**
     * Hook for derived graph types: `number` nodes were appended (ids nodes()-number ... nodes()-1).
     * nodeData is empty or has `number` entries (validated before the base class changed anything).
     */
    virtual void on_nodes_added(INDEX /*number*/, const std::vector<std::vector<double>>& /*nodeData*/) {}
    /**
     * Hook for derived graph types: the isolated node nodeId was removed and the ids above it were
     * shifted down by one. Only called when the removal succeeded.
     */
    virtual void on_node_removed(NodeId /*nodeId*/) {}

    /**
     * Invalidates every cached value that is derived from the adjacency (connectivity, ...).
     * Called by every mutator of the graph structure.
     */
    void invalidate_derived() {
        this->_checked_connected = false;
        this->_is_connected = false;
        this->mark_label_index_dirty();
    }

    /// Throws std::out_of_range unless node < nodes().
    void check_node(NodeId node, const char* where) const {
        if (node >= this->nodes()) {
            throw std::out_of_range(std::string(where) + ": node " + std::to_string(node) + " does not exist (graph has " +
                                    std::to_string(this->nodes()) + " nodes)");
        }
    }

    /// Inserts value into the sorted vector nodes, keeping it sorted.
    static void insert_sorted(Nodes& nodes, NodeId value) {
        nodes.insert(std::upper_bound(nodes.begin(), nodes.end(), value), value);
    }

    // ---- loading (shared by all graph types) ----
    /// Reads a text edge list (.edges/.txt, DIMACS, AIDS) and the optional label/node data file.
    void load_text(const std::string& path, const LoadOptions& options);
    /// Reads the .bin format.
    void load_binary(const std::string& path, const LoadOptions& options);
    /// Replaces all edges by edgeList (node ids must exist; duplicates are dropped, the first one keeps
    /// its features); edgeFeatures, if given, is parallel to edgeList.
    void build_from_edge_list(const std::vector<std::pair<INDEX, INDEX>>& edgeList, const std::vector<std::vector<double>>* edgeFeatures);
    /// Loader hooks for data graphs (the base graph ignores edge features and node data).
    virtual void set_loaded_edge_feature_names(const std::vector<std::string>& names) { (void) names; }
    virtual void set_loaded_edge_data(NodeId source, NodeId destination, const std::vector<double>& data) { (void) source; (void) destination; (void) data; }
    virtual void set_loaded_node_data(const std::vector<std::string>& names, const std::vector<std::pair<NodeId, std::vector<double>>>& rows) { (void) names; (void) rows; }
    /// Called after build_from_edge_list replaced the adjacency (directed graphs recount in/out degrees).
    virtual void on_edges_rebuilt() {}

    /// The single implementation behind all AddNode(s) overloads.
    INDEX add_nodes(INDEX number, const std::vector<Label>& labels, const std::vector<std::vector<double>>& nodeData);





};






inline GraphStruct::GraphStruct(const std::string& name, const INDEX size) {
    create_graph(name, size, Labels());
}

/// Construct new undirected graph
/// \param size
/// \param labels
inline GraphStruct::GraphStruct(const std::string& name, const INDEX size, const Labels& labels) {
    create_graph(name, size, labels);
}

/// Initialize a new undirected graph
/// \param size
/// \param labels
inline void GraphStruct::create_graph(const std::string& name, INDEX size, const Labels& labels) {
    this->SetName(name);
    this->_nodes = size;
    this->_edges = 0;
    // allocate the adjacency first: the label update below iterates over it
    this->_graph = std::vector<std::vector<INDEX>>(nodes(), std::vector<INDEX>());
    this->_degrees = std::vector<INDEX>(nodes(), 0);
    if (labels.empty()) {
        this->_labels.clear();
        this->update_node_label_information(); // sets labelType = UNLABELED
    }
    else {
        this->SetLabels(&labels);
    }
}


inline void GraphStruct::update_graph_struct() {
    this->update_node_label_information();
}

/// Initialize labeled graph using the label type
/// \param label
inline void GraphStruct::update_node_label_information() {
    // the label maps are kept up to date here; the labelled adjacency is rebuilt lazily (build_label_index)
    this->mark_label_index_dirty();
    // invariant: _labels is either empty (unlabeled graph) or has one entry per node
    if (this->_labels.empty()) {
        this->labelType = LABEL_TYPE::UNLABELED;
        this->labelMap.clear();
        this->labelFrequencyMap.clear();
        this->labelMappingPair.first.clear();
        this->labelMappingPair.second.clear();
        this->_labelSet.clear();
        return;
    }
    // save original labels in mapping
    this->labelMap = GraphFunctions::GetGraphLabelMap(_labels);
    this->labelFrequencyMap = GraphFunctions::GetLabelFrequency(labelMap);
    this->labelMappingPair = GraphFunctions::GetLabelMappingPair(_labels);
    this->_labelSet = std::set<Label>(_labels.begin(), _labels.end());
    // If there are 10 or more labels use the dense representation (maps), otherwise the sparse one (vectors)
    this->labelType = GetNumLabels() >= 10 ? LABEL_TYPE::LABELED_DENSE : LABEL_TYPE::LABELED_SPARSE;
}

inline void GraphStruct::build_label_index() const {
    std::lock_guard<std::mutex> lock(libgraph_detail::label_index_mutex());
    if (!this->_label_index_dirty.value.load(std::memory_order_acquire)) {
        return; // another thread built it meanwhile
    }
    this->labeledMapGraph.clear();
    this->labeledDegreeMap.clear();
    this->labeledVectorGraph.clear();
    this->labeledDegreeVector.clear();
    if (this->labelType == LABEL_TYPE::LABELED_DENSE) {
        this->labeledMapGraph.assign(nodes(), std::unordered_map<Label, Nodes>{});
        this->labeledDegreeMap.assign(nodes(), std::unordered_map<Label, INDEX>{});
    } else if (this->labelType == LABEL_TYPE::LABELED_SPARSE) {
        this->labeledVectorGraph.assign(nodes(), std::vector<Nodes>(GetNumLabels()));
        this->labeledDegreeVector.assign(nodes(), std::vector<INDEX>(GetNumLabels(), 0));
    }
    if (this->labelType != LABEL_TYPE::UNLABELED) {
        for (NodeId id = 0; id < nodes(); ++id) {
            // the rows are sorted, so every per-label list is sorted as well
            for (const NodeId neighborId : _graph[id]) {
                const Label index = this->labelMappingPair.first.at(_labels[neighborId]);
                if (this->labelType == LABEL_TYPE::LABELED_DENSE) {
                    this->labeledMapGraph[id][index].emplace_back(neighborId);
                    ++this->labeledDegreeMap[id][index];
                } else {
                    this->labeledVectorGraph[id][index].emplace_back(neighborId);
                    ++this->labeledDegreeVector[id][index];
                }
            }
        }
    }
    this->_label_index_dirty.value.store(false, std::memory_order_release);
}

inline void GraphStruct::BuildLabelIndex() const {
    this->ensure_label_index();
}

inline INDEX GraphStruct::GetLabelIndex(const Label label) const {
    if (this->labelType == LABEL_TYPE::UNLABELED) {
        return label == 0 ? 0 : NO_LABEL_INDEX;
    }
    const auto it = this->labelMappingPair.first.find(label);
    return it == this->labelMappingPair.first.end() ? NO_LABEL_INDEX : it->second;
}

inline Label GraphStruct::GetLabelByIndex(const INDEX index) const {
    if (this->labelType == LABEL_TYPE::UNLABELED) {
        if (index == 0) {
            return 0;
        }
    } else if (const auto it = this->labelMappingPair.second.find(index); it != this->labelMappingPair.second.end()) {
        return it->second;
    }
    throw std::out_of_range("GetLabelByIndex: label index " + std::to_string(index) + " does not exist");
}

/// Get the degree of a graph node
/// \param nodeId
/// \return
inline INDEX GraphStruct::degree(NodeId nodeId) const {
    // the row size (number of stored neighbors; out-degree for directed graphs)
    return this->_graph[nodeId].size();
}

/// Get the number of graph nodes
/// \return
inline INDEX GraphStruct::nodes() const {
    return _nodes;
}

/// Get the number of graph edges
/// \return
inline INDEX GraphStruct::edges() const {
    return _edges;
}



/// Check if a graph contains some edge
/// \param source
/// \param destination
/// \return
inline bool GraphStruct::IsEdge(NodeId source, NodeId destination) const {
    // return false if source or destination are out of bounds
    if (source >= this->nodes() || destination >= this->nodes()){
        return false;
    }
    if (this->degree(source) < this->degree(destination)){
        return std::binary_search(_graph[source].begin(), _graph[source].end(), destination);
    }
    else{
        return std::binary_search(_graph[destination].begin(), _graph[destination].end(), source);
    }
}

/**
 * Check if a graph contains some _edge
 * \param edge
 */
inline bool GraphStruct::IsEdge(const std::pair<NodeId, NodeId>& edge) const {
    return IsEdge(edge.first, edge.second);
}

/**
 * Check if a graph contains some _edge
 * \param edge
 */
inline bool GraphStruct::IsEdge(const EdgeIterator& edge) const {
    return IsEdge(*edge);
}

inline bool GraphStruct::AddEdge(const EdgeIterator &edge) {
    return AddEdge(*edge, true);
}

/// Get all neighbors of a graph node (const)
/// \param nodeId
/// \return
inline const Nodes &GraphStruct::get_neighbors(const NodeId nodeId) const {
    return _graph[nodeId];
}

/// Get all neighbors of a graph node (non const)
/// \param nodeId
/// \return
inline Nodes &GraphStruct::neighbors(const NodeId nodeId) {
    return _graph[nodeId];
}

/// Add an edge to an undirected graph TODO give computational complexity
/// \param source
/// \param destination
/// \param check_existence
/// \return
inline bool GraphStruct::AddEdge(NodeId source, NodeId destination, const CheckExistence check_existence) {
    check_node(source, "AddEdge");
    check_node(destination, "AddEdge");
    if (check_existence && IsEdge(source, destination)) {
        return false;
    }
    // self-loops are stored once (one entry in the neighbor list) and counted once
    insert_sorted(this->_graph[source], destination);
    ++this->_degrees[source];
    if (source != destination) {
        insert_sorted(this->_graph[destination], source);
        ++this->_degrees[destination];
    }
    ++this->_edges;
    this->maxDegree = std::max(this->maxDegree, static_cast<int>(std::max(this->_graph[source].size(), this->_graph[destination].size())));
    this->invalidate_derived();
    return true;
}

/// Add an edge to an undirected graph
/// \param edge
/// \param check_existence
/// \param source
/// \param destination
/// \return
inline bool GraphStruct::AddEdge(const std::pair<NodeId, NodeId>& edge, const CheckExistence check_existence) {
    return AddEdge(edge.first, edge.second, check_existence);
}

inline bool GraphStruct::AddEdge(const NodeId source, const NodeId destination, const std::vector<double> &edgeData) {
    return this->AddEdge(source, destination, edgeData, true);
}

inline bool GraphStruct::AddEdge(const NodeId source, const NodeId destination, const std::vector<double>& /*edgeData*/,
                                 const bool check_existence) {
    // the base graph has no edge data
    return this->AddEdge(source, destination, CheckExistence(check_existence));
}

inline bool GraphStruct::AddEdge(const std::pair<NodeId, NodeId> &edge, const std::vector<double>& edgeData,
    const bool check_existence) {
    return AddEdge(edge.first, edge.second, edgeData, check_existence);
}

/// Add an edge to an undirected graph
/// \param edge
/// \param check_existence
/// \return
inline bool GraphStruct::AddEdge(const EdgeIterator& edge, const CheckExistence check_existence) {
    return AddEdge(*edge, check_existence);
}

inline void GraphStruct::set_graph(const std::vector<Nodes> &nodes) {
    this->_nodes = nodes.size();
    this->_edges = 0;
    this->_graph = nodes;
    this->_degrees.resize(_nodes);
    for (NodeId i = 0; i < _nodes; ++i) {
        const Nodes& neighbors = nodes[i];
        this->_degrees[i] = neighbors.size();
        this->_edges += neighbors.size();
    }
    this->_edges /= 2;
    this->invalidate_derived();
    this->sortNeighborIds();
}

/// Get labels of the graph nodes
/// \return
inline const Labels& GraphStruct::labels() const {
    return _labels;
}

/// Get label of a graph node
/// \param nodeId
/// \return
inline Label GraphStruct::label(NodeId nodeId) const{
    // unlabeled graphs (empty _labels) report the default label 0 for every node
    if (_labels.empty()) {
        return 0;
    }
    return _labels[nodeId];
}


/// Get specific neighbor of a graph node
/// \param nodeId
/// \param neighborIdx
/// \return
inline NodeId GraphStruct::neighbor(NodeId nodeId, INDEX neighborIdx) const {
    return _graph[nodeId][neighborIdx];
}

/// Get specific neighbor of a graph node with specific label
/// \param nodeId
/// \param neighborIdx
/// \param label
/// \return
inline NodeId GraphStruct::neighbor(NodeId nodeId, INDEX neighborIdx, Label label) const {
    check_node(nodeId, "neighbor");
    if (neighborIdx < this->degree(nodeId, label)) {
        if (labelType == LABEL_TYPE::UNLABELED) {
            return neighbor(nodeId, neighborIdx);
        }
        this->ensure_label_index();
        const INDEX index = this->GetLabelIndex(label);
        if (labelType == LABEL_TYPE::LABELED_SPARSE) {
            return this->labeledVectorGraph[nodeId][index][neighborIdx];
        }
        return this->labeledMapGraph[nodeId].find(index)->second[neighborIdx];
    }
    throw std::out_of_range("neighbor: node " + std::to_string(nodeId) + " has fewer than " + std::to_string(neighborIdx + 1) +
                            " neighbors with label " + std::to_string(label));
}

/// Compare the labelled degrees of node nodeId (pattern) with those of node graphNode of graph
inline bool GraphStruct::isBigger(const GraphStruct& graph, const NodeId graphNode, const NodeId nodeId) const {
    if (this->labelType == LABEL_TYPE::UNLABELED) {
        return this->degree(nodeId) > graph.degree(graphNode);
    }
    this->ensure_label_index();
    for (INDEX index = 0; index < this->GetNumLabels(); ++index) {
        const Label label = this->GetLabelByIndex(index);
        if (this->degree(nodeId, label) > graph.degree(graphNode, label)) {
            return true;
        }
    }
    return false;
}

/// Compare the labeled degrees of graph node with given labeled degrees
inline bool GraphStruct::isBigger(const std::vector<INDEX>& labeledDegree, NodeId nodeId) const {
    const std::vector<INDEX>& own = this->degreeByLabel(nodeId);
    for (INDEX index = 0; index < own.size(); ++index) {
        const INDEX other = index < labeledDegree.size() ? labeledDegree[index] : 0;
        if (own[index] > other) {
            return true;
        }
    }
    return false;
}

/// sort all the neighbors according to their Ids
inline void GraphStruct::sortNeighborIds() {
    for (Nodes& nodes1 : this->_graph) {
        std::sort(nodes1.begin(), nodes1.end());
    }
    for (auto& [label, nodes1] : this->labelMap){
        std::sort(nodes1.begin(), nodes1.end());
    }
    // the labelled adjacency is rebuilt from the sorted rows
    this->invalidate_derived();
}

/// Get labeled degree of specific node (all neighbors with specific label)
/// \param nodeId
/// \param label
/// \return
inline INDEX GraphStruct::degree(NodeId nodeId, Label label) const {
    check_node(nodeId, "degree");
    if (labelType == LABEL_TYPE::UNLABELED) {
        return label == 0 ? this->degree(nodeId) : 0;
    }
    const INDEX index = this->GetLabelIndex(label);
    if (index == NO_LABEL_INDEX) {
        return 0;
    }
    this->ensure_label_index();
    if (labelType == LABEL_TYPE::LABELED_SPARSE) {
        return this->labeledDegreeVector[nodeId][index];
    }
    const auto& degrees = this->labeledDegreeMap[nodeId];
    const auto it = degrees.find(index);
    return it == degrees.end() ? 0 : it->second;
}

/// Get degrees of a node specified by labels of the neighbors (indexed by label index)
inline const std::vector<INDEX> &GraphStruct::degreeByLabel(NodeId nodeId) const {
    check_node(nodeId, "degreeByLabel");
    if (labelType == LABEL_TYPE::LABELED_SPARSE) {
        this->ensure_label_index();
        return this->labeledDegreeVector[nodeId];
    }
    thread_local std::vector<INDEX> buffer;
    if (labelType == LABEL_TYPE::UNLABELED) {
        buffer.assign(1, this->degree(nodeId));
        return buffer;
    }
    this->ensure_label_index();
    buffer.assign(this->GetNumLabels(), 0);
    for (const auto& [index, count] : this->labeledDegreeMap[nodeId]) {
        buffer[index] = count;
    }
    return buffer;
}


/// Check if graph node has neighbor with specific label
/// \param nodeId
/// \param label
/// \return
inline bool GraphStruct::has_neighbor_label(NodeId nodeId, Label label) const {
    // used to test whether `label` was a valid index, not whether such a neighbor exists (C1-06)
    return this->degree(nodeId, label) > 0;
}

/// Get a random neighbor among the neighbors at positions minIdx ... degree-1
/// \param nodeId
/// \param minIdx
/// \param gen
/// \return
inline NodeId GraphStruct::random_neighbor_in_range(NodeId nodeId, INDEX minIdx, std::mt19937_64& gen) {
    // uniform among the neighbors at positions minIdx ... degree-1; the adjacency list is not modified
    // (it used to be permuted in place, which broke the sorted rows that IsEdge relies on)
    const Nodes& neighbors = this->get_neighbors(nodeId);
    if (minIdx >= neighbors.size()) {
        throw std::out_of_range("random_neighbor_in_range: node " + std::to_string(nodeId) + " has no neighbor at position " +
                                std::to_string(minIdx) + " or above");
    }
    return neighbors[std::uniform_int_distribution<INDEX>(minIdx, neighbors.size() - 1)(gen)];
}

/// Construct graph from path (optionally with node labels)
/// \param graphPath
/// \param relabeling
/// \param withLabels
/// \param labelPath
inline GraphStruct::GraphStruct(const std::filesystem::path &graphPath, const LoadOptions& options) {
    GraphStruct::Load(graphPath.string(), options);
}

/// Save graph in certain path and format
/// \param graphPath
/// \param Format
/// \param Labeled
/// \param OnlyGraph
/// \param Name
inline void GraphStruct::Save(const SaveParams& saveParams) {
    std::string saveName;
    if (saveParams.graphPath.empty()) {
        if (!this->_path.empty()) {
            saveName = this->_path;
        } else {
            return;
        }
    }
    else {
        saveName = saveParams.graphPath;
    }
    if (!saveParams.Name.empty()) {
        saveName += saveParams.Name;
    }
    else{
        saveName += this->_name;
    }
    // labels are only written if the graph has them (one per node)
    const bool labeled = this->_labels.size() == this->nodes() && this->labelType != LABEL_TYPE::UNLABELED;
    switch (saveParams.Format) {
        case GraphFormat::BGF:
        case GraphFormat::BGFS: {
            const int SaveVersion = 1;
            const int graphNumber = 1;
            std::ofstream Out(saveName + (saveParams.Format == GraphFormat::BGF ? ".bgf" : ".bgfs"), std::ios::out | std::ios::binary);
            Out.write(reinterpret_cast<const char *>(&SaveVersion), sizeof(int));
            Out.write(reinterpret_cast<const char *>(&graphNumber), sizeof(int));
            this->WriteGraph(Out, saveParams);
            this->WriteNodeFeatures(Out, saveParams);
            this->WriteEdges(Out, saveParams);
            break;
        }
        case GraphFormat::BINARY: {
            // layout: uint32 name length, name, GraphType, INDEX nodes, INDEX edges, edges as INDEX pairs
            // (undirected: source <= destination, directed: every arc), bool labeled, labels (Label) if
            // labeled, bool "only graph" (always true)
            std::ofstream Out(saveName + ".bin", std::ios::out | std::ios::binary);
            const std::string graphName = this->_name;
            const auto stringLength = static_cast<unsigned int>(graphName.length());
            const GraphType Type = this->graphType;
            Out.write(reinterpret_cast<const char *>(&stringLength), sizeof(stringLength));
            Out.write(graphName.c_str(), stringLength);
            Out.write(reinterpret_cast<const char *>(&Type), sizeof(GraphType));
            const INDEX Size = this->nodes();
            const INDEX Edges = this->edges();
            Out.write(reinterpret_cast<const char *>(&Size), sizeof(INDEX));
            Out.write(reinterpret_cast<const char *>(&Edges), sizeof(INDEX));
            this->ForEachStoredEdge([&Out](INDEX Src, INDEX Dst) {
                Out.write(reinterpret_cast<const char *>(&Src), sizeof(INDEX));
                Out.write(reinterpret_cast<const char *>(&Dst), sizeof(INDEX));
            });
            const bool writeLabels = saveParams.Labeled && labeled;
            Out.write(reinterpret_cast<const char *>(&writeLabels), sizeof(bool));
            if (writeLabels) {
                for (auto const &L: labels()) {
                    Out.write(reinterpret_cast<const char *>(&L), sizeof(Label));
                }
            }
            const bool onlyGraph = true;
            Out.write(reinterpret_cast<const char *>(&onlyGraph), sizeof(onlyGraph));
            break;
        }
        case GraphFormat::EDGES: {
            std::ofstream Out(saveName + ".edges", std::ios::out);
            bool FirstLine = true;
            this->ForEachStoredEdge([&Out, &FirstLine](INDEX Src, INDEX Dst) {
                if (!FirstLine) {
                    Out << '\n';
                }
                Out << Src << " " << Dst;
                FirstLine = false;
            });
            break;
        }
        case GraphFormat::PEREGRINE_SMALL: {
            // one edge per line: "u label(u) v label(v)" for labeled graphs, "u v" otherwise. Every line ends with
            // '\n' (ChoPS-D2: Peregrine's converter drops an unterminated last line, i.e. the last edge)
            std::ofstream Out(saveName + ".peregrine", std::ios::out);
            this->ForEachStoredEdge([&](INDEX Src, INDEX Dst) {
                if (labeled) {
                    Out << Src << " " << label(Src) << " " << Dst << " " << label(Dst) << '\n';
                } else {
                    Out << Src << " " << Dst << '\n';
                }
            });
            break;
        }
        case GraphFormat::PEREGRINE_DATA: {
            // edges "u v" plus, for labeled graphs, a .peregrine_label file with "node label" lines. Every line ends
            // with '\n' (ChoPS-D2: Peregrine's converter drops an unterminated last line, i.e. the last edge).
            // Self-loops are written as stored; Peregrine's converter drops them.
            std::ofstream Out(saveName + ".peregrine", std::ios::out);
            this->ForEachStoredEdge([&](INDEX Src, INDEX Dst) {
                Out << Src << " " << Dst << '\n';
            });
            if (labeled) {
                std::ofstream OutLabels(saveName + ".peregrine_label", std::ios::out);
                for (NodeId node = 0; node < this->nodes(); ++node) {
                    OutLabels << node << " " << label(node) << '\n';
                }
            }
            break;
        }
        case GraphFormat::DIMACS:
        case GraphFormat::AIDS:
        case GraphFormat::GRAPHLIST:
            throw std::invalid_argument("Save: writing the format " + [&] { std::ostringstream os; os << saveParams.Format; return os.str(); }() +
                                        " is not supported");
    }
}



inline void GraphStruct::ReadNodeFeatures(double value, INDEX /*pos*/, const std::string &nodeFeatureName) {
    if (nodeFeatureName == "label") {
        this->_labels.emplace_back(value);
    }
}

inline void GraphStruct::Init(const std::string &name, int size, int edges, int /*nodeFeatures*/, int /*edgeFeatures*/,
                              const std::vector<std::string> &/*nodeFeatureNames*/,
                              const std::vector<std::string> &/*edgeFeatureNames*/) {
    this->_name = name;
    this->_nodes = size;
    this->_edges = edges;
    this->_degrees.resize(_nodes);
    this->_graph.resize(_nodes);

}

/// Write a vector of nodes to a file
/// \param graphPath
/// \param fileName
/// \param nodes
inline void GraphStruct::write_graph_nodes(const std::string & graphPath, const std::string& fileName, const Nodes& nodes) {
    std::ofstream Out(graphPath + fileName + ".nodes", std::ios::out);
    bool FirstLine = true;
    for (NodeId x : nodes) {
        if (FirstLine) {
            FirstLine = false;
        }
        else{
            Out << " ";
        }
        // original id if the loader compacted the ids (used to insert and print 0 for unknown ids)
        const auto it = this->IdsToOriginalIds.find(x);
        Out << (it == this->IdsToOriginalIds.end() ? x : it->second);
    }
    Out.close();
}

/// Add labels to a graph
/// \param labels
inline void GraphStruct::SetLabels(const Labels* labels) {
    if (labels == nullptr || (!labels->empty() && labels->size() != this->nodes())) {
        throw std::invalid_argument("SetLabels: got " + std::to_string(labels == nullptr ? 0 : labels->size()) +
                                    " labels for a graph with " + std::to_string(this->nodes()) + " nodes");
    }
    this->_labels = *labels;
    update_node_label_information();
}

inline void GraphStruct::Load(const std::string &graphPath, const LoadOptions& options) {
    std::string path = graphPath;
    if (!options.searchName.empty() && std::filesystem::is_directory(path)) {
        // the single file in the directory whose name contains searchName (case-insensitive)
        auto lower = [](std::string text) {
            std::transform(text.begin(), text.end(), text.begin(), [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
            return text;
        };
        const std::string lower_name = lower(options.searchName);
        std::vector<std::string> files;
        for (const auto &entry: std::filesystem::directory_iterator(path)) {
            if (entry.is_regular_file() && lower(entry.path().filename().string()).find(lower_name) != std::string::npos) {
                files.emplace_back(entry.path().string());
            }
        }
        if (files.size() != 1) {
            throw std::runtime_error("Load: " + std::to_string(files.size()) + " files in " + path + " match '" +
                                     options.searchName + "' (expected exactly one)");
        }
        path = files[0];
    }
    if (!std::filesystem::is_regular_file(path)) {
        throw std::runtime_error("Load: " + path + " is not a file");
    }
    this->_path = std::filesystem::path(path).remove_filename().string();
    const std::string extension = std::filesystem::path(path).extension().string();
    if (options.format == "dimacs" || options.format == "aids") {
        this->load_text(path, options);
    } else if (extension == ".bgf" || extension == ".bgfs") {
        // reads graph 0 of the file (validated, see LoadSave::ReadBGF)
        LoadSave::ReadBGFGraph(path, extension, *this, 0);
    } else if (extension == ".bin") {
        this->load_binary(path, options);
    } else if (extension == ".edges" || extension == ".txt") {
        this->load_text(path, options);
    } else {
        throw std::invalid_argument("Load: unknown graph file format of " + path +
                                    " (use .bgf, .bgfs, .bin, .edges or .txt, or LoadOptions::format)");
    }
    this->sortNeighborIds();
    if (GraphFunctions::CheckTree(*this)){
        this->SetType(GraphType::TREE);
    }
}

inline void GraphStruct::load_binary(const std::string& path, const LoadOptions& options) {
    std::ifstream In(path, std::ios::in | std::ios::binary);
    if (!In) {
        throw std::runtime_error("Load: cannot open " + path);
    }
    unsigned int stringLength = 0;
    In.read(reinterpret_cast<char *>(&stringLength), sizeof(stringLength));
    if (!In || stringLength > (1u << 20)) {
        throw std::runtime_error("Load: invalid header in " + path);
    }
    std::string Name(stringLength, '\0');
    In.read(Name.data(), stringLength);
    GraphType Type = GraphType::GENERAL;
    In.read(reinterpret_cast<char *>(&Type), sizeof(GraphType));
    INDEX size = 0;
    INDEX edges = 0;
    In.read(reinterpret_cast<char *>(&size), sizeof(INDEX));
    In.read(reinterpret_cast<char *>(&edges), sizeof(INDEX));
    if (!In) {
        throw std::runtime_error("Load: truncated header in " + path);
    }
    std::vector<std::pair<INDEX, INDEX>> edgeList;
    edgeList.reserve(edges);
    for (INDEX i = 0; i < edges; ++i) {
        INDEX Src = 0;
        INDEX Dst = 0;
        In.read(reinterpret_cast<char *>(&Src), sizeof(INDEX));
        In.read(reinterpret_cast<char *>(&Dst), sizeof(INDEX));
        if (!In || Src >= size || Dst >= size) {
            throw std::runtime_error("Load: invalid edge " + std::to_string(i) + " in " + path);
        }
        edgeList.emplace_back(Src, Dst);
    }
    bool Labeled = false;
    In.read(reinterpret_cast<char *>(&Labeled), sizeof(bool));
    Labels labels;
    if (Labeled) {
        labels.resize(size);
        for (INDEX i = 0; i < size; ++i) {
            In.read(reinterpret_cast<char *>(&labels[i]), sizeof(Label));
        }
        if (!In) {
            throw std::runtime_error("Load: truncated labels in " + path);
        }
    }
    this->Reset(0);
    this->_name = Name;
    this->AddNodes(size);
    this->build_from_edge_list(edgeList, nullptr);
    if (Labeled && options.withLabels) {
        this->SetLabels(&labels);
    }
    this->graphType = Type;
}

inline void GraphStruct::build_from_edge_list(const std::vector<std::pair<INDEX, INDEX>>& edgeList,
                                              const std::vector<std::vector<double>>* edgeFeatures) {
    // Bulk build: normalise, sort once and drop duplicates, then fill the rows. The rows come out sorted
    // (edges sorted by (source, destination) are appended in order), which replaces one sorted insertion
    // per edge (O(sum deg^2) for unsorted input).
    const bool directed = this->IsDirected();
    std::vector<std::tuple<INDEX, INDEX, INDEX>> keyed; // (source, destination, position in edgeList)
    keyed.reserve(edgeList.size());
    for (INDEX i = 0; i < edgeList.size(); ++i) {
        auto [u, v] = edgeList[i];
        check_node(u, "Load");
        check_node(v, "Load");
        if (!directed && u > v) {
            std::swap(u, v);
        }
        keyed.emplace_back(u, v, i);
    }
    std::sort(keyed.begin(), keyed.end()); // the first occurrence of a duplicate keeps its data
    keyed.erase(std::unique(keyed.begin(), keyed.end(), [](const auto& a, const auto& b) {
        return std::get<0>(a) == std::get<0>(b) && std::get<1>(a) == std::get<1>(b);
    }), keyed.end());
    for (auto& row : this->_graph) {
        row.clear();
    }
    std::fill(this->_degrees.begin(), this->_degrees.end(), 0);
    for (const auto& [u, v, i] : keyed) {
        this->_graph[u].push_back(v);
        ++this->_degrees[u];
        if (directed) {
            ++this->_degrees[v];
        } else if (u != v) {
            this->_graph[v].push_back(u);
            ++this->_degrees[v];
        }
    }
    this->_edges = keyed.size();
    this->maxDegree = 0;
    for (const auto& row : this->_graph) {
        this->maxDegree = std::max(this->maxDegree, static_cast<int>(row.size()));
    }
    static const std::vector<double> no_data;
    for (const auto& [u, v, i] : keyed) {
        this->set_loaded_edge_data(u, v, edgeFeatures != nullptr && i < edgeFeatures->size() ? (*edgeFeatures)[i] : no_data);
    }
    this->on_edges_rebuilt();
    this->invalidate_derived();
}

inline void GraphStruct::load_text(const std::string& path, const LoadOptions& options) {
    const LoadSave::TextEdgeList list = LoadSave::ReadTextEdgeList(path, options.format);
    const LoadSave::NodeIdMap ids = LoadSave::MapNodeIds(list, options.relabeling);
    this->Reset(0);
    this->_name = std::filesystem::path(path).stem().string();
    this->_path = std::filesystem::path(path).remove_filename().string();
    this->set_loaded_edge_feature_names(list.featureNames);
    this->AddNodes(ids.nodes);
    std::vector<std::pair<INDEX, INDEX>> edgeList;
    edgeList.reserve(list.edges.size());
    for (const auto& [u, v] : list.edges) {
        edgeList.emplace_back(ids.map(u, path), ids.map(v, path));
    }
    this->build_from_edge_list(edgeList, &list.features);
    // new id -> original id (only stored when the ids were compacted)
    for (INDEX i = 0; i < ids.newToOriginal.size(); ++i) {
        this->IdsToOriginalIds[i] = ids.newToOriginal[i];
    }
    if (!options.withLabels || options.labelPath.empty()) {
        return;
    }
    const std::string label_extension = std::filesystem::path(options.labelPath).extension().string();
    Labels labels(this->nodes(), 0);
    if (label_extension == ".vertexids") {
        // line k lists the (original) ids of the nodes with label k; unlisted nodes get label 0
        std::ifstream label_file(options.labelPath);
        if (!label_file) {
            throw std::runtime_error("Load: cannot open label file " + options.labelPath);
        }
        std::string line;
        Label label = 0;
        while (std::getline(label_file, line)) {
            std::istringstream iss(line);
            std::string token;
            while (iss >> token) {
                labels[ids.map(LoadSave::ParseIndex(token, options.labelPath), options.labelPath)] = label;
            }
            ++label;
        }
    } else if (label_extension == ".data") {
        // node data table "# id name1 name2 ..."; the "label" column gives the labels
        const LoadSave::NodeTable table = LoadSave::ReadNodeTable(options.labelPath);
        std::vector<std::pair<NodeId, std::vector<double>>> rows;
        rows.reserve(table.rows.size());
        for (const auto& [id, values] : table.rows) {
            rows.emplace_back(ids.map(id, options.labelPath), values);
        }
        this->set_loaded_node_data(table.names, rows);
        const auto label_column = std::find(table.names.begin(), table.names.end(), "label");
        if (label_column == table.names.end()) {
            return;
        }
        const auto column = static_cast<std::size_t>(label_column - table.names.begin());
        for (const auto& [node, values] : rows) {
            labels[node] = column < values.size() ? static_cast<Label>(values[column]) : 0;
        }
    } else {
        // "id label" lines keyed by the original id (they used to be assigned in file order)
        const LoadSave::NodeTable table = LoadSave::ReadNodeTable(options.labelPath);
        std::vector<bool> seen(this->nodes(), false);
        INDEX count = 0;
        for (const auto& [id, values] : table.rows) {
            const NodeId node = ids.map(id, options.labelPath);
            if (values.empty()) {
                throw std::runtime_error("Load: missing label of node " + std::to_string(id) + " in " + options.labelPath);
            }
            labels[node] = static_cast<Label>(values[0]);
            count += seen[node] ? 0 : 1;
            seen[node] = true;
        }
        if (count != this->nodes()) {
            throw std::runtime_error("Load: label file " + options.labelPath + " has labels for " + std::to_string(count) +
                                     " of " + std::to_string(this->nodes()) + " nodes");
        }
    }
    this->SetLabels(&labels);
}

inline void GraphStruct::SetName(const std::string &name) {
    this->_name = name;
}



inline void GraphStruct::InitLabels() {
    //Add graph labels if possible
    if (this->_labels.size() == this->_graph.size()) {
        update_node_label_information();
    } else {
        this->labelType = LABEL_TYPE::UNLABELED;
    }
}

inline std::vector<std::string> GraphStruct::node_feature_names() const {
    // labels are advertised only if every node has one (C1-18)
    if (this->_labels.size() == this->nodes() && this->labelType != LABEL_TYPE::UNLABELED) {
        return {"label"};
    }
    return {};
}

inline void GraphStruct::node_features(const NodeId node, std::vector<double>& values) const {
    values.clear();
    if (this->_labels.size() == this->nodes() && this->labelType != LABEL_TYPE::UNLABELED) {
        values.push_back(static_cast<double>(this->_labels[node]));
    }
}

inline void GraphStruct::WriteGraph(std::ofstream& Out, const SaveParams& saveParams) {
    const bool shortFormat = saveParams.Format == GraphFormat::BGFS;
    auto writeCount = [&Out, shortFormat](INDEX value) {
        if (shortFormat) {
            const auto short_value = static_cast<unsigned int>(value);
            Out.write(reinterpret_cast<const char *>(&short_value), sizeof(short_value));
        } else {
            Out.write(reinterpret_cast<const char *>(&value), sizeof(INDEX));
        }
    };
    auto writeNames = [&Out](const std::vector<std::string>& names) {
        const auto number = static_cast<unsigned int>(names.size());
        Out.write(reinterpret_cast<const char *>(&number), sizeof(unsigned int));
        for (const auto& name : names) {
            const auto length = static_cast<unsigned int>(name.length());
            Out.write(reinterpret_cast<const char *>(&length), sizeof(unsigned int));
            Out.write(name.c_str(), length);
        }
    };
    const std::string graphName = this->_name;
    const auto stringLength = static_cast<unsigned int>(graphName.length());
    const GraphType Type = this->graphType;
    Out.write(reinterpret_cast<const char *>(&stringLength), sizeof(unsigned int));
    Out.write(graphName.c_str(), stringLength);
    Out.write(reinterpret_cast<const char *>(&Type), sizeof(GraphType));
    writeCount(this->nodes());
    writeNames(this->node_feature_names());
    // number of edge records written by WriteEdges (self-loops once)
    INDEX records = 0;
    this->ForEachStoredEdge([&records](INDEX, INDEX) { ++records; });
    writeCount(records);
    writeNames(this->edge_feature_names());
}

inline void GraphStruct::WriteNodeFeatures(std::ofstream& Out, const SaveParams &saveParams) {
    const auto features = this->node_feature_names().size();
    std::vector<double> values;
    for (NodeId node = 0; node < this->nodes(); ++node) {
        this->node_features(node, values);
        values.resize(features, 0.0);
        for (const double value : values) {
            if (saveParams.Format == GraphFormat::BGFS) {
                // BGFS stores node features as unsigned int
                const auto short_value = static_cast<unsigned int>(value);
                Out.write(reinterpret_cast<const char *>(&short_value), sizeof(unsigned int));
            } else {
                Out.write(reinterpret_cast<const char *>(&value), sizeof(double));
            }
        }
    }
}

inline void GraphStruct::WriteEdges(std::ofstream& Out, const SaveParams &saveParams) {
    const auto features = this->edge_feature_names().size();
    std::vector<double> values;
    this->ForEachStoredEdge([&](INDEX Src, INDEX Dst) {
        if (saveParams.Format == GraphFormat::BGFS) {
            const auto short_src = static_cast<unsigned int>(Src);
            const auto short_dst = static_cast<unsigned int>(Dst);
            Out.write(reinterpret_cast<const char *>(&short_src), sizeof(unsigned int));
            Out.write(reinterpret_cast<const char *>(&short_dst), sizeof(unsigned int));
        } else {
            Out.write(reinterpret_cast<const char *>(&Src), sizeof(INDEX));
            Out.write(reinterpret_cast<const char *>(&Dst), sizeof(INDEX));
        }
        if (features > 0) {
            // edge features are doubles in both formats
            this->edge_features(Src, Dst, values);
            values.resize(features, 0.0);
            Out.write(reinterpret_cast<const char *>(values.data()), static_cast<std::streamsize>(features * sizeof(double)));
        }
    });
}

inline bool GraphStruct::GetConnectivity() {
    if (this->_checked_connected) {
        return this->_is_connected;
    }
    // the graph with no nodes is treated as not connected (and used to read out of bounds here)
    if (this->nodes() == 0) {
        this->_is_connected = false;
        this->_checked_connected = true;
        return false;
    }

    std::vector<INDEX> reachability = std::vector<INDEX>(this->nodes(), -1);
    INDEX number;
    this->_is_connected = GraphFunctions::ReachableNodes(*this, 0, reachability, 0, number);
    this->_checked_connected = true;

    return this->_is_connected;
}

inline void GraphStruct::SetType(GraphType type) {
    this->graphType = type;
}

inline  GraphType GraphStruct::GetType() const {
    return this->graphType;
}

inline INDEX GraphStruct::add_nodes(const INDEX number, const std::vector<Label>& labels,
                                    const std::vector<std::vector<double>>& nodeData) {
    // validate first, so that a failing call leaves the graph unchanged
    if (!labels.empty() && labels.size() != number) {
        throw std::invalid_argument("AddNodes: got " + std::to_string(labels.size()) + " labels for " +
                                    std::to_string(number) + " new nodes");
    }
    if (!nodeData.empty() && nodeData.size() != number) {
        throw std::invalid_argument("AddNodes: got " + std::to_string(nodeData.size()) + " node data entries for " +
                                    std::to_string(number) + " new nodes");
    }
    if (number == 0) {
        return static_cast<INDEX>(this->_graph.size()) - 1;
    }
    const INDEX old_nodes = this->nodes();
    this->_graph.resize(old_nodes + number);
    this->_degrees.resize(old_nodes + number, 0);
    this->_nodes = old_nodes + number;
    // keep the invariant: _labels is empty (unlabeled) or has one entry per node
    if (!labels.empty()) {
        if (this->_labels.empty()) {
            // an unlabeled graph becomes labeled: the existing nodes get the default label 0
            this->_labels.assign(old_nodes, 0);
        }
        this->_labels.insert(this->_labels.end(), labels.begin(), labels.end());
    } else if (!this->_labels.empty()) {
        this->_labels.resize(this->nodes(), 0); // default label 0
    }
    this->invalidate_derived();
    this->on_nodes_added(number, nodeData);
    this->update_graph_struct();
    return static_cast<INDEX>(this->_graph.size()) - 1;
}

inline INDEX GraphStruct::AddNodes(const INDEX number) {
    return add_nodes(number, {}, {});
}

inline INDEX GraphStruct::AddNodes(const INDEX number, const std::vector<Label>& labels) {
    return add_nodes(number, labels, {});
}

inline INDEX GraphStruct::AddNodes(const INDEX number, const std::vector<Label>& labels,
    const std::vector<std::vector<double>>& nodeData) {
    return add_nodes(number, labels, nodeData);
}

inline INDEX GraphStruct::AddNode() {
    return add_nodes(1, {}, {});
}

inline INDEX GraphStruct::AddNode(const Label label) {
    return add_nodes(1, std::vector<Label>{label}, {});
}

inline INDEX GraphStruct::AddNode(const Label label, const std::vector<double>& nodeData) {
    return add_nodes(1, std::vector<Label>{label}, std::vector<std::vector<double>>{nodeData});
}

inline bool GraphStruct::RemoveNode(const NodeId nodeId) {
    if (nodeId >= this->nodes()) {
        throw std::out_of_range("RemoveNode: node " + std::to_string(nodeId) + " does not exist (graph has " +
                                std::to_string(this->nodes()) + " nodes)");
    }
    // only isolated nodes can be removed
    if (this->_degrees[nodeId] != 0 || !this->_graph[nodeId].empty()) {
        return false;
    }
    --this->_nodes;
    // shift the ids above nodeId down by one (the node is isolated, so no list contains nodeId itself)
    for (auto& nodes : this->_graph) {
        for (auto& neighbor : nodes) {
            if (neighbor > nodeId) {
                --neighbor;
            }
        }
    }
    this->_graph.erase(this->_graph.begin() + static_cast<std::ptrdiff_t>(nodeId));
    this->_degrees.erase(this->_degrees.begin() + static_cast<std::ptrdiff_t>(nodeId));
    if (!this->_labels.empty()) {
        this->_labels.erase(this->_labels.begin() + static_cast<std::ptrdiff_t>(nodeId));
    }
    this->invalidate_derived();
    this->on_node_removed(nodeId);
    this->update_graph_struct();
    return true;
}

inline bool GraphStruct::RemoveNodes(const std::vector<NodeId> &nodeIds) {
    std::vector<NodeId> ids = nodeIds;
    // remove in descending order, so that the remaining ids are not shifted by earlier removals
    std::sort(ids.begin(), ids.end(), std::greater<>());
    ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
    if (!ids.empty() && ids.front() >= this->nodes()) {
        throw std::out_of_range("RemoveNodes: node " + std::to_string(ids.front()) + " does not exist");
    }
    bool all_removed = true;
    for (const auto nodeId : ids) {
        all_removed = this->RemoveNode(nodeId) && all_removed;
    }
    return all_removed;
}

inline void GraphStruct::RelabelNode(const NodeId nodeId, const Label newLabel) {
    // an unlabeled graph becomes labeled: all other nodes get the default label 0
    if (this->_labels.empty()) {
        this->_labels.assign(this->nodes(), 0);
    }
    this->_labels[nodeId] = newLabel;
    // TODO make the update more efficient (based on update event)
    this->update_node_label_information();
}

inline void GraphStruct::RelabelNode(const NodeId nodeId, const Label newLabel, const std::vector<double>& /*nodeData*/) {
    this->RelabelNode(nodeId, newLabel);
}

// the convenience overloads dispatch virtually, so that every graph type adds its own kind of edge
inline bool GraphStruct::AddEdge(const NodeId source, const NodeId destination) {
    return this->AddEdge(source, destination, CheckExistence(true));
}

inline bool GraphStruct::AddEdge(const std::pair<NodeId, NodeId> &edge) {
    return this->AddEdge(edge.first, edge.second, CheckExistence(true));
}


inline bool GraphStruct::RemoveEdge(NodeId source, NodeId destination) {
    check_node(source, "RemoveEdge");
    check_node(destination, "RemoveEdge");
    Nodes& source_neighbors = this->_graph[source];
    const auto it_source = std::lower_bound(source_neighbors.begin(), source_neighbors.end(), destination);
    if (it_source == source_neighbors.end() || *it_source != destination) {
        return false;
    }
    if (source != destination) {
        Nodes& destination_neighbors = this->_graph[destination];
        const auto it_destination = std::lower_bound(destination_neighbors.begin(), destination_neighbors.end(), source);
        if (it_destination == destination_neighbors.end() || *it_destination != source) {
            return false;
        }
        destination_neighbors.erase(it_destination);
        --this->_degrees[destination];
    }
    source_neighbors.erase(it_source);
    --this->_degrees[source];
    --this->_edges;
    this->invalidate_derived();
    return true;
}

inline bool GraphStruct::RemoveEdge(const std::pair<NodeId, NodeId> &edge) {
    return this->RemoveEdge(edge.first, edge.second);
}

inline bool GraphStruct::RemoveEdge(const EdgeIterator &edge) {
    return this->RemoveEdge(*edge);
}

inline void GraphStruct::Reset(const INDEX size) {
    // an empty (unlabeled) graph with `size` nodes; derived types reset their own tables in their override
    this->_graph.assign(size, Nodes());
    this->_degrees.assign(size, 0);
    this->_nodes = size;
    this->_edges = 0;
    this->maxDegree = 0;
    this->_labels.clear();
    this->IdsToOriginalIds.clear();
    this->update_node_label_information();
    this->invalidate_derived();
}







namespace libgraph_detail {
// shifts every key above nodeId down by one after node nodeId was removed (the node is isolated, so it has no data)
inline void shift_edge_data_after_node_removal(std::unordered_map<INDEX, std::unordered_map<INDEX, std::vector<double>>>& edge_data,
                                               const NodeId nodeId) {
    edge_data.erase(nodeId);
    std::unordered_map<INDEX, std::unordered_map<INDEX, std::vector<double>>> new_edge_data;
    new_edge_data.reserve(edge_data.size());
    for (auto& [source, targets] : edge_data) {
        std::unordered_map<INDEX, std::vector<double>> new_targets;
        new_targets.reserve(targets.size());
        for (auto& [target, data] : targets) {
            new_targets.emplace(target > nodeId ? target - 1 : target, std::move(data));
        }
        new_edge_data.emplace(source > nodeId ? source - 1 : source, std::move(new_targets));
    }
    edge_data = std::move(new_edge_data);
}
} // namespace libgraph_detail

#endif //GRAPH_BASE_H
