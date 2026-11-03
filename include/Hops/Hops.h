//
// Created by Florian on 09.03.2021.
//


#ifndef HOPS_HOPS_H
#define HOPS_HOPS_H

#include <utility>
#include <vector>
#include <set>
#include <string>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <limits>
#include <list>
#include <map>
#include <numeric>
#include <random>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>
#include "GraphDataStructures/GraphBase.h"
#include "GraphDataStructures/GraphDirectedBase.h"
#include "GraphDataStructures/GraphData.h"
#include "GraphFunctions.h"
#include "HopsParameters.h"
#include "RootedPattern.h"
#include "Evaluation.h"
#include "../io/FileEvaluation.h"

#ifdef _OPENMP
#include <omp.h>
#endif

// Thin wrappers so Hops builds (single-threaded) without OpenMP. The #ifdef lives
// here at namespace scope and not inside the inline Hops bodies (no #ifdef inside inline bodies).
namespace hops_detail {
#ifdef _OPENMP
    inline int max_threads() { return omp_get_max_threads(); }
    /// Sets the OpenMP thread count and returns the number of threads that will run.
    inline int set_num_threads(int n) { omp_set_num_threads(n); return n; }
    inline int thread_num() { return omp_get_thread_num(); }
    /// the number of threads of the current parallel region
    inline int num_threads() { return omp_get_num_threads(); }
#else
    inline int max_threads() { return 1; }
    /// Without OpenMP the parallel regions run once, so the effective thread count is 1.
    inline int set_num_threads(int) { return 1; }
    inline int thread_num() { return 0; }
    inline int num_threads() { return 1; }
#endif

    /// connectivity from scratch (the graph's cached flag can be stale, see core P-14)
    inline bool IsConnected(const GraphStruct& graph) {
        const INDEX n = graph.nodes();
        if (n <= 1) {
            return true;
        }
        std::vector<char> seen(n, 0);
        std::vector<NodeId> stack{0};
        seen[0] = 1;
        INDEX reached = 1;
        while (!stack.empty()) {
            const NodeId u = stack.back();
            stack.pop_back();
            for (const NodeId v : graph.get_neighbors(u)) {
                if (!seen[v]) {
                    seen[v] = 1;
                    ++reached;
                    stack.push_back(v);
                }
            }
        }
        return reached == n;
    }

    /// The first, sample variance n^2 (E[X^2] - E[X]^2) of the scaled samples n X (C5-17: the second moment was
    /// reported). Clamped at 0 against rounding.
    inline long double ScaledVariance(long double sum, long double sum_of_squares, UInt64 samples, long double n) {
        if (samples == 0) {
            return 0;
        }
        const long double mean = sum / (long double) samples;
        const long double variance = sum_of_squares / (long double) samples - mean * mean;
        return variance > 0 ? n * n * variance : 0;
    }

    /// How often the RandomRun loop reads the clock (B-M6: it read it after every sample)
    inline constexpr unsigned int clock_check_interval = 16;
}


class Hops {
public:
    /// Default constructor
    Hops() = default;
    /// Constructor which gets the _graph data and some parameters for running the approximation
    /// @param graphs input graphs (taken by value: pass an rvalue to avoid a copy, C5-20)
    /// @param out_path directory for the result files (written when RunParameters::save is set)
    explicit Hops(GraphData<GraphStruct> graphs, const std::string& out_path = "") : graphs(std::move(graphs)), out_path(out_path) {};
    /// Constructor which loads the _graph data from in_path
    /// @param in_path path of the graphs
    /// @param out_path directory for the result files (written when RunParameters::save is set)
    explicit Hops(const std::string& in_path, const std::string& out_path = "") : out_path(out_path) {
        this->graphs = GraphData<GraphStruct>(in_path);
    };

    /// Main function of the hops class runs the hops algorithm with different run parameters.
    /// Throws std::out_of_range for an unknown graphId and std::invalid_argument for an empty or disconnected
    /// pattern (R-01) and for invalid run parameters: iteration_per_node (used when runtime is empty) and runtime
    /// must be non-empty, positive and strictly ascending, thread_num is -1 or positive.
    /// @param graphId id of the _graph used for estimation
    /// @param pattern Pattern used for estimation
    /// @param runParameters Parameters for the run of hops e.g. number of iterations, fixed runtime, run labeled or not etc...
    void Run(size_t graphId, GraphStruct& pattern, RunParameters rParameters = RunParameters());
    /// Estimate automorphisms for a certain _graph
    /// \param graphId
    /// \param rParameters
    void Automorphisms(size_t graphId, RunParameters rParameters = RunParameters());

    const GraphData<GraphStruct>& GetGraphs(){return graphs;};

    struct RunProps;

private:
    /// Preprocess the pattern, mainly create rooted pattern from some pattern spanning tree and returns the label type for the run
    /// @param spanTree id of the _graph used for estimation
    /// @param pattern_seed _seed for some randomness of the spanning tree of the pattern
    LABEL_TYPE PatternPreprocessing(const DGraphStruct & spanTree, int pattern_seed = 0);
    void ValidateRun(size_t graphId, const GraphStruct& pattern, const RunParameters& parameters) const;
    /// result of a run without any root image (C5-12): estimate 0, or the full pattern size as GED
    void FinishEmptyRun(std::vector<long double>& snapShotEstimation);
    void InitEstimation(unsigned int& id, RunProps& runProps, const std::vector<NodeId>& PatternRootImages, bool random = true);
    /// Main function for the estimation of how often an unlabeled pattern occurs in the big _graph
    /// @param id id of the estimation
    /// @param accumulatedMean accumulated estimation number for all estimations up to now
    /// @param accumulatedDeviation accumulated squared estimations
    /// @param zeroIterations counter for the iterations which are zero
    /// @param runProps extended properties used in the run (the sample is recorded there for single_number == false)
    bool UnlabeledEmbedding(unsigned int id, long double& accumulatedMean, long double& accumulatedDeviation, UInt64& zeroIterations, RunProps& runProps);
    /// Main function for the estimation of how often a labelled pattern occurs in the big _graph (see UnlabeledEmbedding)
    bool LabeledEmbeddings(unsigned int id, long double& accumulatedMean, long double& accumulatedDeviation, UInt64& zeroIterations, RunProps& runProps);
    bool UnlabeledGraphEditDistance(unsigned int id, unsigned int &currentEditDistance, RunProps &runProps);
    bool LabeledGraphEditDistance(unsigned int id, unsigned int& currentEditDistance, RunProps &runProps);
    /// label: the graph's label index (see GraphLabelIndex), only used in labelled runs
    bool PickRandomNeighbors(unsigned int id, unsigned int sourceSize, unsigned int targetSize, NodeId currentNodeId, const Nodes& currentNodeNeighbors, unsigned int& possibleNeighbors, const Nodes &orderNodes, RunProps& runProps, Label label = 0) const;
    bool FindEmbedding(unsigned int id, unsigned int sourceSize, unsigned int targetSize, NodeId currentNodeId, unsigned int& numberOfEmbeddedNodes, unsigned int &numberOfEmbeddedEdges, const Nodes &orderNodes, RunProps& runProps, Label label = 0) const;
    bool CheckValidGraphEmbedding(const Nodes& nodes, const RunProps& runProps) const;
    bool CheckValidGraphEmbedding(const Nodes& nodes, unsigned int& embeddedEdges, const RunProps& runProps) const;
    NodeId getRootNodeByCondition(ROOT_NODE_CONDITION condition, std::mt19937_64& gen);
    void EvaluateResult(const std::map<UInt64, UInt64>& histogram, std::vector<long double>& snapshots);
    void EvaluateResult(std::vector<long double>& snapshots, long double sum, long double sum_of_squares);
    void EvaluateResult(int approximatedGED, HOPS_TYPE hopsType = HOPS_TYPE::ESTIMATION);
    void SaveIfRequested(HOPS_TYPE hopsType);

    // P-12 (Hops side): labelled queries go through these, with the pattern's ORIGINAL labels translated into the
    // graph's label index: LABELED_SPARSE stores the per-node label vectors by the mapped label
    // (labelMappingPair.first), LABELED_DENSE by the original label. Labels the graph does not have are reported
    // as absent instead of being used as an index (C5-11).
    /// the graph's index for an original label; false if the graph has no node with that label
    bool GraphLabelIndex(Label label, Label& index) const;
    /// the number of neighbours of node with the label of the given graph label index
    INDEX GraphLabeledDegree(NodeId node, Label index) const;
    /// false if the pattern node has more neighbours of some label than the graph node (replaces isBigger, which
    /// compared the pattern's mapped labels with the graph's)
    bool LabeledDegreesFit(NodeId patternNode, NodeId graphNode) const;

    struct LabelGroup {
        Label graphLabel = 0;   // the graph's label index (valid if inGraph)
        bool inGraph = false;   // the graph has nodes with this label
        Nodes nodes;            // the children of one BFSOrder entry with this label
    };
    struct LabeledDegree {
        Label graphLabel = 0;
        bool inGraph = false;
        INDEX count = 0;        // number of pattern neighbours with this label
    };

    GraphData<GraphStruct> graphs;
    GraphStruct* currentGraph = nullptr;
    GraphStruct* currentPattern = nullptr;

    //If CurrentPattern is not a tree this vector contains all edges not in the spanning tree, indexed by the larger BFS index
    std::vector<EDGES> nonTreeEdges;
    DGraphStruct spanningTree;
    INDEX spanningTreeRootNode = std::numeric_limits<INDEX>::max();
    RootedPattern rootedPattern;
    /// labelled runs: for every BFSOrder entry its children grouped by label (from the pattern's own labels)
    std::vector<std::vector<LabelGroup>> labelGroups;
    /// labelled runs: per pattern node its labelled degree
    std::vector<std::vector<LabeledDegree>> patternLabeledDegrees;
    Nodes possibleGraphImagesOfPatternRoot;
    std::uniform_int_distribution<NodeId> initialImageDistribution;
    UInt64 logValueMultiplier = 100000000;
    int currentGraphMaxDegree = 0;
    bool currentPatternIsTree = false;
    std::vector<UInt64> preComputedLogValues;
    std::string out_path;
    RunParameters runParameters;
public:

    Evaluation hopsEvaluation = Evaluation();

    struct RunProps{
        RunProps(const GraphStruct* graph, const GraphStruct* pattern, int graphMaxDegree, LABEL_TYPE labelType = LABEL_TYPE::UNLABELED, RUN_TYPE type = RUN_TYPE::VECTOR, int seed = 0, bool storeSamples = false) :
                treeGraphMap(Nodes(pattern->nodes(), std::numeric_limits<INDEX>::max())),
                NewImagePositions(std::vector<NodeId>(pattern->nodes(), 0)),
                randomNeighbors(std::vector<NodeId>(graphMaxDegree, 0)),
                randomNeighborsSwapPairs(std::vector<std::pair<NodeId, NodeId>>(graphMaxDegree, {0,0})),
                savedNeighbors(Nodes()),
                graphImages(std::unordered_set<NodeId>()),
                gen(std::mt19937_64(seed)),
                seed(seed),
                runType(type),
                labelType(labelType),
                storeSamples(storeSamples){
            std::iota(randomNeighbors.begin(), randomNeighbors.end(), 0);
            if (type == RUN_TYPE::VECTOR) {
                savedNeighbors = Nodes(graph->nodes(), 0);
            }
        };

        bool VisitNeighbor(unsigned int Id, NodeId neighborNodeId);

        INDEX currentRootNode = 0;
        INDEX currentNodeIteration = 0;
        INDEX counter = 0;
        size_t current_iteration_step = 0;
        std::vector<long double> estimation_snapshots;
        std::vector<UInt64> iteration_snapshots;

        Nodes treeGraphMap;
        std::vector<NodeId> NewImagePositions;
        std::vector<NodeId> randomNeighbors;
        std::vector<std::pair<NodeId, NodeId>> randomNeighborsSwapPairs;
        unsigned int swapCount = 0;
        Nodes savedNeighbors;
        std::unordered_set<NodeId> graphImages;
        std::mt19937_64 gen;
        int seed;
        RUN_TYPE runType;
        LABEL_TYPE labelType;
        /// single_number == false: keep the distribution of the samples
        bool storeSamples = false;

        void swapNeighbors(unsigned int idx_a, unsigned int idx_b);

        void swapBackNeighbors();

        bool IsNeighborVisited(unsigned int Id, NodeId neighborNodeId);

        /// records one sample (its log-space value; UInt64 max for 0) when samples are stored. B-M6: a per-thread
        /// histogram of the distinct values instead of a vector of every sample (runtime x threads x rate, tens
        /// of GB on long runs).
        void AddSample(UInt64 logValue) {
            if (storeSamples) {
                ++histogram[logValue];
            }
        }
        std::unordered_map<UInt64, UInt64> histogram;

        std::chrono::time_point<std::chrono::high_resolution_clock , std::chrono::duration<double>> currentTime;
        std::chrono::time_point<std::chrono::high_resolution_clock, std::chrono::duration<double>> endTime;
        std::chrono::time_point<std::chrono::high_resolution_clock, std::chrono::duration<double>> lastSnapShotTime;
        bool runAlgorithm = false;
    };

    void FastRun(long double accumulatedMean, long double accumulatedStd,
                 long double nodeMean, long double nodeStd, UInt64 OverallIterations, UInt64 OverallZeroIterations,
                 unsigned int accumulatedApproximatedGED, unsigned int approximatedGED,
                 std::map<UInt64, UInt64> &histogram,
                 std::vector<long double> &snapShotEstimation, RunProps &runProps, unsigned int Id);
    void RandomRun(long double accumulatedMean, long double accumulatedStd,
                   long double nodeMean, long double nodeStd, UInt64 OverallIterations, UInt64 OverallZeroIterations,
                   unsigned int accumulatedApproximatedGED, unsigned int approximatedGED,
                   std::map<UInt64, UInt64> &histogram,
                   std::vector<long double> &snapShotEstimation, RunProps &runProps, unsigned int Id);
};


inline bool Hops::GraphLabelIndex(const Label label, Label& index) const {
    if (this->currentGraph->labelType == LABEL_TYPE::LABELED_SPARSE) {
        const auto it = this->currentGraph->labelMappingPair.first.find(label);
        if (it == this->currentGraph->labelMappingPair.first.end()) {
            return false;
        }
        index = it->second;
        return true;
    }
    if (this->currentGraph->labelType == LABEL_TYPE::LABELED_DENSE) {
        if (this->currentGraph->labelMap.find(label) == this->currentGraph->labelMap.end()) {
            return false;
        }
        index = label;
        return true;
    }
    index = label;
    return true;
}

inline INDEX Hops::GraphLabeledDegree(const NodeId node, const Label index) const {
    if (this->currentGraph->labelType == LABEL_TYPE::LABELED_SPARSE) {
        return this->currentGraph->degree(node, index);
    }
    if (this->currentGraph->labelType == LABEL_TYPE::LABELED_DENSE) {
        // degree(node, label) uses operator[] on the dense map: only ask for labels the node has (no insertion,
        // which would also be a data race between the threads)
        return this->currentGraph->has_neighbor_label(node, index) ? this->currentGraph->degree(node, index) : 0;
    }
    return this->currentGraph->degree(node);
}

inline bool Hops::LabeledDegreesFit(const NodeId patternNode, const NodeId graphNode) const {
    for (const LabeledDegree& entry : this->patternLabeledDegrees[patternNode]) {
        if (!entry.inGraph || GraphLabeledDegree(graphNode, entry.graphLabel) < entry.count) {
            return false;
        }
    }
    return true;
}

inline NodeId Hops::getRootNodeByCondition(ROOT_NODE_CONDITION condition, std::mt19937_64& gen){
    NodeId rootNodeId = 0;
    size_t MaxDegree = 0;
    size_t MinDegree = std::numeric_limits<size_t>::max();
    switch (condition) {
        case TREE_GIVEN:
            for (NodeId nodeId = 0; nodeId < this->spanningTree.nodes(); ++nodeId) {
                if (this->spanningTree.in_degree(nodeId) == 0){
                    return nodeId;
                }
            }
            break;
        case NODE_GIVEN:
            return this->spanningTreeRootNode;
        case MAX_DEGREE:
            //Get Node with max degree as root node
            for (NodeId nodeId = 0; nodeId < this->currentPattern->nodes(); ++nodeId){
                INDEX Degree = this->currentPattern->degree(nodeId);
                if (Degree > MaxDegree) {
                    MaxDegree = Degree;
                    rootNodeId = nodeId;
                }
            }
            return rootNodeId;
        case MIN_DEGREE:
            //Get Node with min degree as root node
            for (NodeId nodeId = 0; nodeId < this->currentPattern->nodes(); ++nodeId){
                INDEX Degree = this->currentPattern->degree(nodeId);
                if (Degree < MinDegree) {
                    MinDegree = Degree;
                    rootNodeId = nodeId;
                }
            }
            return rootNodeId;
        case MIN_LABEL_BIG_GRAPH: {
            // C5-21: the pattern label that is rarest in the graph (it took the first one in hash order), ties by
            // label value; then a random pattern node with that label. Labels the graph lacks count as frequency 0
            // (the run then has no root image and estimates 0).
            Label best_label = 0;
            INDEX best_frequency = std::numeric_limits<INDEX>::max();
            bool found = false;
            for (NodeId nodeId = 0; nodeId < this->currentPattern->nodes(); ++nodeId) {
                const Label label = this->currentPattern->label(nodeId);
                const auto it = this->currentGraph->labelFrequencyMap.find(label);
                const INDEX frequency = it == this->currentGraph->labelFrequencyMap.end() ? 0 : it->second;
                if (!found || frequency < best_frequency || (frequency == best_frequency && label < best_label)) {
                    best_label = label;
                    best_frequency = frequency;
                    found = true;
                }
            }
            Nodes candidates;
            for (NodeId nodeId = 0; nodeId < this->currentPattern->nodes(); ++nodeId) {
                if (this->currentPattern->label(nodeId) == best_label) {
                    candidates.push_back(nodeId);
                }
            }
            if (candidates.empty()) {
                return 0;
            }
            return candidates[std::uniform_int_distribution<size_t>(0, candidates.size() - 1)(gen)];
        }
    }
    return 0;
}

inline LABEL_TYPE Hops::PatternPreprocessing(const DGraphStruct & spanTree, int pattern_seed) {
    this->currentPatternIsTree = GraphFunctions::CheckTree(*this->currentPattern);

    // labelled iff the run asks for it and the graph has labels; the graph's storage type decides how labelled
    // queries are made (the old rule also fell back to UNLABELED when the requested type differed from the
    // graph's, e.g. LABELED_SPARSE on a graph with >= 10 labels, which is LABELED_DENSE)
    LABEL_TYPE labelType = LABEL_TYPE::UNLABELED;
    if (this->runParameters.labelType != LABEL_TYPE::UNLABELED && this->currentGraph->labelType != LABEL_TYPE::UNLABELED) {
        labelType = this->currentGraph->labelType;
    }

    NodeId PatternRootNode = std::numeric_limits<NodeId>::max();
    std::mt19937_64 randomGenerator(pattern_seed);
    //Generate or check spanning tree for patternId
    if (spanTree.nodes() > 0 && !GraphFunctions::CheckSpanningTree(*this->currentPattern, spanTree)){
        throw std::invalid_argument("Spanning tree is not valid");
    }
    //Spanning tree is already given
    if (spanTree.nodes() > 0){
        this->spanningTree = DGraphStruct(spanTree);
        PatternRootNode = getRootNodeByCondition(TREE_GIVEN, randomGenerator);
    }
    //Spanning tree is not given
    else {
        //Root node is given
        if (this->spanningTreeRootNode != std::numeric_limits<INDEX>::max()) {
            PatternRootNode = getRootNodeByCondition(NODE_GIVEN, randomGenerator);
        }
        // Get some root node by some condition
        else{
            const ROOT_NODE_CONDITION Condition = labelType == LABEL_TYPE::UNLABELED ? MAX_DEGREE : MIN_LABEL_BIG_GRAPH;
            PatternRootNode = getRootNodeByCondition(Condition, randomGenerator);
        }
        this->spanningTree = DGraphStruct::GetBFSTree(*this->currentPattern, PatternRootNode);
    }
    //Generate the rooted pattern from the pattern _graph. R-02: with the reconciled label type, and with the
    //pattern's own labels (C5-11: the BFS tree did not keep them, so BFSOrderLabelMap stayed empty)
    this->rootedPattern = RootedPattern(this->spanningTree, PatternRootNode, labelType, this->currentPattern->labels());

    // R-02: the non-tree edges are built exactly when they are consumed (!currentPatternIsTree); the cached
    // GetType() could disagree with CheckTree
    this->nonTreeEdges.clear();
    if (!this->currentPatternIsTree) {
        this->nonTreeEdges = std::vector<EDGES>(this->currentPattern->nodes(), EDGES());
        for (NodeId Source = 0; Source < this->currentPattern->nodes(); ++Source) {
            for (const NodeId Destination : this->currentPattern->get_neighbors(Source)) {
                // C5-19: every non-tree edge once (it was added from both end points and checked twice)
                if (Source >= Destination || this->spanningTree.edge(Source, Destination, false)) {
                    continue;
                }
                const NodeId RootedPatternSource = this->rootedPattern.GetBFSOrderIndexByNodeId(Source);
                const NodeId RootedPatternDestination = this->rootedPattern.GetBFSOrderIndexByNodeId(Destination);
                this->nonTreeEdges[std::max(RootedPatternSource, RootedPatternDestination)].emplace_back(RootedPatternSource, RootedPatternDestination);
            }
        }
    }

    this->labelGroups.clear();
    this->patternLabeledDegrees.clear();
    if (labelType != LABEL_TYPE::UNLABELED) {
        for (const auto& children_by_label : this->rootedPattern.BFSOrderLabelMap) {
            this->labelGroups.emplace_back();
            for (const auto& [label, nodes] : children_by_label) {
                LabelGroup group;
                group.inGraph = GraphLabelIndex(label, group.graphLabel);
                group.nodes = nodes;
                this->labelGroups.back().push_back(std::move(group));
            }
        }
        this->patternLabeledDegrees.assign(this->currentPattern->nodes(), {});
        for (NodeId node = 0; node < this->currentPattern->nodes(); ++node) {
            std::map<Label, INDEX> counts;
            for (const NodeId neighbor : this->currentPattern->get_neighbors(node)) {
                ++counts[this->currentPattern->label(neighbor)];
            }
            for (const auto& [label, count] : counts) {
                LabeledDegree entry;
                entry.inGraph = GraphLabelIndex(label, entry.graphLabel);
                entry.count = count;
                this->patternLabeledDegrees[node].push_back(entry);
            }
        }
    }

    //Define possible root node mappings (using the degree of the root node)
    this->possibleGraphImagesOfPatternRoot.clear();
    if (labelType == LABEL_TYPE::UNLABELED){
        for (NodeId i = 0; i < this->currentGraph->nodes(); ++i) {
            if(this->currentGraph->degree(i) >= this->currentPattern->degree(PatternRootNode)){
                this->possibleGraphImagesOfPatternRoot.emplace_back(i);
            }
        }
    }
    else{
        // C5-12: find, not operator[] (which inserted an empty entry into the graph's label map)
        const auto it = this->currentGraph->labelMap.find(this->currentPattern->label(PatternRootNode));
        if (it != this->currentGraph->labelMap.end()) {
            for (const NodeId i : it->second) {
                if (LabeledDegreesFit(PatternRootNode, i)) {
                    this->possibleGraphImagesOfPatternRoot.emplace_back(i);
                }
            }
        }
    }
    return labelType;
}

inline void Hops::ValidateRun(const size_t graphId, const GraphStruct& pattern, const RunParameters& parameters) const {
    if (graphId >= this->graphs.size()) {
        throw std::out_of_range("Hops::Run: graph id " + std::to_string(graphId) + " out of range");
    }
    if (pattern.nodes() == 0) {
        throw std::invalid_argument("Hops::Run: the pattern is empty");
    }
    // R-01: the BFS tree only spans the root's component; other nodes were indexed with INDEX max
    if (!hops_detail::IsConnected(pattern)) {
        throw std::invalid_argument("Hops::Run: the pattern must be connected");
    }
    auto positive_ascending = [](const auto& values) {
        if (values.empty() || values.front() <= 0) {
            return false;
        }
        for (size_t i = 1; i < values.size(); ++i) {
            if (!(values[i - 1] < values[i])) {
                return false;
            }
        }
        return true;
    };
    if (parameters.runtime.empty()) {
        if (!positive_ascending(parameters.iteration_per_node)) {
            throw std::invalid_argument("Hops::Run: iteration_per_node must be non-empty, positive and strictly ascending (or set runtime)");
        }
    } else if (!positive_ascending(parameters.runtime)) {
        throw std::invalid_argument("Hops::Run: runtime must be positive and strictly ascending");
    }
    if (parameters.thread_num == 0 || parameters.thread_num < -1) {
        throw std::invalid_argument("Hops::Run: thread_num must be -1 (all threads) or positive");
    }
    if (parameters.spanningTreeRootNode != std::numeric_limits<NodeId>::max() && parameters.spanningTreeRootNode >= pattern.nodes()) {
        throw std::invalid_argument("Hops::Run: spanningTreeRootNode is not a pattern node");
    }
}

inline void Hops::Run(size_t graphId, GraphStruct& pattern, RunParameters rParameters) {
    ValidateRun(graphId, pattern, rParameters);
    this->runParameters = std::move(rParameters);
    if (this->runParameters.thread_num == -1){
        this->runParameters.thread_num = hops_detail::max_threads();
    }
    this->runParameters.thread_num = hops_detail::set_num_threads(this->runParameters.thread_num);
    auto start = std::chrono::high_resolution_clock::now();
    this->currentPattern = &pattern;

    //Value of accumulated estimation and counters for overall (zero) iterations
    long double accumulatedMean = 0;
    long double accumulatedStd = 0;

    long double nodeMean = 0;
    long double nodeStd = 0;
    //Counter of overall iterations
    UInt64 OverallIterations = 0;
    //Counter for overall zero iterations
    UInt64 OverallZeroIterations = 0;

    //For GED approximation
    unsigned int accumulatedApproximatedGED = std::numeric_limits<unsigned int>::max();
    unsigned int approximatedGED = std::numeric_limits<unsigned int>::max();

    //distribution of the samples (single_number == false) and snapshot values
    std::map<UInt64, UInt64> histogram;
    std::vector<long double> snapShotEstimation;

    //Preprocess the _graph information, i.e. precompute the possible combination values by considering the max degree in the _graph
    if (this->currentGraph != &graphs[graphId]) {
        this->currentGraph = &graphs[graphId];
        // The labelled adjacency is only rebuilt on node changes (not by AddEdge/RemoveEdge, core P-11), so a
        // graph built node-first and then edge by edge has empty labelled neighbour lists. Hops owns its copy of
        // the graphs: rebuild the label index once per graph.
        this->currentGraph->InitLabels();
        this->currentGraphMaxDegree = this->currentGraph->maxDegree;
        //Recalculate the precomputed log values
        this->preComputedLogValues = std::vector<UInt64>(this->currentGraphMaxDegree + 1, 0);
        long double Value = 0;
        this->preComputedLogValues[0] = std::numeric_limits<UInt64>::max();
        for (int i = 2; i <= this->currentGraphMaxDegree; ++i) {
            Value += log(i);
            if (Value > (double) std::numeric_limits<UInt64>::max()/ (double) this->logValueMultiplier){
                throw std::overflow_error("Max Degree is too big!!!");
            }
            this->preComputedLogValues[i] = (UInt64) (Value * this->logValueMultiplier);
        }

    }
    this->spanningTreeRootNode = this->runParameters.spanningTreeRootNode;
    //Preprocess the pattern _graph
    const LABEL_TYPE labelType = this->PatternPreprocessing(this->runParameters.spanningTree, this->runParameters.seed);

    if (!this->runParameters.runtime.empty()){
        this->runParameters.iteration_per_node = {0};
    }
    this->hopsEvaluation = Evaluation(*this->currentGraph, *this->currentPattern, this->runParameters);
    // the label type the run really uses
    this->hopsEvaluation.parameters.labelType = labelType;
    //save hops preprocessing runtime
    this->hopsEvaluation.preprocessingTime = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::high_resolution_clock::now() - start);

    const size_t steps = this->runParameters.runtime.empty() ? this->runParameters.iteration_per_node.size() : this->runParameters.runtime.size();
    snapShotEstimation.assign(steps, 0);

    // C5-12: no graph node can be the image of the pattern root (degree or label): nothing to sample
    if (this->possibleGraphImagesOfPatternRoot.empty()) {
        FinishEmptyRun(snapShotEstimation);
        return;
    }

    //Set the run properties
    RunProps runProps = RunProps(this->currentGraph, this->currentPattern, this->currentGraphMaxDegree, labelType, this->runParameters.run_type, this->runParameters.seed, !this->runParameters.single_number);

    //set run id, this will be used to determine the visited nodes by comparing ids
    unsigned int Id = 0;

    if(!this->runParameters.runtime.empty())
    {
        //Run the estimation for random nodes in the _graph
        RandomRun(accumulatedMean, accumulatedStd, nodeMean, nodeStd, OverallIterations, OverallZeroIterations,
                  accumulatedApproximatedGED, approximatedGED, histogram, snapShotEstimation, runProps, Id);
    }
    else {
        //Run the estimation for each node in the _graph
        FastRun(accumulatedMean, accumulatedStd, nodeMean, nodeStd, OverallIterations, OverallZeroIterations,
                accumulatedApproximatedGED, approximatedGED, histogram, snapShotEstimation, runProps, Id);
    }
}

inline void Hops::FinishEmptyRun(std::vector<long double>& snapShotEstimation) {
    this->hopsEvaluation.hopsIterations = 0;
    this->hopsEvaluation.hopsZeroIterations = 0;
    this->hopsEvaluation.hopsStd = 0;
    this->hopsEvaluation.snapshotIterations.assign(snapShotEstimation.size(), 0);
    switch (this->runParameters.hops_type) {
        case HOPS_TYPE::ESTIMATION:
            this->hopsEvaluation.hopsEstimation = 0;
            this->hopsEvaluation.snapshots = snapShotEstimation; // all 0
            this->hopsEvaluation.ComputeSnapshotErrors();
            if (this->runParameters.print) {
                this->hopsEvaluation.print();
            }
            SaveIfRequested(HOPS_TYPE::ESTIMATION);
            break;
        case HOPS_TYPE::GRAPH_EDIT_DISTANCE:
            // nothing of the pattern can be embedded
            EvaluateResult(static_cast<int>(this->currentPattern->nodes() + this->currentPattern->edges()), HOPS_TYPE::GRAPH_EDIT_DISTANCE);
            break;
    }
}

inline void Hops::SaveIfRequested(HOPS_TYPE) {
    // C5-18: honour RunParameters::save on every path (two of the three saved whenever out_path was set)
    if (this->runParameters.save && !this->out_path.empty()) {
        this->hopsEvaluation.save(this->out_path);
    }
}

inline void Hops::FastRun(long double accumulatedMean, long double accumulatedStd,
                   long double nodeMean, long double nodeStd, UInt64 OverallIterations, UInt64 OverallZeroIterations,
                   unsigned int accumulatedApproximatedGED, unsigned int approximatedGED,
                   std::map<UInt64, UInt64> &histogram, std::vector<long double> &snapShotEstimation,
                   Hops::RunProps &runProps, unsigned int Id) {
    //start clock for hops runtime measure
    auto start = std::chrono::high_resolution_clock::now();
    const size_t steps = this->runParameters.iteration_per_node.size();
    const long double rootImages = (long double) this->possibleGraphImagesOfPatternRoot.size();
    // GED: an exact embedding was found by some thread, the remaining work is skipped (C5-14)
    bool exactMatch = false;
    ////run the estimation in parallel mode
#pragma omp parallel default(none) firstprivate(runProps, approximatedGED, nodeMean, nodeStd, Id) shared(histogram, snapShotEstimation, accumulatedApproximatedGED, possibleGraphImagesOfPatternRoot, exactMatch, steps, rootImages) reduction(+: accumulatedMean, accumulatedStd, OverallIterations, OverallZeroIterations)
    {
        runProps.runAlgorithm = true;
        runProps.estimation_snapshots.assign(steps, 0);

#pragma omp for schedule(dynamic)
        for (auto currentNode : possibleGraphImagesOfPatternRoot) {
            bool stop = false;
#pragma omp atomic read
            stop = exactMatch;
            if (stop) {
                continue;
            }
            //set current node
            runProps.currentRootNode = currentNode;
            nodeMean = 0;
            nodeStd = 0;
            //reset iteration to zero for the
            runProps.current_iteration_step = 0;
            //set the _seed for this node
            runProps.gen.seed(runProps.seed + currentNode);
            for (int iter = 0; iter < runParameters.iteration_per_node.back(); ++iter) {
                //get estimation of one embedding
                InitEstimation(Id, runProps, possibleGraphImagesOfPatternRoot, false);
                bool found_exact = false;
                switch (runParameters.hops_type) {
                    //Hops embedding algorithm
                    case HOPS_TYPE::ESTIMATION:
                        if (runProps.labelType == LABEL_TYPE::UNLABELED) {
                            UnlabeledEmbedding(Id, nodeMean, nodeStd, OverallZeroIterations, runProps);
                        }
                        else {
                            LabeledEmbeddings(Id, nodeMean, nodeStd, OverallZeroIterations, runProps);
                        }
                        ++OverallIterations;
                        break;
                    case HOPS_TYPE::GRAPH_EDIT_DISTANCE: {
                        unsigned int approxGED = static_cast<unsigned int>(currentPattern->nodes() + currentPattern->edges());
                        // C5-14: the labelled variant was never called (the label type was reset to UNLABELED)
                        if (runProps.labelType == LABEL_TYPE::UNLABELED) {
                            UnlabeledGraphEditDistance(Id, approxGED, runProps);
                        } else {
                            LabeledGraphEditDistance(Id, approxGED, runProps);
                        }
                        ++OverallIterations;
                        approximatedGED = std::min(approximatedGED, approxGED);
                        found_exact = approxGED == 0;
                        break;
                    }
                }
                //Collect on the fly results
                if (iter == runParameters.iteration_per_node[runProps.current_iteration_step] - 1){
                    runProps.estimation_snapshots[runProps.current_iteration_step] += nodeMean;
                    ++runProps.current_iteration_step;
                }
                if (found_exact) {
#pragma omp atomic write
                    exactMatch = true;
                    break;
                }
            }
            accumulatedMean += nodeMean;
            accumulatedStd += nodeStd;
        }

        // snapshot i: the mean over the first iteration_per_node[i] samples of every root image (C5-15: only
        // computed for more than one step, and lost in the vector mode)
        for (size_t i = 0; i < steps; ++i) {
            runProps.estimation_snapshots[i] /= (rootImages * runParameters.iteration_per_node[i]);
        }

#pragma omp critical
        {
            for (size_t i = 0; i < steps; ++i) {
                snapShotEstimation[i] += runProps.estimation_snapshots[i];
            }
            for (const auto& [value, count] : runProps.histogram) {
                histogram[value] += count;
            }
            // C5-13: always merged (it was skipped for the default single_number/snapshot_time, giving -1)
            accumulatedApproximatedGED = std::min(accumulatedApproximatedGED, approximatedGED);
        }
    }

    //measure hops time
    hopsEvaluation.hopsRuntime = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::high_resolution_clock::now() - start);
    hopsEvaluation.hopsIterations = OverallIterations;
    hopsEvaluation.hopsZeroIterations = OverallZeroIterations;
    hopsEvaluation.snapshotIterations.clear();
    for (const int iterations : runParameters.iteration_per_node) {
        hopsEvaluation.snapshotIterations.push_back(static_cast<UInt64>(iterations) * this->possibleGraphImagesOfPatternRoot.size());
    }

    //evaluate the estimation result of hops
    switch (runParameters.hops_type) {
        case HOPS_TYPE::ESTIMATION:
            if (runParameters.single_number){
                EvaluateResult(snapShotEstimation, accumulatedMean, accumulatedStd);
            } else {
                EvaluateResult(histogram, snapShotEstimation);
            }
            break;
        case HOPS_TYPE::GRAPH_EDIT_DISTANCE:
            EvaluateResult(static_cast<int>(std::min<UInt64>(accumulatedApproximatedGED, currentPattern->nodes() + currentPattern->edges())), HOPS_TYPE::GRAPH_EDIT_DISTANCE);
            break;
    }
}

inline void Hops::RandomRun(long double accumulatedMean, long double accumulatedStd,
                   long double nodeMean, long double nodeStd, UInt64 OverallIterations, UInt64 OverallZeroIterations,
                   unsigned int accumulatedApproximatedGED, unsigned int approximatedGED,
                   std::map<UInt64, UInt64> &histogram, std::vector<long double> &snapShotEstimation,
                   Hops::RunProps &runProps, unsigned int Id) {
    using Clock = std::chrono::high_resolution_clock;
    //start clock for hops runtime measure
    const auto start = Clock::now();
    // C5-07: Clock::time_point instead of the libstdc++-internal std::chrono::_V2::system_clock
    std::vector<Clock::time_point> snapshot_times;
    for (double i : runParameters.runtime) {
        snapshot_times.emplace_back(start + std::chrono::microseconds ((std::size_t) (i*1e6)));
    }
    const size_t steps = snapshot_times.size();
    std::vector<UInt64> snapShotIterations(steps, 0);
    const bool ged = runParameters.hops_type == HOPS_TYPE::GRAPH_EDIT_DISTANCE;
    bool exactMatch = false;
    (void) nodeMean;
    (void) nodeStd;

    ////run the estimation in parallel mode
#pragma omp parallel default(none) firstprivate(runProps, approximatedGED, Id) shared(snapshot_times, histogram, snapShotEstimation, snapShotIterations, accumulatedApproximatedGED, possibleGraphImagesOfPatternRoot, exactMatch, steps, ged) reduction(+: accumulatedMean, accumulatedStd, OverallIterations, OverallZeroIterations)
    {
        runProps.runAlgorithm = true;
        runProps.estimation_snapshots.assign(steps, 0);
        runProps.iteration_snapshots.assign(steps, 0);
        runProps.current_iteration_step = 0;
        runProps.gen.seed(runProps.seed + hops_detail::thread_num());
        unsigned int until_clock_check = 0;
        auto now = Clock::now();
        while (runProps.current_iteration_step < steps) {
            //get estimation of one embedding
            InitEstimation(Id, runProps, possibleGraphImagesOfPatternRoot, true);
            bool stop = false;
            switch (runParameters.hops_type) {
                //Hops embedding algorithm
                case HOPS_TYPE::ESTIMATION:
                    if (runProps.labelType == LABEL_TYPE::UNLABELED) {
                        UnlabeledEmbedding(Id, accumulatedMean, accumulatedStd, OverallZeroIterations, runProps);
                    }
                    else {
                        LabeledEmbeddings(Id, accumulatedMean, accumulatedStd, OverallZeroIterations, runProps);
                    }
                    ++OverallIterations;
                    break;
                case HOPS_TYPE::GRAPH_EDIT_DISTANCE: {
                    unsigned int approxGED = static_cast<unsigned int>(currentPattern->nodes() + currentPattern->edges());
                    if (runProps.labelType == LABEL_TYPE::UNLABELED) {
                        UnlabeledGraphEditDistance(Id, approxGED, runProps);
                    } else {
                        LabeledGraphEditDistance(Id, approxGED, runProps);
                    }
                    ++OverallIterations;
                    approximatedGED = std::min(approximatedGED, approxGED);
                    if (approxGED == 0) {
#pragma omp atomic write
                        exactMatch = true;
                    }
                    break;
                }
            }
            if (ged) {
#pragma omp atomic read
                stop = exactMatch;
            }
            // B-M6: read the clock every few samples only
            if (++until_clock_check >= hops_detail::clock_check_interval || stop) {
                until_clock_check = 0;
                now = Clock::now();
            }
            //Collect on the fly results (several snapshot times may have passed)
            while (runProps.current_iteration_step < steps &&
                   (stop || now > snapshot_times[runProps.current_iteration_step])) {
                runProps.estimation_snapshots[runProps.current_iteration_step] = accumulatedMean;
                runProps.iteration_snapshots[runProps.current_iteration_step] = OverallIterations;
                ++runProps.current_iteration_step;
            }
        }

#pragma omp critical
        {
            // the snapshot sums of all threads; divided by all their samples below (C5-15)
            for (size_t i = 0; i < steps; ++i) {
                snapShotEstimation[i] += runProps.estimation_snapshots[i];
                snapShotIterations[i] += runProps.iteration_snapshots[i];
            }
            for (const auto& [value, count] : runProps.histogram) {
                histogram[value] += count;
            }
            accumulatedApproximatedGED = std::min(accumulatedApproximatedGED, approximatedGED);
        }
    }
    for (size_t i = 0; i < steps; ++i) {
        snapShotEstimation[i] = snapShotIterations[i] == 0 ? 0 : snapShotEstimation[i] / (long double) snapShotIterations[i];
    }

    //measure hops time
    hopsEvaluation.hopsRuntime = std::chrono::duration_cast<std::chrono::microseconds>(Clock::now() - start);
    hopsEvaluation.hopsIterations = OverallIterations;
    hopsEvaluation.hopsZeroIterations = OverallZeroIterations;
    hopsEvaluation.snapshotIterations = snapShotIterations;

    //evaluate the estimation result of hops
    switch (runParameters.hops_type) {
        case HOPS_TYPE::ESTIMATION:
            if (runParameters.single_number){
                EvaluateResult(snapShotEstimation, accumulatedMean, accumulatedStd);
            }else {
                EvaluateResult(histogram, snapShotEstimation);
            }
            break;
        case HOPS_TYPE::GRAPH_EDIT_DISTANCE:
            EvaluateResult(static_cast<int>(std::min<UInt64>(accumulatedApproximatedGED, currentPattern->nodes() + currentPattern->edges())), HOPS_TYPE::GRAPH_EDIT_DISTANCE);
            break;
    }

}

/// single_number == true: sum and sum_of_squares of the (unscaled) samples
inline void Hops::EvaluateResult(std::vector<long double>& snapshots, const long double sum, const long double sum_of_squares) {
    auto start = std::chrono::high_resolution_clock::now();
    const long double startEstimation = (long double) this->possibleGraphImagesOfPatternRoot.size();
    const UInt64 samples = this->hopsEvaluation.hopsIterations;
    this->hopsEvaluation.hopsEstimation = samples == 0 ? 0 : sum * startEstimation / (long double) samples;
    this->hopsEvaluation.hopsStd = hops_detail::ScaledVariance(sum, sum_of_squares, samples, startEstimation);
    this->hopsEvaluation.snapshots = snapshots;
    for (long double & snapshot : this->hopsEvaluation.snapshots) {
        snapshot *= startEstimation;
    }
    this->hopsEvaluation.ComputeSnapshotErrors();

    //Evaluation Runtime
    this->hopsEvaluation.evaluationRuntime = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::high_resolution_clock::now() - start);

    //Print and Save the results
    if (this->runParameters.print){
        this->hopsEvaluation.print();
    }
    SaveIfRequested(HOPS_TYPE::ESTIMATION);
}

/// single_number == false: the distribution of the samples (log-space value -> count)
inline void Hops::EvaluateResult(const std::map<UInt64, UInt64>& histogram, std::vector<long double>& snapshots) {
    auto start = std::chrono::high_resolution_clock::now();
    const long double startEstimation = (long double) this->possibleGraphImagesOfPatternRoot.size();
    long double sum = 0;
    long double sum_of_squares = 0;
    UInt64 samples = 0;
    UInt64 zeros = 0;
    this->hopsEvaluation.estimationMap.clear();
    for (const auto& [value, count] : histogram) {
        //Recalculate estimation from log value
        long double estimation = 0;
        if (value != std::numeric_limits<UInt64>::max()) {
            estimation = std::exp((long double) value / (long double) this->logValueMultiplier);
        } else {
            zeros += count;
        }
        samples += count;
        sum += estimation * (long double) count;
        sum_of_squares += estimation * estimation * (long double) count;
        //Look at the different values of estimations
        this->hopsEvaluation.estimationMap[static_cast<size_t>(std::round(estimation) * startEstimation)] += count;
    }
    this->hopsEvaluation.hopsIterations = samples;
    // C5-18: counted once (it was set from the run and then incremented again here)
    this->hopsEvaluation.hopsZeroIterations = zeros;
    this->hopsEvaluation.hopsEstimation = samples == 0 ? 0 : sum * startEstimation / (long double) samples;
    this->hopsEvaluation.hopsStd = hops_detail::ScaledVariance(sum, sum_of_squares, samples, startEstimation);
    // C5-15: the snapshots were never assigned in this mode
    this->hopsEvaluation.snapshots = snapshots;
    for (long double & snapshot : this->hopsEvaluation.snapshots) {
        snapshot *= startEstimation;
    }
    this->hopsEvaluation.ComputeSnapshotErrors();
    //Evaluation Runtime
    this->hopsEvaluation.evaluationRuntime = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::high_resolution_clock::now() - start);
    //Print and Save the results
    if (this->runParameters.print){
        this->hopsEvaluation.print();
    }
    SaveIfRequested(HOPS_TYPE::ESTIMATION);
}

inline void Hops::EvaluateResult(int approximatedGED, HOPS_TYPE hopsType) {
    // C5-18: assigned before printing (it was only set inside if (print))
    this->hopsEvaluation.hopsEstimation = approximatedGED;
    //Print and Save the results
    if (this->runParameters.print){
        this->hopsEvaluation.print(hopsType);
    }
    SaveIfRequested(hopsType);
}

inline void Hops::InitEstimation(unsigned int& id, Hops::RunProps &runProps, const std::vector<NodeId>& PatternRootImages, bool random) {
    //Check if Id has reached integer limits, if so reset Id and all values for visited neighbors to 0
    if (id == std::numeric_limits<unsigned int>::max()){
        id = 0;
        for(NodeId& nodeId : runProps.savedNeighbors){
            nodeId = 0;
        }
    }
    ++id;
    if (random) {
        //Determine the initial _graph image of the pattern root node (PatternRootImages is not empty, see Run)
        NodeId rand = std::uniform_int_distribution<NodeId>(0, (NodeId) PatternRootImages.size() - 1)(runProps.gen);
        //Assign Initial Image
        runProps.currentRootNode = PatternRootImages[rand];
    }
    if (this->runParameters.hops_type == HOPS_TYPE::GRAPH_EDIT_DISTANCE) {
        // a GED sample may stop half way: mark the nodes it does not reach as not embedded (the edge check read
        // the images of an earlier sample)
        std::fill(runProps.treeGraphMap.begin(), runProps.treeGraphMap.end(), std::numeric_limits<INDEX>::max());
    }
    runProps.treeGraphMap[0] = runProps.currentRootNode;

    if (runProps.runType == RUN_TYPE::UNORDERED_SET) {
        runProps.graphImages.clear();
        runProps.graphImages.emplace(runProps.treeGraphMap[0]);
    }
    else if(runProps.runType == RUN_TYPE::VECTOR){
        runProps.savedNeighbors[runProps.treeGraphMap[0]] = id;
    }
}


inline bool Hops::UnlabeledEmbedding(unsigned int id, long double& accumulatedMean, long double& accumulatedDeviation, UInt64& zeroIterations, RunProps& runProps) {
    NodeId CurrentGraphImageId;
    unsigned int SourceSize, TargetSize, possibleNeighbors;
    UInt64 estimation = 0;
    bool rootNode = true;
    auto zero = [&]() {
        runProps.AddSample(std::numeric_limits<UInt64>::max());
        ++zeroIterations;
        return false;
    };
    // Iterate over all pairs of parent and child in the BFSOrder
    for (auto const & [parentNode, childrenNodes] : this->rootedPattern.BFSOrder) {
        CurrentGraphImageId = runProps.treeGraphMap[this->rootedPattern.GetBFSOrderIndexByNodeId(parentNode)];
        const Nodes& neighbors = this->currentGraph->get_neighbors(CurrentGraphImageId);
        SourceSize = static_cast<unsigned int>(childrenNodes.size());
        TargetSize = static_cast<unsigned int>(neighbors.size());
        if (rootNode) {
            if (SourceSize > TargetSize) {
                return zero();
            }
            rootNode = false;
        }
        else{
            // one neighbour of a non-root image is the image of its parent
            if (SourceSize >= TargetSize) {
                return zero();
            }
        }

        //Check if there is valid neighbor mapping
        if (!Hops::PickRandomNeighbors(id, SourceSize, TargetSize, CurrentGraphImageId, neighbors, possibleNeighbors,
                                       childrenNodes, runProps)) {
            return zero();
        }

        //Calculate the Value for estimation Combinations in Log-Space
        estimation += (this->preComputedLogValues[possibleNeighbors] - this->preComputedLogValues[possibleNeighbors - SourceSize]);

        if(!Hops::CheckValidGraphEmbedding(childrenNodes, runProps)){
            return zero();
        }
    }
    // the moments are accumulated in both modes (C5-15/C5-17: the vector mode had no snapshots and no variance)
    const long double val = std::exp((long double) estimation / (long double) this->logValueMultiplier);
    accumulatedMean += val;
    accumulatedDeviation += val*val;
    runProps.AddSample(estimation);
    return true;
}

inline bool Hops::UnlabeledGraphEditDistance(unsigned int id, unsigned int &currentEditDistance, Hops::RunProps &runProps) {
    NodeId CurrentGraphImageId;
    unsigned int SourceSize, TargetSize;
    auto Error = static_cast<unsigned int>(this->currentPattern->nodes() + this->currentPattern->edges());
    unsigned int embeddedNodes = 1;
    unsigned int embeddedEdges = 0;
    for (auto const & [parentNode, childrenNodes] : this->rootedPattern.BFSOrder) {
        CurrentGraphImageId = runProps.treeGraphMap[this->rootedPattern.GetBFSOrderIndexByNodeId(parentNode)];
        SourceSize = static_cast<unsigned int>(childrenNodes.size());
        TargetSize = static_cast<unsigned int>(this->currentGraph->degree(CurrentGraphImageId));

        //Check if there is valid neighbor mapping
        if (!Hops::FindEmbedding(id, SourceSize, TargetSize, CurrentGraphImageId, embeddedNodes, embeddedEdges,
                                 childrenNodes, runProps)) {
            Hops::CheckValidGraphEmbedding(childrenNodes, embeddedEdges, runProps);
            Error -= (embeddedNodes+embeddedEdges);
            currentEditDistance = std::min(currentEditDistance, Error);
            return false;
        }

        if(!Hops::CheckValidGraphEmbedding(childrenNodes, embeddedEdges, runProps)){
            Error -= (embeddedNodes+embeddedEdges);
            currentEditDistance = std::min(currentEditDistance, Error);
            return false;
        }
    }
    currentEditDistance = 0;
    return true;
}


inline bool Hops::LabeledEmbeddings(unsigned int id, long double& accumulatedMean, long double& accumulatedDeviation, UInt64& zeroIterations, RunProps& runProps) {
    NodeId PatternParentNode, GraphImageOfPatternParentNode;
    unsigned int PossibleNeighborsSize, SourceSize, TargetSize;
    UInt64 estimation = 0;
    auto zero = [&]() {
        runProps.AddSample(std::numeric_limits<UInt64>::max());
        ++zeroIterations;
        return false;
    };
    //Iterate over all nodes in the pattern _graph
    for (size_t i = 0; i < this->rootedPattern.BFSOrder.size(); ++i) {
        PatternParentNode = this->rootedPattern.BFSOrder[i].first;
        GraphImageOfPatternParentNode = runProps.treeGraphMap[this->rootedPattern.GetBFSOrderIndexByNodeId(PatternParentNode)];
        const Nodes & neighbors = this->currentGraph->get_neighbors(GraphImageOfPatternParentNode);
        if (!LabeledDegreesFit(PatternParentNode, GraphImageOfPatternParentNode)) {
            return zero();
        }
        for (const LabelGroup& group : this->labelGroups[i]) {
            SourceSize = static_cast<unsigned int>(group.nodes.size());
            TargetSize = group.inGraph ? static_cast<unsigned int>(GraphLabeledDegree(GraphImageOfPatternParentNode, group.graphLabel)) : 0;
            if (SourceSize > TargetSize) {
                return zero();
            }

            //Do the embedding
            if(!PickRandomNeighbors(id, SourceSize, TargetSize,
                                    GraphImageOfPatternParentNode, neighbors,
                                    PossibleNeighborsSize, group.nodes, runProps,
                                    group.graphLabel)){
                return zero();
            }

            //Calculate the Value for estimation Combinations in Log-Space
            estimation += (this->preComputedLogValues[PossibleNeighborsSize] - this->preComputedLogValues[PossibleNeighborsSize - SourceSize]);
        }

        //Check if all _graph edges are valid
        if(!Hops::CheckValidGraphEmbedding(this->rootedPattern.BFSOrder[i].second, runProps)){
            return zero();
        }
    }
    const long double val = std::exp((long double) estimation / (long double) this->logValueMultiplier);
    accumulatedMean += val;
    accumulatedDeviation += val*val;
    runProps.AddSample(estimation);
    return true;
}


inline bool Hops::LabeledGraphEditDistance(unsigned int id, unsigned int &currentEditDistance, Hops::RunProps &runProps) {
    NodeId PatternParentNode, GraphImageOfPatternParentNode;
    unsigned int SourceSize, TargetSize;
    auto Error = static_cast<unsigned int>(this->currentPattern->nodes() + this->currentPattern->edges());
    unsigned int embeddedNodes = 1;
    unsigned int embeddedEdges = 0;
    //Iterate over all nodes in the pattern _graph
    for (size_t i = 0; i < this->rootedPattern.BFSOrder.size(); ++i) {
        PatternParentNode = this->rootedPattern.BFSOrder[i].first;
        GraphImageOfPatternParentNode = runProps.treeGraphMap[this->rootedPattern.GetBFSOrderIndexByNodeId(PatternParentNode)];
        for (const LabelGroup& group : this->labelGroups[i]) {
            SourceSize = static_cast<unsigned int>(group.nodes.size());
            TargetSize = group.inGraph ? static_cast<unsigned int>(GraphLabeledDegree(GraphImageOfPatternParentNode, group.graphLabel)) : 0;
            //Do the embedding
            //Check if there is valid neighbor mapping
            if (!Hops::FindEmbedding(id, SourceSize, TargetSize, GraphImageOfPatternParentNode, embeddedNodes,
                                     embeddedEdges, group.nodes, runProps, group.graphLabel)) {
                Hops::CheckValidGraphEmbedding(group.nodes, embeddedEdges, runProps);
                Error -= (embeddedNodes + embeddedEdges);
                currentEditDistance = std::min(currentEditDistance, Error);
                return false;
            }
        }

        //Check if all _graph edges are valid
        if(!Hops::CheckValidGraphEmbedding(this->rootedPattern.BFSOrder[i].second, embeddedEdges, runProps)){
            Error -= (embeddedNodes + embeddedEdges);
            currentEditDistance = std::min(currentEditDistance, Error);
            return false;
        }
    }
    currentEditDistance = 0;
    return true;
}


inline bool Hops::PickRandomNeighbors(unsigned int id, unsigned int sourceSize, unsigned int targetSize, NodeId currentNodeId, const Nodes& currentNodeNeighbors, unsigned int& possibleNeighbors, const  Nodes &orderNodes, RunProps& runProps, Label label) const {
    possibleNeighbors = 0;
    unsigned int rand_number, Successes = 0;
    NodeId graphImageNode;
    long int allowedFailures = static_cast<long int>(targetSize) - static_cast<long int>(sourceSize);
    unsigned int maxBound = targetSize - 1;
    for (unsigned int i = 0; i < targetSize; ++i) {
        if (Successes < sourceSize) {
            rand_number = std::uniform_int_distribution<unsigned int>(Successes, maxBound)(runProps.gen);
            if (runProps.labelType != LABEL_TYPE::UNLABELED) {
                graphImageNode = this->currentGraph->neighbor(currentNodeId, runProps.randomNeighbors[rand_number], label);
            }
            else{
                graphImageNode = currentNodeNeighbors[runProps.randomNeighbors[rand_number]];
            }
            if (runProps.VisitNeighbor(id, graphImageNode)) {
                //Random neighbor is not mapped yet
                runProps.swapNeighbors(rand_number, Successes);
                NodeId patternVertex = this->rootedPattern.GetBFSOrderIndexByNodeId(orderNodes[Successes]);
                if (this->currentPattern->degree(orderNodes[Successes]) > this->currentGraph->degree(graphImageNode)){
                    //Swap back vector for random neighbor assignment
                    runProps.swapBackNeighbors();
                    return false;
                }
                else{
                    //Map patternVertex to graphImageNode
                    runProps.treeGraphMap[patternVertex] = graphImageNode;
                    ++Successes, ++possibleNeighbors;
                }
            } else {
                //Random neighbor is already mapped
                --allowedFailures;
                if (allowedFailures < 0) {
                    //Swap back vector for random neighbor assignment
                    runProps.swapBackNeighbors();
                    return false;
                }
                runProps.swapNeighbors(rand_number, maxBound);
                --maxBound;
            }
        }
        else {
            break;
        }
    }
    //Check if remaining neighbors could have been possible neighbors
    for (unsigned int i = Successes; i <= maxBound; ++i) {
        if (runProps.labelType != LABEL_TYPE::UNLABELED) {
            graphImageNode = this->currentGraph->neighbor(currentNodeId, runProps.randomNeighbors[i],
                                                          label);
        }
        else{
            graphImageNode = this->currentGraph->neighbor(currentNodeId, runProps.randomNeighbors[i]);
        }
        if(!runProps.IsNeighborVisited(id, graphImageNode)){
            ++possibleNeighbors;
        }
    }
    //Swap back vector for random neighbor assignment
    runProps.swapBackNeighbors();
    return Successes == sourceSize;
}

inline bool Hops::FindEmbedding(unsigned int id, unsigned int sourceSize, unsigned int targetSize, NodeId currentNodeId, unsigned int &numberOfEmbeddedNodes, unsigned int &numberOfEmbeddedEdges, const Nodes &orderNodes, Hops::RunProps &runProps,
                         Label label) const {
    unsigned int Successes = 0;
    unsigned int rand_number;
    NodeId NeighborNodeId;
    unsigned int maxBound = targetSize - 1;
    for (unsigned int i = 0; i < targetSize; ++i) {
        if (Successes < sourceSize) {
            rand_number = std::uniform_int_distribution<unsigned int>(Successes, maxBound)(runProps.gen);
            if (runProps.labelType != LABEL_TYPE::UNLABELED) {
                NeighborNodeId = this->currentGraph->neighbor(currentNodeId, runProps.randomNeighbors[rand_number],
                                                              label);
            }
            else{
                NeighborNodeId = this->currentGraph->neighbor(currentNodeId, runProps.randomNeighbors[rand_number]);
            }
            if (runProps.VisitNeighbor(id, NeighborNodeId)) {
                //Random neighbor is not mapped yet
                runProps.swapNeighbors(rand_number, Successes);
                runProps.treeGraphMap[this->rootedPattern.GetBFSOrderIndexByNodeId(orderNodes[Successes])] = NeighborNodeId;
                ++Successes, ++numberOfEmbeddedNodes, ++numberOfEmbeddedEdges;
            } else {
                //Random neighbor is already mapped
                runProps.swapNeighbors(rand_number, maxBound);
                --maxBound;
            }
        }
        else{
            break;
        }
    }
    //Swap back vector for random neighbor assignment
    runProps.swapBackNeighbors();
    return Successes == sourceSize;
}


inline bool Hops::CheckValidGraphEmbedding(const Nodes &nodes, const RunProps& runProps) const {
    NodeId sourceId, targetId;
    //Check if all _graph edges are valid
    if (!this->currentPatternIsTree) {
        for (NodeId nodeId: nodes) {
            for (auto &[source, target]: this->nonTreeEdges[this->rootedPattern.GetBFSOrderIndexByNodeId(nodeId)]) {
                sourceId = runProps.treeGraphMap[source];
                targetId = runProps.treeGraphMap[target];

                const Nodes &sourceNeighbors = this->currentGraph->get_neighbors(sourceId);
                const Nodes &targetNeighbors = this->currentGraph->get_neighbors(targetId);

                // a linear search on the shorter list: binary_search needs sorted adjacency rows, which the core
                // does not guarantee yet (K7, P-26)
                if (sourceNeighbors.size() <= targetNeighbors.size()) {
                    if (std::find(sourceNeighbors.begin(), sourceNeighbors.end(), targetId) == sourceNeighbors.end()) {
                        return false;
                    }
                } else {
                    if (std::find(targetNeighbors.begin(), targetNeighbors.end(), sourceId) == targetNeighbors.end()) {
                        return false;
                    }
                }
            }
        }
    }
    return true;
}

inline bool Hops::CheckValidGraphEmbedding(const Nodes &nodes, unsigned int &embeddedEdges, const Hops::RunProps &runProps) const {
    NodeId sourceId, targetId;
    //Check if all _graph edges are valid
    if (!this->currentPatternIsTree)
    {
        int EdgeError = 0;
        for (NodeId nodeId : nodes)
        {
            for (auto & [source, target] : this->nonTreeEdges[this->rootedPattern.GetBFSOrderIndexByNodeId(nodeId)]) {
                sourceId = runProps.treeGraphMap[source];
                targetId = runProps.treeGraphMap[target];
                // a node of the edge may not be embedded (GED); then the edge is missing
                if (sourceId == std::numeric_limits<INDEX>::max() || targetId == std::numeric_limits<INDEX>::max()) {
                    ++EdgeError;
                    continue;
                }
                const Nodes& sourceNeighbors = this->currentGraph->get_neighbors(sourceId);
                const Nodes& targetNeighbors = this->currentGraph->get_neighbors(targetId);
                // linear search, see above (this used binary_search on rows that need not be sorted)
                const bool present = sourceNeighbors.size() <= targetNeighbors.size()
                    ? std::find(sourceNeighbors.begin(), sourceNeighbors.end(), targetId) != sourceNeighbors.end()
                    : std::find(targetNeighbors.begin(), targetNeighbors.end(), sourceId) != targetNeighbors.end();
                if (present) {
                    ++embeddedEdges;
                } else {
                    ++EdgeError;
                }
            }
        }
        return EdgeError == 0;
    }
    return true;
}

inline void Hops::Automorphisms(size_t graphId,RunParameters rParameters) {
    // C5-16: no local copy (hopsEvaluation kept a pointer to it); the pattern is the graph itself
    this->Run(graphId, this->graphs[graphId], std::move(rParameters));
}


inline bool Hops::RunProps::IsNeighborVisited(unsigned int Id, NodeId neighborNodeId) {
    if (runType == RUN_TYPE::VECTOR){
        return this->savedNeighbors[neighborNodeId] == Id;
    }
    else{
        return this->graphImages.find(neighborNodeId) != this->graphImages.end();
    }
}

inline bool Hops::RunProps::VisitNeighbor(unsigned int Id, NodeId neighborNodeId) {
    if (runType == RUN_TYPE::VECTOR){
        if(this->savedNeighbors[neighborNodeId] != Id){
            this->savedNeighbors[neighborNodeId] = Id;
            return true;
        }
        return false;
    }
    else{
        if(this->graphImages.find(neighborNodeId) == this->graphImages.end()){
            this->graphImages.emplace(neighborNodeId);
            return true;
        }
        return false;
    }
}

inline void Hops::RunProps::swapNeighbors(unsigned int idx_a, unsigned int idx_b) {
    std::swap(randomNeighbors[idx_a], randomNeighbors[idx_b]);
    randomNeighborsSwapPairs[swapCount].first=idx_a;
    randomNeighborsSwapPairs[swapCount].second=idx_b;
    ++swapCount;
}

inline void Hops::RunProps::swapBackNeighbors() {
    for (unsigned int i = swapCount; i > 0; --i) {
        const auto& [n,m] = randomNeighborsSwapPairs[i-1];
        std::swap(randomNeighbors[n], randomNeighbors[m]);
    }
    swapCount = 0;
}


#endif //HOPS_HOPS_H
