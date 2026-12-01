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
#include <cstdint>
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
#include "HopsPlan.h"
#include "HopsRootDistribution.h"
#include "HopsReweighting.h"
#include "HopsDiagnostics.h"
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

    /// Stream tags of SeedStream, so that FastRun (per root image) and RandomRun (per thread) never share a stream
    inline constexpr std::uint32_t fast_run_stream = 0x46;
    inline constexpr std::uint32_t random_run_stream = 0x52;
    /// stream tag of the chunks of the fixed-count i.i.d. scheme (IidRun): chunk j uses (seed, j, iid_run_stream)
    inline constexpr std::uint32_t iid_run_stream = 0x49;

    /// true if some sorted adjacency row contains an entry twice (multi-edge); the free-neighbour count of
    /// PickRandomNeighbors then also discounts the duplicates of the drawn neighbours, like the scan it replaces
    inline bool HasMultiEdges(const GraphStruct& graph) {
        for (NodeId v = 0; v < graph.nodes(); ++v) {
            const Nodes& row = graph.get_neighbors(v);
            if (std::adjacent_find(row.begin(), row.end()) != row.end()) {
                return true;
            }
        }
        return false;
    }

    /// Seeds gen with the stream of (seed, index, tag), index being the root image (FastRun) or the thread (RandomRun).
    /// ChoPS-L2: gen.seed(seed + index) gave (seed s + 1, index v) the same stream as (seed s, index v + 1), so runs
    /// with consecutive seeds reused each other's streams (RandomRun: P - 1 of P threads verbatim) and their estimates
    /// were correlated. A seed_seq over all words of (seed, index, tag) gives unrelated streams. This changes the numbers
    /// produced for a given seed; FastRun results still do not depend on the thread count or the schedule.
    inline void SeedStream(std::mt19937_64& gen, int seed, UInt64 index, std::uint32_t tag) {
        std::seed_seq sequence{static_cast<std::uint32_t>(seed), static_cast<std::uint32_t>(index),
                               static_cast<std::uint32_t>(index >> 32), tag};
        gen.seed(sequence);
    }

    /// ChoPS-L1: a user spanning tree must be an out-arborescence (one node of in-degree 0, the root, and in-degree 1
    /// everywhere else): the root is the node of in-degree 0 and the BFS follows the arcs, so a mis-oriented tree gave
    /// a wrong estimate (or an unreachable node) without any error.
    inline bool IsOutArborescence(const DGraphStruct& tree) {
        std::vector<INDEX> in_degree(tree.nodes(), 0);
        for (NodeId u = 0; u < tree.nodes(); ++u) {
            for (const NodeId v : tree.get_neighbors(u)) {
                ++in_degree[v];
            }
        }
        return std::count(in_degree.begin(), in_degree.end(), 0) == 1 &&
               std::all_of(in_degree.begin(), in_degree.end(), [](const INDEX d) { return d <= 1; });
    }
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
    /// the spanning tree (plan, directed away from the root) and the root candidates R of the last run
    const DGraphStruct& GetSpanningTree() const { return spanningTree; }
    const Nodes& GetRootCandidates() const { return possibleGraphImagesOfPatternRoot; }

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
    /// label: the raw label of the neighbours to pick (core label API), only used in labelled runs
    /// placedBefore: number of pattern vertices mapped before this block (a prefix of the BFS order); the free
    /// neighbours are counted from their images (prop:cost), not by scanning the row
    bool PickRandomNeighbors(unsigned int id, unsigned int sourceSize, unsigned int targetSize, NodeId currentNodeId, const Nodes& currentNodeNeighbors, unsigned int& possibleNeighbors, const Nodes &orderNodes, RunProps& runProps, INDEX placedBefore, Label label = 0) const;
    bool FindEmbedding(unsigned int id, unsigned int sourceSize, unsigned int targetSize, NodeId currentNodeId, unsigned int& numberOfEmbeddedNodes, unsigned int &numberOfEmbeddedEdges, const Nodes &orderNodes, RunProps& runProps, Label label = 0) const;
    bool CheckValidGraphEmbedding(const Nodes& nodes, const RunProps& runProps) const;
    bool CheckValidGraphEmbedding(const Nodes& nodes, unsigned int& embeddedEdges, const RunProps& runProps) const;
    NodeId getRootNodeByCondition(ROOT_NODE_CONDITION condition, std::mt19937_64& gen);
    void EvaluateResult(const std::map<UInt64, UInt64>& histogram, std::vector<long double>& snapshots);
    void EvaluateResult(std::vector<long double>& snapshots, long double sum, long double sum_of_squares);
    void EvaluateResult(int approximatedGED, HOPS_TYPE hopsType = HOPS_TYPE::ESTIMATION);
    void SaveIfRequested(HOPS_TYPE hopsType);

    // ---- ChoPS extensions (plans, root distributions, re-weighting, plan ranking, diagnostics) ----
    /// builds the root sampler, the re-weighting and the candidate plans of the run (after PatternPreprocessing)
    void SetupExtensions(LABEL_TYPE labelType);
    /// the log-space weight of the root block(s) for root image v (the first factor of the sample, in the units of
    /// preComputedLogValues), used for the DEGREE root distribution so that stars rooted at their centre are exact
    UInt64 RootBlockLogValue(NodeId v, LABEL_TYPE labelType) const;
    /// per accepted sample (val: the sample before the factor |R|): tail, re-weighting, plan ranking
    void OnAccepted(long double val, RunProps& runProps) const;
    /// adds the per-thread extension statistics to the run totals (inside a critical section)
    void MergeExtensions(const RunProps& runProps);
    /// fills the extension fields of hopsEvaluation (diagnostics, re-weighted estimate, plan ranking)
    void FinishExtensions(long double sum, long double sumOfSquares);
    /// fixed number of i.i.d. iterations in chunks with their own streams (RunParameters::iid_iterations)
    void IidRun(RunProps& runProps, unsigned int Id);
    /// the vertices of the current pattern -> their images in the current sample
    void CurrentEmbedding(const RunProps& runProps, NodeId* phi) const;

    struct ExtensionTotals {
        long double plainStratifiedWithin = 0; ///< sum over roots of the within-root variances (unscaled), FastRun
        UInt64 perStratum = 0;                 ///< iterations per root (FastRun), 0 otherwise
        long double rbSum = 0, rbSumOfSquares = 0, rbStratifiedWithin = 0;
        UInt64 rbNonZero = 0;
        hops_diagnostics::TailTracker tail;
        hops_reweighting::PlanRanking::Accumulator ranking;
    };
    ExtensionTotals extensionTotals;
    /// any per-sample hook is active (tail tracking, re-weighting or plan ranking)
    bool extensionsActive = false;
    /// the root image is drawn from rootSampler and the sample carries 1/(q(v) |R|)
    bool nonUniformRoot = false;
    bool currentGraphHasMultiEdges = false;
    hops_plan::Plan runPlan;
    hops_root::RootSampler rootSampler;
    hops_reweighting::Reweighting reweighting;
    std::vector<hops_plan::Plan> candidatePlans;
    std::vector<hops_root::RootSampler> candidateRootSamplers;
    hops_reweighting::PlanRanking planRanking;

    // P-12: labelled queries use the core label API with RAW labels (degree(n, label), neighbor(n, i, label),
    // isBigger(graph, graphNode, patternNode)); labels a graph does not have give degree 0.

    GraphData<GraphStruct> graphs;
    GraphStruct* currentGraph = nullptr;
    GraphStruct* currentPattern = nullptr;

    //If CurrentPattern is not a tree this vector contains all edges not in the spanning tree, indexed by the larger BFS index
    std::vector<EDGES> nonTreeEdges;
    DGraphStruct spanningTree;
    INDEX spanningTreeRootNode = std::numeric_limits<INDEX>::max();
    RootedPattern rootedPattern;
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

        // ChoPS extensions (per thread; empty unless an extension is active)
        /// 1 / (q(v) |R|) for the current root image v (non-uniform root distributions)
        long double rootFactor = 1;
        std::vector<NodeId> phi;
        hops_plan::ImageAdjacency image;
        long double rbSum = 0, rbSumOfSquares = 0, rbNodeSum = 0, rbNodeSumOfSquares = 0, rbStratifiedWithin = 0;
        UInt64 rbNonZero = 0;
        hops_diagnostics::TailTracker tail;
        hops_reweighting::PlanRanking::Accumulator ranking;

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
    //A plan type other than DEFAULT builds the spanning tree (ChoPS extensions, HopsPlan.h)
    else if (this->runParameters.plan != PLAN_TYPE::DEFAULT) {
        this->spanningTree = hops_plan::BuildPlanTree(*this->currentPattern, this->runParameters.plan,
                                                      this->spanningTreeRootNode, this->runParameters.plan_seed);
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

    // the lazily built label indices are built here, before any parallel region
    this->currentGraph->BuildLabelIndex();
    this->currentPattern->BuildLabelIndex();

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
                if (!this->currentPattern->isBigger(*this->currentGraph, i, PatternRootNode)) {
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
    if (parameters.iid_iterations > 0) {
        // ChoPS extensions: fixed-count i.i.d. scheme
        if (!parameters.runtime.empty()) {
            throw std::invalid_argument("Hops::Run: iid_iterations and runtime cannot be combined");
        }
        if (parameters.iid_chunk_size == 0) {
            throw std::invalid_argument("Hops::Run: iid_chunk_size must be positive");
        }
        if (parameters.hops_type != HOPS_TYPE::ESTIMATION) {
            throw std::invalid_argument("Hops::Run: iid_iterations is only available for ESTIMATION");
        }
    } else if (parameters.runtime.empty()) {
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
    if (parameters.spanningTree.nodes() > 0 && !hops_detail::IsOutArborescence(parameters.spanningTree)) {
        throw std::invalid_argument("Hops::Run: spanningTree must be directed away from its root (one node of in-degree 0, all others in-degree 1)");
    }
    // ChoPS extensions
    if (parameters.root_distribution != ROOT_DISTRIBUTION::UNIFORM) {
        if (parameters.runtime.empty() && parameters.iid_iterations == 0) {
            throw std::invalid_argument("Hops::Run: a non-uniform root distribution needs an i.i.d. scheme (runtime or iid_iterations); FastRun stratifies over the roots");
        }
        if (!parameters.single_number || parameters.hops_type != HOPS_TYPE::ESTIMATION) {
            throw std::invalid_argument("Hops::Run: a non-uniform root distribution needs single_number and ESTIMATION");
        }
    }
    if ((parameters.reweighting != REWEIGHTING::NONE || !parameters.candidate_plans.empty()) && parameters.hops_type != HOPS_TYPE::ESTIMATION) {
        throw std::invalid_argument("Hops::Run: re-weighting and plan ranking are only available for ESTIMATION");
    }
    if (parameters.reweighting_group_cap == 0) {
        throw std::invalid_argument("Hops::Run: reweighting_group_cap must be positive");
    }
    for (const DGraphStruct& tree : parameters.candidate_plans) {
        const std::string error = hops_plan::ValidatePlanTree(pattern, tree);
        if (!error.empty()) {
            throw std::invalid_argument("Hops::Run: invalid candidate plan: " + error);
        }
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
        this->currentGraphHasMultiEdges = hops_detail::HasMultiEdges(*this->currentGraph);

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

    const size_t steps = this->runParameters.iid_iterations > 0 ? 1 :
                         this->runParameters.runtime.empty() ? this->runParameters.iteration_per_node.size() : this->runParameters.runtime.size();
    snapShotEstimation.assign(steps, 0);
    // ChoPS extensions (root sampler, re-weighting, candidate plans); nothing is built with the defaults
    this->SetupExtensions(labelType);

    // C5-12: no graph node can be the image of the pattern root (degree or label): nothing to sample
    if (this->possibleGraphImagesOfPatternRoot.empty()) {
        FinishEmptyRun(snapShotEstimation);
        return;
    }

    //Set the run properties
    RunProps runProps = RunProps(this->currentGraph, this->currentPattern, this->currentGraphMaxDegree, labelType, this->runParameters.run_type, this->runParameters.seed, !this->runParameters.single_number);
    if (this->extensionsActive) {
        runProps.phi.assign(this->currentPattern->nodes(), 0);
        runProps.tail = hops_diagnostics::TailTracker(this->extensionTotals.tail.capacity);
        runProps.ranking.Resize(this->planRanking.Size());
    }

    //set run id, this will be used to determine the visited nodes by comparing ids
    unsigned int Id = 0;

    if (this->runParameters.iid_iterations > 0) {
        IidRun(runProps, Id);
    }
    else if(!this->runParameters.runtime.empty())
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
    // ChoPS-L5: the samples each snapshot really used (fewer than iteration_per_node x |roots| after a GED early stop)
    std::vector<UInt64> snapShotIterations(steps, 0);
    // ChoPS-L4: the number of threads that really ran (the requested number was reported)
    int teamSize = 1;
    // sum over the roots of the unbiased within-root variances of the (unscaled) samples: the stratified variance
    long double plainStratifiedWithin = 0;
    ////run the estimation in parallel mode
#pragma omp parallel default(none) firstprivate(runProps, approximatedGED, nodeMean, nodeStd, Id) shared(histogram, snapShotEstimation, snapShotIterations, teamSize, accumulatedApproximatedGED, possibleGraphImagesOfPatternRoot, exactMatch, steps, rootImages) reduction(+: accumulatedMean, accumulatedStd, OverallIterations, OverallZeroIterations, plainStratifiedWithin)
    {
        runProps.runAlgorithm = true;
        runProps.estimation_snapshots.assign(steps, 0);
        runProps.iteration_snapshots.assign(steps, 0);
        if (hops_detail::thread_num() == 0) {
            teamSize = hops_detail::num_threads();
        }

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
            if (extensionsActive) {
                runProps.rbNodeSum = 0;
                runProps.rbNodeSumOfSquares = 0;
            }
            //set the _seed for this node (ChoPS-L2: an independent stream per (seed, node), see SeedStream)
            hops_detail::SeedStream(runProps.gen, runProps.seed, currentNode, hops_detail::fast_run_stream);
            const UInt64 iterationsBefore = OverallIterations;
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
            const UInt64 rootIterations = OverallIterations - iterationsBefore;
            plainStratifiedWithin += hops_diagnostics::WithinVariance(nodeMean, nodeStd, rootIterations);
            if (extensionsActive) {
                runProps.rbStratifiedWithin += hops_diagnostics::WithinVariance(runProps.rbNodeSum / rootImages,
                                                                                runProps.rbNodeSumOfSquares / (rootImages * rootImages), rootIterations);
            }
            for (size_t i = 0; i < steps; ++i) {
                runProps.iteration_snapshots[i] += std::min<UInt64>(rootIterations, static_cast<UInt64>(runParameters.iteration_per_node[i]));
            }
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
                snapShotIterations[i] += runProps.iteration_snapshots[i];
            }
            for (const auto& [value, count] : runProps.histogram) {
                histogram[value] += count;
            }
            // C5-13: always merged (it was skipped for the default single_number/snapshot_time, giving -1)
            accumulatedApproximatedGED = std::min(accumulatedApproximatedGED, approximatedGED);
            MergeExtensions(runProps);
        }
    }
    this->extensionTotals.plainStratifiedWithin = plainStratifiedWithin;
    this->extensionTotals.perStratum = static_cast<UInt64>(runParameters.iteration_per_node.back());

    //measure hops time
    hopsEvaluation.hopsRuntime = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::high_resolution_clock::now() - start);
    hopsEvaluation.hopsIterations = OverallIterations;
    hopsEvaluation.hopsZeroIterations = OverallZeroIterations;
    // equals iteration_per_node[i] x |roots| unless a GED run stopped early (ChoPS-L5)
    hopsEvaluation.snapshotIterations = snapShotIterations;
    hopsEvaluation.threads = teamSize;
    hopsEvaluation.parameters.thread_num = teamSize;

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
    // ChoPS-L4: the number of threads that really ran (the requested number was reported)
    int teamSize = 1;

    ////run the estimation in parallel mode
#pragma omp parallel default(none) firstprivate(runProps, approximatedGED, Id) shared(snapshot_times, histogram, snapShotEstimation, snapShotIterations, teamSize, accumulatedApproximatedGED, possibleGraphImagesOfPatternRoot, exactMatch, steps, ged) reduction(+: accumulatedMean, accumulatedStd, OverallIterations, OverallZeroIterations)
    {
        runProps.runAlgorithm = true;
        runProps.estimation_snapshots.assign(steps, 0);
        runProps.iteration_snapshots.assign(steps, 0);
        runProps.current_iteration_step = 0;
        if (hops_detail::thread_num() == 0) {
            teamSize = hops_detail::num_threads();
        }
        // ChoPS-L2: an independent stream per (seed, thread), see SeedStream
        hops_detail::SeedStream(runProps.gen, runProps.seed, static_cast<UInt64>(hops_detail::thread_num()), hops_detail::random_run_stream);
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
            MergeExtensions(runProps);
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
    hopsEvaluation.threads = teamSize;
    hopsEvaluation.parameters.thread_num = teamSize;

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
    FinishExtensions(sum, sum_of_squares);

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
        //Look at the different values of estimations (ChoPS-L3: values >= 2^64 are collected under SIZE_MAX; the cast
        //of such a value to size_t was undefined behaviour)
        const long double key = std::round(estimation) * startEstimation;
        const long double max_key = (long double) std::numeric_limits<size_t>::max();
        this->hopsEvaluation.estimationMap[key >= max_key ? std::numeric_limits<size_t>::max() : static_cast<size_t>(key)] += count;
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
    FinishExtensions(sum, sum_of_squares);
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
    if (random && this->nonUniformRoot) {
        // ChoPS extensions: root image from q, the sample carries 1/(q(v) |R|) (|R| is applied to the mean)
        runProps.currentRootNode = this->rootSampler.Draw(runProps.gen);
        runProps.rootFactor = this->rootSampler.InverseProbability(runProps.currentRootNode) / (long double) PatternRootImages.size();
    }
    else if (random) {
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
                                       childrenNodes, runProps, this->rootedPattern.BFSOrderIndex[childrenNodes.front()])) {
            return zero();
        }

        //Calculate the Value for estimation Combinations in Log-Space
        estimation += (this->preComputedLogValues[possibleNeighbors] - this->preComputedLogValues[possibleNeighbors - SourceSize]);

        if(!Hops::CheckValidGraphEmbedding(childrenNodes, runProps)){
            return zero();
        }
    }
    // the moments are accumulated in both modes (C5-15/C5-17: the vector mode had no snapshots and no variance)
    long double val = std::exp((long double) estimation / (long double) this->logValueMultiplier);
    if (this->nonUniformRoot) {
        val *= runProps.rootFactor;
    }
    accumulatedMean += val;
    accumulatedDeviation += val*val;
    runProps.AddSample(estimation);
    if (this->extensionsActive) {
        OnAccepted(val, runProps);
    }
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
        if (this->currentPattern->isBigger(*this->currentGraph, GraphImageOfPatternParentNode, PatternParentNode)) {
            return zero();
        }
        for (const auto& [CurrentLabel, currentNodes] : this->rootedPattern.BFSOrderLabelMap[i]) {
            SourceSize = static_cast<unsigned int>(currentNodes.size());
            TargetSize = static_cast<unsigned int>(this->currentGraph->degree(GraphImageOfPatternParentNode, CurrentLabel));
            if (SourceSize > TargetSize) {
                return zero();
            }

            //Do the embedding
            if(!PickRandomNeighbors(id, SourceSize, TargetSize,
                                    GraphImageOfPatternParentNode, neighbors,
                                    PossibleNeighborsSize, currentNodes, runProps,
                                    this->rootedPattern.BFSOrderIndex[this->rootedPattern.BFSOrder[i].second.front()],
                                    CurrentLabel)){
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
    long double val = std::exp((long double) estimation / (long double) this->logValueMultiplier);
    if (this->nonUniformRoot) {
        val *= runProps.rootFactor;
    }
    accumulatedMean += val;
    accumulatedDeviation += val*val;
    runProps.AddSample(estimation);
    if (this->extensionsActive) {
        OnAccepted(val, runProps);
    }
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
        for (const auto& [CurrentLabel, currentNodes] : this->rootedPattern.BFSOrderLabelMap[i]) {
            SourceSize = static_cast<unsigned int>(currentNodes.size());
            TargetSize = static_cast<unsigned int>(this->currentGraph->degree(GraphImageOfPatternParentNode, CurrentLabel));
            //Do the embedding
            //Check if there is valid neighbor mapping
            if (!Hops::FindEmbedding(id, SourceSize, TargetSize, GraphImageOfPatternParentNode, embeddedNodes,
                                     embeddedEdges, currentNodes, runProps, CurrentLabel)) {
                Hops::CheckValidGraphEmbedding(currentNodes, embeddedEdges, runProps);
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


inline bool Hops::PickRandomNeighbors(unsigned int id, unsigned int sourceSize, unsigned int targetSize, NodeId currentNodeId, const Nodes& currentNodeNeighbors, unsigned int& possibleNeighbors, const  Nodes &orderNodes, RunProps& runProps, INDEX placedBefore, Label label) const {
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
    // The number of free neighbours (ChoPS prop:cost). The old code scanned the remaining positions of the row
    // (Theta(degree) per block). Now: if only a few positions remain (at most 4 per vertex placed before the block,
    // plus 8), they are still scanned; otherwise a = targetSize minus the row entries used before this block, i.e.
    // the images of the placedBefore vertices mapped before it (labelled: those with the label of the block), each
    // found by a binary search in the sorted row of the current image: at most k - 1 searches, O(k log Delta).
    // Both give the same value and use no random numbers, so the samples are unchanged. With multi-edges the scan
    // also skipped the second copy of a neighbour drawn in this block; so does the count.
    const unsigned int remaining = maxBound + 1 - Successes;
    if (remaining <= 4 * placedBefore + 8) {
        for (unsigned int i = Successes; i <= maxBound; ++i) {
            if (runProps.labelType != LABEL_TYPE::UNLABELED) {
                graphImageNode = this->currentGraph->neighbor(currentNodeId, runProps.randomNeighbors[i], label);
            }
            else{
                graphImageNode = currentNodeNeighbors[runProps.randomNeighbors[i]];
            }
            if(!runProps.IsNeighborVisited(id, graphImageNode)){
                ++possibleNeighbors;
            }
        }
    } else {
        const bool labelled = runProps.labelType != LABEL_TYPE::UNLABELED;
        unsigned int used = 0;
        for (INDEX j = 0; j < placedBefore; ++j) {
            const NodeId image = runProps.treeGraphMap[j];
            if (labelled && this->currentGraph->label(image) != label) {
                continue;
            }
            used += static_cast<unsigned int>(hops_plan::RowCount(currentNodeNeighbors, image));
        }
        if (this->currentGraphHasMultiEdges) {
            for (unsigned int i = 0; i < Successes; ++i) {
                used += static_cast<unsigned int>(hops_plan::RowCount(currentNodeNeighbors, runProps.treeGraphMap[this->rootedPattern.GetBFSOrderIndexByNodeId(orderNodes[i])])) - 1;
            }
        }
        possibleNeighbors = targetSize - used;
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

                // C5-19: binary search on the shorter row (the core keeps every adjacency row sorted, K7)
                const bool present = sourceNeighbors.size() <= targetNeighbors.size()
                    ? std::binary_search(sourceNeighbors.begin(), sourceNeighbors.end(), targetId)
                    : std::binary_search(targetNeighbors.begin(), targetNeighbors.end(), sourceId);
                if (!present) {
                    return false;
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
                // binary search on the shorter (sorted, K7) row
                const bool present = sourceNeighbors.size() <= targetNeighbors.size()
                    ? std::binary_search(sourceNeighbors.begin(), sourceNeighbors.end(), targetId)
                    : std::binary_search(targetNeighbors.begin(), targetNeighbors.end(), sourceId);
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


// ------------------------------------------------------------------------------------------------ ChoPS extensions

inline UInt64 Hops::RootBlockLogValue(const NodeId v, const LABEL_TYPE labelType) const {
    // exactly the increments of the root block(s) in UnlabeledEmbedding / LabeledEmbeddings: a = row entries of v
    // minus the used ones (only v itself, i.e. a self-loop), in the same UInt64 arithmetic
    UInt64 value = 0;
    const INDEX loop = hops_plan::RowCount(this->currentGraph->get_neighbors(v), v);
    for (const auto& group : this->runPlan.groups) {
        if (group.parent != this->runPlan.root) {
            continue;
        }
        INDEX a = 0;
        if (labelType == LABEL_TYPE::UNLABELED) {
            a = this->currentGraph->degree(v) - loop;
        } else {
            a = this->currentGraph->degree(v, group.label) - (this->currentGraph->label(v) == group.label ? loop : 0);
        }
        if (a < group.count) {
            return std::numeric_limits<UInt64>::max(); // not a root image of any embedding
        }
        value += this->preComputedLogValues[a] - this->preComputedLogValues[a - group.count];
    }
    return value;
}

inline void Hops::SetupExtensions(const LABEL_TYPE labelType) {
    const RunParameters& p = this->runParameters;
    const bool labelled = labelType != LABEL_TYPE::UNLABELED;
    this->extensionTotals = ExtensionTotals();
    this->extensionTotals.tail = hops_diagnostics::TailTracker(p.diagnostics ? p.tail_classes : 0);
    this->extensionsActive = false;
    this->nonUniformRoot = false;
    this->rootSampler = hops_root::RootSampler();
    this->reweighting = hops_reweighting::Reweighting();
    this->candidatePlans.clear();
    this->candidateRootSamplers.clear();
    this->planRanking = hops_reweighting::PlanRanking();

    // the plan of the run: plan type, root and arcs of the spanning tree
    std::string plan = (p.spanningTree.nodes() > 0 ? std::string("given") : hops_options::ToString(p.plan)) +
                       " root " + std::to_string(this->rootedPattern.RootNode) + " arcs";
    for (NodeId u = 0; u < this->spanningTree.nodes(); ++u) {
        for (const NodeId v : this->spanningTree.get_neighbors(u)) {
            plan += " " + std::to_string(u) + ">" + std::to_string(v);
        }
    }
    this->hopsEvaluation.plan = plan;
    this->hopsEvaluation.rootCandidates = this->possibleGraphImagesOfPatternRoot.size();

    const bool needPlan = p.root_distribution != ROOT_DISTRIBUTION::UNIFORM || p.reweighting != REWEIGHTING::NONE || !p.candidate_plans.empty();
    if (this->possibleGraphImagesOfPatternRoot.empty() || p.hops_type != HOPS_TYPE::ESTIMATION) {
        return; // FinishEmptyRun / GED: nothing to sample or to re-weight
    }
    if (needPlan) {
        this->runPlan = hops_plan::Plan(*this->currentPattern, this->spanningTree, labelled);
        std::vector<long double> weights;
        if (p.root_distribution != ROOT_DISTRIBUTION::UNIFORM) {
            // q(v) proportional to the sampler's own (log-table) weight of the root block, so that X = Z exactly for a
            // star rooted at its centre
            weights.reserve(this->possibleGraphImagesOfPatternRoot.size());
            for (const NodeId v : this->possibleGraphImagesOfPatternRoot) {
                const UInt64 log_value = RootBlockLogValue(v, labelType);
                weights.push_back(log_value == std::numeric_limits<UInt64>::max() ? 0 :
                                  std::exp((long double) log_value / (long double) this->logValueMultiplier));
            }
        }
        this->rootSampler = hops_root::RootSampler(this->possibleGraphImagesOfPatternRoot, weights, p.root_distribution, this->currentGraph->nodes());
        this->nonUniformRoot = p.root_distribution != ROOT_DISTRIBUTION::UNIFORM;
        if (p.reweighting != REWEIGHTING::NONE) {
            hops_reweighting::AutomorphismGroup group;
            if (p.reweighting == REWEIGHTING::ORBITS) {
                group = hops_reweighting::PatternAutomorphisms(*this->currentPattern, labelled, p.reweighting_group_cap);
            }
            this->reweighting = hops_reweighting::Reweighting(p.reweighting, {{&this->runPlan, &this->rootSampler, 1}}, group,
                                                              *this->currentPattern, labelled);
            this->hopsEvaluation.reweighted = true;
            UInt64 factorial = 1;
            for (INDEX i = 2; i <= this->currentPattern->nodes(); ++i) factorial *= i;
            this->hopsEvaluation.rbGroupOrder = p.reweighting == REWEIGHTING::ORBITS ? group.Order() : factorial;
            this->hopsEvaluation.rbFullGroup = p.reweighting == REWEIGHTING::ORBITS ? group.full : true;
        }
        if (!p.candidate_plans.empty()) {
            // reserve first: the components keep pointers into these vectors
            this->candidatePlans.reserve(p.candidate_plans.size());
            this->candidateRootSamplers.reserve(p.candidate_plans.size());
            std::vector<hops_reweighting::Component> components;
            for (const DGraphStruct& tree : p.candidate_plans) {
                this->candidatePlans.emplace_back(*this->currentPattern, tree, labelled);
                const hops_plan::Plan& candidate = this->candidatePlans.back();
                const Nodes roots = hops_plan::RootCandidates(*this->currentGraph, *this->currentPattern, candidate.root, labelType);
                std::vector<long double> rootWeights;
                if (p.root_distribution != ROOT_DISTRIBUTION::UNIFORM) {
                    for (const NodeId v : roots) rootWeights.push_back(candidate.RootBlockWeight(*this->currentGraph, v));
                }
                this->candidateRootSamplers.emplace_back(roots, rootWeights, p.root_distribution, this->currentGraph->nodes());
                components.push_back({&candidate, &this->candidateRootSamplers.back(), 1});
            }
            this->planRanking = hops_reweighting::PlanRanking(components);
            this->extensionTotals.ranking.Resize(components.size());
        }
    }
    this->extensionsActive = (p.diagnostics && p.tail_classes > 0) || p.reweighting != REWEIGHTING::NONE || !p.candidate_plans.empty();
}

inline void Hops::CurrentEmbedding(const RunProps& runProps, NodeId* phi) const {
    for (NodeId u = 0; u < this->currentPattern->nodes(); ++u) {
        phi[u] = runProps.treeGraphMap[this->rootedPattern.BFSOrderIndex[u]];
    }
}

inline void Hops::OnAccepted(const long double val, RunProps& runProps) const {
    // the scaled sample X (what the estimate averages)
    const long double x = val * (long double) this->possibleGraphImagesOfPatternRoot.size();
    runProps.tail.Add(x);
    const REWEIGHTING type = this->reweighting.Type();
    const bool rank = this->planRanking.Size() > 0;
    if (type == REWEIGHTING::NONE && !rank) {
        return;
    }
    CurrentEmbedding(runProps, runProps.phi.data());
    long double value = 0;
    if (type == REWEIGHTING::CLIQUE) {
        value = this->reweighting.CliqueValue(*this->currentGraph, runProps.phi.data());
    }
    if (type == REWEIGHTING::ORBITS || rank) {
        runProps.image.Build(*this->currentGraph, runProps.phi.data(), this->currentPattern->nodes(), this->currentPattern,
                             runProps.labelType != LABEL_TYPE::UNLABELED);
        if (type == REWEIGHTING::ORBITS) {
            value = this->reweighting.Value(runProps.image, *this->currentGraph);
        }
        if (rank) {
            this->planRanking.Add(runProps.ranking, x, runProps.image, *this->currentGraph);
        }
    }
    if (type != REWEIGHTING::NONE) {
        runProps.rbSum += value;
        runProps.rbSumOfSquares += value * value;
        runProps.rbNodeSum += value;
        runProps.rbNodeSumOfSquares += value * value;
        runProps.rbNonZero += value > 0;
    }
}

inline void Hops::MergeExtensions(const RunProps& runProps) {
    if (!this->extensionsActive) {
        return;
    }
    this->extensionTotals.rbSum += runProps.rbSum;
    this->extensionTotals.rbSumOfSquares += runProps.rbSumOfSquares;
    this->extensionTotals.rbStratifiedWithin += runProps.rbStratifiedWithin;
    this->extensionTotals.rbNonZero += runProps.rbNonZero;
    this->extensionTotals.tail.Merge(runProps.tail);
    if (this->planRanking.Size() > 0) {
        this->extensionTotals.ranking.Merge(runProps.ranking);
    }
}

inline void Hops::FinishExtensions(const long double sum, const long double sumOfSquares) {
    Evaluation& e = this->hopsEvaluation;
    const long double R = (long double) this->possibleGraphImagesOfPatternRoot.size();
    const UInt64 N = e.hopsIterations;
    const ExtensionTotals& t = this->extensionTotals;
    e.diagnostics = hops_diagnostics::Summarise(N, N - e.hopsZeroIterations, sum * R, sumOfSquares * R * R, t.tail,
                                                t.perStratum, t.plainStratifiedWithin);
    e.topWeights = t.tail.top;
    if (this->reweighting.Type() != REWEIGHTING::NONE) {
        e.rbDiagnostics = hops_diagnostics::Summarise(N, t.rbNonZero, t.rbSum, t.rbSumOfSquares, hops_diagnostics::TailTracker(),
                                                      t.perStratum, t.rbStratifiedWithin);
        e.rbEstimation = e.rbDiagnostics.estimate;
    }
    if (this->planRanking.Size() > 0) {
        e.bestPlan = this->planRanking.Estimate(t.ranking, N, e.planSecondMoments, e.planSecondMomentErrors);
    }
}

inline void Hops::IidRun(RunProps& runProps, unsigned int Id) {
    using Clock = std::chrono::high_resolution_clock;
    const auto start = Clock::now();
    const UInt64 total = this->runParameters.iid_iterations;
    const UInt64 chunkSize = this->runParameters.iid_chunk_size;
    const UInt64 chunks = total / chunkSize + (total % chunkSize != 0);
    const UInt64 firstChunk = this->runParameters.iid_first_chunk;
    std::vector<long double> chunkSums(this->runParameters.record_chunk_sums ? chunks : 0, 0);
    const long double rootImages = (long double) this->possibleGraphImagesOfPatternRoot.size();
    long double sum = 0;
    long double sumOfSquares = 0;
    UInt64 iterations = 0;
    UInt64 zeros = 0;
    int teamSize = 1;
    std::map<UInt64, UInt64> histogram;
#pragma omp parallel default(none) firstprivate(runProps, Id) shared(histogram, chunkSums, teamSize, chunks, total, chunkSize, firstChunk, rootImages, possibleGraphImagesOfPatternRoot) reduction(+: sum, sumOfSquares, iterations, zeros)
    {
        if (hops_detail::thread_num() == 0) {
            teamSize = hops_detail::num_threads();
        }
#pragma omp for schedule(dynamic)
        for (UInt64 c = 0; c < chunks; ++c) {
            // every chunk has its own stream: the samples do not depend on the threads or the schedule
            hops_detail::SeedStream(runProps.gen, runProps.seed, firstChunk + c, hops_detail::iid_run_stream);
            const UInt64 end = std::min(total, (c + 1) * chunkSize);
            long double chunkSum = 0;
            long double chunkSumOfSquares = 0;
            for (UInt64 i = c * chunkSize; i < end; ++i) {
                InitEstimation(Id, runProps, possibleGraphImagesOfPatternRoot, true);
                if (runProps.labelType == LABEL_TYPE::UNLABELED) {
                    UnlabeledEmbedding(Id, chunkSum, chunkSumOfSquares, zeros, runProps);
                } else {
                    LabeledEmbeddings(Id, chunkSum, chunkSumOfSquares, zeros, runProps);
                }
                ++iterations;
            }
            sum += chunkSum;
            sumOfSquares += chunkSumOfSquares;
            if (!chunkSums.empty()) {
                chunkSums[c] = chunkSum * rootImages;
            }
        }
#pragma omp critical
        {
            for (const auto& [value, count] : runProps.histogram) {
                histogram[value] += count;
            }
            MergeExtensions(runProps);
        }
    }
    hopsEvaluation.hopsRuntime = std::chrono::duration_cast<std::chrono::microseconds>(Clock::now() - start);
    hopsEvaluation.hopsIterations = iterations;
    hopsEvaluation.hopsZeroIterations = zeros;
    hopsEvaluation.snapshotIterations = {iterations};
    hopsEvaluation.threads = teamSize;
    hopsEvaluation.parameters.thread_num = teamSize;
    hopsEvaluation.chunkSums = std::move(chunkSums);
    std::vector<long double> snapshots{iterations == 0 ? 0 : sum / (long double) iterations};
    if (runParameters.single_number) {
        EvaluateResult(snapshots, sum, sumOfSquares);
    } else {
        EvaluateResult(histogram, snapshots);
    }
}

#endif //HOPS_HOPS_H
