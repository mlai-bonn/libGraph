//
// Created by florian on 27.01.22.
//

#ifndef HOPS_HOPSPARAMETERS_H
#define HOPS_HOPSPARAMETERS_H

#include <set>
#include <string>
#include <vector>
#include "typedefs.h"
#include "GraphDataStructures/GraphDirectedBase.h"
#include "GraphDataStructures/GraphData.h"
#include "HopsOptions.h"

enum class TestType{
    NONE,
    TRIANGLE_UNLABELED,
    TRIANGLE_LABELED_SPARSE,
    TRIANGLE_LABELED_DENSE
};

struct Parameters{
    /// parameters for the hops class, mainly the paths for loading and saving
    std::string in_path = "../../GraphData/";
    std::string out_path = "../results/results.csv";
    std::vector<std::string> graph_names = {"amazon"};
    std::string pattern_path = "../data/patterns/" + graph_names[0] + "/cyclic_patterns/";
    TestType testType = TestType::NONE;
    std::string test_mode;
};

struct RunParameters{
    /// parameters for one run (one pattern count estimation) of the hops algorithm
    LABEL_TYPE labelType = LABEL_TYPE::UNLABELED;
    int thread_num = -1;
    std::vector<int> iteration_per_node = {0};
    std::vector<double> runtime = {};
    int seed = 0;
    bool print = true;
    bool save = false;
    bool single_number = true;
    int snapshot_time = -1;

    HOPS_TYPE hops_type = HOPS_TYPE::ESTIMATION;
    RUN_TYPE run_type = RUN_TYPE::VECTOR;


    /// optional spanning tree of the pattern, directed away from its root (Run throws otherwise, ChoPS-L1)
    DGraphStruct spanningTree = DGraphStruct();
    NodeId spanningTreeRootNode = std::numeric_limits<NodeId>::max();

    // ---- ChoPS extensions (HopsOptions.h). All of them are off by default; with the defaults the estimates for a
    // given seed are those of the plain sampler, bit for bit. ----
    /// plan (root and spanning tree) used when spanningTree is empty; spanningTreeRootNode overrides the root rule
    PLAN_TYPE plan = PLAN_TYPE::DEFAULT;
    /// seed of the RANDOM_TREE plan
    UInt64 plan_seed = 0;
    /// law of the root image; non-uniform laws need an i.i.d. scheme (runtime or iid_iterations) and single_number
    ROOT_DISTRIBUTION root_distribution = ROOT_DISTRIBUTION::UNIFORM;
    /// > 0: run exactly this many i.i.d. iterations (roots drawn from root_distribution) instead of FastRun; the
    /// iterations are split into chunks of iid_chunk_size, chunk j seeded from (seed, iid_first_chunk + j), so the
    /// result does not depend on the number of threads. Not with runtime, not for GRAPH_EDIT_DISTANCE.
    UInt64 iid_iterations = 0;
    UInt64 iid_chunk_size = 4096;
    UInt64 iid_first_chunk = 0;
    /// keep the sum of every chunk in Evaluation::chunkSums (median-of-means, stopping rule)
    bool record_chunk_sums = false;
    /// Rao-Blackwellised re-weighting of the accepted samples (reported next to the plain estimate)
    REWEIGHTING reweighting = REWEIGHTING::NONE;
    /// ORBITS: largest automorphism group used (otherwise a stabiliser subgroup, see HopsReweighting.h)
    UInt64 reweighting_group_cap = 5040;
    /// print and save the diagnostics (alpha, rho, kappa, stratified variance, standard errors, tail); the values are
    /// always in Evaluation::diagnostics, but the tail tracker only runs and the extra CSV columns are only written
    /// with this flag (the default CSV header is unchanged)
    bool diagnostics = false;
    /// number of largest weight classes the tail diagnostic keeps
    unsigned int tail_classes = 5;
    /// pilot plan ranking: second moments S_pi of these plans (out-arborescences of the pattern, with the run's root
    /// distribution type) estimated from the accepted samples of this run (Evaluation::planSecondMoments)
    std::vector<DGraphStruct> candidate_plans;
};


#endif //HOPS_HOPSPARAMETERS_H
