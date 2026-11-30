//
// ChoPS extensions of Hops: the option enums of RunParameters (plans, root distributions, re-weighting).
// Every option is off by default; the defaults reproduce the plain sampler bit for bit.
// Theory: ChoPS paper, Section "Theory" and supplement A (Theorems "root and spanning tree", "harmonic-mean law",
// Propositions "root proposals", "cross-plan identity").
//

#ifndef HOPS_HOPSOPTIONS_H
#define HOPS_HOPSOPTIONS_H

#include <algorithm>
#include <cctype>
#include <stdexcept>
#include <string>

/// How the plan (root and spanning tree of the pattern) is chosen when RunParameters::spanningTree is empty. The
/// sampler always processes the tree in its BFS order from the root (children of a vertex are drawn as one block).
enum class PLAN_TYPE {
    DEFAULT,          ///< the plan of the plain sampler: root spanningTreeRootNode if set, otherwise the first pattern
                      ///< vertex of maximum degree (labelled runs: MIN_LABEL_BIG_GRAPH); BFS tree from the root
    LEAF_ROOT,        ///< BFS tree from the first pattern vertex of minimum degree (a leaf for trees), unless
                      ///< spanningTreeRootNode is set
    DFS,              ///< DFS tree (neighbours in ascending order) from the root of DEFAULT
    HAMILTONIAN_PATH, ///< a Hamiltonian path of the pattern starting at the root (spanningTreeRootNode if set, otherwise
                      ///< the first vertex of minimum degree that starts one); throws if the pattern has none
    RANDOM_TREE,      ///< uniformly random spanning tree (Wilson's algorithm, seed plan_seed), rooted at
                      ///< spanningTreeRootNode if set, otherwise at a random vertex (same seed)
};

/// The law of the root image in the i.i.d. schemes (RandomRun, fixed-count i.i.d. runs). The stratified scheme
/// (FastRun) uses every root candidate equally often and only accepts UNIFORM.
enum class ROOT_DISTRIBUTION {
    UNIFORM, ///< uniform on the root candidates R (the plain sampler)
    DEGREE,  ///< q(v) proportional to the weight of the first block, i.e. the falling factorial d(v)^(c(r)) (labelled:
             ///< the product over the root's label groups), restricted to R; built once in O(|R|) (alias table)
    MIXTURE, ///< the equal mixture of UNIFORM and DEGREE; the sample carries 1/q_mix (balance heuristic)
};

/// Re-weighting of accepted samples by conditioning on a class of the drawn embedding (Rao-Blackwellisation,
/// Theorem "harmonic-mean law", eq. (rb)). The plain estimate stays available; both come from the same run.
enum class REWEIGHTING {
    NONE,   ///< plain samples only
    ORBITS, ///< classes = orbits {phi o g : g in A} of a group A of automorphisms of the pattern: Aut(H), or the
            ///< pointwise stabiliser of the first pattern vertices if |Aut(H)| exceeds reweighting_group_cap
    CLIQUE, ///< closed form for H = K_k with the star plan: X = k / sum_{x in image} q(x) / d(x)^(k-1) (O(k));
            ///< throws for other patterns or plans
};

namespace hops_options {
    inline std::string Lower(std::string s) {
        std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
        return s;
    }

    inline PLAN_TYPE ParsePlanType(const std::string& name) {
        const std::string s = Lower(name);
        if (s == "default" || s == "bfs") return PLAN_TYPE::DEFAULT;
        if (s == "leaf" || s == "leaf_root") return PLAN_TYPE::LEAF_ROOT;
        if (s == "dfs") return PLAN_TYPE::DFS;
        if (s == "path" || s == "hamiltonian" || s == "hamiltonian_path") return PLAN_TYPE::HAMILTONIAN_PATH;
        if (s == "random" || s == "random_tree") return PLAN_TYPE::RANDOM_TREE;
        throw std::invalid_argument("unknown plan '" + name + "' (default, leaf, dfs, path, random)");
    }

    inline std::string ToString(const PLAN_TYPE type) {
        switch (type) {
            case PLAN_TYPE::DEFAULT: return "default";
            case PLAN_TYPE::LEAF_ROOT: return "leaf";
            case PLAN_TYPE::DFS: return "dfs";
            case PLAN_TYPE::HAMILTONIAN_PATH: return "path";
            case PLAN_TYPE::RANDOM_TREE: return "random";
        }
        return "default";
    }

    inline ROOT_DISTRIBUTION ParseRootDistribution(const std::string& name) {
        const std::string s = Lower(name);
        if (s == "uniform") return ROOT_DISTRIBUTION::UNIFORM;
        if (s == "degree") return ROOT_DISTRIBUTION::DEGREE;
        if (s == "mixture") return ROOT_DISTRIBUTION::MIXTURE;
        throw std::invalid_argument("unknown root distribution '" + name + "' (uniform, degree, mixture)");
    }

    inline std::string ToString(const ROOT_DISTRIBUTION type) {
        switch (type) {
            case ROOT_DISTRIBUTION::UNIFORM: return "uniform";
            case ROOT_DISTRIBUTION::DEGREE: return "degree";
            case ROOT_DISTRIBUTION::MIXTURE: return "mixture";
        }
        return "uniform";
    }

    inline REWEIGHTING ParseReweighting(const std::string& name) {
        const std::string s = Lower(name);
        if (s == "none") return REWEIGHTING::NONE;
        if (s == "orbits" || s == "orbit") return REWEIGHTING::ORBITS;
        if (s == "clique") return REWEIGHTING::CLIQUE;
        throw std::invalid_argument("unknown re-weighting '" + name + "' (none, orbits, clique)");
    }

    inline std::string ToString(const REWEIGHTING type) {
        switch (type) {
            case REWEIGHTING::NONE: return "none";
            case REWEIGHTING::ORBITS: return "orbits";
            case REWEIGHTING::CLIQUE: return "clique";
        }
        return "none";
    }
}

#endif //HOPS_HOPSOPTIONS_H
