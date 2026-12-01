//
// ChoPS extensions of Hops: automorphisms of the pattern, the Rao-Blackwellised re-weighting of accepted samples
// (Theorem "harmonic-mean law", eq. (rb) of the ChoPS paper) and the cross-plan second-moment estimates used to rank
// plans from one pilot run (Proposition "cross-plan identity").
//
// Re-weighting: for an accepted sample phi and a partition C of Emb(H,G) whose class C(phi) can be listed,
//     X_RB = |C(phi)| / sum_{psi in C(phi)} sum_i lambda_i / w_{pi_i}(psi)
// is unbiased and E[X_RB^2] = sum_phi HM(phi) (harmonic means). Here the classes are the orbits
// {phi o g : g in A} of a group A of automorphisms of the pattern; the orbits of a group partition Emb(H,G) into
// classes of size |A| (the action is free). A = Aut(H) gives the coarsest of these classes (best variance); if
// |Aut(H)| exceeds a cap, A is the pointwise stabiliser of the first f pattern vertices for the smallest f with
// |A| <= cap (a subgroup, so its orbits still partition, and the estimator stays unbiased).
//

#ifndef HOPS_HOPSREWEIGHTING_H
#define HOPS_HOPSREWEIGHTING_H

#include <functional>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
#include "GraphDataStructures/GraphBase.h"
#include "HopsOptions.h"
#include "HopsPlan.h"
#include "HopsRootDistribution.h"

namespace hops_reweighting {

    using hops_plan::ImageAdjacency;

    /// A group of automorphisms of the pattern as a list of permutations g (g[u] = image of u); element 0 is the
    /// identity.
    struct AutomorphismGroup {
        std::vector<std::vector<NodeId>> elements;
        INDEX fixedPrefix = 0; ///< the group is the pointwise stabiliser of the vertices 0 .. fixedPrefix-1 in Aut(H)
        bool full = true;      ///< fixedPrefix == 0: the whole automorphism group
        INDEX Order() const { return elements.size(); }
    };

    /// All automorphisms g of the pattern with g(i) = i for i < fixed (labelled: label preserving), by backtracking with
    /// degree, label and adjacency checks. Returns false (and a partial list) if there are more than cap of them.
    inline bool EnumerateAutomorphisms(const GraphStruct& pattern, const bool labelled, const INDEX fixed, const UInt64 cap,
                                       std::vector<std::vector<NodeId>>& out) {
        const INDEX k = pattern.nodes();
        out.clear();
        std::vector<NodeId> g(k, hops_plan::no_node);
        std::vector<char> used(k, 0);
        auto label = [&pattern](const NodeId u) { return pattern.labels().empty() ? Label{0} : pattern.label(u); };
        bool overflow = false;
        std::function<void(INDEX)> extend = [&](const INDEX i) {
            if (overflow) return;
            if (i == k) {
                if (out.size() >= cap) {
                    overflow = true;
                    return;
                }
                out.push_back(g);
                return;
            }
            for (NodeId v = 0; v < k; ++v) {
                if (i < fixed && v != i) continue;
                if (used[v] || pattern.degree(v) != pattern.degree(i) || (labelled && label(v) != label(i))) continue;
                bool ok = pattern.IsEdge(i, i) == pattern.IsEdge(v, v);
                for (INDEX j = 0; j < i && ok; ++j) {
                    ok = pattern.IsEdge(i, j) == pattern.IsEdge(v, g[j]);
                }
                if (!ok) continue;
                used[v] = 1;
                g[i] = v;
                extend(i + 1);
                used[v] = 0;
                g[i] = hops_plan::no_node;
                if (overflow) return;
            }
        };
        extend(0);
        return !overflow;
    }

    /// Aut(H) if it has at most cap elements, otherwise the largest pointwise stabiliser of a prefix 0..f-1 with at
    /// most cap elements (cap >= 1; for f = k the group is trivial).
    inline AutomorphismGroup PatternAutomorphisms(const GraphStruct& pattern, const bool labelled = false, const UInt64 cap = 5040) {
        if (cap == 0) throw std::invalid_argument("PatternAutomorphisms: cap must be positive");
        AutomorphismGroup group;
        for (INDEX fixed = 0; fixed <= pattern.nodes(); ++fixed) {
            if (EnumerateAutomorphisms(pattern, labelled, fixed, cap, group.elements)) {
                group.fixedPrefix = fixed;
                group.full = fixed == 0;
                // the identity first
                std::vector<NodeId> identity(pattern.nodes());
                std::iota(identity.begin(), identity.end(), 0);
                for (auto& element : group.elements) {
                    if (element == identity) {
                        std::swap(element, group.elements.front());
                        break;
                    }
                }
                return group;
            }
        }
        throw std::logic_error("PatternAutomorphisms: the trivial group was not found");
    }

    /// true if the pattern is the complete graph K_k without loops
    inline bool IsClique(const GraphStruct& pattern) {
        const INDEX k = pattern.nodes();
        for (NodeId u = 0; u < k; ++u) {
            if (pattern.degree(u) != k - 1 || pattern.IsEdge(u, u)) return false;
        }
        return true;
    }

    /// One component of a mixture: a plan, its root distribution and its mixture weight lambda.
    struct Component {
        const hops_plan::Plan* plan = nullptr;
        const hops_root::RootSampler* roots = nullptr;
        long double lambda = 1;

        /// w_pi(phi o g) for the map u -> img.image[perm[u]] (perm == nullptr: phi itself); 0 outside the support
        long double Weight(const ImageAdjacency& img, const NodeId* perm, const GraphStruct& graph) const {
            const NodeId rootImage = img.image[perm == nullptr ? plan->root : perm[plan->root]];
            if (!roots->IsCandidate(rootImage)) return 0;
            const long double product = plan->Product(img, perm, &graph);
            return product > 0 ? roots->InverseProbability(rootImage) * product : 0;
        }
    };

    /// The re-weighted sample X_RB of an accepted embedding. The sampler must draw from the mixture of the components
    /// (one component: just that plan). Thread safety: read-only after construction.
    class Reweighting {
    public:
        Reweighting() = default;

        /// ORBITS: classes = orbits of group. CLIQUE: closed form for K_k with star plans (every component's plan has
        /// a root with k - 1 children), unlabelled only.
        Reweighting(const REWEIGHTING type, std::vector<Component> components, AutomorphismGroup group, const GraphStruct& pattern, const bool labelled)
            : type(type), components(std::move(components)), group(std::move(group)), k(pattern.nodes()) {
            if (this->components.empty()) throw std::invalid_argument("Reweighting: no plan");
            long double sum = 0;
            for (const auto& c : this->components) {
                if (c.plan == nullptr || c.roots == nullptr || !(c.lambda > 0)) throw std::invalid_argument("Reweighting: invalid component");
                sum += c.lambda;
            }
            if (std::abs(sum - 1) > 1e-12L) throw std::invalid_argument("Reweighting: the mixture weights must sum to 1");
            if (type == REWEIGHTING::CLIQUE) {
                if (labelled) throw std::invalid_argument("Reweighting: the clique closed form is for unlabelled runs");
                if (!IsClique(pattern) || k < 2) throw std::invalid_argument("Reweighting: the clique closed form needs H = K_k, k >= 2");
                for (const auto& c : this->components) {
                    if (c.plan->rootChildren + 1 != k) throw std::invalid_argument("Reweighting: the clique closed form needs the star plan");
                }
            } else if (type == REWEIGHTING::ORBITS) {
                if (this->group.elements.empty()) throw std::invalid_argument("Reweighting: empty automorphism group");
            }
        }

        REWEIGHTING Type() const { return type; }
        const AutomorphismGroup& Group() const { return group; }
        /// the adjacency matrix of the image is needed (ORBITS)
        bool NeedsImageAdjacency() const { return type == REWEIGHTING::ORBITS; }

        /// ORBITS: X_RB for the embedding of img (k(k+1)/2 adjacency tests to build img, then O(|A| J k^2) word operations)
        long double Value(const ImageAdjacency& img, const GraphStruct& graph) const {
            long double inverse = 0;
            for (const auto& g : group.elements) {
                for (const auto& c : components) {
                    const long double w = c.Weight(img, g.data(), graph);
                    if (w > 0) inverse += c.lambda / w;
                }
            }
            return inverse > 0 ? (long double) group.elements.size() / inverse : 0;
        }

        /// CLIQUE: X_RB = k / sum_x sum_i lambda_i q_i(x) / (a(x))^(k-1), a(x) = d(x) minus a self-loop at x; O(k)
        long double CliqueValue(const GraphStruct& graph, const NodeId* phi) const {
            long double inverse = 0;
            for (INDEX i = 0; i < k; ++i) {
                const NodeId x = phi[i];
                const long double a = (long double) graph.degree(x) - (long double) hops_plan::RowCount(graph.get_neighbors(x), x);
                const long double f = hops_plan::FallingFactorial(a, k - 1);
                if (!(f > 0)) continue;
                for (const auto& c : components) {
                    inverse += c.lambda * c.roots->Probability(x) / f;
                }
            }
            return inverse > 0 ? (long double) k / inverse : 0;
        }

    private:
        REWEIGHTING type = REWEIGHTING::NONE;
        std::vector<Component> components;
        AutomorphismGroup group;
        INDEX k = 0;
    };

    /// Cross-plan second moments (Proposition "cross-plan identity"): for an accepted pilot sample phi with value X,
    /// Z_pi = X * w_pi(phi) has E[Z_pi] = S_pi = E[X_pi^2] for every candidate plan pi. Thread safety: Add writes only
    /// to the accumulator passed in (one per thread).
    class PlanRanking {
    public:
        struct Accumulator {
            std::vector<long double> sum, sumOfSquares;
            void Resize(const size_t n) { sum.assign(n, 0); sumOfSquares.assign(n, 0); }
            void Merge(const Accumulator& other) {
                for (size_t i = 0; i < sum.size(); ++i) {
                    sum[i] += other.sum[i];
                    sumOfSquares[i] += other.sumOfSquares[i];
                }
            }
        };

        PlanRanking() = default;
        explicit PlanRanking(std::vector<Component> candidates) : candidates(std::move(candidates)) {}
        size_t Size() const { return candidates.size(); }

        void Add(Accumulator& acc, const long double x, const ImageAdjacency& img, const GraphStruct& graph) const {
            for (size_t i = 0; i < candidates.size(); ++i) {
                const long double z = x * candidates[i].Weight(img, nullptr, graph);
                acc.sum[i] += z;
                acc.sumOfSquares[i] += z * z;
            }
        }

        /// estimates S_pi = mean of Z_pi over all N samples (zeros included) and their standard errors; returns the
        /// index of the smallest estimate (-1 if there are no candidates)
        int Estimate(const Accumulator& acc, const UInt64 samples, std::vector<long double>& estimates, std::vector<long double>& errors) const {
            estimates.assign(candidates.size(), 0);
            errors.assign(candidates.size(), 0);
            int best = -1;
            if (samples == 0) return best;
            for (size_t i = 0; i < candidates.size(); ++i) {
                const long double mean = acc.sum[i] / (long double) samples;
                const long double variance = acc.sumOfSquares[i] / (long double) samples - mean * mean;
                estimates[i] = mean;
                errors[i] = variance > 0 ? std::sqrt(variance / (long double) samples) : 0;
                if (best < 0 || estimates[i] < estimates[best]) best = (int) i;
            }
            return best;
        }

    private:
        std::vector<Component> candidates;
    };

} // namespace hops_reweighting

#endif //HOPS_HOPSREWEIGHTING_H
