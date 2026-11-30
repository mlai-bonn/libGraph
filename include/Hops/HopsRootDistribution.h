//
// ChoPS extensions of Hops: root distributions q on the root candidates R (Proposition "root proposals" of the ChoPS
// paper). The sample of an iteration carries the factor 1/q(phi(r)); every q that is positive on R keeps the
// estimator unbiased, because R contains the root image of every embedding.
//

#ifndef HOPS_HOPSROOTDISTRIBUTION_H
#define HOPS_HOPSROOTDISTRIBUTION_H

#include <limits>
#include <random>
#include <stdexcept>
#include <vector>
#include "typedefs.h"
#include "HopsOptions.h"

namespace hops_root {

    /// Draws root images from q and evaluates 1/q. UNIFORM draws exactly like the plain sampler (one
    /// uniform_int_distribution over the candidate list). DEGREE uses Vose's alias table over the candidate weights
    /// (built once in O(|R|), O(1) per draw: one index and one double); MIXTURE first draws a fair coin.
    /// The alias table realises q up to double rounding of its probabilities (relative 1e-16); 1/q is evaluated
    /// from the exact weights. Thread safety: all members are read-only after construction (the generator is the
    /// caller's).
    class RootSampler {
    public:
        RootSampler() = default;

        /// candidates: R (host vertices); weights: the DEGREE weight of every candidate (same order, all >= 0; may be
        /// empty for UNIFORM); hostSize: number of host vertices (for the vertex -> candidate index map)
        RootSampler(const Nodes& candidates, const std::vector<long double>& weights, const ROOT_DISTRIBUTION type, const INDEX hostSize)
            : type(type), candidates(candidates) {
            // an empty candidate list is allowed (nothing can be drawn; every probability is 0)
            if (type == ROOT_DISTRIBUTION::UNIFORM || candidates.empty()) return;
            if (weights.size() != candidates.size()) throw std::invalid_argument("RootSampler: one weight per candidate is needed");
            this->weights = weights;
            total = 0;
            for (const long double w : weights) {
                if (!(w >= 0)) throw std::invalid_argument("RootSampler: the weights of the root candidates must be non-negative");
                total += w;
            }
            indexOf.assign(hostSize, std::numeric_limits<INDEX>::max());
            for (INDEX i = 0; i < candidates.size(); ++i) indexOf[candidates[i]] = i;
            // a candidate of weight 0 is never drawn by DEGREE (allowed: it must not be the root image of an
            // embedding); all weights 0 means that there is no embedding, then DEGREE draws uniformly
            if (!(total > 0)) {
                this->weights.assign(candidates.size(), 1);
                total = (long double) candidates.size();
            }
            BuildAlias();
        }

        ROOT_DISTRIBUTION Type() const { return type; }
        bool IsUniform() const { return type == ROOT_DISTRIBUTION::UNIFORM; }
        INDEX Size() const { return candidates.size(); }
        long double TotalWeight() const { return total; }
        const Nodes& Candidates() const { return candidates; }
        bool IsCandidate(const NodeId v) const {
            if (type == ROOT_DISTRIBUTION::UNIFORM) return true; // the caller guarantees membership
            return v < indexOf.size() && indexOf[v] != std::numeric_limits<INDEX>::max();
        }

        NodeId Draw(std::mt19937_64& gen) const {
            switch (type) {
                case ROOT_DISTRIBUTION::UNIFORM:
                    return DrawUniform(gen);
                case ROOT_DISTRIBUTION::DEGREE:
                    return DrawAlias(gen);
                case ROOT_DISTRIBUTION::MIXTURE:
                    return std::uniform_int_distribution<int>(0, 1)(gen) == 0 ? DrawUniform(gen) : DrawAlias(gen);
            }
            return DrawUniform(gen);
        }

        /// q(v) for a candidate v (0 for other vertices of a non-uniform distribution)
        long double Probability(const NodeId v) const {
            if (candidates.empty()) return 0;
            const long double uniform = 1.0L / (long double) candidates.size();
            if (type == ROOT_DISTRIBUTION::UNIFORM) return uniform;
            if (!IsCandidate(v)) return 0;
            const long double degree = weights[indexOf[v]] / total;
            return type == ROOT_DISTRIBUTION::DEGREE ? degree : 0.5L * uniform + 0.5L * degree;
        }

        /// 1/q(v) for a candidate v (infinity for a non-candidate of a non-uniform distribution)
        long double InverseProbability(const NodeId v) const {
            if (type == ROOT_DISTRIBUTION::UNIFORM && !candidates.empty()) return (long double) candidates.size();
            const long double p = Probability(v);
            return p > 0 ? 1.0L / p : std::numeric_limits<long double>::infinity();
        }

    private:
        NodeId DrawUniform(std::mt19937_64& gen) const {
            return candidates[std::uniform_int_distribution<NodeId>(0, (NodeId) candidates.size() - 1)(gen)];
        }

        NodeId DrawAlias(std::mt19937_64& gen) const {
            const INDEX i = std::uniform_int_distribution<INDEX>(0, candidates.size() - 1)(gen);
            const double u = std::uniform_real_distribution<double>(0.0, 1.0)(gen);
            return candidates[u < aliasProbability[i] ? i : alias[i]];
        }

        /// Vose's alias method
        void BuildAlias() {
            const INDEX n = candidates.size();
            aliasProbability.assign(n, 1.0);
            alias.assign(n, 0);
            std::vector<long double> scaled(n);
            std::vector<INDEX> small, large;
            for (INDEX i = 0; i < n; ++i) {
                scaled[i] = weights[i] * (long double) n / total;
                (scaled[i] < 1 ? small : large).push_back(i);
            }
            while (!small.empty() && !large.empty()) {
                const INDEX s = small.back();
                small.pop_back();
                const INDEX l = large.back();
                aliasProbability[s] = (double) scaled[s];
                alias[s] = l;
                scaled[l] = (scaled[l] + scaled[s]) - 1;
                if (scaled[l] < 1) {
                    large.pop_back();
                    small.push_back(l);
                }
            }
            for (const INDEX i : large) aliasProbability[i] = 1.0, alias[i] = i;
            for (const INDEX i : small) aliasProbability[i] = 1.0, alias[i] = i; // rounding leftovers
        }

        ROOT_DISTRIBUTION type = ROOT_DISTRIBUTION::UNIFORM;
        Nodes candidates;
        std::vector<long double> weights;
        long double total = 0;
        std::vector<INDEX> indexOf;
        std::vector<double> aliasProbability;
        std::vector<INDEX> alias;
    };

} // namespace hops_root

#endif //HOPS_HOPSROOTDISTRIBUTION_H
