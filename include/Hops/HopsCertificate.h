//
// ChoPS extensions of Hops: the a-priori certificate V_pi >= E[X^2] (Theorem "bounds on rho" (iii) of the ChoPS paper)
// and the doubling median-of-means stopping rule that turns any V >= E[X^2] into an (eps, delta)-approximation
// without distributional assumptions (Proposition "confidence statements" (b), full rule in the supplement).
//

#ifndef HOPS_HOPSCERTIFICATE_H
#define HOPS_HOPSCERTIFICATE_H

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <stdexcept>
#include <vector>
#include "GraphDataStructures/GraphBase.h"
#include "HopsPlan.h"
#include "Hops.h"

namespace hops_certificate {

    /// V_pi = sum_{v in R} (1/q(v)) g_r(v) with g_u(v) = f_u(d(v)) prod_{children u'} sum_{x in N(v)} g_{u'}(x),
    /// f_r(d) = d^(c(r)), f_u(d) = (d-1)^(c(u)) (falling factorials), i.e. the sum of D_pi over all homomorphisms of
    /// the spanning tree with root image in R, weighted by the inverse root probability (for q uniform on R this is
    /// |R| sum ... as in the theorem; the pointwise bound w_pi <= D_pi / q holds for every q). O(k (n + m)) operations.
    ///
    /// Arithmetic: long double. All terms are non-negative, so the computed value has relative rounding error at most
    /// gamma = (k (Delta + k + 2) + |R| + 2) * 2^-63; the result is multiplied by (1 + 2 gamma) so that it is an upper
    /// bound of the exact value whenever no overflow occurs. Overflow: long double reaches about 1.19e4932, far beyond
    /// n^2 Delta^(2k-2) for any graph that fits in memory (e.g. n = 1e9, Delta = 1e8, k = 64 gives 1e1026); if a value
    /// does overflow the result is +infinity, which is still a valid (useless) bound.
    /// Unlabelled plans only (labelled runs: throws).
    /// inverseRootProbability(v): 1/q(v) for v in candidates.
    inline long double CertificateV(const GraphStruct& graph, const hops_plan::Plan& plan, const Nodes& candidates,
                                    const std::function<long double(NodeId)>& inverseRootProbability) {
        if (plan.labelled) throw std::invalid_argument("CertificateV: labelled plans are not supported");
        const INDEX n = graph.nodes();
        const INDEX k = plan.k;
        // children per pattern vertex
        std::vector<std::vector<NodeId>> children(k);
        for (NodeId u = 0; u < k; ++u) {
            if (plan.parent[u] != hops_plan::no_node) children[plan.parent[u]].push_back(u);
        }
        std::vector<std::vector<long double>> g(k);
        // process the order backwards: children before parents
        for (INDEX i = k; i-- > 0;) {
            const NodeId u = plan.order[i];
            const INDEX c = children[u].size();
            std::vector<long double> values(n, 0);
            for (NodeId v = 0; v < n; ++v) {
                const long double d = (long double) graph.degree(v);
                long double value = u == plan.root ? hops_plan::FallingFactorial(d, c) : (d >= 1 ? hops_plan::FallingFactorial(d - 1, c) : 0);
                if (k == 1) value = 1;
                for (const NodeId child : children[u]) {
                    if (value == 0) break;
                    long double sum = 0;
                    for (const NodeId x : graph.get_neighbors(v)) sum += g[child][x];
                    value *= sum;
                }
                values[v] = value;
            }
            g[u] = std::move(values);
            for (const NodeId child : children[u]) {
                std::vector<long double>().swap(g[child]); // free the child level
            }
        }
        long double v = 0;
        for (const NodeId r : candidates) v += inverseRootProbability(r) * g[plan.root][r];
        const long double unit = std::ldexp(1.0L, -63);
        const long double gamma = ((long double) k * ((long double) graph.maxDegree + (long double) k + 2) + (long double) candidates.size() + 2) * unit;
        return v * (1 + 2 * gamma);
    }

    /// The doubling median-of-means rule. Round i = 1, 2, ...: b_i = 2^i b0, t_i = ceil(8 ln(i (i+1) / delta)) groups of
    /// b_i samples, mu_i = median of the group means, h_i = 2 sqrt(V / b_i); stop as soon as h_i <= eps (mu_i - h_i).
    /// If V >= E[X^2] and mu > 0, then with probability >= 1 - delta the output satisfies |mu_i - mu| <= eps mu.
    /// Samples are drawn in chunks of b0 i.i.d. samples; chunk j is always the same sample block (the caller seeds it
    /// from j), and the groups of round i are consecutive runs of 2^i chunks, so samples are reused across rounds (which
    /// the union bound over rounds allows) but the groups within one round are disjoint.
    struct StoppingResult {
        long double estimate = 0;   ///< the median of means of the last round
        long double halfWidth = 0;  ///< h_i of the last round (|estimate - mu| <= halfWidth with prob. >= 1 - delta)
        UInt64 samples = 0;         ///< samples drawn (b0 * number of chunks)
        UInt64 groupSize = 0;       ///< b_i of the last round
        UInt64 groups = 0;          ///< t_i of the last round
        int rounds = 0;
        bool stopped = false;       ///< false: maxSamples or maxRounds was reached before the rule stopped
    };

    /// drawChunks(first, count) must return the sums of the chunks first .. first+count-1 (count sums).
    inline StoppingResult DoublingMedianOfMeans(const std::function<std::vector<long double>(UInt64, UInt64)>& drawChunks,
                                                const long double V, const double eps, const double delta, const UInt64 b0,
                                                const UInt64 maxSamples = std::numeric_limits<UInt64>::max(), const int maxRounds = 60) {
        if (!(eps > 0) || !(delta > 0 && delta < 1) || b0 == 0 || !(V >= 0)) {
            throw std::invalid_argument("DoublingMedianOfMeans: needs eps > 0, 0 < delta < 1, b0 >= 1 and V >= 0");
        }
        StoppingResult result;
        std::vector<long double> chunks;
        for (int i = 1; i <= maxRounds; ++i) {
            const UInt64 per = UInt64{1} << i;
            const UInt64 t = (UInt64) std::ceil(8.0 * std::log((double) i * (double) (i + 1) / delta));
            const UInt64 need = t * per;
            if (need > chunks.size()) {
                if ((long double) need * (long double) b0 > (long double) maxSamples) break;
                const std::vector<long double> more = drawChunks(chunks.size(), need - chunks.size());
                if (more.size() != need - chunks.size()) throw std::runtime_error("DoublingMedianOfMeans: wrong number of chunks");
                chunks.insert(chunks.end(), more.begin(), more.end());
            }
            const long double b = (long double) per * (long double) b0;
            std::vector<long double> means(t);
            for (UInt64 j = 0; j < t; ++j) {
                long double sum = 0;
                for (UInt64 c = j * per; c < (j + 1) * per; ++c) sum += chunks[c];
                means[j] = sum / b;
            }
            // lower median: if it misses mu by more than h, at least t/2 group means do
            std::nth_element(means.begin(), means.begin() + (std::ptrdiff_t) ((t - 1) / 2), means.end());
            const long double median = means[(t - 1) / 2];
            const long double h = 2 * std::sqrt(V / b);
            result.estimate = median;
            result.halfWidth = h;
            result.samples = (UInt64) chunks.size() * b0;
            result.groupSize = per * b0;
            result.groups = t;
            result.rounds = i;
            if (h <= (long double) eps * (median - h)) {
                result.stopped = true;
                return result;
            }
        }
        return result;
    }

    /// The certified run of Proposition "confidence statements" (b) on a Hops object: V = V_pi of the run's plan
    /// (CertificateV, unlabelled runs with the uniform root only), then the doubling median-of-means rule with chunks of
    /// b0 i.i.d. samples drawn by Hops::Run (iid_iterations, chunk j seeded from (seed, j), so every chunk is drawn once).
    /// base: the run parameters (plan, seed, threads, ...); its budget fields are overwritten. The estimate is of
    /// emb(H, G) (divide by |Aut(H)| for subgraphs). certificate receives V.
    inline StoppingResult CertifiedRun(Hops& hops, const size_t graphId, GraphStruct& pattern, RunParameters base, const double eps,
                                       const double delta, const UInt64 b0, long double& certificate,
                                       const UInt64 maxSamples = std::numeric_limits<UInt64>::max()) {
        if (base.root_distribution != ROOT_DISTRIBUTION::UNIFORM || base.labelType != LABEL_TYPE::UNLABELED) {
            throw std::invalid_argument("CertifiedRun: the certificate is implemented for unlabelled runs with the uniform root");
        }
        base.runtime.clear();
        base.reweighting = REWEIGHTING::NONE;
        base.candidate_plans.clear();
        base.record_chunk_sums = true;
        base.iid_chunk_size = b0;
        base.print = false;
        base.save = false;
        // a probe run fixes the plan and R
        RunParameters probe = base;
        probe.iid_iterations = 1;
        probe.record_chunk_sums = false;
        hops.Run(graphId, pattern, probe);
        const Nodes candidates = hops.GetRootCandidates();
        if (candidates.empty()) {
            certificate = 0;
            StoppingResult empty;
            empty.stopped = true;
            return empty;
        }
        const hops_plan::Plan plan(pattern, hops.GetSpanningTree(), false);
        const long double nR = (long double) candidates.size();
        certificate = CertificateV(hops.GetGraphs()[graphId], plan, candidates, [nR](NodeId) { return nR; });
        const auto draw = [&](const UInt64 first, const UInt64 count) {
            RunParameters p = base;
            p.iid_first_chunk = first;
            p.iid_iterations = count * b0;
            hops.Run(graphId, pattern, p);
            return hops.hopsEvaluation.chunkSums;
        };
        return DoublingMedianOfMeans(draw, certificate, eps, delta, b0, maxSamples);
    }

} // namespace hops_certificate

#endif //HOPS_HOPSCERTIFICATE_H
