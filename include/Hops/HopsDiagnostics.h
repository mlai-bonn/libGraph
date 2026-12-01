//
// ChoPS extensions of Hops: run diagnostics (Theorem "exact moments" and Proposition "stratification" of the ChoPS
// paper): acceptance rate alpha, relative variance rho, weight dispersion kappa = alpha (rho + 1), the pooled and the
// stratified variance with the standard errors of the estimate, and a tail diagnostic (the largest observed weights).
//

#ifndef HOPS_HOPSDIAGNOSTICS_H
#define HOPS_HOPSDIAGNOSTICS_H

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>
#include <vector>
#include "typedefs.h"

namespace hops_diagnostics {

    /// The `capacity` largest distinct non-zero sample values with their multiplicities. Equal weights are equal
    /// values (the sampler's weights are exp of integer log values), so a "weight class" is a distinct value.
    /// Add is one comparison for values below the current threshold. Merging the trackers of several threads is exact:
    /// a value among the global top `capacity` is among the top `capacity` of every thread that saw it.
    struct TailTracker {
        size_t capacity = 0;
        std::vector<std::pair<long double, UInt64>> top; ///< descending by value

        explicit TailTracker(const size_t capacity = 0) : capacity(capacity) {}

        void Add(const long double value, const UInt64 count = 1) {
            if (capacity == 0 || count == 0) return;
            if (top.size() == capacity && value < top.back().first) return;
            auto it = std::lower_bound(top.begin(), top.end(), value, [](const auto& entry, const long double v) { return entry.first > v; });
            if (it != top.end() && it->first == value) {
                it->second += count;
                return;
            }
            top.insert(it, {value, count});
            if (top.size() > capacity) top.pop_back();
        }

        void Merge(const TailTracker& other) {
            for (const auto& [value, count] : other.top) Add(value, count);
        }
    };

    /// Summary statistics of a run from the moments of the samples X (scaled, i.e. what the estimate averages).
    struct Summary {
        UInt64 samples = 0;
        UInt64 nonZero = 0;
        long double estimate = 0;
        long double acceptanceRate = 0;      ///< alpha = fraction of non-zero samples
        long double relativeVariance = 0;    ///< rho = Var[X] / E[X]^2 (plug-in)
        long double weightDispersion = 0;    ///< kappa = alpha (rho + 1), the ratio of arithmetic and harmonic mean of the weights
        long double pooledVariance = 0;      ///< per-sample variance, plug-in (/N), as hopsStd
        long double standardError = 0;       ///< sqrt(pooledVariance / N): the standard error of i.i.d. sampling
        long double stratifiedVariance = std::numeric_limits<long double>::quiet_NaN();  ///< N Var(stratified estimate), estimated
        long double stratifiedStandardError = std::numeric_limits<long double>::quiet_NaN();
        long double maxWeight = 0;           ///< largest observed sample value
        UInt64 maxWeightCount = 0;           ///< how many samples had it
        long double maxWeightShare = 0;      ///< share of sum X carried by the largest weight class
        long double topWeightsShare = 0;     ///< share of sum X carried by the `tail.capacity` largest weight classes
    };

    /// sum, sumOfSquares: of the scaled samples; stratifiedWithin: sum over the strata (root candidates) of the
    /// unbiased within-stratum variances of the scaled samples divided by |R|^2, i.e. sum_v s_v^2 for the unscaled
    /// samples Y_v; perStratum: samples per stratum (M, 0 for i.i.d. runs); strata: |R|.
    inline Summary Summarise(const UInt64 samples, const UInt64 nonZero, const long double sum, const long double sumOfSquares,
                             const TailTracker& tail, const UInt64 perStratum = 0, const long double stratifiedWithin = 0,
                             const long double strata = 0) {
        Summary s;
        s.samples = samples;
        s.nonZero = nonZero;
        if (samples == 0) return s;
        const long double N = (long double) samples;
        const long double mean = sum / N;
        const long double second = sumOfSquares / N;
        s.estimate = mean;
        s.acceptanceRate = (long double) nonZero / N;
        const long double variance = std::max<long double>(second - mean * mean, 0);
        s.pooledVariance = variance;
        s.standardError = std::sqrt(variance / N);
        if (mean > 0) {
            s.relativeVariance = variance / (mean * mean);
            s.weightDispersion = s.acceptanceRate * second / (mean * mean);
        }
        if (perStratum >= 2) {
            // Var(sum_v Ybar_v) = sum_v Var(Y_v) / M, estimated by sum_v s_v^2 / M; per sample: N times that
            s.stratifiedStandardError = std::sqrt(std::max<long double>(stratifiedWithin, 0) / (long double) perStratum);
            s.stratifiedVariance = N * std::max<long double>(stratifiedWithin, 0) / (long double) perStratum;
        }
        (void) strata;
        if (!tail.top.empty() && sum > 0) {
            s.maxWeight = tail.top.front().first;
            s.maxWeightCount = tail.top.front().second;
            s.maxWeightShare = s.maxWeight * (long double) s.maxWeightCount / sum;
            long double topSum = 0;
            for (const auto& [value, count] : tail.top) topSum += value * (long double) count;
            s.topWeightsShare = topSum / sum;
        }
        return s;
    }

    /// the unbiased variance of the M values of one stratum from their sum and sum of squares (0 for M < 2)
    inline long double WithinVariance(const long double sum, const long double sumOfSquares, const UInt64 M) {
        if (M < 2) return 0;
        const long double m = (long double) M;
        const long double v = (sumOfSquares - sum * sum / m) / (m - 1);
        return v > 0 ? v : 0;
    }

} // namespace hops_diagnostics

#endif //HOPS_HOPSDIAGNOSTICS_H
