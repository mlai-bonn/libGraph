//
// Created by Florian on 16.03.2021.
//

#ifndef HOPS_EVALUATION_H
#define HOPS_EVALUATION_H

#include <iostream>
#include <utility>
#include <vector>
#include <chrono>
#include <fstream>
#include <filesystem>
#include <limits>
#include <map>
#include <cmath>
#include <ctime>
#include <string>
#include <sstream>
#include <iomanip>
#include "GraphDataStructures/GraphBase.h"
#include "HopsParameters.h"
#include "HopsDiagnostics.h"
#include "../GraphStaticFunctions.h"
#include "../io/StaticFunctions.h"
#include "../io/FileEvaluation.h"


/// The result of one Hops run. It keeps copies of the graph and pattern properties it reports (P-47/C5-16:
/// it used to keep raw pointers, and Automorphisms passed a local copy, so print()/save() read freed memory).
class Evaluation {
public:
    Evaluation() = default;
    Evaluation(const GraphStruct& graph, const GraphStruct& pattern, const RunParameters& runParameters)
        : threads(runParameters.thread_num), seed(runParameters.seed), parameters(runParameters),
          graphName(graph.GetName()), graphNodes(graph.nodes()), graphEdges(graph.edges()),
          patternName(pattern.GetName()), patternNodes(pattern.nodes()), patternEdges(pattern.edges()),
          patternIsTree(GraphFunctions::CheckTree(pattern)) {
        snapShotTimes = runParameters.runtime;
    };
    double HopsRuntime() const{return (double)(hopsRuntime.count())/1000000.0;};
    long double hopsEstimation = 0;
    /// the variance of one sample of the estimator, n^2 (E[X^2] - E[X]^2) with n the number of root images
    /// (C5-17: it used to be the raw second moment). The name is kept for compatibility.
    long double hopsStd = 0;
    int threads = 0;
    int seed = 0;
    std::map<size_t, size_t> estimationMap;
    std::vector<double> snapShotTimes;
    std::vector<long double> snapshots;
    std::vector<long double> snapShotErrors;
    std::vector<UInt64> snapshotIterations;
    UInt64 hopsIterations = 0;
    UInt64 hopsZeroIterations = 0;

    //Time vars
    std::chrono::microseconds loadingTime{};
    std::chrono::microseconds preprocessingTime{};
    std::chrono::microseconds hopsRuntime{};
    std::chrono::microseconds evaluationRuntime{};

    //Run parameters (labelType is the label type the run actually used)
    RunParameters parameters;

    // the graph and the pattern of the run
    std::string graphName;
    INDEX graphNodes = 0;
    INDEX graphEdges = 0;
    std::string patternName;
    INDEX patternNodes = 0;
    INDEX patternEdges = 0;
    bool patternIsTree = false;

    // ---- ChoPS extensions (filled by ESTIMATION runs) ----
    /// alpha, rho, kappa, pooled and stratified variance, standard errors, tail of the plain samples
    hops_diagnostics::Summary diagnostics;
    /// the largest weight classes (value of the scaled sample, count), descending; only with RunParameters::diagnostics
    std::vector<std::pair<long double, UInt64>> topWeights;
    /// |R| and the plan that was used (root and arcs of the spanning tree)
    INDEX rootCandidates = 0;
    std::string plan;
    /// re-weighted (Rao-Blackwellised) estimate of the same run and its diagnostics (RunParameters::reweighting)
    bool reweighted = false;
    long double rbEstimation = 0;
    hops_diagnostics::Summary rbDiagnostics;
    /// order of the automorphism group whose orbits were used, and whether it is all of Aut(H)
    UInt64 rbGroupOrder = 0;
    bool rbFullGroup = true;
    /// pilot plan ranking: estimated second moments S_pi of RunParameters::candidate_plans, their standard errors and
    /// the index of the smallest estimate (-1 without candidates)
    std::vector<long double> planSecondMoments;
    std::vector<long double> planSecondMomentErrors;
    int bestPlan = -1;
    /// sums of the scaled samples of every chunk of an i.i.d. run (RunParameters::record_chunk_sums)
    std::vector<long double> chunkSums;

    /// the diagnostic section of print() and the extra CSV columns are written
    bool ExtendedOutput() const {
        return parameters.diagnostics || parameters.reweighting != REWEIGHTING::NONE || !parameters.candidate_plans.empty();
    }

    /// relative change between consecutive snapshots; computed once (C5-18: print() appended them again on
    /// every call, and save() without print() wrote []). 0 when both snapshots are 0, inf when only the later is.
    void ComputeSnapshotErrors() {
        snapShotErrors.clear();
        for (size_t i = 1; i < snapshots.size(); ++i) {
            const long double difference = std::abs(snapshots[i - 1] - snapshots[i]);
            if (snapshots[i] == 0) {
                snapShotErrors.emplace_back(difference == 0 ? 0 : std::numeric_limits<long double>::infinity());
            } else {
                snapShotErrors.emplace_back(difference / std::abs(snapshots[i]));
            }
        }
    }

    void print(HOPS_TYPE hopsType = HOPS_TYPE::ESTIMATION) const {
        switch (hopsType) {
            case HOPS_TYPE::ESTIMATION:
                std::cout << "////////////////////////////////////////////////////////////////////////////////////////////" << '\n';
                std::cout << "\t" << "Graph: " << graphName << '\n';
                std::cout << "\t" << "Pattern: " << patternName << '\n';
                if (parameters.labelType != LABEL_TYPE::UNLABELED) {
                    std::cout << "\t" << "Labeled embedding" << '\n';
                }
                else{
                    std::cout << "\t" << "Unlabeled embedding" << '\n';
                }
                std::cout << "\t" << "Estimation: " << hopsEstimation << '\n';
                std::cout << "\t" << "HopsVariance: " << hopsStd << '\n';
                std::cout << "\t" << "Iterations per Node: " << (parameters.iteration_per_node.empty() ? 0 : parameters.iteration_per_node.back()) << '\n';
                std::cout << "\t" << "Overall Iterations: " << hopsIterations << '\n';
                std::cout << "\t" << "NonZeroIterations: " << hopsIterations - hopsZeroIterations << '\n';
                std::cout << "\t" << "ZeroIterations: " << hopsZeroIterations << '\n';
                std::cout << "---Parallelization---" << '\n';
                std::cout << "\t" << "Threads: " << parameters.thread_num << '\n';
                std::cout << "---Runtime Performance---" << '\n';
                std::cout << "\t" << "HopsRuntime: " << (double) hopsRuntime.count() / 1000000 << " seconds" << '\n';
                std::cout << "\t" << "Iterations/second: " << (double) hopsIterations / ((double) hopsRuntime.count() / 1000000) << '\n';
                std::cout << "\t" << "Iterations/(Threads * second): " << (double) hopsIterations / ((double) hopsRuntime.count() / 1000000 * parameters.thread_num) << '\n';
                std::cout << "\t" << "NonZeroIterations/second: " << (double) (hopsIterations - hopsZeroIterations) / ((double) hopsRuntime.count() / 1000000) << '\n';
                std::cout << "\t" << "PreprocessingTime: " << (double) preprocessingTime.count() / 1000000 << " seconds" << '\n';
                std::cout << "\t" << "EvaluationRuntime: " << (double) evaluationRuntime.count() / 1000000 << " seconds" << '\n';

                std::cout << "---Additional Evaluation---" << '\n';
                std::cout << "\t" << "Snapshot Times: " << '\n';
                StaticFunctionsLib::print(snapShotTimes);
                std::cout << "\t" << "Snapshot Iterations: " << '\n';
                StaticFunctionsLib::print(snapshotIterations);
                std::cout << "\t" << "Snapshot Values: " << '\n';
                StaticFunctionsLib::print(snapshots);
                std::cout << "\t" << "Snapshots Errors: " << '\n';
                StaticFunctionsLib::print(snapShotErrors);
                std::cout << "\t" << "Distinct Estimation Values: " << '\n';
                std::cout << StaticFunctionsLib::mapToString(estimationMap) << '\n';
                if (ExtendedOutput()) {
                    PrintDiagnostics();
                }
                break;
            case HOPS_TYPE::GRAPH_EDIT_DISTANCE:
                std::cout << "////////////////////////////////////////////////////////////////////////////////////////////" << '\n';
                std::cout << "\t" << "Graph: " << graphName << '\n';
                std::cout << "\t" << "Pattern: " << patternName << '\n';
                if (parameters.labelType != LABEL_TYPE::UNLABELED) {
                    std::cout << "\t" << "Labeled embedding" << '\n';
                }
                else{
                    std::cout << "\t" << "Unlabeled embedding" << '\n';
                }
                std::cout << "\t" << "ApproximatedGED: " << hopsEstimation << '\n';
                std::cout << "\t" << "Iterations: " << hopsIterations << '\n';
                std::cout << "---Parallelization---" << '\n';
                std::cout << "\t" << "Threads:" << parameters.thread_num << '\n';
                std::cout << "---Runtime Performance---" << '\n';
                std::cout << "\t" << "HopsRuntime: " << (double) hopsRuntime.count() / 1000000 << " seconds" << '\n';
                std::cout << "\t" << "Iterations/second: " << (double) hopsIterations / ((double) hopsRuntime.count() / 1000000) << '\n';
                std::cout << "\t" << "Iterations/(Threads * second): " << (double) hopsIterations / ((double) hopsRuntime.count() / 1000000 * parameters.thread_num) << '\n';
                std::cout << "\t" << "PreprocessingTime: " << (double) preprocessingTime.count() / 1000000 << " seconds" << '\n';
                break;
        }
        std::cout << std::flush;
    };

    void PrintDiagnostics() const {
        const auto& d = diagnostics;
        std::cout << "---Diagnostics---" << '\n';
        std::cout << "\t" << "Plan: " << plan << " (root candidates " << rootCandidates << ", root distribution "
                  << hops_options::ToString(parameters.root_distribution) << ")" << '\n';
        std::cout << "\t" << "AcceptanceRate (alpha): " << d.acceptanceRate << '\n';
        std::cout << "\t" << "RelativeVariance (rho): " << d.relativeVariance << '\n';
        std::cout << "\t" << "WeightDispersion (kappa = alpha (rho + 1)): " << d.weightDispersion << '\n';
        std::cout << "\t" << "StandardError (i.i.d.): " << d.standardError << '\n';
        std::cout << "\t" << "StandardError (stratified): " << d.stratifiedStandardError << '\n';
        std::cout << "\t" << "StratifiedVariance (per sample): " << d.stratifiedVariance << '\n';
        std::cout << "\t" << "MaxWeight: " << d.maxWeight << " (" << d.maxWeightCount << " samples, share " << d.maxWeightShare << ")" << '\n';
        std::cout << "\t" << "TopWeightsShare (" << topWeights.size() << " classes): " << d.topWeightsShare << '\n';
        if (reweighted) {
            std::cout << "\t" << "Reweighting: " << hops_options::ToString(parameters.reweighting) << " (group order " << rbGroupOrder
                      << (rbFullGroup ? ", Aut(H)" : ", stabiliser subgroup") << ")" << '\n';
            std::cout << "\t" << "RBEstimation: " << rbEstimation << '\n';
            std::cout << "\t" << "RBRelativeVariance: " << rbDiagnostics.relativeVariance << '\n';
            std::cout << "\t" << "RBStandardError (i.i.d.): " << rbDiagnostics.standardError << '\n';
            std::cout << "\t" << "RBStandardError (stratified): " << rbDiagnostics.stratifiedStandardError << '\n';
        }
        for (size_t i = 0; i < planSecondMoments.size(); ++i) {
            std::cout << "\t" << "CandidatePlan " << i << ": S = " << planSecondMoments[i] << " +- " << planSecondMomentErrors[i]
                      << (static_cast<int>(i) == bestPlan ? " (smallest)" : "") << '\n';
        }
    }

    /// the extra CSV columns (only written when ExtendedOutput())
    void DiagnosticColumns(std::vector<std::string>& header, std::vector<std::string>& values) const {
        auto num = [](const long double x) {
            std::ostringstream out;
            out << std::setprecision(17) << x;
            return out.str();
        };
        const auto& d = diagnostics;
        std::vector<long double> top;
        for (const auto& [value, count] : topWeights) {
            top.push_back(value);
            top.push_back((long double) count);
        }
        header.insert(header.end(), {"Plan", "RootDistribution", "RootCandidates", "AcceptanceRate", "RelativeVariance",
                                     "WeightDispersion", "StandardError", "StratifiedVariance", "StratifiedStandardError",
                                     "MaxWeight", "MaxWeightCount", "MaxWeightShare", "TopWeightsShare", "TopWeights",
                                     "Reweighting", "RBGroupOrder", "RBEstimation", "RBRelativeVariance", "RBStandardError",
                                     "RBStratifiedStandardError", "PlanSecondMoments", "PlanSecondMomentErrors", "BestPlan"});
        values.insert(values.end(), {plan, hops_options::ToString(parameters.root_distribution), std::to_string(rootCandidates),
                                     num(d.acceptanceRate), num(d.relativeVariance), num(d.weightDispersion), num(d.standardError),
                                     num(d.stratifiedVariance), num(d.stratifiedStandardError), num(d.maxWeight),
                                     std::to_string(d.maxWeightCount), num(d.maxWeightShare), num(d.topWeightsShare),
                                     StaticFunctionsLib::vectorToString(top, ' '),
                                     hops_options::ToString(reweighted ? parameters.reweighting : REWEIGHTING::NONE),
                                     std::to_string(rbGroupOrder), num(rbEstimation), num(rbDiagnostics.relativeVariance),
                                     num(rbDiagnostics.standardError), num(rbDiagnostics.stratifiedStandardError),
                                     StaticFunctionsLib::vectorToString(planSecondMoments, ' '),
                                     StaticFunctionsLib::vectorToString(planSecondMomentErrors, ' '), std::to_string(bestPlan)});
    }

    void save(const std::string& Path) const {
        FileEvaluation fileEvaluation = FileEvaluation(Path, graphName, ".hops");
        const double hopsTime = (double) hopsRuntime.count() / 1000000;
        const double evaluationTime = (double) evaluationRuntime.count() / 1000000;
        // get timestamp
        std::time_t t = std::time(nullptr);
        std::vector<std::string> header = {"TimeStamp", "Graph", "Size", "Edges", "PatternName", "PatternSize",
                                          "PatternEdges", "IsPatternTree", "Threads", "HopsTime",
                                          "HopsCount", "HopsIterationsPerNode", "HopsIterations", "Zero", "NonZero",
                                          "HopsIterations/second","Zero/second", "NonZero/second", "PreprocessingTime", "EvaluationTime", "SnapshotTimes", "SnapshotIterations",
                                          "Snapshots", "SnapshotErrors"};
        std::vector<std::string> values = {std::to_string(t), graphName, std::to_string(graphNodes), std::to_string(graphEdges), patternName, std::to_string(patternNodes),
                                          std::to_string(patternEdges), std::to_string(patternIsTree), std::to_string(threads), std::to_string(hopsTime),
                                          std::to_string(hopsEstimation), std::to_string(parameters.iteration_per_node.empty() ? 0 : parameters.iteration_per_node.back()), std::to_string(hopsIterations), std::to_string(hopsZeroIterations), std::to_string(hopsIterations - hopsZeroIterations),
                                          std::to_string((double) hopsIterations/hopsTime), std::to_string((double ) hopsZeroIterations/hopsTime), std::to_string((double)(hopsIterations - hopsZeroIterations)/hopsTime),
                                          // C5-18: this column used to get hopsTime
                                          std::to_string((double) preprocessingTime.count() / 1000000), std::to_string(evaluationTime),
                                          // vectors are written space-separated, so they stay one CSV field (C5-33)
                                          StaticFunctionsLib::vectorToString(snapShotTimes, ' '), StaticFunctionsLib::vectorToString(snapshotIterations, ' '),
                                          StaticFunctionsLib::vectorToString(snapshots, ' '), StaticFunctionsLib::vectorToString(snapShotErrors, ' ')};
        // ChoPS extensions: extra columns only when requested, so the default header (and appending to existing
        // result files) is unchanged
        if (ExtendedOutput()) {
            DiagnosticColumns(header, values);
        }
        fileEvaluation.headerValueInsert(header, values);
        fileEvaluation.save();
   };


};
#endif
