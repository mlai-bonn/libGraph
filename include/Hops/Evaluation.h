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
#include "GraphDataStructures/GraphBase.h"
#include "HopsParameters.h"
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

    void save(const std::string& Path) const {
        FileEvaluation fileEvaluation = FileEvaluation(Path, graphName, ".hops");
        const double hopsTime = (double) hopsRuntime.count() / 1000000;
        const double evaluationTime = (double) evaluationRuntime.count() / 1000000;
        // get timestamp
        std::time_t t = std::time(nullptr);
        fileEvaluation.headerValueInsert({"TimeStamp", "Graph", "Size", "Edges", "PatternName", "PatternSize",
                                          "PatternEdges", "IsPatternTree", "Threads", "HopsTime",
                                          "HopsCount", "HopsIterationsPerNode", "HopsIterations", "Zero", "NonZero",
                                          "HopsIterations/second","Zero/second", "NonZero/second", "PreprocessingTime", "EvaluationTime", "SnapshotTimes", "SnapshotIterations",
                                          "Snapshots", "SnapshotErrors"},
                                         {std::to_string(t), graphName, std::to_string(graphNodes), std::to_string(graphEdges), patternName, std::to_string(patternNodes),
                                          std::to_string(patternEdges), std::to_string(patternIsTree), std::to_string(threads), std::to_string(hopsTime),
                                          std::to_string(hopsEstimation), std::to_string(parameters.iteration_per_node.empty() ? 0 : parameters.iteration_per_node.back()), std::to_string(hopsIterations), std::to_string(hopsZeroIterations), std::to_string(hopsIterations - hopsZeroIterations),
                                          std::to_string((double) hopsIterations/hopsTime), std::to_string((double ) hopsZeroIterations/hopsTime), std::to_string((double)(hopsIterations - hopsZeroIterations)/hopsTime),
                                          // C5-18: this column used to get hopsTime
                                          std::to_string((double) preprocessingTime.count() / 1000000), std::to_string(evaluationTime),
                                          // vectors are written space-separated, so they stay one CSV field (C5-33)
                                          StaticFunctionsLib::vectorToString(snapShotTimes, ' '), StaticFunctionsLib::vectorToString(snapshotIterations, ' '),
                                          StaticFunctionsLib::vectorToString(snapshots, ' '), StaticFunctionsLib::vectorToString(snapShotErrors, ' ')});
        fileEvaluation.save();
   };


};
#endif
