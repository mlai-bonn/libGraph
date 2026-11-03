//
// Created by florian on 17.10.23.
//
// This file contains the algorithm from the paper "Constant approximation algorithms for embedding
//_graph metrics into trees and outerplanar graphs" by Chepoi, Dragan, Newman, Rabinovich and Vaxès.

#ifndef LIBGRAPH_TREEEMBEDDING_H
#define LIBGRAPH_TREEEMBEDDING_H

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include "Layering.h"
#include "../Graph/GraphAlgorithms.h"
#include "Algorithms/Graph/SpanningTrees.h"
#include "io/FileEvaluation.h"

enum class ApproximationType{
    RANDOM_SPANNING_TREES,
    OUTERPLANAR_SPANNING_GRAPHS,
    LAYERING_TREE,
};

/**
 * @brief Parameters and results of EvaluateApproximations::Evaluation
 * @param approximationType OUTERPLANAR_SPANNING_GRAPHS is not implemented and throws std::invalid_argument
 * @param output_path directory for the result files; empty (the default) writes no file. It is created if missing.
 * @param print print a summary to std::cout
 * The fields after `print` are outputs. Pairs (i, j) with i != j that are unreachable in the graph are skipped.
 * Pairs that are reachable in the graph but not in the approximation (e.g. the layering tree covers only the
 * component of its root) are counted in `unreachable_in_approximation` and left out of the error statistics.
 */
struct ParametersEvaluation{
    ApproximationType approximationType = ApproximationType::LAYERING_TREE;
    int seed = 0;
    int root_node_id = -1;
    int tree_number = 1;
    bool store_all = false;
    std::string output_path;
    bool print = false;

    // Output
    INDEX false_distances = 0;
    INDEX correct_distances = 0;
    INDEX unreachable_in_approximation = 0;
    INDEX absolute_error = 0;
    double mean_error = 0.0;
    double mean_relative_error = 0.0;
    int minimum_error = 0;
    int maximum_error = 0;
};



class EvaluateApproximations {

public:
    explicit EvaluateApproximations(GraphStruct &graph) : _graph(graph) {}

    void Evaluation(ParametersEvaluation& params);

private:
    GraphStruct& _graph;
};

inline void EvaluateApproximations::Evaluation(ParametersEvaluation &params) {
    if (params.approximationType == ApproximationType::OUTERPLANAR_SPANNING_GRAPHS) {
        throw std::invalid_argument("EvaluateApproximations: OUTERPLANAR_SPANNING_GRAPHS is not implemented");
    }
    constexpr INDEX unreachable = std::numeric_limits<INDEX>::max();
    // for each node run a BFS in the _graph and in the approximation and compare the results
    std::mt19937_64 generator(params.seed);
    std::vector<INDEX> graphDistances;
    std::vector<INDEX> approximationDistances;
    std::vector<INDEX> spanningTreeDistances;
    LayeringTree layeringTree;
    std::vector<GraphStruct> spanningTrees;
    std::vector<bool> visited;
    std::vector<INDEX> distances;
    const INDEX n = _graph.nodes();
    // make a case distinction for the approximation type
    switch (params.approximationType) {
        case ApproximationType::RANDOM_SPANNING_TREES:
            // run the random spanning tree approximation
            for (int i = 0; i < params.tree_number && n > 0; ++i){
                spanningTrees.emplace_back();
                NodeId root_node = std::uniform_int_distribution<NodeId>(0, n - 1)(generator);
                BFSSpanningTree(_graph, spanningTrees.back(), root_node, visited, distances, false, params.seed + i);
            }
            break;
        case ApproximationType::LAYERING_TREE:
            // run the layering tree approximation
            layeringTree = LayeringTree(_graph, params.seed, static_cast<NodeId>(params.root_node_id));
            break;
        case ApproximationType::OUTERPLANAR_SPANNING_GRAPHS:
            break;
    }

    std::vector<std::vector<std::pair<INDEX, INDEX>>> distance_matrix;
    INDEX false_distances = 0;
    INDEX correct_distances = 0;
    INDEX unreachable_in_approximation = 0;
    double relative_error = 0.0;
    INDEX absolute_error = 0;
    int minimum_error = std::numeric_limits<int>::max();
    int maximum_error = std::numeric_limits<int>::min();

    if (params.store_all){
        distance_matrix = std::vector<std::vector<std::pair<INDEX, INDEX>>>(n, std::vector<std::pair<INDEX, INDEX>>(n, {0, 0}));
    }

    for (NodeId i = 0; i < n; ++i) {
        GraphFunctions::BFSDistances(_graph, i, graphDistances);
        switch (params.approximationType) {
            case ApproximationType::RANDOM_SPANNING_TREES:
                approximationDistances.assign(n, unreachable);
                for (auto& spanningTree : spanningTrees){
                    GraphFunctions::BFSDistances(spanningTree, i, spanningTreeDistances);
                    for (NodeId j = 0; j < n; ++j) {
                        approximationDistances[j] = std::min(approximationDistances[j], spanningTreeDistances[j]);
                    }
                }
                break;
            case ApproximationType::LAYERING_TREE:
                GraphFunctions::BFSDistances(layeringTree.tree, i, approximationDistances);
                break;
            case ApproximationType::OUTERPLANAR_SPANNING_GRAPHS:
                break;
        }

        for (NodeId j = 0; j < n; ++j) {
            // count only pairs of distinct nodes that are connected in the graph
            if (graphDistances[j] == 0 || graphDistances[j] == unreachable) {
                continue;
            }
            if (params.store_all) {
                distance_matrix[i][j] = {graphDistances[j], approximationDistances[j]};
            }
            if (approximationDistances[j] == unreachable) {
                ++unreachable_in_approximation;
                continue;
            }
            if (graphDistances[j] != approximationDistances[j]) {
                ++false_distances;
            } else {
                ++correct_distances;
            }
            if (graphDistances[j] > approximationDistances[j]) {
                absolute_error += graphDistances[j] - approximationDistances[j];
            } else {
                absolute_error += approximationDistances[j] - graphDistances[j];
            }
            const int error = (int) graphDistances[j] - (int) approximationDistances[j];
            minimum_error = std::min(minimum_error, error);
            maximum_error = std::max(maximum_error, error);
            relative_error += (double) approximationDistances[j] / (double) graphDistances[j];
        }
    }

    const INDEX compared = false_distances + correct_distances;
    params.false_distances = false_distances;
    params.correct_distances = correct_distances;
    params.unreachable_in_approximation = unreachable_in_approximation;
    params.absolute_error = absolute_error;
    params.mean_error = compared == 0 ? 0.0 : (double) absolute_error / (double) compared;
    params.mean_relative_error = compared == 0 ? 0.0 : relative_error / (double) compared;
    params.minimum_error = compared == 0 ? 0 : minimum_error;
    params.maximum_error = compared == 0 ? 0 : maximum_error;

    if (params.print) {
        switch (params.approximationType) {
            case ApproximationType::RANDOM_SPANNING_TREES:
                std::cout << "Random Spanning Tree Evaluation" << '\n';
                std::cout << "Number of spanning trees: " << params.tree_number << '\n';
                break;
            case ApproximationType::LAYERING_TREE:
                std::cout << "Root node: " << layeringTree.layeringPartition.root_node_id() << '\n';
                std::cout << "Layering Tree Evaluation" << '\n';
                break;
            case ApproximationType::OUTERPLANAR_SPANNING_GRAPHS:
                break;
        }
        std::cout << "Number of false distances: " << params.false_distances << '\n';
        std::cout << "Number of correct distances: " << params.correct_distances << '\n';
        std::cout << "Pairs unreachable in the approximation: " << params.unreachable_in_approximation << '\n';
        std::cout << "Absolute error: " << params.absolute_error << '\n';
        std::cout << "Mean absolute error: " << params.mean_error << '\n';
        std::cout << "Mean relative error: " << params.mean_relative_error << '\n';
        std::cout << "Minimum error: " << params.minimum_error << '\n';
        std::cout << "Maximum error: " << params.maximum_error << std::endl;
    }

    if (params.output_path.empty()) {
        return;
    }
    // store all values to file using FileEvaluation
    std::filesystem::create_directories(params.output_path);
    std::string out_dir = params.output_path;
    if (out_dir.back() != '/') {
        out_dir += '/';
    }
    FileEvaluation evaluation;
    std::string filename;
    std::vector<std::string> all_headers;
    std::vector<std::string> all_values;
    switch (params.approximationType) {
        case ApproximationType::RANDOM_SPANNING_TREES:
            evaluation = FileEvaluation(out_dir, "random_spanning_trees_evaluation");
            all_headers = {"Number of Spanning Trees"};
            all_values = {std::to_string(params.tree_number)};
            filename = out_dir + "random_spanning_trees_distance_matrix.csv";
            break;
        case ApproximationType::LAYERING_TREE:
            evaluation = FileEvaluation(out_dir, "layering_tree_evaluation");
            all_headers = {"Root Node"};
            all_values = {std::to_string(layeringTree.layeringPartition.root_node_id())};
            filename = out_dir + "layering_tree_distance_matrix.csv";
            break;
        case ApproximationType::OUTERPLANAR_SPANNING_GRAPHS:
            break;
    }
    const std::vector<std::string> headers = {"False Distances", "Correct Distances", "Absolute Error", "Mean Absolute Error",
                                              "Mean Relative Error", "Minimum Error", "Maximum Error"};
    const std::vector<std::string> values = {std::to_string(params.false_distances), std::to_string(params.correct_distances),
                                             std::to_string(params.absolute_error), std::to_string(params.mean_error),
                                             std::to_string(params.mean_relative_error), std::to_string(params.minimum_error),
                                             std::to_string(params.maximum_error)};
    all_headers.insert(all_headers.end(), headers.begin(), headers.end());
    all_values.insert(all_values.end(), values.begin(), values.end());
    evaluation.headerValueInsert(all_headers, all_values);
    evaluation.save();

    // if store all is true save the distance matrix
    if (params.store_all){
        std::ofstream file(filename);
        for (NodeId i = 0; i < n; ++i){
            for (NodeId j = 0; j < n; ++j){
                file << "(" << distance_matrix[i][j].first << ";" << distance_matrix[i][j].second << ")" << ",";
            }
            file << '\n';
        }
    }
}



#endif //LIBGRAPH_TREEEMBEDDING_H
