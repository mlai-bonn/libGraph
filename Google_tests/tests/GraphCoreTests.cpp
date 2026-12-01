//
// Created by florian on 26.10.23.
//

#include <chrono>
#include <filesystem>
#include <iostream>
#include <random>
#include <set>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "libGraph.h"
#include "test_utils.h"

TEST(GraphCoreTestSuite, ExampleCoreRandomAlgorithmErdosRenyi){
    const std::string out_dir = libgraph_test::OutDir("ExampleCoreRandomAlgorithmErdosRenyi");
    GraphStruct graph = SimplePatterns::ErdosRenyi(1000, 20000, 0, true);
    auto coreRandomAlgorithm = CoreRandomAlgorithm(graph);
    CoreAlgorithmParameters parameters = {.generator_size = 5};
    coreRandomAlgorithm.Run(parameters);
    parameters.core_evaluation.save(out_dir, "cores", ".csv");
    parameters.detailed_evaluation.save(out_dir, "details_random_core_" + graph.GetName(), ".csv");
    EXPECT_EQ(parameters.core_nodes.size(), graph.nodes());

    parameters = {.generator_size = 5, .core_iterations = 10};
    coreRandomAlgorithm.Run(parameters);
    parameters.core_evaluation.save(out_dir, "cores", ".csv");
    EXPECT_EQ(parameters.core_nodes.size(), graph.nodes());

    parameters = {.generator_size = 1};
    coreRandomAlgorithm.Run(parameters);
    EXPECT_EQ(parameters.core_nodes.size(), 0);
}

TEST(GraphCoreTestSuite, ExampleCoreGrowAlgorithmErdosRenyi){
    const std::string out_dir = libgraph_test::OutDir("ExampleCoreGrowAlgorithmErdosRenyi");
    GraphStruct graph = SimplePatterns::ErdosRenyi(1000, 20000, 0, true);
    auto coreGrowAlgorithm = CoreGrowAlgorithm(graph);
    CoreGrowAlgorithmParameters parameters = {.num_runs = 10, .grow_steps = 5, .core_percentage = 0.9};
    coreGrowAlgorithm.Run(parameters);
    parameters.core_evaluation.save(out_dir, "cores", ".csv");
    parameters.detailed_evaluation.save(out_dir, "details_grow_core_" + graph.GetName(), ".csv");
    EXPECT_EQ(parameters.core_nodes.size(), graph.nodes());
}

