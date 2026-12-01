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

TEST(OuterplanarSubgraphsTestSuite, ExampleOuterplanarDFSCircle){
    GraphStruct circle = SimplePatterns::Circle(4);

    OuterplanarSubgraphDFS outerplanarSubgraphDFS = OuterplanarSubgraphDFS(circle);
    OuterPlanarSubgraphMitchell outerPlanarSubgraphMitchell = OuterPlanarSubgraphMitchell(circle);
    GraphStruct o1;
    outerplanarSubgraphDFS.generate(o1,0, false);
    //GraphStruct& o2 = outerPlanarSubgraphMitchell.subgraph(0, false);
    EXPECT_EQ(o1.nodes(), circle.nodes());
    EXPECT_EQ(o1.edges(), circle.edges());
    //EXPECT_EQ(o2.nodes(), circle.nodes());
    //EXPECT_EQ(o2.edges(), circle.edges());
    // the same edges
    for(auto edge = circle.first_edge(); edge != circle.last_edge(); ++edge){
        EXPECT_EQ(o1.IsEdge((*edge).first, (*edge).second), true);
        //EXPECT_EQ(o2.IsEdge((*edge).first, (*edge).second), true);
    }
}

TEST(OuterplanarSubgraphsTestSuite, ExampleOuterplanarDFSCircleWithDiagonals){
    GraphStruct circle_diagonals = SimplePatterns::Circle(10);
    for(int i = 1; i < 9; ++i){
        circle_diagonals.AddEdge(0, i);
    }

    OuterplanarSubgraphDFS outerplanarSubgraphDFS = OuterplanarSubgraphDFS(circle_diagonals);
    GraphStruct o1;
    outerplanarSubgraphDFS.generate(o1, 0, false);
    //GraphStruct& o2 = outerPlanarSubgraphMitchell.subgraph(0, false);
    EXPECT_EQ(o1.nodes(), circle_diagonals.nodes());
    EXPECT_EQ(o1.edges(), circle_diagonals.edges());
    //EXPECT_EQ(o2.nodes(), circle.nodes());
    //EXPECT_EQ(o2.edges(), circle.edges());
    // the same edges
    for(auto edge = circle_diagonals.first_edge(); edge != circle_diagonals.last_edge(); ++edge){
        EXPECT_EQ(o1.IsEdge((*edge).first, (*edge).second), true);
        //EXPECT_EQ(o2.IsEdge((*edge).first, (*edge).second), true);
    }
}


TEST(OuterplanarSubgraphsTestSuite, ExampleOuterplanarDFSDoubleTriangle){
    GraphStruct doubleTriangle = SimplePatterns::DoubleTriangle();

    OuterplanarSubgraphDFS outerplanarSubgraphDFS = OuterplanarSubgraphDFS(doubleTriangle);
    OuterPlanarSubgraphMitchell outerPlanarSubgraphMitchell = OuterPlanarSubgraphMitchell(doubleTriangle);
    GraphStruct o1;
    outerplanarSubgraphDFS.generate(o1, 0, false);
    //GraphStruct& o2 = outerPlanarSubgraphMitchell.subgraph(0, false);
    EXPECT_EQ(o1.nodes(), doubleTriangle.nodes());
    EXPECT_EQ(o1.edges(), doubleTriangle.edges());
    //EXPECT_EQ(o2.nodes(), doubleTriangle.nodes());
    //EXPECT_EQ(o2.edges(), doubleTriangle.edges());
    // the same edges
    for(auto edge = doubleTriangle.first_edge(); edge != doubleTriangle.last_edge(); ++edge){
        EXPECT_EQ(o1.IsEdge((*edge).first, (*edge).second), true);
        //EXPECT_EQ(o2.IsEdge((*edge).first, (*edge).second), true);
    }
}

TEST(OuterplanarSubgraphsTestSuite, ExampleOuterplanarDFSFullyBipartite){
    GraphStruct fullyBipartite = SimplePatterns::FullyBipartite(2,3);
    OuterplanarSubgraphDFS outerplanarSubgraphDFS = OuterplanarSubgraphDFS(fullyBipartite);
    //OuterPlanarSubgraphMitchell outerPlanarSubgraphMitchell = OuterPlanarSubgraphMitchell(fullyBipartite);
    GraphStruct o1;
    outerplanarSubgraphDFS.generate(o1, 0, false);
    //GraphStruct o2 = outerPlanarSubgraphMitchell.subgraph(0, false);
    EXPECT_EQ(o1.edges(), 5);
    //EXPECT_EQ(o2.edges(), 5);
}

TEST(OuterplanarSubgraphDataTestSuite, ExampleOuterplanarSubgraphData){
    int size = 3;
    int circle_number = 4;
    GraphStruct n_circles = GraphStruct("n_circles", (INDEX) (circle_number*(size - 1) + 1));
    for(int i = 0; i < circle_number; ++i){
        for(int j = 0; j < size; ++j){
            n_circles.AddEdge(i*(size - 1) + j, i*(size - 1) + (j + 1) % size);
        }
    }
    OuterplanarGraphData outerplanarGraphData = OuterplanarGraphData(n_circles);
    EXPECT_EQ(outerplanarGraphData.nodes(), n_circles.nodes());
    EXPECT_EQ(outerplanarGraphData.edges(), n_circles.edges());
    EXPECT_EQ(outerplanarGraphData.Components.size(), circle_number);
}

TEST(OuterplanarSubgraphDataTestSuite, ExampleDetailedTest) {
    int seed = 0;
    int nodes = 10;
    int edges = 15;
    std::vector<int> neighbors = std::vector<int>();
    int nonOuterPlanarNumber = 0;
    std::vector<int> nonOuterPlanarSeeds;
    int nonMaximalNumber = 0;
    std::vector<int> nonMaximalSeeds;

    std::vector<double> maximalEdges;
    std::vector<double> nonMaximalEdgeNumPerCent;
    std::vector<double> outerPlanarEdgeNum;
    std::vector<double> maximalEdgesNum;
    std::vector<double> algorithmMissingEdges;
    std::vector<double> missingEdgesNum;
    size_t outerplanar_runtime = 0;
    size_t outerplanar_structure_runtime = 0;
    OuterplanarGraphStatistics statistics = OuterplanarGraphStatistics();
    auto graph = SimplePatterns::ErdosRenyi(nodes, edges, seed, true);
    const std::string out_dir = libgraph_test::OutDir("ExampleDetailedTest");
    // save graph as edge list to file
    graph.Save({.graphPath = out_dir, .Name = "erdos_renyi", .Format = GraphFormat::EDGES});

    auto start = std::chrono::high_resolution_clock::now();
    auto subgraphGeneration = OuterplanarSubgraphDFS(graph);
    GraphStruct o1;
    subgraphGeneration.generate(o1, seed, false);

    outerplanar_runtime += std::chrono::duration_cast<std::chrono::microseconds>(
            std::chrono::high_resolution_clock::now() - start).count();

    start = std::chrono::high_resolution_clock::now();
    OuterplanarGraphData outerplanarSubgraph = OuterplanarGraphData(o1);
    outerplanar_structure_runtime += std::chrono::duration_cast<std::chrono::microseconds>(
            std::chrono::high_resolution_clock::now() - start).count();
    outerplanarSubgraph.Save({.graphPath = out_dir, .Name = "erdos_renyi_outerplanar_subgraph", .Format = GraphFormat::EDGES});

    //Check outerplanarity + quality
    GraphAlgorithms::CheckingOuterpanarity(graph, o1, nonOuterPlanarNumber,
                          nonMaximalNumber,
                          nonOuterPlanarSeeds,
                          nonMaximalSeeds, algorithmMissingEdges, maximalEdges,
                          seed);
    maximalEdgesNum.emplace_back(o1.edges() + algorithmMissingEdges.back());
    nonMaximalEdgeNumPerCent.emplace_back(
            (double) (o1.edges()) /
            ((double) o1.edges() + algorithmMissingEdges.back()) * 100.0);
    missingEdgesNum.emplace_back(algorithmMissingEdges.back());

    statistics += OuterplanarGraphStatistics(o1);
    outerPlanarEdgeNum.emplace_back(o1.edges());
    EXPECT_EQ(graph.GetConnectivity(), true);
    EXPECT_EQ(nonOuterPlanarNumber, 0);
}

TEST(OuterplanarSubgraphDataTestSuite, ExampleOuterplanarGraphData) {
    // load CA-GrQc graph
    const std::string path = libgraph_test::ExternalDataDir() + "RealWorld/Collaboration/CA-GrQc_component.bin";
    if (!std::filesystem::exists(path)) {
        GTEST_SKIP() << "external data file missing: " << path << " (set LIBGRAPH_TEST_DATA)";
    }
    GraphStruct graph = GraphStruct(path);
    OuterplanarSubgraphDFS outerplanarSubgraphDFS = OuterplanarSubgraphDFS(graph);
    std::vector<GraphStruct> subgraphs;
    std::vector<OuterplanarGraphData> subgraphs_extended;
    outerplanarSubgraphDFS.subgraphs_extended(10, subgraphs_extended, 0);
    outerplanarSubgraphDFS.subgraphs(10, subgraphs, 0);

    for (int i = 0; i < 10; ++i) {
        EXPECT_EQ(subgraphs[i].nodes(), subgraphs_extended[i].nodes());
        EXPECT_EQ(subgraphs[i].edges(), subgraphs_extended[i].edges());
    }

}


