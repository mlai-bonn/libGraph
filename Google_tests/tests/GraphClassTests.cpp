//
// Created by florian on 24.10.23.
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

TEST(GraphConstructorTestSuite, ExampleDefaultGraphConstructor){
    GraphStruct graph = GraphStruct();

    EXPECT_EQ(graph.nodes(), 0);
    EXPECT_EQ(graph.edges(), 0);
}

TEST(GraphConstructorTestSuite, ExampleGraphConstructor){
    GraphStruct graph = GraphStruct("g", (INDEX) 10);

    EXPECT_EQ(graph.nodes(), 10);
    EXPECT_EQ(graph.edges(), 0);
}

TEST(GraphNodesTestSuite, ExampleAddNode){
    GraphStruct graph = GraphStruct("g", (INDEX) 10);

    graph.AddNode();

    EXPECT_EQ(graph.nodes(), 11);
    EXPECT_EQ(graph.edges(), 0);
}

TEST(GraphNodesTestSuite, ExampleAddNodes){
    GraphStruct graph = GraphStruct("g", (INDEX) 10);

    graph.AddNodes(10);

    EXPECT_EQ(graph.nodes(), 20);
    EXPECT_EQ(graph.edges(), 0);
}

TEST(GraphEdgesTestSuite, ExampleAddEdge){
    GraphStruct graph = GraphStruct("g", (INDEX) 10);

    graph.AddEdge(0, 1);

    EXPECT_EQ(graph.nodes(), 10);
    EXPECT_EQ(graph.edges(), 1);
    EXPECT_EQ(graph.IsEdge(0, 1), true);
    EXPECT_EQ(graph.degree(0), 1);
    EXPECT_EQ(graph.degree(1), 1);
    for (int i = 2; i < graph.nodes(); ++i) {
        EXPECT_EQ(graph.degree(i), 0);
    }
}
TEST(GraphEdgesTestSuite, ExampleAddEdgeNoCheck){
    GraphStruct graph = GraphStruct("g", (INDEX) 10);

    graph.AddEdge(0, 1, false);

    EXPECT_EQ(graph.nodes(), 10);
    EXPECT_EQ(graph.edges(), 1);
    EXPECT_EQ(graph.IsEdge(0, 1), true);
    EXPECT_EQ(graph.degree(0), 1);
    EXPECT_EQ(graph.degree(1), 1);
    for (int i = 2; i < graph.nodes(); ++i) {
        EXPECT_EQ(graph.degree(i), 0);
    }
}

TEST(GraphEdgesTestSuite, ExampleRemoveEdge){
    GraphStruct graph = GraphStruct("g", (INDEX) 10);

    graph.AddEdge(0, 1);
    graph.RemoveEdge(0, 1);

    EXPECT_EQ(graph.nodes(), 10);
    EXPECT_EQ(graph.edges(), 0);
    EXPECT_EQ(graph.IsEdge(0, 1), false);
    for (int i = 0; i < graph.nodes(); ++i) {
        EXPECT_EQ(graph.degree(i), 0);
    }
}

TEST(GraphEdgesTestSuite, ExampleCopy){
    GraphStruct graph = GraphStruct("g", (INDEX) 10);

    GraphStruct copy = graph;
    copy.AddEdge(0, 1);
    EXPECT_EQ(graph.nodes(), 10);
    EXPECT_EQ(graph.edges(), 0);
    EXPECT_EQ(copy.nodes(), 10);
    EXPECT_EQ(copy.edges(), 1);
    graph.AddEdge(1,2);
    EXPECT_EQ(graph.edges(), 1);
    EXPECT_EQ(copy.edges(), 1);
}

TEST(GraphIteratorsTestSuite, ExampleIterateOverNodes){
    GraphStruct graph = GraphStruct("g", (INDEX) 10);

    graph.AddEdge(0, 1);

    int counter = 0;
    for (auto node : graph){
        EXPECT_EQ(node, counter);
        ++counter;
    }
}

TEST(GraphIteratorsTestSuite, ExampleEdgeIterator){
    GraphStruct no_edges = GraphStruct("g", (INDEX) 100);
    int counter = 0;
    // Iterate over edges
    for (auto edge = no_edges.first_edge(); edge != no_edges.last_edge(); ++edge) {
        ++counter;
    }

    GraphStruct graph = GraphStruct("g", (INDEX) 10);

    graph.AddEdge(0, 1);
    graph.AddEdge(0, 2);
    graph.AddEdge(8, 9);



    counter = 0;
    std::vector<std::pair<NodeId, NodeId> > edges = {{0, 1}, {0, 2}, {8, 9}};
    GraphStruct::EdgeIterator edge = graph.first_edge();
    NodeId last_edge = graph.last_edge();
    EXPECT_EQ(edges[0], *edge);
    EXPECT_EQ(last_edge, 10);
    ++edge;
    EXPECT_EQ(edges[1], *edge);
    ++edge;
    EXPECT_EQ(edges[2], *edge);
    ++edge;
    for (auto edge = graph.first_edge(); edge != graph.last_edge(); ++edge){
        EXPECT_EQ(edges[counter], *edge);
        ++counter;
    }
}

// Benchmark (100M nodes, several GB of memory, too heavy for CI and sanitizer runs).
// Run explicitly with --gtest_also_run_disabled_tests --gtest_filter='*ExampleRuntimeIterator'.
TEST(GraphIteratorsTestSuite, DISABLED_ExampleRuntimeIterator){
    INDEX graph_size = 100000000;
    GraphStruct graph = GraphStruct("g", (INDEX) (graph_size));

    // iterator runtime for nodes
    auto start = std::chrono::high_resolution_clock::now();
    std::vector<NodeId> nodes;
    for (auto node : graph){
        nodes.emplace_back(node);
    }
    auto iterator_time = std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::high_resolution_clock::now() - start).count();
    std::cout << "Iterator time for nodes: " << ((double) iterator_time / 1e9) << std::endl;
    EXPECT_EQ(nodes.size(), graph_size);

    start = std::chrono::high_resolution_clock::now();
    nodes.clear();
    for(NodeId i = 0; i < graph.nodes(); ++i){
        nodes.emplace_back(i);
    }
    auto for_time = std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::high_resolution_clock::now() - start).count();
    std::cout << "For time for nodes: " << ((double) for_time / 1e9) << std::endl;
    EXPECT_EQ(nodes.size(), graph_size);
    std::cout << "For loop is " << (double) iterator_time / (double) for_time << " times faster than the iterator" << std::endl;

    std::mt19937_64 generator(0);
    for (int i = 0; i < 1000; ++i) {
        for (int j = 0; j < 100; ++j) {
            graph.AddEdge(i, std::uniform_int_distribution<NodeId>(0, graph_size - 1)(generator));
        }
    }
    EXPECT_EQ(graph.edges(), 100000);

    std::vector<std::pair<NodeId, NodeId>> edges;
    start = std::chrono::high_resolution_clock::now();
    for (NodeId i = 0; i < graph.nodes(); ++i) {
        for (int j = 0; j < graph.degree(i); ++j) {
            NodeId neighbor = graph[i][j];
            edges.emplace_back(i, neighbor);
        }
    }
    auto edge_for_time = std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::high_resolution_clock::now() - start).count();
    std::cout << "Num Edges:" << edges.size() << std::endl;
    EXPECT_EQ(graph.edges()*2, edges.size());

    edges.clear();
    start = std::chrono::high_resolution_clock::now();
    for (auto i : graph) {
        for (int j = 0; j < graph.degree(i); ++j) {
            NodeId neighbor = graph[i][j];
            edges.emplace_back(i, neighbor);
        }
    }
    auto edge_node_iterator = std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::high_resolution_clock::now() - start).count();
    std::cout << "Num Edges:" << edges.size() << std::endl;
    EXPECT_EQ(graph.edges()*2, edges.size());

    edges.clear();
    start = std::chrono::high_resolution_clock::now();
    for (NodeId i = 0; i < graph.nodes(); ++i) {
        for (auto neighbor = graph.beginN(i); neighbor != graph.endN(i);++neighbor) {
            NodeId n = *neighbor;
            edges.emplace_back(i, n);
        }
    }
    auto neighbor_iterator_time = std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::high_resolution_clock::now() - start).count();
    std::cout << "Num Edges:" << edges.size() << std::endl;
    EXPECT_EQ(graph.edges()*2, edges.size());

    edges.clear();
    start = std::chrono::high_resolution_clock::now();
    for (auto node : graph) {
        for (auto neighbor = graph.beginN(node); neighbor != graph.endN(node);++neighbor) {
            NodeId n = *neighbor;
            edges.emplace_back(node, n);
        }
    }
    auto node_neighbor_iterator_time = std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::high_resolution_clock::now() - start).count();
    std::cout << "Num Edges:" << edges.size() << std::endl;
    EXPECT_EQ(graph.edges()*2, edges.size());

    edges.clear();
    start = std::chrono::high_resolution_clock::now();
    for (auto edge = graph.first_edge(); edge != graph.last_edge(); ++edge) {
        edges.emplace_back(edge.srcId, edge.dstId);
    }
    auto edge_iterator_time = std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::high_resolution_clock::now() - start).count();
    std::cout << "Num Edges:" << edges.size() << std::endl;
    EXPECT_EQ(graph.edges(), edges.size());

    edges.clear();
    start = std::chrono::high_resolution_clock::now();
    for (auto edge = graph.first_edge_directed(); edge != graph.last_edge_directed(); ++edge) {
        edges.emplace_back(edge.srcId, edge.dstId);
    }
    auto edge_iterator_directed_time = std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::high_resolution_clock::now() - start).count();
    std::cout << "Num Edges:" << edges.size() << std::endl;
    EXPECT_EQ(graph.edges()*2, edges.size());

    std::cout << "Iterating over all edges (for loop) is: " << (double) edge_for_time / (double) 1e9 << std::endl;
    std::cout << "Iterating over all edges (node iterator) is: " << (double) edge_node_iterator / (double) 1e9 << std::endl;
    std::cout << "Iterating over all edges (for loop + neighbor iterator): " << (double) neighbor_iterator_time / (double) 1e9 << std::endl;
    std::cout << "Iterating over all edges (node iterator + neighbor iterator): " << (double) node_neighbor_iterator_time / (double) 1e9 << std::endl;
    std::cout << "Iterating over all edges (undirected edge iterator): " << (double) edge_iterator_time / (double) 1e9 << std::endl;
    std::cout << "Iterating over all edges (directed edge iterator): " << (double) edge_iterator_directed_time / (double) 1e9 << std::endl;

    // NeighborIterators
}


