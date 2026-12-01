//
// Created by florian on 15.12.21.
//

#ifndef SIMPLEPATTERNS_H
#define SIMPLEPATTERNS_H


#include <random>
#include <string>
#include <vector>
#include "GraphDataStructures/GraphBase.h"

/**
 * Small example graphs. T is any graph type with a T(name, (INDEX) size) constructor
 * (GraphStruct by default, e.g. SimplePatterns::Circle(5) or SimplePatterns::Circle<UDataGraph>(5)).
 * The optional labels must have one entry per node; num_labels is kept for compatibility and unused.
 */
class SimplePatterns {
public:
    template<typename T = GraphStruct>
    static T Circle(int size, const Labels* labels = nullptr, int num_labels = 2);
    template<typename T = GraphStruct>
    static T StarGraph(int size, const Labels* labels = nullptr, int num_labels = 2);
    template<typename T = GraphStruct>
    static T Triangle(const Labels* labels = nullptr, int num_labels = 2);
    template<typename T = GraphStruct>
    static T MaxPreClosure(int i, Labels *labels = nullptr, int num_labels = 2);

    template<typename T = GraphStruct>
    static T FullyConnected(int i, const Labels* labels = nullptr, int num_labels = 2);

    template<typename T = GraphStruct>
    static T DoubleTriangle(const Labels *labels = nullptr, int num_labels = 2);

    /// Path with i edges, i.e. i + 1 nodes 0 - 1 - ... - i (labels, if given, need i + 1 entries).
    template<typename T = GraphStruct>
    static T Path(int i, Labels *labels = nullptr, int num_labels = 2);
    template<typename T = GraphStruct>
    static T ErdosRenyi(int size, int edges, int seed = 0, bool connected = false);

    template<typename T = GraphStruct>
    static T FullyBipartite(int partitionASize, int partitionBSize);

private:
    // Data graphs (UDataGraph, DDataGraph) hide the two-argument AddEdge; add an edge with empty data there.
    template<typename T>
    static void add_edge(T& G, NodeId source, NodeId destination) {
        if constexpr (requires { G.AddEdge(source, destination); }) {
            G.AddEdge(source, destination);
        } else {
            G.AddEdge(source, destination, std::vector<double>{}, true);
        }
    }
};

template<typename T>
inline T SimplePatterns::Triangle(const Labels* labels, int num_labels) {
    return Circle<T>(3, labels, num_labels);
}

template<typename T>
inline T SimplePatterns::DoubleTriangle(const Labels* labels, int /*num_labels*/) {
    T G = T("double_triangle", (INDEX) 4);
    add_edge(G, 0, 1);
    add_edge(G, 0, 2);
    add_edge(G, 1, 2);
    add_edge(G, 1, 3);
    add_edge(G, 2,3);
    G.SetName("double_triangle");
    if (labels != nullptr){
        G.SetLabels(labels);
        G.SetName(G.GetName() + "_labels_");
        for (auto l : *labels) {
            G.SetName(G.GetName() + std::to_string(l));
        }
    }


    return G;
}

template<typename T>
inline T SimplePatterns::FullyConnected(int i, const Labels* labels, int /*num_labels*/) {
    T G = T("fully_connected", (INDEX) i);
    for (int j = 0; j < i; ++j) {
        for (int k = j + 1; k < i; ++k) {
            add_edge(G, j, k);
        }
    }
    G.SetName("fully_connected");
    if (labels != nullptr){
        G.SetLabels(labels);
        G.SetName(G.GetName() + "_labels_");
        for (auto l : *labels) {
            G.SetName(G.GetName() +std::to_string(l));
        }
    }
    return G;
}

template<typename T>
inline T SimplePatterns::Path(int i, Labels *labels, int /*num_labels*/) {
    T G = T("path_" + std::to_string(i), (INDEX) (i + 1));
    for (int j = 0; j < i; ++j) {
        add_edge(G, j, j + 1);
    }
    G.SetName("path_" + std::to_string(i));
    G.SetType(GraphType::TREE);

    if (labels != nullptr){
        G.SetLabels(labels);
        G.SetName(G.GetName() + "_labels_");
        for (auto l : *labels) {
            G.SetName(G.GetName() + std::to_string(l));
        }
    }
    return G;
}

template<typename T>
inline T SimplePatterns::Circle(int size, const Labels *labels, int /*num_labels*/) {
    T G = T("circle_" + std::to_string(size), (INDEX) size);
    for (int i = 0; i < size; ++i) {
        add_edge(G, i, (i + 1) % size);
    }
    G.SetName("circle_" + std::to_string(size));
    G.SetType(GraphType::OUTERPLANAR);
    if (labels != nullptr){
        G.SetLabels(labels);
        G.SetName(G.GetName() + "_labels_");
        for (auto l : *labels) {
            G.SetName(G.GetName() + std::to_string(l));
        }
    }
    return G;
}

template<typename T>
inline T SimplePatterns::StarGraph(int size, const Labels *labels, int /*num_labels*/) {
    T G = T("star_" + std::to_string(size), (INDEX) size);
    for (int i = 0; i < size - 1; ++i) {
        add_edge(G, 0, i + 1);
    }
    G.SetName("star_" + std::to_string(size));
    G.SetType(GraphType::TREE);
    if (labels != nullptr){
        G.SetLabels(labels);
        G.SetName(G.GetName() + "_labels_");
        for (auto l : *labels) {
            G.SetName(G.GetName() + std::to_string(l));
        }
    }
    return G;
}

template<typename T>
inline T SimplePatterns::ErdosRenyi(int size, int edges, int seed, bool connected) {
    std::mt19937_64 gen(seed);
    T G = T("erdos_renyi_" + std::to_string(size) + "_" + std::to_string(edges), (INDEX) size);
    if (connected){
        int max_tries = 1000000;
        int tries = 0;
        while (!G.GetConnectivity() && tries < max_tries) {
            G = T("erdos_renyi_" + std::to_string(size) + "_" + std::to_string(edges), (INDEX) size);
            while (G.edges() < static_cast<INDEX>(edges)) {
                int src = std::uniform_int_distribution<int>(0, size - 1)(gen);
                int dst = std::uniform_int_distribution<int>(0, size - 1)(gen);
                if (src != dst) {
                    add_edge(G, src, dst);
                }
            }
            ++tries;
        }
    }
    else {
        while (G.edges() < static_cast<INDEX>(edges)) {
            int src = std::uniform_int_distribution<int>(0, size - 1)(gen);
            int dst = std::uniform_int_distribution<int>(0, size - 1)(gen);
            if (src != dst) {
                add_edge(G, src, dst);
            }
        }
    }
    G.SetName("erdos_renyi_" + std::to_string(size) + "_" + std::to_string(edges));
    return G;
}

template<typename T>
inline T SimplePatterns::MaxPreClosure(int i, Labels *labels, int /*num_labels*/) {
    T G = T("max_pre_closure_" + std::to_string(i), (INDEX) (4 + 2 * i));
    add_edge(G, 0, 2);
    add_edge(G, 0, 3);
    add_edge(G, 1, 2);
    add_edge(G, 1, 3);
    for (int j = 0; j < i; ++j) {
        add_edge(G, 2*j + 2, 2*j + 4);
        add_edge(G, 2*j + 2, 2*j + 5);
        add_edge(G, 2*j + 3, 2*j + 4);
        add_edge(G, 2*j + 3, 2*j + 5);
    }
    G.SetName("max_pre_closure_" + std::to_string(i));
    if (labels != nullptr){
        G.SetLabels(labels);
        G.SetName(G.GetName() + "_labels_");
        for (auto l : *labels) {
            G.SetName(G.GetName() + std::to_string(l));
        }
    }
    return G;
}

template<typename T>
inline T SimplePatterns::FullyBipartite(int partitionASize, int partitionBSize) {
    T G = T("fully_bipartite_" + std::to_string(partitionASize) + "_" + std::to_string(partitionBSize), (INDEX) (partitionASize + partitionBSize));
    for (int i = 0; i < partitionASize; ++i) {
        for (int j = partitionASize; j < partitionASize + partitionBSize; ++j) {
            add_edge(G, i, j);
        }
    }
    G.SetName("fully_bipartite_" + std::to_string(partitionASize) + "_" + std::to_string(partitionBSize));
    return G;
}


#endif //SIMPLEPATTERNS_H
