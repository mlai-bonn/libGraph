// This file shows how to use the libGraph graph library


#include <iostream>
#include <string>
#include "GraphDataStructures/GraphBase.h"

// Creating Simple (Unlabeled) Graphs
void unlabeled_graphs() {

    // Triangle
    std::string name = "Triangle";
    auto triangle = GraphStruct(name, (INDEX) 0);
    // Adding nodes
    for (int i = 0; i < 3; ++i) {
        triangle.AddNode();
    }
    // Adding edges
    triangle.AddEdge(0, 1);
    triangle.AddEdge(1, 2);
    triangle.AddEdge(2, 0);
    // Printing the graph
    std::cout << triangle << std::endl;
}

void labeled_graphs() {

    //Triangle
    std::string name = "Triangle";
    auto triangle = GraphStruct(name, (INDEX) 0);
    // Adding nodes
    for (int i = 0; i < 3; ++i) {
        triangle.AddNode();
    }
    const Labels labels{1,1,2};
    triangle.SetLabels(&labels);
    // Adding edges
    triangle.AddEdge(0, 1);
    triangle.AddEdge(1, 2);
    triangle.AddEdge(2, 0);
    // Printing the graph
    std::cout << triangle << std::endl;

}

// main function to run the examples

int main() {
    unlabeled_graphs();
    labeled_graphs();
    return 0;

}

