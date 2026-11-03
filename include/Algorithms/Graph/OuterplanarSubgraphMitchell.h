//
// Created by florian on 26.10.23.
//

#ifndef GOOGLE_TESTS_OUTERPLANARSUBGRAPHMITCHELL_H
#define GOOGLE_TESTS_OUTERPLANARSUBGRAPHMITCHELL_H

#include <iostream>
#include <random>
#include <utility>
#include <vector>
#include "Algorithms/Graph/GraphAlgorithms.h"
#include "Algorithms/Graph/OuterplanarSubgraph.h"
#include "Algorithms/Graph/SpanningTrees.h"

/**
 * @brief Random maximal outerplanar spanning subgraph, tested with Mitchell's outerplanarity reduction.
 * @details generate() keeps a random BFS spanning forest of the graph (a forest is outerplanar), then tries the
 * remaining edges in random order and keeps an edge if the biconnected component that contains it stays outerplanar.
 * That test is Mitchell's degree-2 reduction (GraphAlgorithms::IsOuterPlanar restricted to the component of the
 * edge). Because outerplanarity is closed under edge deletion, an edge rejected once can never be added later, so
 * the result is a maximal outerplanar subgraph: it has the nodes of the graph, every edge is an edge of the graph,
 * and adding any further edge of the graph breaks outerplanarity.
 *
 * Every call to generate() is independent (no state is kept between calls) and deterministic for a fixed seed.
 * Cost: O(m) candidate edges, each tested on its biconnected component, i.e. O(m * (n + m)) in the worst case.
 *
 * This replaces the former triangulation-forest implementation, which returned edges not in the graph, dropped
 * bridges and could not be called twice (PLAN.md P-33).
 */
class OuterPlanarSubgraphMitchell : public OuterplanarSubgraph {
public:
    explicit OuterPlanarSubgraphMitchell(const GraphStruct& graph) : OuterplanarSubgraph(graph) {}
    void generate(GraphStruct& subgraph, int seed, bool print) override;
};

inline void OuterPlanarSubgraphMitchell::generate(GraphStruct& subgraph, int seed, bool print) {
    const INDEX n = _graph.nodes();
    subgraph.Reset(n);
    subgraph.SetType(GraphType::OUTERPLANAR);
    if (n == 0) {
        return;
    }
    std::mt19937_64 generator(seed);

    // a random spanning forest: always outerplanar, and it keeps the subgraph's components equal to the graph's
    GraphStruct tree;
    std::vector<bool> visited;
    std::vector<INDEX> distances;
    BFSSpanningTree(_graph, tree, static_cast<NodeId>(-1), visited, distances, false, seed);
    std::vector<std::pair<NodeId, NodeId>> candidates;
    for (NodeId u = 0; u < n; ++u) {
        for (NodeId v : _graph.get_neighbors(u)) {
            if (u < v) {
                if (tree.IsEdge(u, v)) {
                    subgraph.AddEdge(u, v);
                } else {
                    candidates.emplace_back(u, v);
                }
            }
        }
    }

    // the other edges in random order
    for (INDEX i = 0; i + 1 < candidates.size(); ++i) {
        std::swap(candidates[i], candidates[std::uniform_int_distribution<INDEX>(i, candidates.size() - 1)(generator)]);
    }
    INDEX kept = 0;
    for (const auto& [u, v] : candidates) {
        subgraph.AddEdge(u, v);
        // only the biconnected component that contains u and v can have lost outerplanarity
        if (GraphAlgorithms::IsOuterPlanar(subgraph, u, v)) {
            ++kept;
        } else {
            subgraph.RemoveEdge(u, v);
        }
    }
    if (print) {
        std::cout << "OuterPlanarSubgraphMitchell: " << tree.edges() << " spanning forest edges, " << kept << " of "
                  << candidates.size() << " other edges kept" << std::endl;
    }
}

#endif //GOOGLE_TESTS_OUTERPLANARSUBGRAPHMITCHELL_H
