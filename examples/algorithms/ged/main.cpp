// This file shows how to use the libGraph GED module together with GEDLIB.
// Build it with examples/algorithms/ged/CMakeLists.txt: it defines GEDLIB (and GUROBI when found) and
// sets up the GEDLIB include paths and libraries.

#include "libGraphGED.h"
#include "src/env/ged_env.hpp"

// A labelled cycle on n nodes with one feature per node (its label) and edge label 1. The nodes are added with
// AddNodes(n, labels, features), so every node has its feature vector: UDataGraph(name, n) (and so
// SimplePatterns::Circle<UDataGraph>) currently leaves the node features empty, and the edit path then reads
// past them when it inserts a node (see the P-10 integration note).
UDataGraph LabelledCycle(const std::string& name, const Labels& labels) {
    UDataGraph g;
    g.SetName(name);
    g.set_node_data_names({{"label", 0}});
    g.set_edge_data_names({{"label", 0}});
    std::vector<std::vector<double>> features;
    for (const Label l : labels) {
        features.push_back({static_cast<double>(l)});
    }
    const INDEX n = labels.size();
    g.AddNodes(n, labels, features);
    for (INDEX i = 0; i < n; ++i) {
        g.AddEdge(i, (i + 1) % n, std::vector<double>{1}, true);
    }
    return g;
}

int main() {
    const UDataGraph triangle = LabelledCycle("triangle", {0, 1, 2});
    const UDataGraph pentagon = LabelledCycle("pentagon", {0, 1, 1, 2, 0});

    GraphData<UDataGraph> graph_data;
    graph_data.SetName("example");
    graph_data.add(triangle);
    graph_data.add(pentagon);

    ged::GEDEnv<ged::LabelID, ged::LabelID, ged::LabelID> env;
    env.set_edit_costs(ged::Options::EditCosts::CONSTANT);
    AddGraphsToGEDEnvironment(env, graph_data);
    env.init();
#ifdef GUROBI
    env.set_method(ged::Options::GEDMethod::F2); // exact
#else
    env.set_method(ged::Options::GEDMethod::BIPARTITE); // heuristic, needs no GUROBI
#endif
    env.init_method();
    constexpr int source_id = 0;
    constexpr int target_id = 1;

    env.run_method(source_id,target_id);
    GEDEvaluation result = ComputeGEDResult(env, graph_data, source_id, target_id);
#ifdef GUROBI
    CheckResultValidity(result, ged::Options::GEDMethod::F2);
#else
    CheckResultValidity(result, ged::Options::GEDMethod::BIPARTITE);
#endif
    std::cout << "Valid result: " << (result.valid ? "yes" : "no") << std::endl;
    std::cout << "Approximated Distance: " << result.distance << std::endl;
    std::cout << "Time: " << result.time << " seconds" << std::endl;
    // print node mapping
    std::cout << "Node Mapping First: " << std::endl;
    for (const auto& x : result.node_mapping.first) {
        std::cout << x << " ";
    }
    std::cout << std::endl;
    std::cout << "Node Mapping Second: " << std::endl;
    for (const auto& x : result.node_mapping.second) {
        std::cout << x << " ";
    }
    std::cout << std::endl;

    EditPath<UDataGraph> edit_path;
    result.get_edit_path(edit_path, 0);
    // print edit path length
    std::cout << "Edit Path Length: " << edit_path.edit_path_graphs.size() - 1 << std::endl;
    GraphData<GraphStruct> edit_path_graphs;
    for (const auto& g : edit_path.edit_path_graphs) {
        edit_path_graphs.add(g);
    }
    edit_path_graphs.graphData.back().SetName(edit_path.target_graph->GetName());
    std::cout << edit_path << std::endl;
    // print all the graphs
    for (const auto& g : edit_path_graphs.graphData) {
        std::cout << g << std::endl;
    }

    return 0;
}
