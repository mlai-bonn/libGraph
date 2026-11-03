//
// Created by Florian on 16.03.2021.
//

#ifndef LOADSAVEGRAPHDATASETS_H
#define LOADSAVEGRAPHDATASETS_H

#include <algorithm>
#include <charconv>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <set>
#include <stdexcept>
#include <string>
#include <system_error>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <vector>
#include "typedefs.h"
#include "GraphDataStructures/GraphBase.h"
#include "GraphDataStructures/GraphData.h"
#include "GraphDataStructures/GraphStructs.h"
#include "GraphDataStructures/GraphUndirectedFeaturedBase.h"


class LoadSaveGraphDatasets {
public:

    template <typename T>
    static void LoadTUDortmundGraphData(const std::string& path,
        const std::string& dbName, GraphData<T>& graphs,
        std::vector<int>& graphLabels,
        std::vector<std::vector<Label>>* graphsNodeLabels=nullptr,
        std::vector<std::vector<Label>>* graphsEdgeLabels= nullptr,
        std::vector<std::vector<std::vector<double>>>* graphsNodeAttributes= nullptr,
        std::vector<std::vector<std::vector<double>>>* graphsEdgeAttributes= nullptr,
        bool use_node_attributes=false);
    static bool PreprocessTUDortmundGraphData(const std::string& dataset_name, const std::string &input_path, const std::string &output_path, bool use_node_attributes=false);
    template <typename T>
    static void LoadPreprocessedGraphData(const std::string& dataset_name , const std::string &output_path, GraphData<T>& graph_data, bool print=false);
};


namespace tu_detail {

/// The comma-separated fields of a line, with surrounding whitespace removed
inline std::vector<std::string> SplitFields(const std::string& line) {
    std::vector<std::string> fields;
    size_t start = 0;
    while (true) {
        const size_t comma = line.find(',', start);
        std::string field = line.substr(start, comma == std::string::npos ? std::string::npos : comma - start);
        const size_t first = field.find_first_not_of(" \t\r\n");
        const size_t last = field.find_last_not_of(" \t\r\n");
        fields.push_back(first == std::string::npos ? std::string() : field.substr(first, last - first + 1));
        if (comma == std::string::npos) {
            break;
        }
        start = comma + 1;
    }
    return fields;
}

inline long long ParseInteger(const std::string& field, const std::string& file, size_t line) {
    long long value = 0;
    const auto [end, error] = std::from_chars(field.data(), field.data() + field.size(), value);
    if (error != std::errc() || end != field.data() + field.size()) {
        throw std::runtime_error("TU dataset: " + file + " line " + std::to_string(line) + ": '" + field + "' is not an integer");
    }
    return value;
}

inline double ParseDouble(const std::string& field, const std::string& file, size_t line) {
    // std::stod accepts trailing garbage; strtod with an end check does not
    char* end = nullptr;
    const double value = std::strtod(field.c_str(), &end);
    if (field.empty() || end != field.c_str() + field.size()) {
        throw std::runtime_error("TU dataset: " + file + " line " + std::to_string(line) + ": '" + field + "' is not a number");
    }
    return value;
}

/// Calls f(fields, line_number) for every non-blank line. C5-25: opened read-only (std::ios_base::out made it
/// fopen "r+", so read-only files loaded as empty). A required file that cannot be opened throws.
template<typename F>
bool ForEachLine(const std::string& file, bool required, F f) {
    std::ifstream in(file);
    if (!in) {
        if (required) {
            throw std::runtime_error("TU dataset: cannot open " + file);
        }
        return false;
    }
    std::string line;
    size_t line_number = 0;
    while (std::getline(in, line)) {
        ++line_number;
        if (line.find_first_not_of(" \t\r\n") == std::string::npos) {
            continue; // C5-26: a blank line used to become the edge (0, 0)
        }
        f(SplitFields(line), line_number);
    }
    return true;
}

inline std::vector<long long> ReadIntegers(const std::string& file, bool required, bool& present) {
    std::vector<long long> values;
    present = ForEachLine(file, required, [&](const std::vector<std::string>& fields, size_t line) {
        if (fields.size() != 1) {
            throw std::runtime_error("TU dataset: " + file + " line " + std::to_string(line) + ": expected one value");
        }
        values.push_back(ParseInteger(fields[0], file, line));
    });
    return values;
}

inline std::vector<std::vector<double>> ReadDoubleRows(const std::string& file, bool& present) {
    std::vector<std::vector<double>> rows;
    present = ForEachLine(file, false, [&](const std::vector<std::string>& fields, size_t line) {
        std::vector<double> row;
        row.reserve(fields.size());
        for (const auto& field : fields) {
            row.push_back(ParseDouble(field, file, line)); // C5-22: parsed the whole line (stod(str)) for every field
        }
        if (!rows.empty() && row.size() != rows.front().size()) {
            throw std::runtime_error("TU dataset: " + file + " line " + std::to_string(line) + ": inconsistent number of attributes");
        }
        rows.push_back(std::move(row));
    });
    return rows;
}

} // namespace tu_detail

/* Loads a dataset of the TU Dortmund collection (https://chrsmrrs.github.io/datasets/) from
 * path/dbName/dbName_*.txt. _A and _graph_indicator are required; _graph_labels, _node_labels, _edge_labels,
 * _node_attributes (only with use_node_attributes) and _edge_attributes are optional.
 *  - graphs gets one graph per graph id (named dbName_<id-1>); nodes carry the node labels if the dataset has them
 *    (otherwise the graphs are UNLABELED, C5-24: unlabelled datasets such as IMDB, COLLAB, REDDIT crashed).
 *  - For UDataGraph (and types derived from it) the node features are {label, attr_1..attr_d} (label 0 without
 *    node labels) and the edge features {label, attr_1..attr_k} (the parts that exist).
 *  - The optional outputs are filled per graph (edge entries per line of _A, i.e. per direction).
 * Malformed input throws std::runtime_error (C5-26): unknown node ids, edges between graphs, decreasing graph
 * indicators, and label or attribute files whose length differs from the node or edge count.
 */
template<typename T>
void LoadSaveGraphDatasets::LoadTUDortmundGraphData(const std::string &path, const std::string &dbName, GraphData<T> &graphs,
                                       std::vector<int> &graphLabels,
                                       std::vector<std::vector<Label>> *graphsNodeLabels,
                                       std::vector<std::vector<Label>> *graphsEdgeLabels,
                                       std::vector<std::vector<std::vector<double>>> *graphsNodeAttributes,
                                       std::vector<std::vector<std::vector<double>>> *graphsEdgeAttributes,
                                       const bool use_node_attributes) {
    static_assert(std::is_base_of_v<GraphStruct, T>, "T must derive from GraphStruct");
    constexpr bool data_graph = std::is_base_of_v<UDataGraph, T>;
    graphs.SetName(dbName);
    const std::string prefix = path + dbName + "/" + dbName;
    auto file = [&prefix](const std::string& suffix) { return prefix + suffix; };

    // edges (both directions, as in the files)
    std::vector<std::pair<long long, long long>> edges;
    tu_detail::ForEachLine(file("_A.txt"), true, [&](const std::vector<std::string>& fields, size_t line) {
        if (fields.size() != 2) {
            throw std::runtime_error("TU dataset: " + file("_A.txt") + " line " + std::to_string(line) + ": expected 'u, v'");
        }
        edges.emplace_back(tu_detail::ParseInteger(fields[0], file("_A.txt"), line),
                           tu_detail::ParseInteger(fields[1], file("_A.txt"), line));
    });
    bool present = false;
    const std::vector<long long> graphIndicator = tu_detail::ReadIntegers(file("_graph_indicator.txt"), true, present);
    const std::vector<long long> graph_labels = tu_detail::ReadIntegers(file("_graph_labels.txt"), false, present);
    bool isNodeLabels = false;
    const std::vector<long long> nodeLabels = tu_detail::ReadIntegers(file("_node_labels.txt"), false, isNodeLabels);
    bool isEdgeLabels = false;
    const std::vector<long long> edgeLabels = tu_detail::ReadIntegers(file("_edge_labels.txt"), false, isEdgeLabels);
    bool isNodeAttributes = false;
    std::vector<std::vector<double>> nodeAttributes;
    if (use_node_attributes) {
        nodeAttributes = tu_detail::ReadDoubleRows(file("_node_attributes.txt"), isNodeAttributes);
    }
    bool isEdgeAttributes = false;
    // C5-23: every line used to become a zero vector of length stoi(line)
    const std::vector<std::vector<double>> edgeAttributes = tu_detail::ReadDoubleRows(file("_edge_attributes.txt"), isEdgeAttributes);

    const size_t number_of_nodes = graphIndicator.size();
    if (isNodeLabels && nodeLabels.size() != number_of_nodes) {
        throw std::runtime_error("TU dataset " + dbName + ": " + std::to_string(nodeLabels.size()) + " node labels for " + std::to_string(number_of_nodes) + " nodes");
    }
    if (isNodeAttributes && nodeAttributes.size() != number_of_nodes) {
        throw std::runtime_error("TU dataset " + dbName + ": " + std::to_string(nodeAttributes.size()) + " node attribute rows for " + std::to_string(number_of_nodes) + " nodes");
    }
    if (isEdgeLabels && edgeLabels.size() != edges.size()) {
        throw std::runtime_error("TU dataset " + dbName + ": " + std::to_string(edgeLabels.size()) + " edge labels for " + std::to_string(edges.size()) + " edges");
    }
    if (isEdgeAttributes && edgeAttributes.size() != edges.size()) {
        throw std::runtime_error("TU dataset " + dbName + ": " + std::to_string(edgeAttributes.size()) + " edge attribute rows for " + std::to_string(edges.size()) + " edges");
    }

    // node id (1-based) -> (graph, local id); C5-26/C5-29: a vector with checks instead of an unordered_map whose
    // operator[] mapped unknown ids to graph 0, node 0
    std::vector<std::pair<INDEX, INDEX>> idMap(number_of_nodes + 1, {0, 0});
    std::vector<INDEX> graph_sizes;
    long long previous = 0;
    for (size_t node = 0; node < number_of_nodes; ++node) {
        const long long indicator = graphIndicator[node];
        if (indicator < 1 || indicator < previous) {
            throw std::runtime_error("TU dataset " + dbName + ": graph indicators must be positive and non-decreasing (node " + std::to_string(node + 1) + ")");
        }
        previous = indicator;
        if (graph_sizes.size() < static_cast<size_t>(indicator)) {
            graph_sizes.resize(indicator, 0); // ids that do not occur become empty graphs
        }
        idMap[node + 1] = {static_cast<INDEX>(indicator - 1), graph_sizes[indicator - 1]++};
    }
    const size_t number_of_graphs = graph_sizes.size();

    graphLabels.clear();
    for (const long long label : graph_labels) {
        graphLabels.push_back(static_cast<int>(label));
    }

    // the per-graph node labels and attributes
    std::vector<std::vector<Label>> node_labels(number_of_graphs);
    std::vector<std::vector<std::vector<double>>> node_attributes(number_of_graphs);
    for (size_t node = 0; node < number_of_nodes; ++node) {
        const INDEX g = idMap[node + 1].first;
        if (isNodeLabels) node_labels[g].push_back(static_cast<Label>(nodeLabels[node]));
        if (isNodeAttributes) node_attributes[g].push_back(nodeAttributes[node]);
    }

    // C5-28: T(name, (INDEX) 0) (T(name, 0) was ambiguous for GraphStruct)
    std::vector<T> loaded;
    loaded.reserve(number_of_graphs);
    std::vector<std::string> nodeFeatureNames = {"label"};
    if (isNodeAttributes) {
        for (size_t a = 1; a <= nodeAttributes.front().size(); ++a) nodeFeatureNames.push_back("attr_" + std::to_string(a));
    }
    std::vector<std::string> edgeFeatureNames;
    if (isEdgeLabels) edgeFeatureNames.emplace_back("label");
    if (isEdgeAttributes) {
        for (size_t a = 1; a <= edgeAttributes.front().size(); ++a) edgeFeatureNames.push_back("attr_" + std::to_string(a));
    }
    for (size_t g = 0; g < number_of_graphs; ++g) {
        T graph(dbName + "_" + std::to_string(g), (INDEX) 0);
        std::vector<std::vector<double>> node_data(graph_sizes[g]);
        if constexpr (data_graph) {
            std::unordered_map<std::string, int> node_names, edge_names;
            for (size_t i = 0; i < nodeFeatureNames.size(); ++i) node_names[nodeFeatureNames[i]] = static_cast<int>(i);
            for (size_t i = 0; i < edgeFeatureNames.size(); ++i) edge_names[edgeFeatureNames[i]] = static_cast<int>(i);
            graph.set_node_data_names(node_names);
            graph.set_edge_data_names(edge_names);
            // C5-24: node i gets its own attributes (it got all nodes' attributes of the dataset)
            for (INDEX i = 0; i < graph_sizes[g]; ++i) {
                node_data[i].push_back(isNodeLabels ? static_cast<double>(node_labels[g][i]) : 0.0);
                if (isNodeAttributes) {
                    node_data[i].insert(node_data[i].end(), node_attributes[g][i].begin(), node_attributes[g][i].end());
                }
            }
        }
        if (graph_sizes[g] > 0) {
            graph.AddNodes(graph_sizes[g], isNodeLabels ? node_labels[g] : Labels{}, node_data);
        }
        loaded.push_back(std::move(graph));
    }

    std::vector<std::vector<Label>> edge_labels(isEdgeLabels ? number_of_graphs : 0);
    std::vector<std::vector<std::vector<double>>> edge_attributes(isEdgeAttributes ? number_of_graphs : 0);
    for (size_t e = 0; e < edges.size(); ++e) {
        const auto [u, v] = edges[e];
        if (u < 1 || v < 1 || static_cast<size_t>(u) > number_of_nodes || static_cast<size_t>(v) > number_of_nodes) {
            throw std::runtime_error("TU dataset " + dbName + ": edge " + std::to_string(e + 1) + " has an unknown node id");
        }
        const auto [graph_u, local_u] = idMap[u];
        const auto [graph_v, local_v] = idMap[v];
        if (graph_u != graph_v) {
            throw std::runtime_error("TU dataset " + dbName + ": edge " + std::to_string(e + 1) + " connects two graphs");
        }
        std::vector<double> edge_data;
        if (isEdgeLabels) {
            edge_labels[graph_u].push_back(static_cast<Label>(edgeLabels[e]));
            edge_data.push_back(static_cast<double>(static_cast<Label>(edgeLabels[e])));
        }
        if (isEdgeAttributes) {
            edge_attributes[graph_u].push_back(edgeAttributes[e]);
            edge_data.insert(edge_data.end(), edgeAttributes[e].begin(), edgeAttributes[e].end()); // C5-23: [graphId][edgeCounter]
        }
        loaded[graph_u].AddEdge(local_u, local_v, edge_data, true);
    }

    for (auto& graph : loaded) {
        graphs.add(std::move(graph));
    }
    if (graphsNodeLabels != nullptr) {
        *graphsNodeLabels = isNodeLabels ? std::move(node_labels) : std::vector<std::vector<Label>>();
    }
    if (graphsNodeAttributes != nullptr) {
        *graphsNodeAttributes = isNodeAttributes ? std::move(node_attributes) : std::vector<std::vector<std::vector<double>>>();
    }
    if (graphsEdgeLabels != nullptr) {
        *graphsEdgeLabels = std::move(edge_labels);
    }
    if (graphsEdgeAttributes != nullptr) {
        *graphsEdgeAttributes = std::move(edge_attributes);
    }
}

inline bool LoadSaveGraphDatasets::PreprocessTUDortmundGraphData(const std::string &dataset_name, const std::string &input_path, const std::string &output_path, const bool use_node_attributes) {
    // C5-27: only the input matters (an existing output folder used to hide a missing input and cache an empty .bgf)
    if (!std::filesystem::is_directory(input_path + dataset_name))
    {
        std::cout << "Folder " << input_path + dataset_name << " does not exist" << std::endl;
        // Please create it and download the data dataset_name from link
        std::cout << "Please download the dataset from https://chrsmrrs.github.io/datasets/docs/datasets/" << std::endl;
        return false;
    }
    if (!std::filesystem::exists(output_path)) {
        std::filesystem::create_directories(output_path);
    }

    // Check whether Processed graphs already exists
    if (std::filesystem::exists(output_path + dataset_name + ".bgf")) {
        std::cout << "Graph " << dataset_name << " already exists" << std::endl;
        return true;
    }

    GraphData<UDataGraph> graphs;
    std::vector<int> graphLabels;
    std::vector<std::vector<INDEX>> graphNodeLabels;
    std::vector<std::vector<std::vector<double>>> graphNodeAttributes;
    std::vector<std::vector<std::vector<double>>> graphEdgeAttributes;
    std::vector<std::vector<INDEX>> graphEdgeLabels;
    // C5-27: use_node_attributes was not forwarded
    LoadSaveGraphDatasets::LoadTUDortmundGraphData(input_path, dataset_name, graphs, graphLabels, &graphNodeLabels, &graphEdgeLabels, &graphNodeAttributes, &graphEdgeAttributes, use_node_attributes);

    SaveParams params = {
        output_path,
        dataset_name,
        GraphFormat::BGF,
        true,
    };
    // Save the graphs in the BGF format
    graphs.Save(params);
    return true;
}

template <typename T>
void LoadSaveGraphDatasets::LoadPreprocessedGraphData(const std::string& dataset_name , const std::string &output_path, GraphData<T>& graph_data, bool print) {
    // base class should be GraphStruct
    static_assert(std::is_base_of_v<GraphStruct, T>, "T must derive from GraphStruct");
    // Load the graph from the bgfs format
    std::string graph_path = output_path + dataset_name + ".bgf";

    if (!std::filesystem::exists(graph_path)) {
        std::cout << "Graph " << dataset_name << " does not exist" << std::endl;
    }
    else {
        graph_data.Load(graph_path);
        // print the loaded graphs
        if (print) {
            for ( auto &x : graph_data.graphData) {
                std::cout << x << std::endl;
            }
        }
        std::cout << "Successfully loaded " << graph_data.size() << " graphs from: " << dataset_name << std::endl;
    }
    graph_data.SetName(dataset_name);
}


#endif //LOADSAVEGRAPHDATASETS_H
