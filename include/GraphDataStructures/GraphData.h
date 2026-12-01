//
// Created by florian on 13.09.25.
//

#ifndef GRAPH_DATA_H
#define GRAPH_DATA_H

#include <algorithm>
#include <cctype>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
#include "GraphStructs.h"
#include "GraphBase.h"
#include "LoadSave.h"

enum class GraphFormat;

template <typename T>
class GraphData {
public:
    GraphData()= default;
    explicit GraphData(const std::string& graphPath, const std::string& labelPath = "", const std::string& searchName = "", const std::string& extension = "", bool sort = true, std::set<int>* graphSizes = nullptr, int patternNum = -1);
    explicit GraphData(GraphFormat graphFormat, const std::string& graphPath, const std::string& search_name = "", bool sort = true);

    void Load(const std::string &graphPath);
    void Load(std::vector<T>& graphs, const std::string &graphPath, GraphFormat graphFormat = GraphFormat::BGFS, const std::string& datasetName = "");

    void LoadBGF(std::vector<T>& graphs, const std::string &graphPath, GraphFormat graphFormat);
    void LoadAIDS(std::vector<T>& graphs, const std::string &graphPath);
    void LoadGRAPHLIST(std::vector<T>& graphs, const std::string &graphPath, const std::string& datasetName = "");
    void Save(const SaveParams& saveParams = SaveParams());

    void add_graph(const std::string& graphPath, bool withLabels = false);
    void add(const T& graph);
    void add(T&& graph);
    void add(const std::vector<T>& graphs);
    void add(const std::string& graphPath, const std::string& labelPath = "", const std::string& searchName = "", const std::string& extension = ".edges", bool sort = true, std::set<int>* graphSizes = nullptr, int patternNum = -1);

    std::vector<T> graphData;
    T& operator[](size_t index){return graphData[index];};
    const T& operator[](size_t index) const{return graphData[index];};
    [[nodiscard]] INDEX size() const{return static_cast<INDEX>(graphData.size());};

    // Setter and getter
    void SetName(const std::string& name){_name = name;};
    std::string GetName() const{return _name;};

private:
    std::string _name;
};

template<typename T>
void GraphData<T>::LoadBGF(std::vector<T> &graphs, const std::string &graphPath, GraphFormat graphFormat) {
    LoadSave::ReadBGFGraphs(graphPath, graphFormat == GraphFormat::BGFS ? ".bgfs" : ".bgf", graphs);
}

template<typename T>
void GraphData<T>::LoadGRAPHLIST(std::vector<T> &graphs, const std::string &graphPath, const std::string& datasetName) {
    // Format: first line: number of graphs; per graph: a line with the number of nodes n, a line with the
    // n node labels, then one "nodeA nodeB edgeLabel" line per edge until the next node-count line or EOF.
    // Parsed as a state machine over the non-blank lines (blank lines used to drop or misparse graphs).
    std::ifstream infile(graphPath);
    if (!infile) {
        throw std::runtime_error("LoadGRAPHLIST: cannot open " + graphPath);
    }
    std::vector<std::vector<std::string>> lines;
    std::string line;
    while (std::getline(infile, line)) {
        std::istringstream iss(line);
        std::vector<std::string> tokens;
        std::string token;
        while (iss >> token) {
            tokens.push_back(token);
        }
        if (!tokens.empty()) {
            lines.push_back(std::move(tokens));
        }
    }
    auto fail = [&graphPath](const std::string& what) {
        throw std::runtime_error("LoadGRAPHLIST: " + what + " in " + graphPath);
    };
    std::size_t pos = 0;
    if (lines.empty() || lines[0].size() != 1) {
        fail("missing number of graphs");
    }
    const INDEX total_graphs = LoadSave::ParseIndex(lines[pos++][0], graphPath);
    graphs.reserve(graphs.size() + total_graphs);
    for (INDEX graph_counter = 0; graph_counter < total_graphs; ++graph_counter) {
        if (pos >= lines.size() || lines[pos].size() != 1) {
            fail("missing node count of graph " + std::to_string(graph_counter));
        }
        const INDEX num_nodes = LoadSave::ParseIndex(lines[pos++][0], graphPath);
        Labels nodeLabels;
        if (num_nodes > 0) {
            if (pos >= lines.size() || lines[pos].size() != num_nodes) {
                fail("expected " + std::to_string(num_nodes) + " node labels for graph " + std::to_string(graph_counter));
            }
            for (const auto& token : lines[pos++]) {
                nodeLabels.push_back(LoadSave::ParseIndex(token, graphPath)); // negative labels used to wrap
            }
        }
        graphs.emplace_back();
        T& graph = graphs.back();
        graph.Init(datasetName + "_" + std::to_string(graph_counter), 0, 0, 1, 1, {"label"}, {"label"});
        std::vector<std::vector<double>> nodeData;
        nodeData.reserve(num_nodes);
        for (const Label label : nodeLabels) {
            nodeData.emplace_back(std::vector<double>{static_cast<double>(label)});
        }
        graph.AddNodes(num_nodes, nodeLabels, nodeData);
        graph.SetPath(graphPath);
        while (pos < lines.size() && lines[pos].size() != 1) {
            const auto& tokens = lines[pos++];
            if (tokens.size() < 3) {
                fail("short edge line in graph " + std::to_string(graph_counter)); // tokens[2] was read out of range
            }
            const INDEX u = LoadSave::ParseIndex(tokens[0], graphPath);
            const INDEX v = LoadSave::ParseIndex(tokens[1], graphPath);
            if (u >= num_nodes || v >= num_nodes) {
                fail("invalid edge in graph " + std::to_string(graph_counter));
            }
            // the edge label is edge data (it used to bind to the check_existence flag)
            graph.AddEdge(u, v, std::vector<double>{static_cast<double>(LoadSave::ParseIndex(tokens[2], graphPath))});
        }
        graph.InitLabels();
    }
}

template<typename T>
void GraphData<T>::LoadAIDS(std::vector<T> &graphs, const std::string &graphPath) {

    NodeId src;
    NodeId dest;
    std::string a, b, c;
    std::string line;
    std::ifstream infile(graphPath);
    std::vector<std::pair<INDEX, INDEX>> graphEdges;
    Labels edgeLabels;
    std::set<INDEX> graphNodeIds;
    std::unordered_map<INDEX, INDEX> originalIdsToNodeIds;
    Labels nodeLabels;
    unsigned int num_nodes = 0;
    unsigned int num_edges = 0;
    bool label_line = false;
    bool edge_line = false;
    int graph_counter = 0;
    while (std::getline(infile, line)) {
        std::istringstream iss(line);
        if (edge_line){
            iss >> a;
            iss >> b;
            iss >> c;
            graphEdges.emplace_back(std::stoi(a), std::stoi(b));
            graphNodeIds.emplace(std::stoi(a));
            graphNodeIds.emplace(std::stoi(b));
            edgeLabels.emplace_back(std::stoi(c));
            ++num_edges;
            edge_line = false;

            graphs.emplace_back();
            T& graph = graphs.back();
            //Create graph
            graph.Init(std::to_string(graph_counter), num_nodes, 0,1, 1,{"node_label"}, {"edge_label"});

            INDEX nodeCounter = 0;
            for (auto x: graphNodeIds) {
                originalIdsToNodeIds.insert({x, nodeCounter});
                ++nodeCounter;
            }
            std::size_t edge_counter = 0; // edge labels belong to the last edges
            for (auto edge: graphEdges) {
                // the edge label (only the last edge line carries one) is the edge data
                const std::size_t label_index = edgeLabels.size() + edge_counter;
                const double edge_label = label_index >= graphEdges.size() ? static_cast<double>(edgeLabels[label_index - graphEdges.size()]) : 0.0;
                ++edge_counter;
                graph.AddEdge(originalIdsToNodeIds[edge.first], originalIdsToNodeIds[edge.second], std::vector<double>{edge_label});
            }

            // (a line `*std::max(begin, end)` dereferenced end() here, C2-01)
            graph.SetLabels(&nodeLabels);
            graph.InitLabels();

            graphEdges.clear();
            edgeLabels.clear();
            graphNodeIds.clear();
            originalIdsToNodeIds.clear();
            nodeLabels.clear();
            num_nodes = 0;
            num_edges = 0;

            ++graph_counter;
            continue;
        }
        iss >> a;
        if (a == "#" || a == "$") {
            label_line = true;
            continue;
        }
        if (label_line){
            ++num_nodes;
            nodeLabels.emplace_back(std::stoi(a));
            while (iss >> a){
                ++num_nodes;
                nodeLabels.emplace_back(std::stoi(a));
            }
            label_line = false;
            edge_line = true;
            continue;
        }

        iss >> b;
        // Check if file is of format
        // num_nodes
        // node_idA node_idB
        // ...
        src = std::stoull(a);
        dest = std::stoull(b);
        graphEdges.emplace_back(src, dest);
        graphNodeIds.emplace(src);
        graphNodeIds.emplace(dest);
    }
}

template<typename T>
void GraphData<T>::Save(const SaveParams& saveParams) {
    // directory: graphPath, or the directory of the first graph's file; name: Name or "GraphData"
    namespace fs = std::filesystem;
    fs::path directory = saveParams.graphPath;
    if (saveParams.graphPath.empty() && !this->graphData.empty()) {
        directory = fs::path(this->graphData[0].GetPath());
        if (!fs::is_directory(directory)) {
            directory = directory.parent_path();
        }
    }
    fs::path stem = saveParams.Name.empty() ? fs::path("GraphData") : fs::path(saveParams.Name);
    const std::string stem_extension = stem.extension().string();
    if (stem_extension == ".bgf" || stem_extension == ".bgfs" || stem_extension == ".edges" || stem_extension == ".bin") {
        stem.replace_extension(); // only the name's own extension (dotted directories used to be cut off)
    }
    const std::string saveName = (directory / stem).string();
    // never overwrite a file the graphs were loaded from (the default Save() used to, C2-14)
    for (const auto& graph : this->graphData) {
        for (const char* ext : {".bgf", ".bgfs"}) {
            const fs::path target = saveName + ext;
            if (!graph.GetPath().empty() && fs::exists(target) && fs::exists(graph.GetPath()) && fs::equivalent(target, graph.GetPath())) {
                throw std::runtime_error("GraphData::Save: refusing to overwrite the input file " + target.string());
            }
        }
    }
    int counter;
    switch (saveParams.Format) {
        case GraphFormat::BGF:
        case GraphFormat::BGFS: {
            int SaveVersion = 1;
            int graphNumber = (int) this->graphData.size();
            std::ofstream Out(saveName + (saveParams.Format == GraphFormat::BGF ? ".bgf" : ".bgfs"), std::ios::out | std::ios::binary);
            Out.write((char *) (&SaveVersion), sizeof(int));
            Out.write((char *) (&graphNumber), sizeof(int));
            for (auto &graph: this->graphData) {
                graph.WriteGraph(Out, saveParams);
            }
            for (auto &graph: this->graphData) {
                graph.WriteNodeFeatures(Out, saveParams);
                graph.WriteEdges(Out, saveParams);
            }
            Out.close();
            break;
        }
        case GraphFormat::EDGES:
            // iterate over all graphs and save them as list of edges
            counter = 0;
            for (auto &graph: this->graphData) {
                auto out_name = saveName;
                // add _id_counter
                out_name.append("_id_" + std::to_string(counter) + ".edges");
                std::ofstream Out(out_name, std::ios::out);
                for (auto beginEdge = graph.first_edge(); beginEdge != graph.last_edge(); ++beginEdge) {
                    Out << (*beginEdge).first << " " << (*beginEdge).second << '\n';
                }
                Out.close();
                ++counter;
            }
            break;
        case GraphFormat::BINARY:
        case GraphFormat::PEREGRINE_DATA:
        case GraphFormat::PEREGRINE_SMALL:
        case GraphFormat::DIMACS:
        case GraphFormat::AIDS:
        case GraphFormat::GRAPHLIST:
            // these used to be silent no-ops
            throw std::invalid_argument("GraphData::Save: saving several graphs in this format is not supported (use BGF, BGFS or EDGES)");
    }
}

template<typename T>
void GraphData<T>::Load(const std::string &graphPath) {
    if (std::filesystem::is_regular_file(graphPath)) {
        const std::string extension = std::filesystem::path(graphPath).extension().string();
        if (extension == ".bgf" || extension == ".bgfs") {
            LoadSave::ReadBGFGraphs(graphPath, extension, this->graphData);
        }
    }
}

template<typename T>
void GraphData<T>::Load(std::vector<T>& graphs, const std::string &graphPath, GraphFormat graphFormat, const std::string& datasetName) {
    switch (graphFormat) {
        case GraphFormat::BGF:
            LoadBGF(graphs, graphPath, graphFormat);
            break;
        case GraphFormat::BGFS:
            LoadBGF(graphs, graphPath, graphFormat);
            break;
        case GraphFormat::BINARY:
            break;
        case GraphFormat::EDGES:
            break;
        case GraphFormat::PEREGRINE_DATA:
            break;
        case GraphFormat::PEREGRINE_SMALL:
            break;
        case GraphFormat::DIMACS:
            break;
        case GraphFormat::GRAPHLIST:
            LoadGRAPHLIST(graphs, graphPath, datasetName);
            break;
        case GraphFormat::AIDS:
            LoadAIDS(graphs, graphPath);
            break;
    }
}

/// Construct a graph database from a graph path with labels
/// \param graphPath
/// \param labelPath
/// \param extension
/// \param graphSizes
/// \param patternNum
/// Construct a graph database from a file or a directory of graph files
/// \param graphPath a single graph file (.bgf/.bgfs: all graphs in it) or a directory
/// \param labelPath label file (single graph file) or directory with <stem>.labels files
/// \param searchName only files whose name contains this text (case-insensitive)
/// \param extension only files with this extension (default: the known graph formats)
/// \param graphSizes, patternNum only graphs with these sizes, at most patternNum per size
template<typename T>
inline GraphData<T>::GraphData(const std::string& graphPath, const std::string& labelPath, const std::string& searchName, const std::string& extension, bool sort, std::set<int>* graphSizes, int patternNum) {
    const std::string fileExtension = std::filesystem::path(graphPath).extension().string();
    if (std::filesystem::is_regular_file(graphPath) && (fileExtension == ".bgf" || fileExtension == ".bgfs") && searchName.empty() &&
        graphSizes == nullptr) {
        // keep the order of the graphs in the file (persisted GED results refer to it, K12)
        Load(graphPath);
        return;
    }
    // a single non-BGF file used to be passed on as a directory ("Not a directory", A-M1); directories are
    // listed once (each matching file used to trigger a reload of the whole directory, C2-13)
    LoadSave::LoadGraphsFromPath(graphPath, labelPath, this->graphData, searchName, extension, sort, graphSizes, patternNum);
}

/// Construct a graph database from a graph path with labels
/// \param graphPath
/// \param labelPath
/// \param extension
/// \param graphSizes
/// \param patternNum
template<typename T>
inline GraphData<T>::GraphData(GraphFormat graphFormat, const std::string& graphPath, const std::string& search_name, bool sort){
    std::vector<std::string> possible_files;
    std::vector<std::string> files;
    if (!is_regular_file(std::filesystem::path(graphPath))){
        for (const auto &entry: std::filesystem::directory_iterator(graphPath)) {
            if (entry.is_regular_file()) {
                std::string string_path = std::filesystem::path(entry).string();

                possible_files.emplace_back(entry.path().string());
            }
        }
        for (const auto &p: possible_files) {
            std::string lower_name = search_name;
            std::transform(lower_name.begin(), lower_name.end(), lower_name.begin(),
                           [](unsigned char c) { return std::tolower(c); } // correct
            );
            std::string path_lower = p;
            std::transform(path_lower.begin(), path_lower.end(), path_lower.begin(),
                           [](unsigned char c) { return std::tolower(c); } // correct
            );
            if (path_lower.find(lower_name) != std::string::npos) {
                files.emplace_back(p);
            }
        }
    }
    else{
        files = {graphPath};
    }



    std::sort(files.begin(), files.end());
    for (auto const & file : files) {
        // errors propagate (they used to be printed to cerr and skipped)
        Load(this->graphData, file, graphFormat);
    }
    if (sort) {
        std::sort(this->graphData.begin(), this->graphData.end(), GraphStruct::sort_by_size());
    }
}

/// Add a graph to a graph database
/// \param graph
template<typename T>
inline void GraphData<T>::add(const T& graph) {
    graphData.push_back(graph);
}

/// Add a graph to a graph database by moving ownership
/// \param graph
template<typename T>
inline void GraphData<T>::add(T&& graph) {
    graphData.emplace_back(std::move(graph));
}

/// Add graphs from path to a graph database, optionally with labels
/// \param graphPath
/// \param labelPath
/// \param extension
/// \param graphSizes
/// \param patternNum
template<typename T>
inline void
GraphData<T>::add(const std::string &graphPath, const std::string &labelPath, const std::string& searchName, const std::string & extension, bool sort, std::set<int> *graphSizes, int patternNum) {
    LoadSave::LoadGraphsFromPath(graphPath, labelPath, this->graphData, searchName, extension, sort, graphSizes, patternNum);
}

/// Add a vector of undirected graph to a graph
/// \param graphs
template<typename T>
inline void GraphData<T>::add(const std::vector<T> &graphs) {
    this->graphData.reserve(this->graphData.size() + graphs.size());
    this->graphData.insert(this->graphData.end(), graphs.begin(), graphs.end());
}

/// Add graph from path a graph database
/// \param graphPath
/// \param withLabels
template<typename T>
inline void GraphData<T>::add_graph(const std::string& graphPath, bool withLabels) {
    this->graphData.emplace_back(graphPath, LoadOptions{.relabeling = true, .withLabels = withLabels});
}


#endif //GRAPH_DATA_H
