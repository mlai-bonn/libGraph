//
// Created by Florian on 16.03.2021.
//

#ifndef LOADSAVE_H
#define LOADSAVE_H

#include <fstream>
#include <algorithm>
#include <filesystem>
#include <iostream>
#include <vector>
#include <string>
#include <set>
#include <cctype>
#include <charconv>
#include <sstream>
#include <tuple>
#include <stdexcept>
#include <unordered_map>
#include "typedefs.h"
#include "GraphDataStructures/GraphStructs.h"


class LoadSave {
public:
    static bool LoadLabels(const std::string& Path, Labels &labels);
    static void LoadLabelsFromPath(const std::string& Path, std::vector<Labels> &Labels, std::unordered_map<size_t, std::string> &LabelNames, std::set<int>* graphSizes = nullptr, int patternNum = -1);


    /// Converts all graphs in a directory using the same extension to the given format
    /// \param path
    /// \param Format
    template<typename T>
    static void Convert(const std::string & path, GraphFormat Format = GraphFormat::BGF, const std::string & extension = ".txt");

    // ---- text formats (.edges/.txt, DIMACS, AIDS) and node files (labels, node data) ----
    struct TextEdgeList;
    struct NodeIdMap;
    struct NodeTable;
    /// Parses a node id; throws std::runtime_error (naming file) if token is not a non-negative integer.
    static INDEX ParseIndex(const std::string& token, const std::string& file);
    /// Parses a number (std::stod, the whole token); throws std::runtime_error otherwise.
    static double ParseValue(const std::string& token, const std::string& file);
    /// Reads an edge list: blank lines and lines starting with '#', '%' or "c" are skipped, a single number
    /// is the node count, "u v [features...]" an edge; format "dimacs"/"aids": "p edge n m" and "e u v".
    static TextEdgeList ReadTextEdgeList(const std::string& path, const std::string& format);
    /// Maps the file ids to 0 ... n-1: as they are if relabeling is false, if they fit the header count or
    /// are already 0 ... k-1; otherwise compacted in increasing order. The header count keeps isolated nodes.
    static NodeIdMap MapNodeIds(const TextEdgeList& list, bool relabeling);
    /// Reads "id value ..." rows with an optional "# id name1 name2 ..." header.
    static NodeTable ReadNodeTable(const std::string& path);

    /// Reads and validates the BGF/BGFS header of all graphs; throws std::runtime_error on a malformed file.
    static bool ReadBGF(const std::string &extension, std::ifstream &In, int &saveVersion, int &graphNumber,
                        std::vector<std::string> &graphsNames, std::vector<GraphType> &graphsTypes,
                        std::vector<INDEX> &graphsSizes, std::vector<std::vector<std::string>> &graphsNodeFeatureNames,
                        std::vector<INDEX> &graphsEdges, std::vector<std::vector<std::string>> &graphsEdgeFeatureNames);
    /// Reads the body of one graph (node features, then edges) into graph; graph == nullptr skips it.
    template<typename G>
    static void ReadBGFBody(std::ifstream& In, const std::string& extension, const std::string& path, GraphType type,
                            const std::string& name, INDEX size, INDEX edges, const std::vector<std::string>& nodeFeatureNames,
                            const std::vector<std::string>& edgeFeatureNames, G* graph);
    /// Loads graph graphId of a .bgf/.bgfs file into graph (the following graphs are not read).
    template<typename G>
    static void ReadBGFGraph(const std::string& path, const std::string& extension, G& graph, int graphId = 0);
    /// Appends all graphs of a .bgf/.bgfs file to graphs.
    template<typename G>
    static void ReadBGFGraphs(const std::string& path, const std::string& extension, std::vector<G>& graphs);

    template<typename  T>
    static void LoadGraphsFromPath(const std::string& graphPath, const std::string& labelPath, std::vector<T> &graphs, const std::string & searchName = "", const std::string & extension = "", bool sort = true, std::set<int>* graphSizes = nullptr, int patternNum = -1);
    template<typename T>
    static void Convert(const std::string & graphPath, const std::string& Name = "", GraphFormat Format = GraphFormat::BGF, bool relabeling = true, bool withLabels = false, const std::string& labelPath = "", bool Labeled = false);

};

inline bool LoadSave::LoadLabels(const std::string& Path, Labels &labels) {
    labels.clear();
    if (std::filesystem::path(Path).extension() == ".labels") {
        try {
            std::ifstream infile(Path);
            NodeId id;
            Label label;
            while (infile >> id >> label){
                labels.push_back(label);
            }
        }
        catch (...) {
            return false;
        }
        return true;
    }
    return false;
}

void
inline LoadSave::LoadLabelsFromPath(const std::string& Path, std::vector<Labels> &Labels, std::unordered_map<size_t, std::string> &LabelNames, std::set<int>* graphSizes, int patternNum) {
    std::vector<Label> LabelVector;
    std::unordered_map<INDEX, INDEX> sizesNumMap;
    if (graphSizes != nullptr) {
        for (INDEX size : *graphSizes) {
            sizesNumMap.insert({size, 0});
        }
    }

    for (const auto &entry : std::filesystem::directory_iterator(Path)) {
        if (LoadLabels(entry.path().string(), LabelVector)) {
            LabelNames.insert(std::pair<size_t, std::string>(Labels.size(), entry.path().stem().string()));
            if (graphSizes == nullptr || graphSizes->find(LabelVector.size()) != graphSizes->end()) {
                if (patternNum == -1 || graphSizes == nullptr || sizesNumMap[LabelVector.size()] < static_cast<INDEX>(patternNum)) {
                    Labels.push_back(LabelVector);
                    if (graphSizes != nullptr) {
                        ++sizesNumMap[LabelVector.size()];
                    }
                }
            }

        }
    }
}

template<typename T>
inline void LoadSave::Convert(const std::string &graphPath, const std::string &Name,
                                 GraphFormat Format, bool relabeling, bool withLabels, const std::string &labelPath, bool Labeled) {
    T graph = T(graphPath, LoadOptions{relabeling, withLabels, labelPath});
    graph.Save({"", Name, Format, Labeled});
}

template<typename T>
inline void LoadSave::Convert(const std::string &path, GraphFormat Format, const std::string &extension) {
    std::vector<std::string> files;
    for (const auto &entry: std::filesystem::directory_iterator(path)) {
        if (entry.is_regular_file()) {
            files.emplace_back(entry.path().string());
        }
    }
    for(const auto& f_path : files){
        if (std::filesystem::path(f_path).extension() == extension){
            T graph = T(f_path);
            graph.Save({"", "", Format, false});
        }
    }

}
template<typename T>
inline void LoadSave::LoadGraphsFromPath(const std::string& graphPath, const std::string& labelPath, std::vector<T> &graphs, const std::string & searchName, const std::string & extension, const bool sort, std::set<int>* graphSizes, int patternNum)
{
    namespace fs = std::filesystem;
    auto lower = [](std::string text) {
        std::transform(text.begin(), text.end(), text.begin(), [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
        return text;
    };
    const std::string lower_name = lower(searchName);
    const auto is_graph_file = [&](const fs::path& file) {
        const std::string ext = file.extension().string();
        if (!extension.empty()) {
            return ext == extension;
        }
        return ext == ".bgf" || ext == ".bgfs" || ext == ".bin" || ext == ".edges" || ext == ".txt";
    };
    // collect and sort the matching files once
    std::vector<fs::path> files;
    if (fs::is_regular_file(graphPath)) {
        files.emplace_back(graphPath);
    } else if (fs::is_directory(graphPath)) {
        for (const auto &entry: fs::directory_iterator(graphPath)) {
            if (entry.is_regular_file() && is_graph_file(entry.path()) &&
                (lower_name.empty() || lower(entry.path().filename().string()).find(lower_name) != std::string::npos) &&
                (labelPath.empty() || !fs::equivalent(entry.path(), labelPath))) {
                files.emplace_back(entry.path());
            }
        }
        std::sort(files.begin(), files.end());
    } else {
        throw std::runtime_error("LoadGraphsFromPath: " + graphPath + " does not exist");
    }
    // labels: a directory is searched for <stem>.labels per graph file; a single file is only used
    // for a single graph file (it used to be applied to every graph, R-05)
    const bool labelDirectory = !labelPath.empty() && fs::is_directory(labelPath);
    if (!labelPath.empty() && !labelDirectory && files.size() > 1) {
        throw std::invalid_argument("LoadGraphsFromPath: one label file " + labelPath + " for " + std::to_string(files.size()) +
                                    " graph files; pass a directory with <stem>.labels files instead");
    }
    std::unordered_map<INDEX, INDEX> sizesNumMap;
    auto keep = [&](const T& graph) {
        if (graphSizes != nullptr && graphSizes->find(static_cast<int>(graph.nodes())) == graphSizes->end()) {
            return false;
        }
        if (patternNum != -1 && graphSizes != nullptr) {
            if (sizesNumMap[graph.nodes()] >= static_cast<INDEX>(patternNum)) {
                return false;
            }
            ++sizesNumMap[graph.nodes()];
        }
        return true;
    };
    graphs.reserve(graphs.size() + files.size());
    for (const auto& file : files) {
        const std::string ext = file.extension().string();
        if (ext == ".bgf" || ext == ".bgfs") {
            std::vector<T> fileGraphs;
            ReadBGFGraphs(file.string(), ext, fileGraphs);
            for (auto& graph : fileGraphs) {
                if (keep(graph)) {
                    graphs.emplace_back(std::move(graph));
                }
            }
            continue;
        }
        std::string labels;
        if (labelDirectory) {
            const fs::path candidate = fs::path(labelPath) / (file.stem().string() + ".labels");
            if (fs::is_regular_file(candidate)) {
                labels = candidate.string();
            }
        } else {
            labels = labelPath;
        }
        T graph(file, LoadOptions{.relabeling = true, .withLabels = !labels.empty(), .labelPath = labels});
        if (keep(graph)) {
            graphs.emplace_back(std::move(graph));
        }
    }
    if (sort) {
        std::sort(graphs.begin(), graphs.end(), typename T::sort_by_name{});
    }
}

/*
 * BGF / BGFS file layout (version 1, native byte order and type sizes):
 *   int32 version (= 1), int32 number of graphs
 *   per graph, a header:
 *     uint32 name length, name bytes, GraphType, size (BGF: INDEX, BGFS: uint32),
 *     uint32 #node features, per feature: uint32 name length + name bytes,
 *     number of edge records (BGF: INDEX, BGFS: uint32),
 *     uint32 #edge features, per feature: uint32 name length + name bytes
 *   then per graph, in the same order, a body:
 *     for every node: its node features (BGF: double, BGFS: uint32)
 *     for every edge record: source, destination (BGF: INDEX, BGFS: uint32), then its edge features
 *     (double in both formats). Undirected graphs store every edge once (source <= destination),
 *     directed graphs every arc.
 * The format is not portable between platforms with different type sizes or byte orders.
 */
inline bool LoadSave::ReadBGF(const std::string& extension,std::ifstream& In, int &saveVersion,  int &graphNumber, std::vector<std::string> &graphsNames,
                                 std::vector<GraphType> &graphsTypes, std::vector<INDEX> &graphsSizes,
                                 std::vector<std::vector<std::string>> &graphsNodeFeatureNames,
                                 std::vector<INDEX> &graphsEdges,
                                 std::vector<std::vector<std::string>> &graphsEdgeFeatureNames) {
    constexpr unsigned int maxStringLength = 1u << 20;
    constexpr unsigned int maxFeatures = 1u << 16;
    const bool shortFormat = extension == ".bgfs";
    auto fail = [](const std::string& what) -> bool {
        throw std::runtime_error("ReadBGF: " + what);
    };
    auto readString = [&](std::string& value) {
        unsigned int length = 0;
        In.read(reinterpret_cast<char *>(&length), sizeof(unsigned int));
        if (!In || length > maxStringLength) {
            fail("invalid string length");
        }
        value.assign(length, '\0');
        In.read(value.data(), length);
    };
    auto readCount = [&](INDEX& value) {
        if (shortFormat) {
            unsigned int short_value = 0;
            In.read(reinterpret_cast<char *>(&short_value), sizeof(unsigned int));
            value = short_value;
        } else {
            In.read(reinterpret_cast<char *>(&value), sizeof(INDEX));
        }
    };
    if (!In) {
        fail("cannot read the file");
    }
    saveVersion = 0;
    graphNumber = 0;
    In.read(reinterpret_cast<char *>(&saveVersion), sizeof(int));
    if (!In) {
        fail("file is empty or truncated");
    }
    if (saveVersion != 1) {
        return false;
    }
    In.read(reinterpret_cast<char *>(&graphNumber), sizeof(int));
    if (!In || graphNumber < 0) {
        fail("invalid number of graphs");
    }
    for (int i = 0; i < graphNumber; ++i) {
        std::string graphName;
        readString(graphName);
        GraphType Type = GraphType::GENERAL;
        In.read(reinterpret_cast<char *>(&Type), sizeof(GraphType));
        INDEX Size = 0;
        readCount(Size);
        unsigned int nodeFeatures = 0;
        In.read(reinterpret_cast<char *>(&nodeFeatures), sizeof(unsigned int));
        if (!In || nodeFeatures > maxFeatures) {
            fail("invalid header of graph " + std::to_string(i));
        }
        std::vector<std::string> nodeFeatureNames(nodeFeatures);
        for (auto& name : nodeFeatureNames) {
            readString(name);
        }
        INDEX Edges = 0;
        readCount(Edges);
        unsigned int edgeFeatures = 0;
        In.read(reinterpret_cast<char *>(&edgeFeatures), sizeof(unsigned int));
        if (!In || edgeFeatures > maxFeatures) {
            fail("invalid header of graph " + std::to_string(i));
        }
        std::vector<std::string> edgeFeatureNames(edgeFeatures);
        for (auto& name : edgeFeatureNames) {
            readString(name);
        }
        if (!In) {
            fail("truncated header of graph " + std::to_string(i));
        }
        graphsNames.emplace_back(std::move(graphName));
        graphsTypes.emplace_back(Type);
        graphsSizes.emplace_back(Size);
        graphsNodeFeatureNames.emplace_back(std::move(nodeFeatureNames));
        graphsEdges.emplace_back(Edges);
        graphsEdgeFeatureNames.emplace_back(std::move(edgeFeatureNames));
    }
    return true;
}

template<typename G>
inline void LoadSave::ReadBGFBody(std::ifstream& In, const std::string& extension, const std::string& path, const GraphType type,
                                  const std::string& name, const INDEX size, const INDEX edges,
                                  const std::vector<std::string>& nodeFeatureNames,
                                  const std::vector<std::string>& edgeFeatureNames, G* graph) {
    const bool shortFormat = extension == ".bgfs";
    if (graph != nullptr) {
        graph->Init(name, static_cast<int>(size), static_cast<int>(edges), static_cast<int>(nodeFeatureNames.size()),
                    static_cast<int>(edgeFeatureNames.size()), nodeFeatureNames, edgeFeatureNames);
        graph->SetType(type);
    }
    // node features
    for (INDEX j = 0; j < size; ++j) {
        for (const auto& featureName : nodeFeatureNames) {
            double val = 0;
            if (shortFormat) {
                unsigned int int_val = 0;
                In.read(reinterpret_cast<char *>(&int_val), sizeof(unsigned int));
                val = int_val;
            } else {
                In.read(reinterpret_cast<char *>(&val), sizeof(double));
            }
            if (graph != nullptr) {
                graph->ReadNodeFeatures(val, j, featureName);
            }
        }
    }
    if (!In) {
        throw std::runtime_error("ReadBGF: truncated node features of graph " + name + " in " + path);
    }
    // edges
    INDEX added_edges = 0;
    std::vector<double> edgeData;
    for (INDEX j = 0; j < edges; ++j) {
        INDEX Src = 0;
        INDEX Dst = 0;
        if (shortFormat) {
            unsigned int int_Src = 0;
            unsigned int int_Dst = 0;
            In.read(reinterpret_cast<char *>(&int_Src), sizeof(unsigned int));
            In.read(reinterpret_cast<char *>(&int_Dst), sizeof(unsigned int));
            Src = int_Src;
            Dst = int_Dst;
        } else {
            In.read(reinterpret_cast<char *>(&Src), sizeof(INDEX));
            In.read(reinterpret_cast<char *>(&Dst), sizeof(INDEX));
        }
        edgeData.assign(edgeFeatureNames.size(), 0.0);
        if (!edgeData.empty()) {
            In.read(reinterpret_cast<char *>(edgeData.data()), static_cast<std::streamsize>(edgeData.size() * sizeof(double)));
        }
        if (!In || Src >= size || Dst >= size) {
            throw std::runtime_error("ReadBGF: invalid edge " + std::to_string(j) + " of graph " + name + " in " + path);
        }
        if (graph != nullptr && graph->AddEdge(Src, Dst, edgeData)) {
            ++added_edges;
        }
    }
    if (graph != nullptr) {
        graph->set_edge_num(added_edges);
        graph->InitLabels();
    }
}

template<typename G>
inline void LoadSave::ReadBGFGraph(const std::string& path, const std::string& extension, G& graph, const int graphId) {
    std::ifstream In(path, std::ios::in | std::ios::binary);
    if (!In) {
        throw std::runtime_error("ReadBGF: cannot open " + path);
    }
    int saveVersion = 0;
    int graphNumber = 0;
    std::vector<std::string> graphsNames;
    std::vector<GraphType> graphsTypes;
    std::vector<INDEX> graphsSizes;
    std::vector<std::vector<std::string>> graphsNodeFeatureNames;
    std::vector<INDEX> graphsEdges;
    std::vector<std::vector<std::string>> graphsEdgeFeatureNames;
    if (!ReadBGF(extension, In, saveVersion, graphNumber, graphsNames, graphsTypes, graphsSizes,
                 graphsNodeFeatureNames, graphsEdges, graphsEdgeFeatureNames)) {
        throw std::runtime_error("ReadBGF: unsupported version " + std::to_string(saveVersion) + " of " + path);
    }
    if (graphId < 0 || graphId >= graphNumber) {
        throw std::out_of_range("ReadBGF: " + path + " has no graph " + std::to_string(graphId));
    }
    for (int i = 0; i <= graphId; ++i) {
        // graph i uses its own header (it used to read graph 0's edge count for every graph)
        ReadBGFBody(In, extension, path, graphsTypes[i], graphsNames[i], graphsSizes[i], graphsEdges[i],
                    graphsNodeFeatureNames[i], graphsEdgeFeatureNames[i], i == graphId ? &graph : static_cast<G*>(nullptr));
    }
}

template<typename G>
inline void LoadSave::ReadBGFGraphs(const std::string& path, const std::string& extension, std::vector<G>& graphs) {
    std::ifstream In(path, std::ios::in | std::ios::binary);
    if (!In) {
        throw std::runtime_error("ReadBGF: cannot open " + path);
    }
    int saveVersion = 0;
    int graphNumber = 0;
    std::vector<std::string> graphsNames;
    std::vector<GraphType> graphsTypes;
    std::vector<INDEX> graphsSizes;
    std::vector<std::vector<std::string>> graphsNodeFeatureNames;
    std::vector<INDEX> graphsEdges;
    std::vector<std::vector<std::string>> graphsEdgeFeatureNames;
    if (!ReadBGF(extension, In, saveVersion, graphNumber, graphsNames, graphsTypes, graphsSizes,
                 graphsNodeFeatureNames, graphsEdges, graphsEdgeFeatureNames)) {
        throw std::runtime_error("ReadBGF: unsupported version " + std::to_string(saveVersion) + " of " + path);
    }
    graphs.reserve(graphs.size() + static_cast<std::size_t>(graphNumber));
    for (int i = 0; i < graphNumber; ++i) {
        graphs.emplace_back();
        G& graph = graphs.back();
        ReadBGFBody(In, extension, path, graphsTypes[i], graphsNames[i], graphsSizes[i], graphsEdges[i],
                    graphsNodeFeatureNames[i], graphsEdgeFeatureNames[i], &graph);
        graph.SetPath(path);
    }
}



/// Edge list read from a text file (.edges/.txt, DIMACS, AIDS), with the ids as in the file
/// (DIMACS ids are converted to 0-based).
struct LoadSave::TextEdgeList {
    std::vector<std::pair<INDEX, INDEX>> edges;
    std::vector<std::vector<double>> features;  // edge feature values per edge (parallel to edges)
    std::vector<std::string> featureNames;      // from a leading "# idA idB name1 name2 ..." line
    INDEX headerNodes = 0;                      // node count from a header line ("n" or "p edge n m")
    bool hasHeaderNodes = false;
};

/// Mapping from the ids of a text file to node ids 0 ... nodes-1.
struct LoadSave::NodeIdMap {
    INDEX nodes = 0;
    std::unordered_map<INDEX, INDEX> originalToNew; // empty if the ids are used as they are
    std::vector<INDEX> newToOriginal;               // empty if the ids are used as they are
    INDEX map(const INDEX original, const std::string& file) const {
        if (newToOriginal.empty()) {
            if (original >= nodes) {
                throw std::runtime_error("Load: unknown node id " + std::to_string(original) + " in " + file);
            }
            return original;
        }
        const auto it = originalToNew.find(original);
        if (it == originalToNew.end()) {
            throw std::runtime_error("Load: unknown node id " + std::to_string(original) + " in " + file);
        }
        return it->second;
    }
};

/// Rows "id value1 value2 ..." of a node file, with the column names of a "# id name1 name2 ..." header.
struct LoadSave::NodeTable {
    std::vector<std::string> names;
    std::vector<std::pair<INDEX, std::vector<double>>> rows;
};

inline INDEX LoadSave::ParseIndex(const std::string& token, const std::string& file) {
    INDEX value = 0;
    const auto [end, error] = std::from_chars(token.data(), token.data() + token.size(), value);
    if (error != std::errc() || end != token.data() + token.size()) {
        throw std::runtime_error("Load: '" + token + "' in " + file + " is not a node id");
    }
    return value;
}

inline double LoadSave::ParseValue(const std::string& token, const std::string& file) {
    try {
        std::size_t used = 0;
        const double value = std::stod(token, &used);
        if (used == token.size()) {
            return value;
        }
    } catch (const std::exception&) {
    }
    throw std::runtime_error("Load: '" + token + "' in " + file + " is not a number");
}

namespace libgraph_detail {
/// Splits a line into whitespace separated tokens; returns false for blank lines and comments
/// (lines starting with '#' or '%', or with the token "c"). A '#' line's tokens (without '#') go to comment.
inline bool tokenize_line(const std::string& line, std::vector<std::string>& tokens, std::vector<std::string>* comment) {
    tokens.clear();
    std::istringstream iss(line);
    std::string token;
    while (iss >> token) {
        tokens.push_back(token);
    }
    if (tokens.empty()) {
        return false;
    }
    if (tokens[0][0] == '#' || tokens[0][0] == '%') {
        if (comment != nullptr) {
            comment->assign(tokens.begin(), tokens.end());
            if ((*comment)[0].size() == 1) {
                comment->erase(comment->begin());
            } else {
                (*comment)[0] = (*comment)[0].substr(1);
            }
        }
        tokens.clear();
        return false;
    }
    if (tokens[0] == "c") {
        tokens.clear();
        return false;
    }
    return true;
}
} // namespace libgraph_detail

inline LoadSave::TextEdgeList LoadSave::ReadTextEdgeList(const std::string& path, const std::string& format) {
    std::ifstream infile(path);
    if (!infile) {
        throw std::runtime_error("Load: cannot open " + path);
    }
    const bool dimacs = format == "dimacs" || format == "aids";
    TextEdgeList list;
    std::string line;
    std::vector<std::string> tokens; // declared per line (they used to be reused across lines)
    std::vector<std::string> comment;
    while (std::getline(infile, line)) {
        comment.clear();
        if (!libgraph_detail::tokenize_line(line, tokens, &comment)) {
            // "# idA idB name1 name2 ..." before the first edge names the edge features
            if (comment.size() > 2 && list.edges.empty() && list.featureNames.empty() && !dimacs) {
                list.featureNames.assign(comment.begin() + 2, comment.end());
            }
            continue;
        }
        if (dimacs) {
            if (tokens[0] == "p") {
                if (tokens.size() >= 3) {
                    list.headerNodes = ParseIndex(tokens[2], path);
                    list.hasHeaderNodes = true;
                }
            } else if (tokens[0] == "e" && tokens.size() >= 3) {
                const INDEX u = ParseIndex(tokens[1], path);
                const INDEX v = ParseIndex(tokens[2], path);
                if (u == 0 || v == 0) {
                    throw std::runtime_error("Load: DIMACS node ids start at 1 (" + path + ")");
                }
                list.edges.emplace_back(u - 1, v - 1);
                list.features.emplace_back();
            }
            continue;
        }
        if (tokens.size() == 1) {
            // a single number is the node count (isolated nodes included)
            list.headerNodes = std::max(list.headerNodes, ParseIndex(tokens[0], path));
            list.hasHeaderNodes = true;
            continue;
        }
        list.edges.emplace_back(ParseIndex(tokens[0], path), ParseIndex(tokens[1], path));
        std::vector<double> values;
        values.reserve(tokens.size() - 2);
        for (std::size_t k = 2; k < tokens.size(); ++k) {
            values.push_back(ParseValue(tokens[k], path)); // used to be parsed with stoull (C2-19)
        }
        list.features.push_back(std::move(values));
    }
    return list;
}

inline LoadSave::NodeIdMap LoadSave::MapNodeIds(const TextEdgeList& list, const bool relabeling) {
    NodeIdMap ids;
    std::vector<INDEX> distinct;
    distinct.reserve(2 * list.edges.size());
    for (const auto& [u, v] : list.edges) {
        distinct.push_back(u);
        distinct.push_back(v);
    }
    std::sort(distinct.begin(), distinct.end());
    distinct.erase(std::unique(distinct.begin(), distinct.end()), distinct.end());
    const INDEX bound = distinct.empty() ? 0 : distinct.back() + 1; // max id + 1
    const bool fitsHeader = list.hasHeaderNodes && bound <= list.headerNodes;
    if (!relabeling || fitsHeader || distinct.size() == bound) {
        // ids used as they are; the header count keeps isolated nodes
        ids.nodes = std::max(bound, list.headerNodes);
        return ids;
    }
    // compact the ids to 0 ... k-1 in increasing order
    ids.newToOriginal = distinct;
    ids.originalToNew.reserve(distinct.size());
    for (INDEX i = 0; i < distinct.size(); ++i) {
        ids.originalToNew.emplace(distinct[i], i);
    }
    ids.nodes = std::max<INDEX>(distinct.size(), list.headerNodes);
    return ids;
}

inline LoadSave::NodeTable LoadSave::ReadNodeTable(const std::string& path) {
    std::ifstream infile(path);
    if (!infile) {
        throw std::runtime_error("Load: cannot open " + path);
    }
    NodeTable table;
    std::string line;
    std::vector<std::string> tokens;
    std::vector<std::string> comment;
    while (std::getline(infile, line)) {
        comment.clear();
        if (!libgraph_detail::tokenize_line(line, tokens, &comment)) {
            if (comment.size() > 1 && table.rows.empty() && table.names.empty()) {
                table.names.assign(comment.begin() + 1, comment.end());
            }
            continue;
        }
        std::vector<double> values;
        values.reserve(tokens.size() - 1);
        for (std::size_t k = 1; k < tokens.size(); ++k) {
            values.push_back(ParseValue(tokens[k], path));
        }
        table.rows.emplace_back(ParseIndex(tokens[0], path), std::move(values));
    }
    return table;
}


#endif //LOADSAVE_H
