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
                if (patternNum == -1 || graphSizes == nullptr || sizesNumMap[LabelVector.size()] < patternNum) {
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
    std::unordered_map<INDEX, INDEX> sizesNumMap;
    if (graphSizes != nullptr) {
        for (INDEX size : *graphSizes) {
            sizesNumMap.insert({size, 0});
        }
    }
    for (const auto &entry: std::filesystem::directory_iterator(graphPath)) {
        if (std::filesystem::is_regular_file(entry)) {
            if (entry.path().extension().string() == extension || extension.empty()) {
                std::string path = entry.path().string();
                if (searchName.empty() || path.find(searchName) != std::string::npos) {
                    T graph(path, LoadOptions{.relabeling = true, .withLabels = true, .labelPath = labelPath});
                    if (graphSizes == nullptr ||
                        graphSizes->find(static_cast<int>(graph.nodes())) != graphSizes->end()) {
                        if (patternNum == -1 || graphSizes == nullptr ||
                            sizesNumMap[graph.nodes()] < patternNum) {
                            graphs.emplace_back(graph);
                            if (graphSizes != nullptr) {
                                ++sizesNumMap[graph.nodes()];
                            }
                            }
                        }
                }
            }
        }
    }
    if (sort) {
        // `T::sort_by_name` may be a dependent nested type (a comparator type).
        // Use `typename` and brace-init to create a temporary comparator object.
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


#endif //LOADSAVE_H
