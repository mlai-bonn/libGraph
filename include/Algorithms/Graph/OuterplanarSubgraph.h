//
// Created by anonymous on 12.08.21.
//

#ifndef CLOSURES_OUTERPLANARSUBGRAPH_H
#define CLOSURES_OUTERPLANARSUBGRAPH_H

#include <algorithm>
#include <filesystem>
#include <limits>
#include <random>
#include <regex>
#include <string>
#include <vector>
#include "GraphDataStructures/GraphBase.h"
#include "GraphDataStructures/OuterplanarGraphData.h"
#include "Algorithms/Graph/GraphAlgorithms.h"
#include "io/StaticFunctions.h"



class OuterplanarSubgraph {
public:
    explicit OuterplanarSubgraph(const GraphStruct & graph) : _graph(graph) {};
    OuterplanarSubgraph(const OuterplanarSubgraph&) = default;
    virtual ~OuterplanarSubgraph() = default;

    virtual void generate(GraphStruct& subgraph, int seed, bool print) = 0;

    /**
     * @brief Generates num_subgraphs subgraphs.
     * @param out_path if empty, the subgraphs are returned in subgraphs; otherwise they are saved as
     * out_path/subgraph_<i>.bgfs (the directory is created if needed). Earlier subgraph_<i>.bgfs files in out_path are
     * deleted first; no other file is touched.
     */
    void subgraphs(int num_subgraphs, std::vector<GraphStruct>& subgraphs, int seed, const std::string& out_path = ""){
        std::mt19937_64 generator(seed);
        std::uniform_int_distribution<int> distribution(0, std::numeric_limits<int>::max());

        if (out_path.empty()) {
            subgraphs.clear();
            for (int i = 0; i < num_subgraphs; ++i) {
                subgraphs.emplace_back();
                generate(subgraphs.back(), distribution(generator), false);
            }
        }
        else{
            // delete the subgraphs of an earlier run (subgraph_<i>.bgfs), but no other file
            std::filesystem::create_directories(out_path);
            const std::regex own_file("subgraph_[0-9]+\\.bgfs");
            for (const auto & entry : std::filesystem::directory_iterator(out_path)){
                if (entry.is_regular_file() && std::regex_match(entry.path().filename().string(), own_file)){
                    std::filesystem::remove(entry.path());
                }
            }
            for (int i = 0; i < num_subgraphs; ++i) {
                GraphStruct subgraph;
                SaveParams saveParams = {.graphPath = out_path, .Name = "subgraph_" + std::to_string(i)};
                generate(subgraph, distribution(generator), false);
                subgraph.Save(saveParams);
            }
        }
    }

    void subgraph_extended(GraphStruct& subgraph, OuterplanarGraphData& outerplanarGraphData, int seed, bool print){
        generate(subgraph, seed, print);
        outerplanarGraphData = OuterplanarGraphData(subgraph);
    }
    void subgraphs_extended(int num_subgraphs, std::vector<OuterplanarGraphData>& subgraphs, int seed){
        std::mt19937_64 generator(seed);
        std::uniform_int_distribution<int> distribution(0, std::numeric_limits<int>::max());
        subgraphs.clear();
        for (int i = 0; i < num_subgraphs; ++i) {
            GraphStruct subgraph;
            subgraphs.emplace_back();
            subgraph_extended(subgraph, subgraphs.back(), distribution(generator), false);
        }
    }




protected:
    const GraphStruct& _graph;
};




/**
 * @brief Statistics of outerplanar graphs: one entry per analysed graph in every vector.
 * @details ComponentSizes / ComponentFaces hold the node and inner-face counts of the biconnected components with
 * more than two nodes; ComponentNumber, BiggestComponent and FaceNumbers their number, the biggest size and the
 * largest face count (0 for a forest). getStatistics appends one graph, += appends another statistics object.
 */
struct OuterplanarGraphStatistics{
    OuterplanarGraphStatistics() = default;
    explicit OuterplanarGraphStatistics(const GraphStruct& outerplanarGraph);
    std::vector<std::vector<int>> ComponentSizes;
    std::vector<std::vector<int>> ComponentFaces;
    std::vector<double> ComponentNumber;
    std::vector<double> BiggestComponent;
    std::vector<double> FaceNumbers;
    void operator +=(const OuterplanarGraphStatistics& other){
        ComponentSizes.insert(ComponentSizes.end(), other.ComponentSizes.begin(),  other.ComponentSizes.end());
        ComponentFaces.insert(ComponentFaces.end(), other.ComponentFaces.begin(),  other.ComponentFaces.end());
        ComponentNumber.insert(ComponentNumber.end(), other.ComponentNumber.begin(),  other.ComponentNumber.end());
        BiggestComponent.insert(BiggestComponent.end(), other.BiggestComponent.begin(),  other.BiggestComponent.end());
        FaceNumbers.insert(FaceNumbers.end(), other.FaceNumbers.begin(), other.FaceNumbers.end());
    };
    void getStatistics(const GraphStruct& outerplanarGraph);
    void evaluate(std::vector<std::string>& headers, std::vector<std::string>& values) const;
};

inline void OuterplanarGraphStatistics::getStatistics(const GraphStruct &outerplanarGraph) {
    std::vector<GraphStruct> components;
    GraphAlgorithms::GetBiconnectedComponents(outerplanarGraph, components);
    this->ComponentSizes.emplace_back();
    this->ComponentFaces.emplace_back();
    std::vector<int>& sizes = this->ComponentSizes.back();
    std::vector<int>& faces = this->ComponentFaces.back();
    for (auto& component : components) {
        if (component.nodes() > 2) {
            sizes.emplace_back(static_cast<int>(component.nodes()));
            faces.emplace_back(0);
            GraphAlgorithms::GetBiconnectedOuterplanarFaceNum(component, faces.back());
        }
    }
    // a forest has no component with more than two nodes: report 0 instead of dereferencing end()
    this->ComponentNumber.emplace_back(static_cast<double>(sizes.size()));
    this->BiggestComponent.emplace_back(sizes.empty() ? 0 : *std::max_element(sizes.begin(), sizes.end()));
    this->FaceNumbers.emplace_back(faces.empty() ? 0 : *std::max_element(faces.begin(), faces.end()));
}

inline OuterplanarGraphStatistics::OuterplanarGraphStatistics(const GraphStruct& outerplanarGraph) {
    getStatistics(outerplanarGraph);
}


inline void OuterplanarGraphStatistics::evaluate(std::vector<std::string> &headers, std::vector<std::string> &values) const {
    headers.clear();
    values.clear();
    headers = {"Avg. Component Number", "Std. Component Number", "Avg. Biggest Component", "Std. Biggest Component", "Avg. Face Number", "Std. Face Number"};
    values = {std::to_string(StaticFunctionsLib::mean(ComponentNumber)),
              std::to_string(StaticFunctionsLib::standard_deviation(ComponentNumber)),
              std::to_string(StaticFunctionsLib::mean(BiggestComponent)),
              std::to_string(StaticFunctionsLib::standard_deviation(BiggestComponent)),
              std::to_string(StaticFunctionsLib::mean(FaceNumbers)),
              std::to_string(StaticFunctionsLib::standard_deviation(FaceNumbers))};
}






#endif //CLOSURES_OUTERPLANARSUBGRAPH_H
