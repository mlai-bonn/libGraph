//
// Created by Florian on 12.04.2021.
//

#ifndef CLOSURES_GRAPHCLOSURES_H
#define CLOSURES_GRAPHCLOSURES_H


#include <algorithm>
#include <chrono>
#include <deque>
#include <filesystem>
#include <iterator>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <vector>
#include "BaseOperator.h"
#include "Algorithms/Graph/OuterplanarSubgraphDFS.h"

enum class EGraphClosureType {
    EXACT_GEODESIC,
    EXACT_GEODESIC_ITERATIVE,
    APPROXIMATION_PRECLOSURE,
    APPROXIMATION_SUBSTRUCTURE,
    APPROXIMATION_LAYERING,
};

/**
 * @brief Parameters for the closure computation on graphs
 * @details The parameters are used to define the closure computation
 * @see ClosureParameters
 * @param closureType defines the closure function
 * @param element_to_add defines the element to add to the input set, works only if the input set is already closed
 * @param number_of_substructures defines the number of substructures used for the approximation
 * @param relative_threshold defines the relative theta for the approximation
 */
struct GraphClosureParameters : ClosureParameters {
    GraphClosureParameters() = default;
    // implicit on purpose: allows GraphClosureParameters({.input_set = {...}}), see ClosureParametersData
    GraphClosureParameters(ClosureParametersData data) : ClosureParameters(std::move(data)) {}

    EGraphClosureType closureType = EGraphClosureType::EXACT_GEODESIC;

    // Used only for approximation methods
    std::string path_to_substructures;
    std::vector<GraphStruct*> sub_structures;
    double relative_threshold = 0;
    INDEX absolute_threshold = 1;
    EGraphClosureType closure_on_substructures = EGraphClosureType::EXACT_GEODESIC;

    std::vector<NodeId> frequency;
};

/**
 * @brief Class for computing the closure of a _graph
 */
class GraphClosure : public BaseOperator<GraphStruct> {
public:
    /**
     * @brief Default constructor
     * @param graph Input _graph
     */
    explicit GraphClosure(GraphStruct& graph) : _graph(graph){
        Id = 0;
        _graph_distances = std::vector<int>(graph.nodes(), -2);
        _graph_containment_list = std::vector<int>(graph.nodes(), 0);
        _graph_predecessors = std::vector<std::vector<NodeId>>(graph.nodes(), std::vector<NodeId>());
        _graph_bfs_list = std::vector<int>(graph.nodes(), 0);
    };

    /**
     * @brief Computes the closure of the input set, the closure function is determined in the closure parameters
     * @param closureParameters defines all necessary parameters for the closure computation
     */
    void closure(ClosureParameters& closureParameters) override;




private:
    /**
     * @brief Forward search through the _graph
     * @param graph the _graph
     * @param closureParameters defines all necessary parameters for the closure computation
     */
    void bfs_forward(GraphClosureParameters& closureParameters, NodeId bfs_start, std::deque<NodeId> &bfsQueue);
    /**
     * @brief Backward search
     * @param closureParameters
     * @param bfsQueue
     * @param bfsElements
     * @param generatedElements
     */
    void bfs_backward(GraphClosureParameters &closureParameters,bool use_only_preclosure, std::deque<NodeId> &bfsQueue, std::deque<NodeId>& bfsElements, std::unordered_set<NodeId>& generatedElements);

    void set_break_condition(bool &break_condition, std::deque<NodeId> &newElements, GraphClosureParameters &closureParameters);

    static void get_generators(OuterplanarComponent& outerplanarComponent, std::set<NodeId> &input_set,
                        std::set<NodeId> &generator_set);

private:
    int Id = 0;
    std::vector<int> _graph_distances;
    std::vector<std::vector<NodeId>> _graph_predecessors;
    std::vector<int> _graph_containment_list;
    std::vector<int> _graph_bfs_list;
    GraphStruct& _graph;
    std::chrono::time_point<std::chrono::system_clock> time;
    int _iterations = 0;

    void substructure_approximation(GraphClosureParameters& parameters, const std::set<NodeId>& input);

    /**
     * @brief Geodesic closure (or preclosure) of input
     * @param element_to_add if not NO_ELEMENT, input minus this element is assumed closed and the search starts
     * from element_to_add only
     */
    void exact_geodesic_closure(GraphClosureParameters& closureParameters, const std::set<NodeId>& input, NodeId element_to_add, bool use_only_pre_closure);

    // added_elements = closed_set \ input_set, output_is_all, output_intersects_forbidden
    void finalize_outputs(GraphClosureParameters& parameters) const;

    /**
 * @brief Computes the closure of the input set
 * @param outerplanarGraphData
 * @param closureParameters
 */
    void outerplanar_closure(GraphClosureParameters &closureParameters, const std::set<NodeId>& input);
};

inline void GraphClosure::closure(ClosureParameters& closureParameters) {
    // the parameters must be GraphClosureParameters (the old C-style cast read closureType out of bounds otherwise)
    auto* parameters = dynamic_cast<GraphClosureParameters*>(&closureParameters);
    if (parameters == nullptr) {
        throw std::invalid_argument("GraphClosure::closure: the parameters must be of type GraphClosureParameters");
    }
    if (parameters->closureType == EGraphClosureType::APPROXIMATION_LAYERING) {
        throw std::invalid_argument("GraphClosure::closure: APPROXIMATION_LAYERING is not implemented");
    }
    // the effective input: input_set plus element_to_add; the caller's input_set and element_to_add are not changed
    const NodeId element_to_add = parameters->element_to_add;
    std::set<NodeId> input = parameters->input_set;
    if (element_to_add != ClosureParameters::NO_ELEMENT) {
        input.insert(element_to_add);
    }
    if (!input.empty() && *input.rbegin() >= _graph.nodes()) {
        throw std::out_of_range("GraphClosure::closure: node " + std::to_string(*input.rbegin()) + " is not a node of the graph");
    }
    // reset all outputs
    parameters->closed_set = input;
    parameters->added_elements.clear();
    parameters->output_is_all = false;
    parameters->output_intersects_forbidden = false;
    parameters->maximum_pre_closure_depth = 0;
    parameters->pre_closure_depth.clear();

    if (input.size() > 1) {
        switch (parameters->closureType) {
            case EGraphClosureType::EXACT_GEODESIC:
                exact_geodesic_closure(*parameters, input, element_to_add, parameters->onlyPreClosure);
                break;
            case EGraphClosureType::EXACT_GEODESIC_ITERATIVE: {
                // add the generators one by one; each intermediate set is closed, so each step searches from the new
                // generator only
                std::set<NodeId> closed;
                for (NodeId generator: input) {
                    std::set<NodeId> step_input = closed;
                    step_input.insert(generator);
                    exact_geodesic_closure(*parameters, step_input, generator, parameters->onlyPreClosure);
                    closed = parameters->closed_set;
                }
                break;
            }
            case EGraphClosureType::APPROXIMATION_PRECLOSURE:
                exact_geodesic_closure(*parameters, input, element_to_add, true);
                break;
            case EGraphClosureType::APPROXIMATION_SUBSTRUCTURE:
                substructure_approximation(*parameters, input);
                break;
            case EGraphClosureType::APPROXIMATION_LAYERING:
                break;
        }
    }
    finalize_outputs(*parameters);
}

inline void GraphClosure::finalize_outputs(GraphClosureParameters &parameters) const {
    parameters.added_elements.clear();
    std::set_difference(parameters.closed_set.begin(), parameters.closed_set.end(),
                        parameters.input_set.begin(), parameters.input_set.end(),
                        std::inserter(parameters.added_elements, parameters.added_elements.end()));
    parameters.output_is_all = parameters.closed_set.size() == _graph.nodes();
    parameters.output_intersects_forbidden = false;
    if (parameters.forbidden_elements != nullptr) {
        for (NodeId node: *parameters.forbidden_elements) {
            if (parameters.closed_set.find(node) != parameters.closed_set.end()) {
                parameters.output_intersects_forbidden = true;
                break;
            }
        }
    }
}

inline void GraphClosure::exact_geodesic_closure(GraphClosureParameters& closureParameters, const std::set<NodeId>& input, NodeId element_to_add, bool use_only_pre_closure) {

    //Check if outerplanar closure should be computed
    if (dynamic_cast<OuterplanarGraphData *>(&_graph) != nullptr) {
        closureParameters.closed_set = input;
        outerplanar_closure(closureParameters, input);
        return;
    }

    // If the _graph type is tree or outerplanar only preclosure is needed
    if (_graph.GetType() == GraphType::TREE || _graph.GetType() == GraphType::OUTERPLANAR) {
        use_only_pre_closure = true;
    }

    //Initialize variables
    _graph_distances.resize(_graph.nodes(), -2);
    std::fill(_graph_distances.begin(), _graph_distances.end(), -2);
    _graph_containment_list.resize(_graph.nodes(), 0);
    _graph_predecessors.resize(_graph.nodes(), std::vector<NodeId>());
    std::fill(_graph_predecessors.begin(), _graph_predecessors.end(), std::vector<NodeId>());
    _graph_bfs_list.resize(_graph.nodes(), 0);


    std::unordered_set<NodeId> generatedElements;
    std::deque<NodeId> bfsQueue;

    // set closed set to input set (added_elements is computed in finalize_outputs)
    closureParameters.closed_set = input;

    // determine all elements to start the bfs from
    std::deque<NodeId> bfs_root_elements;
    if (element_to_add != ClosureParameters::NO_ELEMENT){
        // the assumption is that the input set is already closed, i.e., one need to start the bfs search only from the element to add
        bfs_root_elements.push_back(element_to_add);
    }
    else {
        bfs_root_elements = std::deque<NodeId>(input.begin(), input.end());
    }

    closureParameters.maximum_pre_closure_depth = 0;
    _iterations = 0;
    bool break_condition = false;
    this->time = std::chrono::system_clock::now();
    set_break_condition(break_condition, bfs_root_elements, closureParameters);
    closureParameters.maximum_pre_closure_depth = 1;
    NodeId last_pre_closure_element = bfs_root_elements.back();
    bool new_pre_closure_step = false;
    while (!break_condition) {
        NodeId bfsStart = bfs_root_elements.front();

//Set detailed closure analysis
//            if (closureParameters.detailed_analysis) {
//                if (closureParameters.pre_closure_depth.find(closureParameters.maximum_pre_closure_depth) ==
//                    closureParameters.pre_closure_depth.end()) {
//                    // insert preclosure depth and empty vector to the map pre_closure_depth
//                    auto insert_pair = std::pair<int, std::vector<int>>(closureParameters.maximum_pre_closure_depth,
//                                                                        std::vector<int>());
//                    //closureParameters.pre_closure_depth.insert(insert_pair);
//                }
//                closureParameters.pre_closure_depth[closureParameters.maximum_pre_closure_depth].emplace_back(bfsStart);
//            }
        if (bfsStart == last_pre_closure_element) {
            new_pre_closure_step = true;
        }
        if (new_pre_closure_step) {
            last_pre_closure_element = bfs_root_elements.back();
            new_pre_closure_step = false;
            ++closureParameters.maximum_pre_closure_depth;
        }

        bfs_root_elements.pop_front();
//                if (_graph.graphType == graphType::OUTERPLANAR) {
//                    auto const it = generatedElements.find(bfsStart);
//                    if (it == generatedElements.end()) {
//                        bfs_forward(_graph, closureParameters.closed_set, bfsStart, bfsQueue);
//                        bfs_backward(_graph, closureParameters.closed_set, closureParameters, bfsQueue, bfs_root_elements,
//                                     generatedElements);
//                        ++iterations;
//                    }
//                } else {
        bfs_forward(closureParameters, bfsStart, bfsQueue);
        bfs_backward(closureParameters, use_only_pre_closure, bfsQueue, bfs_root_elements, generatedElements);
        ++_iterations;
//}
        // if the _graph is a tree and the theta is infinite one bfs is enough to find the closure
        if (_graph.GetType() == GraphType::TREE && closureParameters.theta == std::numeric_limits<int>::max()) {
            break;
        }
        set_break_condition(break_condition, bfs_root_elements, closureParameters);
    }
}

inline void GraphClosure::bfs_forward(GraphClosureParameters& closureParameters, NodeId bfs_start, std::deque<NodeId> &bfsQueue){

    //Forward Search through _graph O(m)
    //all elements in closed set
    ++Id;
    if (Id == 0){
        std::fill(_graph_containment_list.begin(), _graph_containment_list.end(), 0);
        std::fill(_graph_bfs_list.begin(), _graph_bfs_list.end(), 0);
        ++Id;
    }
    for (NodeId elem : closureParameters.closed_set) {
        _graph_containment_list[elem] = Id;
    }
    _graph_distances[bfs_start] = 0;
    _graph_bfs_list[bfs_start] = Id;
    _graph_predecessors[bfs_start].clear();
    bfsQueue.clear();
    bfsQueue.push_back(bfs_start);
    int visitedSize = 1;
    int clean_paths = 0;
    int lastDistance = std::numeric_limits<int>::max();
    while (!bfsQueue.empty()) {
        NodeId currentNodeId = bfsQueue.back();
        bfsQueue.pop_back();
        int currentDistance = _graph_distances[currentNodeId];
        if ((visitedSize == closureParameters.closed_set.size() && currentDistance > lastDistance)) {
            break;
        }
        // Use theta to stop search this corresponds to considering only shortest paths of length <= theta
        if (currentDistance + 1 > closureParameters.theta){
            break;
        }
        for (int i = 0; i < _graph.degree(currentNodeId); ++i) {
            NodeId neighborId = _graph.neighbor(currentNodeId, i);
            //Neighbor is unvisited by bfs
            if (_graph_bfs_list[neighborId] != Id) {
                _graph_distances[neighborId] = currentDistance + 1;
                _graph_bfs_list[neighborId] = Id;
                _graph_predecessors[neighborId].clear();
                _graph_predecessors[neighborId].push_back(currentNodeId);
                bfsQueue.push_front(neighborId);
                //Neighbor is in closed set
                if (_graph_containment_list[neighborId] == Id) {
                    ++visitedSize;
                }
            }
            else{
                if (_graph_distances[neighborId] == currentDistance + 1) {
                    _graph_predecessors[neighborId].push_back(currentNodeId);
                }
            }
        }
        if (visitedSize == closureParameters.closed_set.size()) {
            lastDistance = currentDistance;
        }
    }
}

inline void GraphClosure::bfs_backward(GraphClosureParameters &closureParameters, bool use_only_pre_closure,
                                       std::deque<NodeId> &bfsQueue, std::deque<NodeId>& bfsElements, std::unordered_set<NodeId>& generatedElements) {
    //Backward search
    ++Id;
    if (Id == 0){
        std::fill(_graph_containment_list.begin(), _graph_containment_list.end(), 0);
        ++Id;
    }
    bfsQueue.clear();
//        if (_graph.graphType == GraphType::OUTERPLANAR){
//            for (NodeId elem: closureParameters.input_set) {
//                _graph_containment_list[elem] = _Id;
//                bfsQueue.push_back(elem);
//            }
//        }
//        else {
    for (NodeId elem: closureParameters.closed_set) {
        _graph_containment_list[elem] = Id;
        bfsQueue.push_back(elem);
    }
//        }

    while (!bfsQueue.empty()){
        NodeId NextElementId = bfsQueue.back();
        bfsQueue.pop_back();
        for (NodeId NeighborNodeId : _graph_predecessors[NextElementId]) {
            if (_graph_containment_list[NeighborNodeId] != Id) {
                _graph_containment_list[NeighborNodeId] = Id;
                closureParameters.closed_set.insert(NeighborNodeId);
                bfsQueue.push_back(NeighborNodeId);

                // if analyse preclosure depth then store the depth of the newly found element
                if (closureParameters.analyze_pre_closure_depth){
                    if (closureParameters.pre_closure_depth.find(closureParameters.maximum_pre_closure_depth) ==
                        closureParameters.pre_closure_depth.end()) {
                        closureParameters.pre_closure_depth[closureParameters.maximum_pre_closure_depth] = std::vector<NodeId>(1, NeighborNodeId);
                    }
                    else{
                        closureParameters.pre_closure_depth[closureParameters.maximum_pre_closure_depth].emplace_back(NeighborNodeId);
                    }
                 }

                // Add the newly found elements to the bfs start nodes if not only the preclosure is computed
                if (!use_only_pre_closure){
                    bfsElements.push_back(NeighborNodeId);
                }
            }
            else{
                if (_graph.GetType() == GraphType::TREE){
                    generatedElements.insert(NeighborNodeId);
                }
            }
        }
    }

}

inline void GraphClosure::outerplanar_closure(GraphClosureParameters &closureParameters, const std::set<NodeId>& input) {
    auto* graph = dynamic_cast<OuterplanarGraphData *>(&_graph);
    if (graph != nullptr) {
        closureParameters.closed_set = input;
        GraphClosureParameters bbTreeParameters;
        for (const auto &elem: input) {
            graph->get_bb_tree_ids(elem, bbTreeParameters.input_set);
        }
        GraphClosure closure_bb_tree = GraphClosure(graph->get_bbTree());
        closure_bb_tree.closure(bbTreeParameters);
        int nodeId = 0;
        int componentId = 0;
        std::vector<std::set<NodeId>> componentInput = std::vector<std::set<NodeId>>(graph->Components.size(),
                                                                               std::set<NodeId>());
        std::vector<NodeOrComponent> nodeOrComponents;
        for (auto const &inputElement: input) {
            graph->get_components(inputElement, nodeOrComponents);
            for (auto const &nodeOrComp: nodeOrComponents) {
                if (nodeOrComp.is_component(componentId)) {
                    OuterplanarComponent &currentComponent = graph->Components[componentId];
                    componentInput[componentId].insert( currentComponent.NodeIdToComponentNodeId[inputElement]);
                }
            }
        }
        for (auto const &elem: bbTreeParameters.closed_set) {
            NodeOrComponent nodeComponent = graph->get_bbNodeOrComponent(elem);
            if (nodeComponent.is_node(nodeId)) {
                closureParameters.closed_set.insert(nodeId);
                graph->get_components(nodeId, nodeOrComponents);
                for (auto const &nodeOrComp: nodeOrComponents) {
                    if (nodeOrComp.is_component(componentId)) {
                        OuterplanarComponent &currentComponent = graph->Components[componentId];
                        componentInput[componentId].insert((int) currentComponent.componentId(nodeId));
                    }
                }
            }
        }

        for (int i = 0; i < graph->Components.size(); ++i) {
            OuterplanarComponent &component = graph->Components[i];
            GraphClosureParameters componentGraphClosureParameters;
            if (componentInput[i].size() > 1) {
                GraphClosure::get_generators(component, componentInput[i], componentGraphClosureParameters.input_set);
                GraphClosure componentClosure = GraphClosure(component.component);
                componentClosure.closure(componentGraphClosureParameters);
                for (auto const &elem: componentGraphClosureParameters.closed_set) {
                    closureParameters.closed_set.insert(component.nodeId(elem));
                }
            }
        }
    }
}

inline void GraphClosure::set_break_condition(bool &break_condition, std::deque<NodeId> &newElements, GraphClosureParameters &closureParameters)
{
    break_condition = newElements.empty();
    if (closureParameters.iteration_number > 0){
        break_condition = break_condition || _iterations > closureParameters.iteration_number;
    }
    if (closureParameters.timeConstraint != -1){
        double time_count = (double) std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now() - this->time).count();
        double max_time =  closureParameters.timeConstraint * 1000000;
        break_condition = break_condition || time_count > max_time ;
    }
}

inline void GraphClosure::get_generators(OuterplanarComponent& outerplanarComponent, std::set<NodeId> &input_set,
                                  std::set<NodeId> &generator_set) {
    // TODO get the three defining generators for each face
    generator_set.clear();
    std::vector<GraphStruct> faces;
    std::vector<std::vector<NodeId>> nodeToFaces;
    generator_set = input_set;
}

inline void GraphClosure::substructure_approximation(GraphClosureParameters& parameters, const std::set<NodeId>& input) {
    (void) input;
    parameters.frequency.clear();
    parameters.frequency.resize(_graph.nodes(), 0);
    if (parameters.relative_threshold != 0){
        parameters.absolute_threshold = (int) ((double) parameters.sub_structures.size() * parameters.relative_threshold);
    }
     if (!parameters.path_to_substructures.empty()){
        //load substructures by getting all graphs parameters.path_to_substructures
        std::vector<std::string> paths;
        // iterate over all files in all subdirectories of file_path that end with .bgfs
        for (const auto &entry: std::filesystem::recursive_directory_iterator(parameters.path_to_substructures)) {
            if (entry.path().extension() == ".bgfs") {
                paths.push_back(entry.path().string());
            }
        }
        for (const auto &p: paths) {
            GraphStruct substructure = GraphStruct(p);
            GraphClosure substructureClosure = GraphClosure(substructure);
            EGraphClosureType closureType = parameters.closureType;
            parameters.closureType = parameters.closure_on_substructures;
            substructureClosure.closure(parameters);
            this->closure(parameters);
            parameters.closureType = closureType;
            for (auto elem : parameters.closed_set) {
                ++parameters.frequency[elem];
            }
        }
        parameters.closed_set.clear();
        for (auto i = 0; i < _graph.nodes(); ++i){
            if (parameters.frequency[i] > parameters.absolute_threshold){
                parameters.closed_set.insert(i);
            }
        }
    }
    else{
        // compute the closure on each of the substructure
        for (auto substructure : parameters.sub_structures) {
            GraphClosure substructureClosure = GraphClosure(*substructure);
            // ordinary closure
            EGraphClosureType closureType = parameters.closureType;
            parameters.closureType = parameters.closure_on_substructures;
            substructureClosure.closure(parameters);
            for (auto elem: parameters.closed_set) {
                ++parameters.frequency[elem];
            }
            parameters.closureType = closureType;

        }
        parameters.closed_set.clear();
        for (auto i = 0; i < _graph.nodes(); ++i){
            if (parameters.frequency[i] > parameters.absolute_threshold){
                parameters.closed_set.insert(i);
            }
        }
    }
}


#endif //CLOSURES_GRAPHCLOSURES_H
