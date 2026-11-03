//
// Created by anonymous on 07.11.21.
//

#ifndef CLOSURES_OUTERPLANARGRAPHDATA_H
#define CLOSURES_OUTERPLANARGRAPHDATA_H


#include "GraphBase.h"
#include "OuterplanarStructs.h"
#include "Algorithms/Graph/GraphAlgorithms.h"

class OuterplanarGraphData : public GraphStruct {
public:
    OuterplanarGraphData() : GraphStruct(){};
    explicit OuterplanarGraphData(const std::filesystem::path & path, const LoadOptions& options = {}) : GraphStruct(path, options){
        nodeToComponents = std::vector<std::vector<int>>(this->nodes());
        maxCompSize = std::vector<int>(this->nodes(), 0);
        set();
    };
    explicit OuterplanarGraphData(GraphStruct& graph) : GraphStruct(graph){
        nodeToComponents = std::vector<std::vector<int>>(graph.nodes());
        maxCompSize = std::vector<int>(graph.nodes(), 0);
        set();
    };

    std::vector<OuterplanarComponent> Components;

    GraphStruct& get_bbTree() {return bbTree.tree;};
    NodeOrComponent& get_bbNodeOrComponent(NodeId nodeId){return bbTree.BBNodesToNodeOrComponent[nodeId];};
    void get_components(NodeId nodeId, std::vector<NodeOrComponent>& nodeOrComponent);
    int get_component_num(NodeId nodeId){return (int) bbTree.nodeToBBNodes[nodeId].size();};
    int max_component_size(NodeId nodeId){return maxCompSize[nodeId];};
    void get_bb_tree_ids(NodeId nodeId, std::set<NodeId>& ids);
    void Reset(INDEX size) override;
    void Regenerate(INDEX size);

private:
    std::vector<std::vector<int>> nodeToComponents;
    std::vector<int> maxCompSize;
    BBTree bbTree;

    void init_outerplanar();
    void set();
};

inline void OuterplanarGraphData::Reset(INDEX size) {
    GraphStruct::Reset(size);
    nodeToComponents.clear();
    maxCompSize.clear();
    Components.clear();
    bbTree.tree = GraphStruct();
    bbTree.nodeToBBNodes.clear();
    bbTree.BBNodesToNodeOrComponent.clear();
    this->nodeToComponents = std::vector<std::vector<int>>(size);
    this->maxCompSize = std::vector<int>(size, 0);
}

inline void OuterplanarGraphData::Regenerate(INDEX size) {
    Reset(size);
    set();
}

inline void OuterplanarGraphData::set() {
    if (nodeToComponents.empty()){
        this->init_outerplanar();
    }
    bbTree.tree.SetType(GraphType::TREE);
    // work on a reference: static_cast<GraphStruct>(*this) copied the whole graph, once per component (C2-27)
    const GraphStruct& self = static_cast<const GraphStruct&>(*this);
    std::vector<std::vector<NodeId>> components;
    GraphAlgorithms::GetBiconnectedComponents(self, components);
    for (int i = 0; i < (int) components.size(); ++i) {
        auto & currentComponent = components[i];
        if (currentComponent.size() > 2) {
            Components.emplace_back();
            Components.back().component = GraphFunctions::SubGraph(self, currentComponent);
            Components.back().component.SetType(GraphType::OUTERPLANAR);
            Components.back().getInnerFaces();
        }
        for (int j = 0; j < (int) currentComponent.size(); ++j) {
            NodeId currentNodeId = currentComponent[j];
            nodeToComponents[currentNodeId].emplace_back(i);
            maxCompSize[currentNodeId] = std::max(maxCompSize[currentNodeId], (int) currentComponent.size());
            if (currentComponent.size() > 2) {
                Components.back().NodeIdToComponentNodeId[currentNodeId] = j;
                Components.back().ComponentNodeIdToNodeId[j] = currentNodeId;
            }
        }
    }
    // BB tree nodes: cut vertices / bridge ends first, then one node per component with more than two
    // nodes; they are counted first and added at once (AddNode per node used to rebuild per call)
    INDEX bbNodes = 0;
    for (int i = 0; i < (int) nodeToComponents.size(); ++i) {
        if (nodeToComponents[i].size() > 1 || max_component_size(i) == 2) {
            ++bbNodes;
        }
    }
    for (const auto& component : components) {
        if (component.size() > 2) {
            ++bbNodes;
        }
    }
    const NodeId firstBBNode = bbTree.tree.nodes();
    bbTree.tree.AddNodes(bbNodes);
    NodeId nextBBNode = firstBBNode;
    for (int i = 0; i < (int) nodeToComponents.size(); ++i) {
        auto & comps = nodeToComponents[i];
        if (comps.size() > 1 || max_component_size(i) == 2){
            NodeId currentNode = nextBBNode++;
            bbTree.nodeToBBNodes[i] = {currentNode};
            bbTree.BBNodesToNodeOrComponent[currentNode] = {i, -1};
        }
        else{
            bbTree.nodeToBBNodes[i] = {};
        }
    }
    int c = 0;
    for (auto & component : components) {
        auto & currentComponent = component;
        if (currentComponent.size() > 2) {
            NodeId component_node = nextBBNode++;
            for (unsigned int j : currentComponent) {
                bbTree.nodeToBBNodes[j].emplace_back(component_node);
                bbTree.BBNodesToNodeOrComponent[component_node] = {-1, c};
                NodeId currentNodeId = j;
                if (nodeToComponents[currentNodeId].size() > 1){
                    bbTree.tree.AddEdge(bbTree.nodeToBBNodes[currentNodeId][0], component_node);
                }
            }
        }
        else{
            --c;
            bbTree.tree.AddEdge(bbTree.nodeToBBNodes[component[0]][0], bbTree.nodeToBBNodes[component[1]][0]);
        }
        ++c;
    }
}

inline void OuterplanarGraphData::get_components(NodeId nodeId, std::vector<NodeOrComponent> &nodeOrComponent) {
    nodeOrComponent.clear();
    for(auto const & bbnode : bbTree.nodeToBBNodes[nodeId]){
        nodeOrComponent.emplace_back(bbTree.BBNodesToNodeOrComponent[bbnode]);
    }
}

inline void OuterplanarGraphData::get_bb_tree_ids(NodeId nodeId, std::set<NodeId>& ids) {
    ids.insert(bbTree.nodeToBBNodes[nodeId].begin(), bbTree.nodeToBBNodes[nodeId].end());
}

inline void OuterplanarGraphData::init_outerplanar() {
    nodeToComponents = std::vector<std::vector<int>>(nodes());
    maxCompSize = std::vector<int>(nodes(), 0);
}

inline void OuterplanarComponent::getInnerFaces() {

}

inline BBTree::~BBTree() {
}



#endif //CLOSURES_OUTERPLANARGRAPHDATA_H
