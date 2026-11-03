//
// Created by Florian on 10.03.2021.
//

#ifndef HOPS_ROOTEDPATTERN_H
#define HOPS_ROOTEDPATTERN_H

#include <deque>
#include <limits>
#include <map>
#include <stdexcept>
#include <utility>
#include <vector>
#include "typedefs.h"
#include "GraphFunctions.h"
#include "GraphDataStructures/GraphDirectedBase.h"

class RootedPattern {
public:
    RootedPattern() = default;

    /// \param tree the BFS (spanning) tree of the pattern, edges directed away from the root
    /// \param RootNode the root of the tree
    /// \param labelType the label type of the run (BFSOrderLabelMap is only built for labelled runs)
    /// \param labels the labels of the pattern nodes. If empty, the tree's labels are used. Hops passes the
    ///        pattern's own labels (C5-11: the BFS tree did not keep them, so the map stayed empty).
    explicit RootedPattern(DGraphStruct& tree, NodeId RootNode = -1, LABEL_TYPE labelType = LABEL_TYPE::UNLABELED,
                           const Labels& labels = Labels());
    void GetBFSOrder(NodeId RootNodeId);
    NodeId GetBFSOrderIndexByNodeId(NodeId Id) const;

    DGraphStruct tree;
    NodeId RootNode = 0;
    Nodes BFSOrderIndex;
    size_t NumberOfPartitions = 0;
    std::vector<std::pair<NodeId, Nodes>> BFSOrder = std::vector<std::pair<NodeId, Nodes>>();
    /// for every entry of BFSOrder: the children grouped by their (original, unmapped) label
    std::vector<std::map<Label, Nodes>> BFSOrderLabelMap = std::vector<std::map<Label, Nodes>>();
};

inline RootedPattern::RootedPattern(DGraphStruct& tree, NodeId RootNode, LABEL_TYPE labelType, const Labels& labels)
    : tree(tree), RootNode(RootNode) {
    this->BFSOrderIndex = Nodes(this->tree.nodes(), std::numeric_limits<INDEX>::max());
    if (this->RootNode != std::numeric_limits<INDEX>::max()) {
        this->GetBFSOrder(this->RootNode);
        const Labels& node_labels = labels.empty() ? this->tree.labels() : labels;
        if (labelType != LABEL_TYPE::UNLABELED) {
            if (!node_labels.empty() && node_labels.size() != this->tree.nodes()) {
                throw std::invalid_argument("RootedPattern: the number of labels does not match the pattern");
            }
            // an unlabelled pattern in a labelled run: every node has the default label 0
            auto label_of = [&node_labels](const NodeId node) { return node_labels.empty() ? Label{0} : node_labels[node]; };
            for (const auto& [parent, children] : this->BFSOrder) {
                this->BFSOrderLabelMap.emplace_back();
                for (const NodeId child : children) {
                    this->BFSOrderLabelMap.back()[label_of(child)].push_back(child);
                }
            }
        }
    }
}

inline void RootedPattern::GetBFSOrder(NodeId RootNodeId) {
    BFSOrder.clear();
    NumberOfPartitions = 0;
    std::vector<bool> VisitedNodes(tree.nodes(), false);
    // C5-20: a FIFO queue (the old vector::insert(begin()) made the BFS quadratic)
    std::deque<NodeId> CurrentNodes{RootNodeId};
    VisitedNodes[RootNodeId] = true;
    NodeId NodeCounter = 0;
    BFSOrderIndex[RootNodeId] = 0;
    while (!CurrentNodes.empty()) {
        const NodeId Current_Node = CurrentNodes.front();
        CurrentNodes.pop_front();
        const NodeId Degree = tree.out_degree(Current_Node);
        if (Degree > 0) {
            BFSOrder.emplace_back(Current_Node, Nodes());
            ++NumberOfPartitions;
            for (NodeId Id = 0; Id < Degree; ++Id) {
                const NodeId Child_Node = tree.neighbor(Current_Node, Id);
                if (!VisitedNodes[Child_Node]) {
                    CurrentNodes.push_back(Child_Node);
                    ++NodeCounter;
                    BFSOrderIndex[Child_Node] = NodeCounter;
                    BFSOrder.back().second.push_back(Child_Node);
                    VisitedNodes[Child_Node] = true;
                }
            }
        }
    }
}

/// The position of the node in the BFS order. Throws for nodes the root cannot reach (R-01: the old code
/// returned INDEX max and Hops wrote out of bounds with it).
inline NodeId RootedPattern::GetBFSOrderIndexByNodeId(NodeId Id) const {
    const NodeId index = BFSOrderIndex[Id];
    if (index == std::numeric_limits<INDEX>::max()) {
        throw std::invalid_argument("RootedPattern: node " + std::to_string(Id) + " is not reachable from the root");
    }
    return index;
}

#endif //HOPS_ROOTEDPATTERN_H
