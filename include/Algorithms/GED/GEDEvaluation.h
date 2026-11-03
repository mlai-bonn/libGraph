//
// Created by florian on 09.09.25.
//

#ifndef GED_EVALUATION_H
#define GED_EVALUATION_H
#include <algorithm>
#include <numeric>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "GEDStructs.h"
#include "typedefs.h"
#include "GraphDataStructures/GraphBase.h"

template <typename T>
struct GEDEvaluation {
    double distance = std::numeric_limits<double>::max();
    double lower_bound = std::numeric_limits<double>::min();
    double upper_bound = std::numeric_limits<double>::max();
    std::pair<T*, T*> graphs = {nullptr, nullptr};
    std::pair<INDEX, INDEX> graph_ids = {std::numeric_limits<INDEX>::max(), std::numeric_limits<INDEX>::max()};
    std::pair<Nodes, Nodes> node_mapping = {std::vector<NodeId>(), std::vector<NodeId>()};
    std::string graph_data_name;
    double time = std::numeric_limits<double>::max();
    bool valid = false;

    void get_edit_operations(std::unordered_set<EditOperation, EditOperationHash>& edit_operations) const;
    void get_edit_path(EditPath<T>& edit_path, int seed = 42, bool connected_only = false, std::vector<EditPathStrategy> strategies = {EditPathStrategy::Random}) const;

    // edit path extension
    void remove_edge(EditPath<T>& edit_path, const EditOperation& operation, bool remove_isolated_nodes=false) const;
    static void add_edge(EditPath<T>& edit_path, const EditOperation& operation);
    static void relabel_edge(EditPath<T>& edit_path, const EditOperation& operation);
    void remove_node(EditPath<T>& edit_path, const EditOperation& operation, bool remove_isolated_nodes=false) const;
    static void add_node(EditPath<T>& edit_path, const EditOperation& operation);
    static void relabel_node(EditPath<T>& edit_path, const EditOperation& operation);

};

template<typename T>
std::vector<int> CheckResultsValidity(const std::vector<GEDEvaluation<T>>& results);

template <typename T>
inline void GEDEvaluation<T>::get_edit_operations(std::unordered_set<EditOperation, EditOperationHash>& edit_operations) const {
    edit_operations.clear();
    // get list of edit operations from the node mapping (get node operations) and derive edge operations
    const Nodes& mapping_first = node_mapping.first;
    const Nodes& mapping_second = node_mapping.second;


    std::set<NodeId> deleted_nodes;
    std::set<NodeId> inserted_nodes;
    std::set<NodeId> relabeled_nodes;
    std::set<EDGE> deleted_edges;
    std::set<EDGE> inserted_edges;
    std::set<EDGE> relabeled_edges;
    // node operations

    // Find deleted nodes id is in SOURCE SPACE
    NodeId source_id = 0;
    for (auto target_id : mapping_first) {
        if (target_id > mapping_second.size()) {
            deleted_nodes.insert(source_id);
        }
        ++source_id;
    }

    // Find inserted nodes id is in TARGET SPACE
    NodeId target_id = 0;
    for (auto s_id : mapping_second) {
        if (s_id > mapping_first.size()) {
            inserted_nodes.insert(target_id);
        }
        ++target_id;
    }

    // Find relabeled nodes id is in SOURCE SPACE
    // K6: GEDLIB gives every node of an UNLABELED graph the label 0 (AddGraphToGEDEnvironment) and charges
    // a relabel when the mapped node's label differs. label() also reports 0 on an unlabelled graph, so the
    // labels are compared whenever one of the graphs is labelled; two unlabelled graphs never relabel.
    if (graphs.first->labelType != LABEL_TYPE::UNLABELED || graphs.second->labelType != LABEL_TYPE::UNLABELED) {
        source_id = 0;
        for (auto x : mapping_first) {
            if (x < mapping_second.size()) {
                // check if labels are different
                if (graphs.first->label(source_id) != graphs.second->label(x)) {
                    relabeled_nodes.insert(source_id);
                }
            }
            ++source_id;
        }
    }

    // Find relabeled edges id is in SOURCE SPACE
    for (auto source_i = 0; source_i < graphs.first->nodes(); ++source_i) {
        for (auto source_j : graphs.first->get_neighbors(source_i)) {
            if (source_i < source_j) {
                NodeId target_i = mapping_first[source_i];
                NodeId target_j = mapping_first[source_j];
                if (target_i < mapping_second.size() && target_j < mapping_second.size()) {
                    if (graphs.first->IsEdge(source_i, source_j) && graphs.second->IsEdge(target_i, target_j)) {
                        // check if labels are different
                        if (graphs.first->GetEdgeData({source_i, source_j}, "label") != graphs.second->GetEdgeData({target_i, target_j}, "label")) {
                            relabeled_edges.insert({source_i, source_j});
                        }
                    }
                }
            }
        }
    }

    // Edge operations
    // Find deleted edges id is in SOURCE SPACE
    for (NodeId source_i = 0; source_i < graphs.first->nodes(); ++source_i) {
        for (NodeId source_j : graphs.first->get_neighbors(source_i)) {
            NodeId target_i = mapping_first[source_i];
            NodeId target_j = mapping_first[source_j];
            if (source_i < source_j) { // to avoid double counting
                // check if edge exists in second graph
                if (target_i < mapping_second.size() && target_j < mapping_second.size()) {
                    if (!graphs.second->IsEdge(target_i, target_j)) {
                        deleted_edges.insert({source_i, source_j});
                    }
                } else {
                    deleted_edges.insert({source_i, source_j});
                }
            }
        }
    }
    // Find inserted edges id is in TARGET SPACE
    for (auto target_i = 0; target_i < graphs.second->nodes(); ++target_i) {
        for (auto target_j : graphs.second->get_neighbors(target_i)) {
            if (target_i < target_j) {
                NodeId source_i = mapping_second[target_i];
                NodeId source_j = mapping_second[target_j];
                if (source_i < mapping_first.size() && source_j < mapping_first.size()) {
                    if (!graphs.first->IsEdge(source_i, source_j)) {
                        inserted_edges.insert({target_i, target_j});
                    }
                } else {
                    inserted_edges.insert({target_i, target_j});
                }
            }
        }
    }

    // Create the edit operations
    for (auto x : deleted_nodes) {
        EditOperation operation = {
            .operationObject = OperationObject::NODE,
            .type = EditType::DELETE,
            .node = x,
        };
        edit_operations.insert(operation);
    }
    for (auto x : inserted_nodes) {
        EditOperation operation = {
            .operationObject = OperationObject::NODE,
            .type = EditType::INSERT,
            .node = x,
        };
        edit_operations.insert(operation);
    }
    for (auto x : relabeled_nodes) {
        EditOperation operation = {
            .operationObject = OperationObject::NODE,
            .type = EditType::RELABEL,
            .node = x,
        };
        edit_operations.insert(operation);
    }
    for (auto x : deleted_edges) {
        EditOperation operation = {
            .operationObject = OperationObject::EDGE,
            .type = EditType::DELETE,
            .edge = x,
        };
        edit_operations.insert(operation);
    }
    for (auto x : inserted_edges) {
        EditOperation operation = {
            .operationObject = OperationObject::EDGE,
            .type = EditType::INSERT,
            .edge = x,
        };
        edit_operations.insert(operation);
    }
    for (auto x : relabeled_edges) {
        EditOperation operation = {
            .operationObject = OperationObject::EDGE,
            .type = EditType::RELABEL,
            .edge = x,
        };
        edit_operations.insert(operation);
    }
}

template <typename T>
inline void GEDEvaluation<T>::get_edit_path(EditPath<T>& edit_path, int seed, bool connected_only, std::vector<EditPathStrategy> strategies) const
{
    // connected_only does not change the path itself: CreateAllEditPaths filters the disconnected graphs.
    // Here it only decides whether the connectivity of every step graph is computed (and cached).
    bool delete_isolated_nodes = false;
    edit_path.compute_connectivity = connected_only;
    edit_path.total_costs = distance;
    edit_path.edit_operations.clear();
    get_edit_operations(edit_path.edit_operations);


    // add first graph to edit path graphs
    edit_path.source_graph = graphs.first;
    edit_path.target_graph = graphs.second;
    if (connected_only) {
        // GetConnectivity cannot handle 0-node graphs (C4-14)
        if (edit_path.source_graph->nodes() > 0) edit_path.source_graph->GetConnectivity();
        if (edit_path.target_graph->nodes() > 0) edit_path.target_graph->GetConnectivity();
    }

    edit_path.edit_path_graphs.clear();
    edit_path.edit_path_graphs.push_back(*edit_path.source_graph);
    edit_path.source_to_current = std::vector<NodeId>(edit_path.source_graph->nodes(), 0);
    std::iota(std::begin(edit_path.source_to_current), std::end(edit_path.source_to_current), 0);
    edit_path.target_to_current = node_mapping.second;
    edit_path.node_mapping = node_mapping;

    // get a random order of the edit_path.edit_operations and store it in edit_path.remaining_operations
    std::vector<EditOperation> operations_vector(edit_path.edit_operations.begin(), edit_path.edit_operations.end());
    std::mt19937 generator(seed);
    std::ranges::shuffle(operations_vector, generator);
    // store missing operations in corresponding vectors (using the order of operations_vector)
    std::vector<EditOperation> missing_edge_deletions;;
    std::vector<EditOperation> missing_edge_insertions;
    std::vector<EditOperation> missing_node_deletions;
    std::vector<EditOperation> missing_node_insertions;
    std::vector<EditOperation> missing_edge_relabels;
    std::vector<EditOperation> missing_node_relabels;
    edit_path.remaining_operations.clear();
    edit_path.remaining_edge_deletions.clear();
    edit_path.remaining_edge_insertions.clear();
    edit_path.remaining_node_deletions.clear();
    edit_path.remaining_node_insertions.clear();
    edit_path.remaining_edge_relabels.clear();
    edit_path.remaining_node_relabels.clear();

    for (auto x : operations_vector) {
        if (x.operationObject == OperationObject::NODE) {
            if (x.type == EditType::DELETE) {
                edit_path.remaining_node_deletions.insert(x);
                missing_node_deletions.push_back(x);
            } else if (x.type == EditType::INSERT) {
                edit_path.remaining_node_insertions.insert(x);
                missing_node_insertions.push_back(x);
            } else if (x.type == EditType::RELABEL) {
                edit_path.remaining_node_relabels.insert(x);
                missing_node_relabels.push_back(x);
            }
        } else if (x.operationObject == OperationObject::EDGE) {
            if (x.type == EditType::DELETE) {
                edit_path.remaining_edge_deletions.insert(x);
                missing_edge_deletions.push_back(x);
            } else if (x.type == EditType::INSERT) {
                edit_path.remaining_edge_insertions.insert(x);
                missing_edge_insertions.push_back(x);
            } else if (x.type == EditType::RELABEL) {
                edit_path.remaining_edge_relabels.insert(x);
                missing_edge_relabels.push_back(x);
            }
        }
    }



    // TODO apply strategies one by one to sort operations_vector
    unsigned long fixed_operations = 0;
    for (const auto& strategy : strategies) {
        switch (strategy) {
            case EditPathStrategy::Random:
                for (const auto& op : operations_vector) {
                    edit_path.remaining_operations.push_back(op);
                }
                missing_edge_deletions.clear();
                missing_edge_insertions.clear();
                missing_node_deletions.clear();
                missing_node_insertions.clear();
                missing_edge_relabels.clear();
                missing_node_relabels.clear();
                break;
            case EditPathStrategy::DeleteEdges: {
                // next add all edge deletions to remaining operations that are not yet added
                for (const auto& op : missing_edge_deletions) {
                    ++fixed_operations;
                        edit_path.remaining_operations.push_back(op);
                }
                missing_edge_deletions.clear();
                break;
            }
            case EditPathStrategy::InsertEdges: {
                // next add all edge insertions to remaining operations that are not yet added
                for (const auto& op : missing_edge_insertions) {
                    ++fixed_operations;
                        edit_path.remaining_operations.push_back(op);
                }
                missing_edge_insertions.clear();
                break;
            }
            case EditPathStrategy::DeleteNodes: {
                // next add all node deletions to remaining operations that are not yet added
                for (const auto& op : missing_node_deletions) {
                    ++fixed_operations;
                        edit_path.remaining_operations.push_back(op);
                }
                missing_node_deletions.clear();
                break;
            }
            case EditPathStrategy::InsertNodes: {
                // next add all node insertions to remaining operations that are not yet added
                for (const auto& op : missing_node_insertions) {
                    ++fixed_operations;
                        edit_path.remaining_operations.push_back(op);
                }
                missing_node_insertions.clear();
                break;
            }
            case EditPathStrategy::RelabelEdges: {
                // next add all edge relabelings to remaining operations that are not yet added
                for (const auto& op : missing_edge_relabels) {
                        edit_path.remaining_operations.push_back(op);
                }
                missing_edge_relabels.clear();
                break;
            }
            case EditPathStrategy::RelabelNodes: {
                // next add all node relabelings to remaining operations that are not yet added
                for (const auto& op : missing_node_relabels) {
                        edit_path.remaining_operations.push_back(op);
                }
                missing_node_relabels.clear();
                break;
            }
            case EditPathStrategy::RandomDeleteEdges: {
                // next add all edge deletions to remaining operations that are not yet added in random order
                for (const auto& op : missing_edge_deletions) {
                    auto random_insert_pos = std::uniform_int_distribution<size_t>(fixed_operations, edit_path.remaining_operations.size())(generator);
                    edit_path.remaining_operations.insert(std::next(edit_path.remaining_operations.begin(), random_insert_pos), op);
                }
                missing_edge_deletions.clear();
                break;
            }
            case EditPathStrategy::RandomInsertEdges: {
                // next add all edge insertions to remaining operations that are not yet added in random order
                for (const auto& op : missing_edge_insertions) {
                    auto random_insert_pos = std::uniform_int_distribution<size_t>(fixed_operations, edit_path.remaining_operations.size())(generator);
                    edit_path.remaining_operations.insert(std::next(edit_path.remaining_operations.begin(), random_insert_pos), op);
                }
                missing_edge_insertions.clear();
            }
            case EditPathStrategy::RandomDeleteNodes: {
                // next add all node deletions to remaining operations that are not yet added in random order
                for (const auto& op : missing_node_deletions) {
                    auto random_insert_pos = std::uniform_int_distribution<size_t>(fixed_operations, edit_path.remaining_operations.size())(generator);
                    edit_path.remaining_operations.insert(std::next(edit_path.remaining_operations.begin(), random_insert_pos), op);
                }
                missing_node_deletions.clear();
                break;
            }
            case EditPathStrategy::RandomInsertNodes: {
                // next add all node insertions to remaining operations that are not yet added in random order
                for (const auto& op : missing_node_insertions) {
                    auto random_insert_pos = std::uniform_int_distribution<size_t>(fixed_operations, edit_path.remaining_operations.size())(generator);
                    edit_path.remaining_operations.insert(std::next(edit_path.remaining_operations.begin(), random_insert_pos), op);
                }
                missing_node_insertions.clear();
                break;
            }
            case EditPathStrategy::RandomRelabelEdges: {
                // next add all edge relabelings to remaining operations that are not yet added in random order
                for (const auto& op : missing_edge_relabels) {
                    auto random_insert_pos = std::uniform_int_distribution<size_t>(0, edit_path.remaining_operations.size())(generator);
                    edit_path.remaining_operations.insert(std::next(edit_path.remaining_operations.begin(), random_insert_pos), op);
                }
                missing_edge_relabels.clear();
                break;
            }
            case EditPathStrategy::RandomRelabelNodes: {
                // next add all node relabelings to remaining operations that are not yet added in random order
                for (const auto& op : missing_node_relabels) {
                    auto random_insert_pos = std::uniform_int_distribution<size_t>(0, edit_path.remaining_operations.size())(generator);
                    edit_path.remaining_operations.insert(std::next(edit_path.remaining_operations.begin(), random_insert_pos), op);
                }
                missing_node_relabels.clear();
                break;
            }
            case EditPathStrategy::DeleteIsolatedNodes: {
                // turn on a flag to delete only isolated nodes
                delete_isolated_nodes = true;
            }
        }
    }
    // Check if all operations are added
    if (!missing_edge_deletions.empty() || !missing_edge_insertions.empty() || !missing_node_deletions.empty() || !missing_node_insertions.empty() || !missing_edge_relabels.empty() || !missing_node_relabels.empty()) {
        std::cerr << "Error: Not all edit operations have been added to edit_path.remaining_operations." << std::endl;
    }
    // Sizes of edit_path.remaining_operations and edit_path.edit_operations and operations_vector should be the same
    if (edit_path.remaining_operations.size() != edit_path.edit_operations.size() || edit_path.remaining_operations.size() != operations_vector.size()) {
        std::cerr << "Error: Sizes of edit_path.remaining_operations, edit_path.edit_operations and operations_vector do not match." << std::endl;
    }




    // Go through the edit operations and apply them one by one. Every iteration pops the front explicitly,
    // so the loop always terminates (it used to spin when an operation was not removed by Update).
    while (!edit_path.remaining_operations.empty()) {
        const EditOperation next_operation = edit_path.remaining_operations.front();
        edit_path.remaining_operations.pop_front();
        if (!edit_path.IsRemaining(next_operation)) {
            // already applied as part of an earlier operation (e.g. a node insertion done by add_edge)
            continue;
        }

        if (next_operation.operationObject == OperationObject::EDGE) {
            if (next_operation.type == EditType::DELETE) {
                remove_edge(edit_path, next_operation, delete_isolated_nodes);
            } else if (next_operation.type == EditType::INSERT) {
                add_edge(edit_path, next_operation);
            } else if (next_operation.type == EditType::RELABEL) {
                relabel_edge(edit_path, next_operation);
            }
        } else if (next_operation.operationObject == OperationObject::NODE) {
            if (next_operation.type == EditType::DELETE) {
                remove_node(edit_path, next_operation, delete_isolated_nodes);
            }
            else if (next_operation.type == EditType::INSERT) {
                add_node(edit_path, next_operation);
            } else if (next_operation.type == EditType::RELABEL) {
                relabel_node(edit_path, next_operation);
            }
        }
        if (edit_path.IsRemaining(next_operation)) {
            // it would be applied a second time later on: the mapping or the path state is inconsistent
            std::ostringstream message;
            message << "get_edit_path: edit operation " << next_operation << " was not applied";
            throw std::logic_error(message.str());
        }
    }

    //     // first edge deletions
    //     while (!edit_path.remaining_edge_deletions.empty()) {
    //         auto it = edit_path.remaining_edge_deletions.begin();
    //         remove_edge(edit_path, *it);
    //     }
    //     // Then edge insertions
    //     while (!edit_path.remaining_edge_insertions.empty()) {
    //         auto it = edit_path.remaining_edge_insertions.begin();
    //         add_edge(edit_path, *it);
    //     }
    //
    //     // Then remaining node deletions
    //     while (!edit_path.remaining_node_deletions.empty()) {
    //         auto it = edit_path.remaining_node_deletions.begin();
    //         remove_node(edit_path, *it);
    //     }
    //
    //     // Then remaining node insertions
    //     while (!edit_path.remaining_node_insertions.empty()) {
    //         auto it = edit_path.remaining_node_insertions.begin();
    //         add_node(edit_path, *it);
    //     }
    //     // TODO relabellings
    //     while (!edit_path.remaining_node_relabels.empty()) {
    //         auto it = edit_path.remaining_node_relabels.begin();
    //         relabel_node(edit_path, *it);
    //     }
    //     while (!edit_path.remaining_edge_relabels.empty()) {
    //         auto it = edit_path.remaining_edge_relabels.begin();
    //         relabel_edge(edit_path, *it);
    //     }
    //
    // }
}

template <typename T>
inline void GEDEvaluation<T>::remove_edge(EditPath<T> &edit_path, const EditOperation &operation, bool remove_isolated_nodes) const {
    const NodeId source_i = operation.edge.first;
    const NodeId source_j = operation.edge.second;
    const NodeId current_i = edit_path.source_to_current[source_i];
    const NodeId current_j = edit_path.source_to_current[source_j];
    EditOperation current_operation = operation;
    current_operation.edge = {current_i, current_j};
    // if an edge deletion creates an isolated node, delete the node as well
    // new graph after deleting the edge
    T new_graph = edit_path.edit_path_graphs.back();
    const std::string name = edit_path.source_graph->GetName() + "_step_" + std::to_string(edit_path.edit_path_graphs.size()) + "_" + edit_path.target_graph->GetName();
    new_graph.SetName(name);
    new_graph.RemoveEdge(current_i, current_j);
    if (edit_path.compute_connectivity) {
        new_graph.GetConnectivity();
    }

    edit_path.Update(std::move(new_graph), operation, current_operation);

    if (remove_isolated_nodes) {
        // new_graph was moved into the path: read the stored copy (K1, no use-after-move)
        const T& updated_graph = edit_path.edit_path_graphs.back();
        // check if node1 is isolated
        if (updated_graph.degree(current_i) == 0) {
            EditOperation isolated_node_deletion = {
                .operationObject = OperationObject::NODE,
                .type = EditType::DELETE,
                .node = source_i,
            };
            if (edit_path.remaining_node_deletions.contains(isolated_node_deletion)) {
                // swap to the front of the remaining operations
                edit_path.remaining_operations.remove(isolated_node_deletion);
                edit_path.remaining_operations.push_front(isolated_node_deletion);
            }
        }
        // check if node2 is isolated
        if (updated_graph.degree(current_j) == 0) {
            EditOperation isolated_node_deletion = {
                .operationObject = OperationObject::NODE,
                .type = EditType::DELETE,
                .node = source_j,
            };
            if (edit_path.remaining_node_deletions.contains(isolated_node_deletion)) {
                // swap to the front of the remaining operations
                edit_path.remaining_operations.remove(isolated_node_deletion);
                edit_path.remaining_operations.push_front(isolated_node_deletion);
                return;
            }
        }
    }
}

template <typename T>
inline void GEDEvaluation<T>::remove_node(EditPath<T> &edit_path, const EditOperation &operation, bool remove_isolated_nodes) const {
    const NodeId source_node = operation.node;
    NodeId current_node = edit_path.source_to_current[source_node];

    const EditOperation current_operation = {
        .operationObject = OperationObject::NODE,
        .type = EditType::DELETE,
        .node = current_node,
    };
    // check whether node has degree 0 o.w. delete all incident edges first
    T& last_graph = edit_path.edit_path_graphs.back();
    if (last_graph.degree(current_node) != 0) {
        for (const auto neighbor : edit_path.source_graph->get_neighbors(source_node)) {
            //update last_graph and current node
            T& last_path_graph = edit_path.edit_path_graphs.back();
            current_node = edit_path.source_to_current[source_node];
            // check wheter last graph still has the edge
            if (!last_path_graph.IsEdge(current_node, edit_path.source_to_current[neighbor])) {
                continue;
            }
            INDEX min = std::min(neighbor, source_node);
            INDEX max = std::max(neighbor, source_node);
            const EditOperation edge_deletion = {
                .operationObject = OperationObject::EDGE,
                .type = EditType::DELETE,
                .edge = {min, max},
            };

            if (edit_path.remaining_edge_deletions.contains(edge_deletion)) {
                remove_edge(edit_path, edge_deletion, remove_isolated_nodes);
            }
            else {

                std::cerr << "Warning: Edge deletion " << edge_deletion << " not found in remaining edge deletions when removing node " << operation << std::endl;
            }
        }
        if (!edit_path.remaining_node_deletions.contains(operation)) {
            // it could be that the remove edge operations already removed the node. Thus, we check again if the node still exists in the remaining_node_deletions
            return;
        }
        current_node = edit_path.source_to_current[source_node];
        if (edit_path.edit_path_graphs.back().degree(current_node) != 0) {
            // RemoveNode would refuse, but the maps below would still be shifted (C4-10)
            throw std::logic_error("get_edit_path: node " + std::to_string(source_node) +
                                   " still has edges after its incident edge deletions");
        }
    }
    // new graph
    T new_graph = edit_path.edit_path_graphs.back();
    new_graph.RemoveNode(current_node);
    const std::string name = edit_path.source_graph->GetName() + "_step_" + std::to_string(edit_path.edit_path_graphs.size()) + "_" + edit_path.target_graph->GetName();
    new_graph.SetName(name);

    // Updating the maps
    for (NodeId i = source_node + 1; i < graphs.first->nodes(); ++i) {
        edit_path.source_to_current[i] -= 1;
    }
    for (NodeId j = 0; j < graphs.second->nodes(); ++j) {
        if (edit_path.target_to_current[j] > current_node) {
            edit_path.target_to_current[j] -=1;
        }
    }
    edit_path.source_to_current[source_node] = -1;

    edit_path.Update(std::move(new_graph), operation, current_operation);
}

template <typename T>
inline void GEDEvaluation<T>::add_edge(EditPath<T> &edit_path, const EditOperation &operation) {
    // Check if both nodes of the edge are already inserted
    const NodeId target_i = operation.edge.first;
    const NodeId target_j = operation.edge.second;

    NodeId current_i = edit_path.target_to_current[target_i];
    NodeId current_j = edit_path.target_to_current[target_j];

    // C4-01: a target node is present in the current graph iff its current id is a valid node id there.
    // Nodes not inserted yet still hold the mapping's sentinel (>= nodes()). Both checks are made before
    // any insertion. (The old bound max(n1, n2) failed once the current graph grew beyond it.)
    const INDEX current_nodes = edit_path.edit_path_graphs.back().nodes();
    const bool first_node_inserted = current_i < current_nodes;
    const bool second_node_inserted = current_j < current_nodes;

    if (!first_node_inserted) {
        const EditOperation first_node_insertion = {
            .operationObject = OperationObject::NODE,
            .type = EditType::INSERT,
            .node = operation.edge.first,
        };
        add_node(edit_path, first_node_insertion);
    }
    if (!second_node_inserted) {
        const EditOperation second_node_insertion = {
            .operationObject = OperationObject::NODE,
            .type = EditType::INSERT,
            .node = operation.edge.second,
        };
        add_node(edit_path, second_node_insertion);
    }

    // Update last graph if node is inserted
    const T& last_graph = edit_path.edit_path_graphs.back();
    // new graph after inserting the edge
    current_i = edit_path.target_to_current[target_i];
    current_j = edit_path.target_to_current[target_j];

    const EditOperation current_operation = {
        .operationObject = OperationObject::EDGE,
        .type = EditType::INSERT,
        .edge = {current_i, current_j},
    };

    T new_graph = last_graph;
    const std::string name = edit_path.source_graph->GetName() + "_step_" + std::to_string(edit_path.edit_path_graphs.size()) + "_" + edit_path.target_graph->GetName();
    new_graph.SetName(name);
    std::vector<double> edge_features = edit_path.target_graph->GetEdgeData(EDGE(target_i, target_j));
    new_graph.AddEdge(current_i, current_j, edge_features, true);
    if (edit_path.compute_connectivity) {
        new_graph.GetConnectivity();
    }
    edit_path.Update(std::move(new_graph), operation, current_operation);
}

template <typename T>
inline void GEDEvaluation<T>::add_node(EditPath<T> &edit_path, const EditOperation &operation) {
    const T& last_graph = edit_path.edit_path_graphs.back();
    // new graph after inserting the node
    auto new_graph = last_graph;
    // C4-03: the inserted node gets the target node's features (not {label}). K6: it is labelled whenever
    // either graph is labelled (label() is 0 on an unlabelled graph, as in GEDLIB), so the final graph
    // carries the target's labels even if the current graph is UNLABELED (e.g. all source nodes deleted).
    const std::vector<std::vector<double>> node_data{edit_path.target_graph->GetNodeData(operation.node)};
    if (new_graph.labelType != LABEL_TYPE::UNLABELED || edit_path.target_graph->labelType != LABEL_TYPE::UNLABELED) {
        new_graph.AddNodes(1, std::vector<Label>{edit_path.target_graph->label(operation.node)}, node_data);
    } else {
        new_graph.AddNodes(1, std::vector<Label>{}, node_data);
    }
    const std::string name = edit_path.source_graph->GetName() + "_step_" + std::to_string(edit_path.edit_path_graphs.size()) + "_" + edit_path.target_graph->GetName();
    new_graph.SetName(name);

    auto current_operation = EditOperation{
        .operationObject = OperationObject::NODE,
        .type = EditType::INSERT,
        .node = last_graph.nodes(),
    };

    //Update the maps
    edit_path.target_to_current[operation.node] = last_graph.nodes();

    edit_path.Update(std::move(new_graph), operation, current_operation);
}

template <typename T>
inline void GEDEvaluation<T>::relabel_edge(EditPath<T> &edit_path, const EditOperation &operation) {
    const T& last_graph = edit_path.edit_path_graphs.back();
    T new_graph = last_graph;
    NodeId source_i = operation.edge.first;
    NodeId source_j = operation.edge.second;
    NodeId target_i = edit_path.node_mapping.first[source_i];
    NodeId target_j = edit_path.node_mapping.first[source_j];
    NodeId current_i = edit_path.target_to_current[target_i];
    NodeId current_j = edit_path.target_to_current[target_j];

    const EditOperation current_operation = {
        .operationObject = OperationObject::EDGE,
        .type = EditType::RELABEL,
        .edge = {current_i, current_j},
    };

    std::vector<double> target_edge_data = edit_path.target_graph->GetEdgeData(EDGE(target_i, target_j));

    new_graph.RelabelEdge(current_i, current_j, target_edge_data);

    const std::string name = edit_path.source_graph->GetName() + "_step_" + std::to_string(edit_path.edit_path_graphs.size()) + "_" + edit_path.target_graph->GetName();
    new_graph.SetName(name);

    edit_path.Update(std::move(new_graph), operation, current_operation);
}

template <typename T>
inline void GEDEvaluation<T>::relabel_node(EditPath<T> &edit_path, const EditOperation &operation) {
    const NodeId source_i = operation.node;
    const NodeId current_i = edit_path.source_to_current[source_i];
    const NodeId target_i = edit_path.node_mapping.first[source_i];

    const EditOperation current_operation = {
        .operationObject = OperationObject::NODE,
        .type = EditType::RELABEL,
        .node = current_i,
    };

    const T& last_graph = edit_path.edit_path_graphs.back();
    T new_graph = last_graph;
    Label target_label = edit_path.target_graph->label(target_i);
    std::vector<double> target_node_data = edit_path.target_graph->GetNodeData(target_i);
    new_graph.RelabelNode(current_i, target_label, target_node_data);

    const std::string name = edit_path.source_graph->GetName() + "_step_" + std::to_string(edit_path.edit_path_graphs.size()) + "_" + edit_path.target_graph->GetName();
    new_graph.SetName(name);

    edit_path.Update(std::move(new_graph), operation, current_operation);
}

template<typename T>
inline std::vector<int> CheckResultsValidity(const std::vector<GEDEvaluation<T>>& results) {
    std::vector<int> invalids;
    for (size_t i = 0; i < results.size(); ++i) {
        const auto& result = results[i];
        const auto& fst = result.node_mapping.first;
        const auto& snd = result.node_mapping.second;
        const int fst_deleted_nodes = std::count_if(fst.begin(), fst.end(), [&](NodeId x){ return x > result.graphs.second->nodes(); });
        const int snd_deleted_nodes = std::count_if(snd.begin(), snd.end(), [&](NodeId x){ return x > result.graphs.first->nodes(); });
        auto first_set = std::set<std::decay_t<decltype(fst[0])>>{};
        for (const auto& v : fst) first_set.insert(v);
        auto second_set = std::set<std::decay_t<decltype(snd[0])>>{};
        for (const auto& v : snd) second_set.insert(v);
        bool has_duplicate = fst.size() - std::max(0, fst_deleted_nodes-1) != first_set.size() || snd.size() - std::max(0, snd_deleted_nodes-1) != second_set.size();
        bool distance_not_integer = false;
        //(std::abs(result.distance - std::round(result.distance)) > 1e-6);
        if (has_duplicate || distance_not_integer) {
            invalids.push_back(static_cast<int>(i));
        }
    }
    return invalids;
}

#endif //GED_EVALUATION_H
