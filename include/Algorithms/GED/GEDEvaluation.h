//
// Created by florian on 09.09.25.
//

#ifndef GED_EVALUATION_H
#define GED_EVALUATION_H
#include <algorithm>
#include <array>
#include <cstddef>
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

namespace ged_detail {
/* The edge label as GEDLIB receives it (AddGraphToGEDEnvironment): the "label" edge feature cast to INDEX.
 * Relabels are detected on these values, so that the edit path and GEDLIB's cost agree (C4-09).
 */
template<typename T>
INDEX EdgeLabelID(const T& graph, const EDGE& edge) {
    return static_cast<INDEX>(graph.GetEdgeData(edge, "label"));
}
} // namespace ged_detail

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
    /* P-43: checks that node_mapping is a consistent partial bijection between the two graphs: the sizes match
     * the node counts, and every mapped node (id below the other graph's node count) maps back to itself. Ids
     * >= the other graph's node count mean "not mapped" (GEDLIB uses GED_DUMMY_NODE). On failure, reason (if
     * given) describes the first problem. Does not change valid; see CheckNodeMapping and CheckResultValidity.
     */
    [[nodiscard]] bool consistent_node_mapping(std::string* reason = nullptr) const;
    void get_edit_path(EditPath<T>& edit_path, int seed = 42, bool connected_only = false, std::vector<EditPathStrategy> strategies = {EditPathStrategy::Random}) const;

    // edit path extension
    void remove_edge(EditPath<T>& edit_path, const EditOperation& operation, bool remove_isolated_nodes=false) const;
    static void add_edge(EditPath<T>& edit_path, const EditOperation& operation);
    static void relabel_edge(EditPath<T>& edit_path, const EditOperation& operation);
    void remove_node(EditPath<T>& edit_path, const EditOperation& operation, bool remove_isolated_nodes=false) const;
    static void add_node(EditPath<T>& edit_path, const EditOperation& operation);
    static void relabel_node(EditPath<T>& edit_path, const EditOperation& operation);

};

/* P-43: the one validator for a GED result. Sets result.valid to the outcome (both ways) and returns it. */
template<typename T>
bool CheckNodeMapping(GEDEvaluation<T>& result, std::string* reason = nullptr);

/* The indices of the results whose node mapping is not consistent (see consistent_node_mapping). */
template<typename T>
std::vector<int> CheckResultsValidity(const std::vector<GEDEvaluation<T>>& results);

template <typename T>
inline bool GEDEvaluation<T>::consistent_node_mapping(std::string* reason) const {
    auto fail = [reason](const std::string& message) {
        if (reason) *reason = message;
        return false;
    };
    if (graphs.first == nullptr || graphs.second == nullptr) {
        return fail("graphs are not set");
    }
    const Nodes& forward = node_mapping.first;
    const Nodes& backward = node_mapping.second;
    const INDEX n1 = graphs.first->nodes();
    const INDEX n2 = graphs.second->nodes();
    if (forward.size() != n1 || backward.size() != n2) {
        return fail("mapping sizes " + std::to_string(forward.size()) + "/" + std::to_string(backward.size()) +
                    " do not match the node counts " + std::to_string(n1) + "/" + std::to_string(n2));
    }
    for (NodeId i = 0; i < n1; ++i) {
        const NodeId j = forward[i];
        if (j < n2 && backward[j] != i) {
            return fail("source node " + std::to_string(i) + " maps to " + std::to_string(j) + ", which maps back to " +
                        std::to_string(backward[j]));
        }
    }
    for (NodeId j = 0; j < n2; ++j) {
        const NodeId i = backward[j];
        if (i < n1 && forward[i] != j) {
            return fail("target node " + std::to_string(j) + " maps to " + std::to_string(i) + ", which maps back to " +
                        std::to_string(forward[i]));
        }
    }
    return true;
}

template<typename T>
inline bool CheckNodeMapping(GEDEvaluation<T>& result, std::string* reason) {
    result.valid = result.consistent_node_mapping(reason);
    return result.valid;
}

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
        if (target_id >= mapping_second.size()) { // not mapped (GEDLIB: dummy_node())
            deleted_nodes.insert(source_id);
        }
        ++source_id;
    }

    // Find inserted nodes id is in TARGET SPACE
    NodeId target_id = 0;
    for (auto s_id : mapping_second) {
        if (s_id >= mapping_first.size()) { // not mapped (GEDLIB: dummy_node())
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
    for (NodeId source_i = 0; source_i < graphs.first->nodes(); ++source_i) {
        for (auto source_j : graphs.first->get_neighbors(source_i)) {
            if (source_i < source_j) {
                NodeId target_i = mapping_first[source_i];
                NodeId target_j = mapping_first[source_j];
                if (target_i < mapping_second.size() && target_j < mapping_second.size()) {
                    if (graphs.first->IsEdge(source_i, source_j) && graphs.second->IsEdge(target_i, target_j)) {
                        // check if labels are different, as GEDLIB sees them (C4-09: the same cast as the wrapper)
                        if (ged_detail::EdgeLabelID(*graphs.first, {source_i, source_j}) != ged_detail::EdgeLabelID(*graphs.second, {target_i, target_j})) {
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
    for (NodeId target_i = 0; target_i < graphs.second->nodes(); ++target_i) {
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
    // P-42: the strategy list is normalised here (duplicates dropped, missing kinds filled in with their
    // Random* version) and an invalid list throws, instead of silently producing an incomplete path.
    {
        std::string error;
        if (!ged_detail::NormalizeStrategies(strategies, error)) {
            throw std::invalid_argument("get_edit_path: invalid strategy list: " + error);
        }
        // C4-10: an inconsistent map gives operations that do not turn the source into the target
        if (!consistent_node_mapping(&error)) {
            throw std::invalid_argument("get_edit_path: inconsistent node mapping: " + error);
        }
    }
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

    // P-27/C4-17: start from the canonical (sorted) order, so the shuffled order depends only on the seed
    // and not on the hash function or on the standard library's unordered_set iteration order. The shuffle
    // and the random positions use ged_detail's portable routines instead of std::shuffle and
    // std::uniform_int_distribution, whose results are implementation-defined.
    std::vector<EditOperation> operations_vector(edit_path.edit_operations.begin(), edit_path.edit_operations.end());
    std::sort(operations_vector.begin(), operations_vector.end());
    std::mt19937 generator(seed);
    ged_detail::Shuffle(operations_vector, generator);

    edit_path.remaining_operations.clear();
    edit_path.remaining_edge_deletions.clear();
    edit_path.remaining_edge_insertions.clear();
    edit_path.remaining_node_deletions.clear();
    edit_path.remaining_node_insertions.clear();
    edit_path.remaining_edge_relabels.clear();
    edit_path.remaining_node_relabels.clear();

    // operations not yet placed, per kind, in the shuffled order
    enum Kind { EdgeDeletion, EdgeInsertion, NodeDeletion, NodeInsertion, EdgeRelabel, NodeRelabel, KindCount };
    std::array<std::vector<EditOperation>, KindCount> missing;
    for (const auto& x : operations_vector) {
        const bool node = x.operationObject == OperationObject::NODE;
        switch (x.type) {
            case EditType::DELETE:
                (node ? edit_path.remaining_node_deletions : edit_path.remaining_edge_deletions).insert(x);
                missing[node ? NodeDeletion : EdgeDeletion].push_back(x);
                break;
            case EditType::INSERT:
                (node ? edit_path.remaining_node_insertions : edit_path.remaining_edge_insertions).insert(x);
                missing[node ? NodeInsertion : EdgeInsertion].push_back(x);
                break;
            case EditType::RELABEL:
                (node ? edit_path.remaining_node_relabels : edit_path.remaining_edge_relabels).insert(x);
                missing[node ? NodeRelabel : EdgeRelabel].push_back(x);
                break;
        }
    }

    // Build the order in a vector (C4-16: no std::next on a list). A deterministic strategy appends all
    // operations of its kind and fixes everything placed so far; a Random* strategy inserts its operations
    // at random positions after the fixed part. Relabels count as fixed like every other deterministic kind,
    // and RandomRelabel* is bounded by the fixed part too.
    std::vector<EditOperation> order;
    order.reserve(operations_vector.size());
    size_t fixed_operations = 0;
    auto append_fixed = [&](const Kind kind) {
        order.insert(order.end(), missing[kind].begin(), missing[kind].end());
        missing[kind].clear();
        fixed_operations = order.size();
    };
    auto insert_random = [&](const Kind kind) {
        for (const auto& op : missing[kind]) {
            const size_t position = ged_detail::UniformIndex(generator, fixed_operations, order.size());
            order.insert(order.begin() + static_cast<std::ptrdiff_t>(position), op);
        }
        missing[kind].clear();
    };
    for (const auto& strategy : strategies) {
        switch (strategy) {
            case EditPathStrategy::Random:
                order = operations_vector;
                for (auto& m : missing) {
                    m.clear();
                }
                break;
            case EditPathStrategy::DeleteEdges: append_fixed(EdgeDeletion); break;
            case EditPathStrategy::InsertEdges: append_fixed(EdgeInsertion); break;
            case EditPathStrategy::DeleteNodes: append_fixed(NodeDeletion); break;
            case EditPathStrategy::InsertNodes: append_fixed(NodeInsertion); break;
            case EditPathStrategy::RelabelEdges: append_fixed(EdgeRelabel); break;
            case EditPathStrategy::RelabelNodes: append_fixed(NodeRelabel); break;
            case EditPathStrategy::RandomDeleteEdges: insert_random(EdgeDeletion); break;
            case EditPathStrategy::RandomInsertEdges: insert_random(EdgeInsertion); break;
            case EditPathStrategy::RandomDeleteNodes: insert_random(NodeDeletion); break;
            case EditPathStrategy::RandomInsertNodes: insert_random(NodeInsertion); break;
            case EditPathStrategy::RandomRelabelEdges: insert_random(EdgeRelabel); break;
            case EditPathStrategy::RandomRelabelNodes: insert_random(NodeRelabel); break;
            case EditPathStrategy::DeleteIsolatedNodes:
                // turn on a flag to delete only isolated nodes
                delete_isolated_nodes = true;
                break;
        }
    }
    // a normalised strategy list places every operation exactly once
    if (order.size() != operations_vector.size()) {
        throw std::logic_error("get_edit_path: the strategies did not place every edit operation exactly once");
    }
    edit_path.remaining_operations.assign(order.begin(), order.end());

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
                // move it to the front; its old position is skipped once it is applied (no O(L) list::remove)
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
                // move it to the front (see above)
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
    edit_path.source_to_current[source_node] = GED_INVALID_NODE;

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
        if (!results[i].consistent_node_mapping()) {
            invalids.push_back(static_cast<int>(i));
        }
    }
    return invalids;
}

#endif //GED_EVALUATION_H
