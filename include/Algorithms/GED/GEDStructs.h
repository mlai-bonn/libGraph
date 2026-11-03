//
// Created by florian on 09.09.25.
//

#ifndef GED_STRUCTS_H
#define GED_STRUCTS_H
#include <cstdint>
#include <iostream>
#include <limits>
#include <list>
#include <random>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

#include "typedefs.h"
#include "GraphDataStructures/GraphBase.h"

/* Node-map sentinels (P-43). GEDLIB marks an unmapped node with ged::GEDGraph::dummy_node(), which is
 * SIZE_MAX - 1; any id >= the other graph's node count is treated as "not mapped". GED_INVALID_NODE marks a
 * node that no longer exists in the current edit-path graph (source_to_current after a deletion).
 */
inline constexpr NodeId GED_DUMMY_NODE = std::numeric_limits<NodeId>::max() - 1;
inline constexpr NodeId GED_INVALID_NODE = std::numeric_limits<NodeId>::max();


enum class EditType {
    INSERT,
    DELETE,
    RELABEL,
  };

inline std::ostream& operator<<(std::ostream& os, const EditType& type) {
    switch (type) {
        case EditType::INSERT:
            return os << "INSERT";
        case EditType::DELETE:
            return os << "DELETE";
        case EditType::RELABEL:
            return os << "RELABEL";
        default:
            return os;
    }
}

enum class EditPathStrategy {
    Random,
    DeleteEdges,
    InsertEdges,
    DeleteNodes,
    InsertNodes,
    RelabelEdges,
    RelabelNodes,
    RandomDeleteEdges,
    RandomInsertEdges,
    RandomDeleteNodes,
    RandomInsertNodes,
    RandomRelabelEdges,
    RandomRelabelNodes,
    DeleteIsolatedNodes,
  };

inline std::string EditPathStrategyToString(const EditPathStrategy& strategy) {
    switch (strategy) {
        case EditPathStrategy::Random:
            return "Random";
        case EditPathStrategy::DeleteEdges:
            return "DeleteEdges";
        case EditPathStrategy::InsertEdges:
            return "InsertEdges";
        case EditPathStrategy::DeleteNodes:
            return "DeleteNodes";
        case EditPathStrategy::InsertNodes:
            return "InsertNodes";
        case EditPathStrategy::RelabelEdges:
            return "RelabelEdges";
        case EditPathStrategy::RelabelNodes:
            return "RelabelNodes";
        case EditPathStrategy::RandomDeleteEdges:
            return "RandomDeleteEdges";
        case EditPathStrategy::RandomInsertEdges:
            return "RandomInsertEdges";
        case EditPathStrategy::RandomDeleteNodes:
            return "RandomDeleteNodes";
        case EditPathStrategy::RandomInsertNodes:
            return "RandomInsertNodes";
        case EditPathStrategy::RandomRelabelEdges:
            return "RandomRelabelEdges";
        case EditPathStrategy::RandomRelabelNodes:
            return "RandomRelabelNodes";
        case EditPathStrategy::DeleteIsolatedNodes:
            return "DeleteIsolatedNodes";
        default:
            return "Random";
    }
}

inline std::string EditPathStrategyToStringShort(const EditPathStrategy& strategy) {
    switch (strategy) {
        case EditPathStrategy::Random:
            return "Rnd";
        case EditPathStrategy::DeleteEdges:
            return "d-E";
        case EditPathStrategy::InsertEdges:
            return "i-E";
        case EditPathStrategy::DeleteNodes:
            return "d-N";
        case EditPathStrategy::InsertNodes:
            return "i-N";
        case EditPathStrategy::RelabelEdges:
            return "r-E";
        case EditPathStrategy::RelabelNodes:
            return "r-N";
        // P-42: the Random* variants used to map to "", so folder names did not describe the ordering
        case EditPathStrategy::RandomDeleteEdges:
            return "rd-E";
        case EditPathStrategy::RandomInsertEdges:
            return "ri-E";
        case EditPathStrategy::RandomDeleteNodes:
            return "rd-N";
        case EditPathStrategy::RandomInsertNodes:
            return "ri-N";
        case EditPathStrategy::RandomRelabelEdges:
            return "rr-E";
        case EditPathStrategy::RandomRelabelNodes:
            return "rr-N";
        case EditPathStrategy::DeleteIsolatedNodes:
            return "d-IsoN";
    }
    return "";
}

inline std::string EditPathStrategiesToStringShort(const std::vector<EditPathStrategy>& strategies) {
    // For naming output folders: the short names joined with '_' (empty for an empty list)
    std::string result;
    for (const auto& strategy : strategies) {
        const auto strategy_string = EditPathStrategyToStringShort(strategy);
        if (strategy_string.empty()) {
            continue;
        }
        if (!result.empty()) {
            result += "_";
        }
        result += strategy_string;
    }
    return result;
}

inline std::vector<std::string> EditPathStrategiesToString(const std::vector<EditPathStrategy>& strategies) {
    std::vector<std::string> strategy_strings;
    for (const auto& strategy : strategies) {
        strategy_strings.push_back(EditPathStrategyToString(strategy));
    }
    return strategy_strings;
}

inline EditPathStrategy StringToEditPathStrategy(const std::string& strategy_str) {
    if (strategy_str == "Random") {
        return EditPathStrategy::Random;
    } else if (strategy_str == "DeleteEdges") {
        return EditPathStrategy::DeleteEdges;
    } else if (strategy_str == "InsertEdges") {
        return EditPathStrategy::InsertEdges;
    } else if (strategy_str == "DeleteNodes") {
        return EditPathStrategy::DeleteNodes;
    } else if (strategy_str == "InsertNodes") {
        return EditPathStrategy::InsertNodes;
    } else if (strategy_str == "DeleteIsolatedNodes") {
        return EditPathStrategy::DeleteIsolatedNodes;
    } else if (strategy_str == "RelabelEdges") {
        return EditPathStrategy::RelabelEdges;
    } else if (strategy_str == "RelabelNodes") {
        return EditPathStrategy::RelabelNodes;
    } else if (strategy_str == "RandomDeleteEdges") {
        return EditPathStrategy::RandomDeleteEdges;
    } else if (strategy_str == "RandomInsertEdges") {
        return EditPathStrategy::RandomInsertEdges;
    } else if (strategy_str == "RandomDeleteNodes") {
        return EditPathStrategy::RandomDeleteNodes;
    } else if (strategy_str == "RandomInsertNodes") {
        return EditPathStrategy::RandomInsertNodes;
    } else if (strategy_str == "RandomRelabelEdges") {
        return EditPathStrategy::RandomRelabelEdges;
    } else if (strategy_str == "RandomRelabelNodes") {
        return EditPathStrategy::RandomRelabelNodes;
    } else {
        throw std::invalid_argument(
            "Invalid edit path strategy: " + strategy_str +
            ". Valid strategies are: Random, DeleteEdges, InsertEdges, DeleteNodes, InsertNodes, RelabelEdges, RelabelNodes, RandomDeleteEdges, RandomInsertEdges, RandomDeleteNodes, RandomInsertNodes, RandomRelabelEdges, RandomRelabelNodes, DeleteIsolatedNodes");
    }
}

inline std::vector<EditPathStrategy> StringsToEditPathStrategies(const std::vector<std::string>& strategy_strs) {
    std::vector<EditPathStrategy> strategies;
    for (const auto& strategy_str : strategy_strs) {
        strategies.push_back(StringToEditPathStrategy(strategy_str));
    }
    return strategies;
}

inline std::vector<EditPathStrategy> StringToEditPathStrategies(const std::string& strategies_str) {
    // split by space, comma or semicolon
    std::vector<std::string> strategy_strs;
    size_t start = 0;
    size_t end = strategies_str.find_first_of(" ,;");
    while (end != std::string::npos) {
        strategy_strs.push_back(strategies_str.substr(start, end - start));
        start = end + 1;
        end = strategies_str.find_first_of(" ,;", start);
    }
    strategy_strs.push_back(strategies_str.substr(start));
    return StringsToEditPathStrategies(strategy_strs);
}



namespace ged_detail {

/* Normalises an edit-path strategy list in place (P-42, set based):
 *  - duplicates are dropped (the first occurrence is kept);
 *  - an empty list becomes {Random};
 *  - Random may only be combined with DeleteIsolatedNodes;
 *  - X and RandomX exclude each other;
 *  - for every kind of operation that is neither fixed (X) nor random (RandomX), RandomX is appended.
 * On an invalid list it returns false, leaves the list unchanged and describes the problem in error.
 */
inline bool NormalizeStrategies(std::vector<EditPathStrategy>& strategies, std::string& error) {
    using S = EditPathStrategy;
    std::vector<S> unique;
    std::set<S> seen;
    for (const S s : strategies) {
        if (seen.insert(s).second) {
            unique.push_back(s);
        }
    }
    if (unique.empty()) {
        strategies = {S::Random};
        return true;
    }
    if (seen.contains(S::Random)) {
        for (const S s : unique) {
            if (s != S::Random && s != S::DeleteIsolatedNodes) {
                error = "Random strategy can only be combined with DeleteIsolatedNodes (got " + EditPathStrategyToString(s) + ")";
                return false;
            }
        }
        strategies = std::move(unique);
        return true;
    }
    const std::pair<S, S> kinds[] = {
        {S::DeleteEdges, S::RandomDeleteEdges},   {S::InsertEdges, S::RandomInsertEdges},
        {S::DeleteNodes, S::RandomDeleteNodes},   {S::InsertNodes, S::RandomInsertNodes},
        {S::RelabelEdges, S::RandomRelabelEdges}, {S::RelabelNodes, S::RandomRelabelNodes},
    };
    for (const auto& [fixed, random] : kinds) {
        if (seen.contains(fixed) && seen.contains(random)) {
            error = EditPathStrategyToString(fixed) + " strategy cannot be combined with " + EditPathStrategyToString(random);
            return false;
        }
    }
    // missing kinds default to their random version (has_X || has_random_X counts as present)
    for (const auto& [fixed, random] : kinds) {
        if (!seen.contains(fixed) && !seen.contains(random)) {
            unique.push_back(random);
        }
    }
    strategies = std::move(unique);
    return true;
}

/* A uniformly distributed integer in [low, high], from the raw 32-bit output of std::mt19937 by rejection
 * sampling. Unlike std::uniform_int_distribution (implementation-defined), the result is the same with every
 * standard library, so a seed gives the same edit path everywhere (C4-17).
 */
inline size_t UniformIndex(std::mt19937& generator, const size_t low, const size_t high) {
    if (high <= low) {
        return low;
    }
    const uint64_t range = static_cast<uint64_t>(high - low) + 1; // >= 2
    if (range <= (uint64_t{1} << 32)) {
        // reject the top (2^32 mod range) values so that x % range is unbiased
        const uint64_t limit = (uint64_t{1} << 32) - ((uint64_t{1} << 32) % range);
        uint64_t x;
        do {
            x = static_cast<uint64_t>(generator());
        } while (x >= limit);
        return low + static_cast<size_t>(x % range);
    }
    const uint64_t threshold = (uint64_t{0} - range) % range; // 2^64 mod range
    uint64_t x;
    do {
        x = (static_cast<uint64_t>(generator()) << 32) | static_cast<uint64_t>(generator());
    } while (x < threshold);
    return low + static_cast<size_t>(x % range);
}

/* Fisher-Yates shuffle with UniformIndex (std::shuffle is implementation-defined). */
template<typename V>
void Shuffle(std::vector<V>& values, std::mt19937& generator) {
    for (size_t i = values.size(); i > 1; --i) {
        const size_t j = UniformIndex(generator, 0, i - 1);
        std::swap(values[i - 1], values[j]);
    }
}

/* Boost-style hash combination (P-27): the old shift-xor gave e.g. edges (2,0) and (0,1) the same hash. */
inline void hash_combine(size_t& seed, const size_t value) {
    seed ^= value + static_cast<size_t>(0x9e3779b97f4a7c15ULL) + (seed << 6) + (seed >> 2);
}

} // namespace ged_detail

/* Normalises the strategy list (see ged_detail::NormalizeStrategies). Returns false and prints the reason
 * to std::cerr for an invalid list. get_edit_path normalises its list itself and throws instead.
 */
inline bool GetValidStrategy(std::vector<EditPathStrategy>& strategies) {
    std::string error;
    if (!ged_detail::NormalizeStrategies(strategies, error)) {
        std::cerr << "Error: " << error << "." << std::endl;
        return false;
    }
    return true;
}



inline std::ostream& operator<<(std::ostream& os, const EditPathStrategy& strategy) {
    switch (strategy) {
        case EditPathStrategy::Random:
            return os << "Random";
        case EditPathStrategy::DeleteEdges:
            return os << "DeleteEdges";
        case EditPathStrategy::InsertEdges:
            return os << "InsertEdges";
        case EditPathStrategy::DeleteNodes:
            return os << "DeleteNodes";
        case EditPathStrategy::InsertNodes:
            return os << "InsertNodes";
        case EditPathStrategy::RelabelEdges:
            return os << "RelabelEdges";
        case EditPathStrategy::RelabelNodes:
            return os << "RelabelNodes";
        case EditPathStrategy::RandomDeleteEdges:
            return os << "RandomDeleteEdges";
        case EditPathStrategy::RandomInsertEdges:
            return os << "RandomInsertEdges";
        case EditPathStrategy::RandomDeleteNodes:
            return os << "RandomDeleteNodes";
        case EditPathStrategy::RandomInsertNodes:
            return os << "RandomInsertNodes";
        case EditPathStrategy::RandomRelabelEdges:
            return os << "RandomRelabelEdges";
        case EditPathStrategy::RandomRelabelNodes:
            return os << "RandomRelabelNodes";
        case EditPathStrategy::DeleteIsolatedNodes:
            return os << "DeleteIsolatedNodes";
        default:
            return os << "Random";
    }
}

inline std::ostream& operator<<(std::ostream& os, const std::vector<EditPathStrategy>& strategies) {
    for (size_t i = 0; i < strategies.size(); ++i) {
        os << strategies[i];
        if (i < strategies.size() - 1) {
            os << ", ";
        }
    }
    return os;
}




enum class OperationObject {
    NODE,
    EDGE,
  };

inline std::ostream& operator<<(std::ostream& os, const OperationObject& operationObject) {
    switch (operationObject) {
        case OperationObject::NODE:
            return os << "NODE";
        case OperationObject::EDGE:
            return os << "EDGE";
        default:
            return os;
    }
}



struct EditOperation {
    OperationObject operationObject = OperationObject::NODE;
    EditType type = EditType::INSERT;
    NodeId node = -1;
    EDGE edge = {-1, -1};

    bool operator==(const EditOperation& other) const {
        return operationObject == other.operationObject &&
               type == other.type &&
               node == other.node &&
               edge == other.edge;
    }

    bool operator<(const EditOperation& other) const {
        if (operationObject != other.operationObject) {
            return operationObject < other.operationObject;
        }
        if (type != other.type) {
            return type < other.type;
        }
        if (node != other.node) {
            return node < other.node;
        }
        return edge < other.edge;
    }

    void WriteToBinary(std::ofstream& file) const {
        file.write(reinterpret_cast<const char *>(&operationObject), sizeof(operationObject));
        file.write(reinterpret_cast<const char *>(&type), sizeof(type));
        file.write(reinterpret_cast<const char *>(&node), sizeof(node));
        file.write(reinterpret_cast<const char *>(&edge.first), sizeof(edge.first));
        file.write(reinterpret_cast<const char *>(&edge.second), sizeof(edge.second));
    }

    void ReadFromBinary(std::ifstream& file) {
        file.read(reinterpret_cast<char *>(&operationObject), sizeof(operationObject));
        file.read(reinterpret_cast<char *>(&type), sizeof(type));
        file.read(reinterpret_cast<char *>(&node), sizeof(node));
        file.read(reinterpret_cast<char *>(&edge.first), sizeof(edge.first));
        file.read(reinterpret_cast<char *>(&edge.second), sizeof(edge.second));
    }

};

class EditOperationHash {
public:
    size_t operator()(const EditOperation& operation) const {
        size_t seed = std::hash<int>()(static_cast<int>(operation.operationObject));
        ged_detail::hash_combine(seed, std::hash<int>()(static_cast<int>(operation.type)));
        ged_detail::hash_combine(seed, std::hash<NodeId>()(operation.node));
        ged_detail::hash_combine(seed, std::hash<INDEX>()(operation.edge.first));
        ged_detail::hash_combine(seed, std::hash<INDEX>()(operation.edge.second));
        return seed;
    }
};



inline std::ostream& operator<<(std::ostream& os, const EditOperation& operation) {
    switch (operation.operationObject) {
        case OperationObject::NODE:
            os << "NODE " << operation.node;
            break;
        case OperationObject::EDGE:
            os << "EDGE " << operation.edge.first << "--" << operation.edge.second;
            break;
        default:
            // raise error
            os << "UNKNOWN OBJECT";
            break;
    }
    switch (operation.type) {
        case EditType::INSERT:
            os << " INSERT" << '\n';
            break;
        case EditType::DELETE:
            os << " DELETE" << '\n';
            break;
        case EditType::RELABEL:
            os << " RELABEL" << '\n';
            break;
    }
    return os;
}

template<typename T>
struct EditPath {
    double total_costs = 0;
    std::unordered_set<EditOperation, EditOperationHash> edit_operations;
    std::vector<EditOperation> sequence_of_operations;
    std::vector<EditOperation> sequence_of_operations_current;
    std::vector<T> edit_path_graphs;

    T* source_graph = nullptr;
    T* target_graph = nullptr;
    // compute (and cache) the connectivity of every step graph; set by get_edit_path from connected_only
    bool compute_connectivity = false;

    // tmp variables
    std::vector<NodeId> source_to_current = std::vector<NodeId>();
    std::vector<NodeId> target_to_current = std::vector<NodeId>();
    std::pair<Nodes, Nodes> node_mapping = {std::vector<NodeId>(), std::vector<NodeId>()};

    std::list<EditOperation> remaining_operations;
    std::unordered_set<EditOperation, EditOperationHash> remaining_edit_operations;
    std::unordered_set<EditOperation, EditOperationHash> remaining_edge_deletions;
    std::unordered_set<EditOperation, EditOperationHash> remaining_edge_insertions;
    std::unordered_set<EditOperation, EditOperationHash> remaining_node_deletions;
    std::unordered_set<EditOperation, EditOperationHash> remaining_node_insertions;
    std::unordered_set<EditOperation, EditOperationHash> remaining_edge_relabels;
    std::unordered_set<EditOperation, EditOperationHash> remaining_node_relabels;

    // appends graph as the next step and records the operation (kept for callers; get_edit_path uses
    // PushStep + Record, which copy the last graph once per step instead of three times, C4-13)
    void Update(T graph, const EditOperation& operation, const EditOperation& operation_current);
    // appends a copy of the last graph, named <source>_step_<k>_<target>, and returns it for in-place changes
    T& PushStep();
    // records an applied operation (in source/target ids and in current ids) and marks it as done
    void Record(const EditOperation& operation, const EditOperation& operation_current);
    // true while the operation (in source/target space) has not been applied yet
    [[nodiscard]] bool IsRemaining(const EditOperation& operation) const;
};

// print Edit Path using the sequence of operations
template<typename T>
inline std::ostream& operator<<(std::ostream& os, const EditPath<T>& edit_path) {
    os << "Edit Costs: " << edit_path.total_costs << std::endl;
    os << "Sequence of Operations: " << std::endl;
    for (const auto& operation : edit_path.sequence_of_operations) {
        os << operation;
    }
    return os;
}

template<typename T>
void EditPath<T>::Update(T graph, const EditOperation& operation, const EditOperation& operation_current) {
    this->edit_path_graphs.emplace_back(std::move(graph));
    Record(operation, operation_current);
}

template<typename T>
T& EditPath<T>::PushStep() {
    const std::string name = source_graph->GetName() + "_step_" + std::to_string(edit_path_graphs.size()) + "_" + target_graph->GetName();
    // push_back of an element of the same vector is well defined (also when it reallocates)
    edit_path_graphs.push_back(edit_path_graphs.back());
    T& graph = edit_path_graphs.back();
    graph.SetName(name);
    return graph;
}

template<typename T>
void EditPath<T>::Record(const EditOperation& operation, const EditOperation& operation_current) {
    this->sequence_of_operations.push_back(operation);
    this->sequence_of_operations_current.push_back(operation_current);
    // remaining_operations is not searched here (C4-16: O(L) per step); get_edit_path skips applied operations
    if (operation.operationObject == OperationObject::NODE) {
        if (operation.type == EditType::DELETE) {
            this->remaining_node_deletions.erase(operation);
        } else if (operation.type == EditType::INSERT) {
            this->remaining_node_insertions.erase(operation);
        } else if (operation.type == EditType::RELABEL) {
            this->remaining_node_relabels.erase(operation);
        }
    } else if (operation.operationObject == OperationObject::EDGE) {
        if (operation.type == EditType::DELETE) {
            this->remaining_edge_deletions.erase(operation);
        } else if (operation.type == EditType::INSERT) {
            this->remaining_edge_insertions.erase(operation);
        } else if (operation.type == EditType::RELABEL) {
            this->remaining_edge_relabels.erase(operation);
        }
    }
}

template<typename T>
bool EditPath<T>::IsRemaining(const EditOperation& operation) const {
    if (operation.operationObject == OperationObject::NODE) {
        switch (operation.type) {
            case EditType::DELETE: return remaining_node_deletions.contains(operation);
            case EditType::INSERT: return remaining_node_insertions.contains(operation);
            case EditType::RELABEL: return remaining_node_relabels.contains(operation);
        }
    } else if (operation.operationObject == OperationObject::EDGE) {
        switch (operation.type) {
            case EditType::DELETE: return remaining_edge_deletions.contains(operation);
            case EditType::INSERT: return remaining_edge_insertions.contains(operation);
            case EditType::RELABEL: return remaining_edge_relabels.contains(operation);
        }
    }
    return false;
}

#endif //GED_STRUCTS_H
