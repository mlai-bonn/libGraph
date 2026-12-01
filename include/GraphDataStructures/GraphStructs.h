//
// Created by florian on 26.10.23.
//

#ifndef GRAPH_STRUCTS_H
#define GRAPH_STRUCTS_H

#include "typedefs.h"
#include <algorithm>
#include <functional>
#include <string>
#include <iostream>

/**
 * Defines the type of the graph (general, tree, outerplanar)
 * Some algorithms can be optimized if the type is known in advance
*/
enum class GraphType{
    GENERAL,
    TREE,
    OUTERPLANAR,
};

inline std::ostream& operator<<(std::ostream& os, const GraphType& graphType) {
    switch (graphType) {
        case GraphType::GENERAL:
            os << "GENERAL";
            break;
        case GraphType::TREE:
            os << "TREE";
            break;
        case GraphType::OUTERPLANAR:
            os << "OUTERPLANAR";
            break;
    }
    return os;
}

/**
 * Defines the format of the graph file (for saving and loading)
*/
enum class GraphFormat{
    BGF,
    BGFS,
    BINARY,
    EDGES,
    PEREGRINE_DATA,
    PEREGRINE_SMALL,
    DIMACS,
    AIDS,
    GRAPHLIST,
};

inline std::ostream& operator<<(std::ostream& os, const GraphFormat& graphFormat) {
    // no default case, so that -Wswitch reports new formats
    switch (graphFormat) {
        case GraphFormat::BGF: return os << "BGF";
        case GraphFormat::BGFS: return os << "BGFS";
        case GraphFormat::BINARY: return os << "BINARY";
        case GraphFormat::EDGES: return os << "EDGES";
        case GraphFormat::PEREGRINE_DATA: return os << "PEREGRINE_DATA";
        case GraphFormat::PEREGRINE_SMALL: return os << "PEREGRINE_SMALL";
        case GraphFormat::DIMACS: return os << "DIMACS";
        case GraphFormat::AIDS: return os << "AIDS";
        case GraphFormat::GRAPHLIST: return os << "GRAPHLIST";
    }
    return os << "UNKNOWN";
}

/**
 * Struct for saving the graph to a file
 * graphPath: path to the graph file
 * Name: name of the graph
 * Format: format of the graph file
 * Labeled: if true the graph will be saved with labels
 */
/**
 * Options for loading a graph from a file (the path constructors and Load of all graph types).
 * relabeling: compact the node ids of text formats to 0 ... n-1 (in increasing id order)
 * withLabels: read node labels (from the file itself or from labelPath)
 * labelPath:  separate label file (.labels: "id label" lines, .vertexids: one line of ids per label,
 *             .data for data graphs)
 * format:     "" (choose by extension), "dimacs" or "aids"
 * searchName: if graphPath is a directory, load the single file whose name contains this text
 */
struct LoadOptions{
    bool relabeling = true;
    bool withLabels = false;
    std::string labelPath{};
    std::string format{};
    std::string searchName{};
};

/**
 * The check_existence flag of AddEdge(u, v, check). A tag type instead of a plain bool, so that
 * AddEdge(u, v, {x}) cannot silently bind x to the flag (it used to turn edge labels into the flag).
 */
struct CheckExistence{
    constexpr CheckExistence(bool check) noexcept : value(check) {}
    constexpr operator bool() const noexcept { return value; }
    bool value;
};

struct SaveParams{
    std::string graphPath;
    std::string Name;
    GraphFormat Format = GraphFormat::BGFS;
    bool Labeled = false;
};



struct NodePair{
    NodePair() = default;
    NodePair(NodeId src, NodeId dst, bool sort = true){
        if (sort){
            source = std::min(src, dst);
            destination = std::max(src, dst);
            return;
        }
        else {
            source = src;
            destination = dst;
        }
    };
    explicit NodePair(const std::pair<NodeId, NodeId>& pair, bool sort = true){
        if (sort){
            source = std::min(pair.first, pair.second);
            destination = std::max(pair.first, pair.second);
            return;
        }
        else {
            source = pair.first;
            destination = pair.second;
        }
    };
    bool operator == (const NodePair& nodePair) const{
        return source == nodePair.source && destination == nodePair.destination;
    }
    bool operator < (const NodePair& nodePair) const{
        return source < nodePair.source || (source == nodePair.source && destination < nodePair.destination);
    }
    [[nodiscard]] NodeId first() const{return source;};
    [[nodiscard]] NodeId second() const{return destination;};

    void print() const{
        std::cout << " " << source << "-" << destination << " ";
    }

private:
    NodeId source = 0; // NodePair() used to leave both uninitialised
    NodeId destination = 0;
};

// The specialized hash function for `unordered_map` keys
struct hashNodePair
{
    std::size_t operator() (const NodePair &nodePair) const
    {
        // boost-style hash combine: h1 ^ h2 collided for every pair with the same xor (C1-27)
        std::size_t h1 = std::hash<NodeId>()(nodePair.first());
        const std::size_t h2 = std::hash<NodeId>()(nodePair.second());
        h1 ^= h2 + 0x9e3779b97f4a7c15ULL + (h1 << 6) + (h1 >> 2);
        return h1;
    }
};


#endif //GRAPH_STRUCTS_H
