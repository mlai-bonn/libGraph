//
// Created by Florian on 15.04.2021.
//

#ifndef HOPS_LOAD_H
#define HOPS_LOAD_H

#include <string>
#include <sstream>
#include <string>
#include <fstream>
#include <algorithm>
#include <cstring>
#include <stdexcept>
//    labels_from_gml("D:\\EigeneDokumente\\Forschung\\Code\\cyclic_hops\\data\\graphs\\soc-pokec\\soc-pokec.gml", "D:\\EigeneDokumente\\Forschung\\Code\\cyclic_hops\\data\\graphs\\soc-pokec\\soc-pokec.labels");

inline void removeCharsFromString(std::string &str,const char* charsToRemove ) {
    for ( unsigned int i = 0; i < strlen(charsToRemove); ++i ) {
        str.erase( remove(str.begin(), str.end(), charsToRemove[i]), str.end() );
    }
}

/**
 * Writes the node labels of a GML file as "id label" lines (one per node, in file order).
 * Only `label` entries inside `node [ ... ]` blocks are used, keyed by the node's `id`
 * (edge labels and the line order used to be mixed in, C5-32). Throws std::runtime_error if the input
 * cannot be read or a node has no id.
 */
inline void labels_from_gml(const std::string& input_path, const std::string& output_path){
    std::ifstream infile(input_path);
    if (!infile) {
        throw std::runtime_error("labels_from_gml: cannot open " + input_path);
    }
    std::ofstream out(output_path);
    enum class Context { NONE, NODE, EDGE };
    Context context = Context::NONE;
    int depth = 0;          // bracket depth inside the current node/edge block
    bool has_id = false;
    bool has_label = false;
    std::string id;
    std::string label;
    std::string line;
    while (std::getline(infile, line)) {
        std::istringstream iss(line);
        std::string token;
        while (iss >> token) {
            if (context == Context::NONE && (token == "node" || token == "edge")) {
                std::string bracket;
                if (!(iss >> bracket) || bracket != "[") {
                    continue;
                }
                context = token == "node" ? Context::NODE : Context::EDGE;
                depth = 1;
                has_id = has_label = false;
            } else if (token == "[") {
                ++depth;
            } else if (token == "]") {
                if (context != Context::NONE && --depth == 0) {
                    if (context == Context::NODE && has_label) {
                        if (!has_id) {
                            throw std::runtime_error("labels_from_gml: node without id in " + input_path);
                        }
                        out << id << " " << label << '\n';
                    }
                    context = Context::NONE;
                }
            } else if (context == Context::NODE && depth == 1 && (token == "id" || token == "label")) {
                std::string value;
                if (!(iss >> value)) {
                    throw std::runtime_error("labels_from_gml: missing value after " + token + " in " + input_path);
                }
                removeCharsFromString(value, "\"");
                if (token == "id") {
                    id = value;
                    has_id = true;
                } else {
                    label = value;
                    has_label = true;
                }
            }
        }
    }
}

#endif //HOPS_LOAD_H
