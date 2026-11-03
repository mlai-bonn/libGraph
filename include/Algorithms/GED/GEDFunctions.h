//
// Created by florian on 29.08.25.
//

#ifndef GED_FUNCTIONS_H
#define GED_FUNCTIONS_H
#include "GEDEvaluation.h"
#include "typedefs.h"
#include "GraphDataStructures/GraphData.h"
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>


// for approximated GED computation we use the gedlib library see https://github.com/dbblumenthal/gedlib
// the following functions are only to embedd the library results in our code base, i.e., the evaluation of the result

// main function to run the examples
template<typename T>
inline EditPath<T> CreateEditPath(const GEDEvaluation<T>& result, int seed = 42, bool connected_only=false, std::vector<EditPathStrategy> strategies={EditPathStrategy::Random})
{
    std::cout << "Time: " << result.time << " seconds" << std::endl;
    // print node mapping
    //std::cout << "Node Mapping First: " << std::endl;
    //for (const auto& x : result.node_mapping.first) {
    //    std::cout << x << " ";
    //}
    //std::cout << std::endl;
    //std::cout << "Node Mapping Second: " << std::endl;
    //for (const auto& x : result.node_mapping.second) {
    //    std::cout << x << " ";
    //}
    //std::cout << std::endl;

    EditPath<T> edit_path;
    result.get_edit_path(edit_path, seed, connected_only, strategies);
    // print edit path length
    std::cout << "Edit Path Length: " << edit_path.edit_path_graphs.size() - 1 << std::endl;
    // print all the graphs
    //for (const auto& g : edit_path_graphs.graphData) {
    //    std::cout << g << std::endl;
    //}
    edit_path.edit_path_graphs.back().SetName(edit_path.target_graph->GetName());
    return edit_path;
}

/* Writes the edit-path info files of CreateAllEditPaths, one entry per operation: line/entry k of a pair is the
 * transition from step graph k to step graph k+1 (named <name>_<source>_<target>_<k> in the BGF file).
 *  - <output>_edit_paths_pairs.txt: "source_id step_id target_id"
 *  - <output>_edit_paths_data.bin / _data_current.bin: entry count, then source_id, step_id, target_id and the
 *    operation (in source/target ids, resp. in the ids of the current graph)
 *  - <output>_edit_paths_data.txt / _data_current.txt: the same as text
 */
template<typename T>
inline void WriteEditPathInfo(const std::vector<GEDEvaluation<T>>& results, const std::vector<std::vector<EditOperation>>& edit_operations, const std::vector<std::vector<EditOperation>>& edit_operations_current, const GraphData<T>& graph_data, const std::string& output_path) {
    if (edit_operations.size() != results.size() || edit_operations_current.size() != results.size()) {
        throw std::invalid_argument("WriteEditPathInfo: one operation sequence per result is needed");
    }
    auto open = [](std::ofstream& ofs, const std::string& path, std::ios::openmode mode) {
        ofs.open(path, mode | std::ios::trunc);
        if (!ofs) {
            throw std::runtime_error("Error opening file for writing: " + path);
        }
    };
    INDEX entries = 0;
    for (const auto& ops : edit_operations) {
        entries += ops.size();
    }

    std::ofstream ofs;
    open(ofs, output_path + "_edit_paths_pairs.txt", std::ios::out);
    for (size_t counter = 0; counter < results.size(); ++counter) {
        const INDEX source_id = results[counter].graph_ids.first;
        const INDEX target_id = results[counter].graph_ids.second;
        for (INDEX step_id = 0; step_id < edit_operations[counter].size(); ++step_id) {
            ofs << source_id << " " << step_id << " " << target_id << '\n';
        }
    }
    ofs.close();

    auto write_binary = [&](const std::string& path, const std::vector<std::vector<EditOperation>>& operations) {
        open(ofs, path, std::ios::binary);
        ofs.write(reinterpret_cast<const char *>(&entries), sizeof(entries));
        for (size_t counter = 0; counter < results.size(); ++counter) {
            const INDEX source_id = results[counter].graph_ids.first;
            const INDEX target_id = results[counter].graph_ids.second;
            for (INDEX step_id = 0; step_id < operations[counter].size(); ++step_id) {
                ofs.write(reinterpret_cast<const char *>(&source_id), sizeof(source_id));
                ofs.write(reinterpret_cast<const char *>(&step_id), sizeof(step_id));
                ofs.write(reinterpret_cast<const char *>(&target_id), sizeof(target_id));
                operations[counter][step_id].WriteToBinary(ofs);
            }
        }
        ofs.close();
    };
    write_binary(output_path + "_edit_paths_data.bin", edit_operations);
    write_binary(output_path + "_edit_paths_data_current.bin", edit_operations_current);

    auto write_text = [&](const std::string& path, const std::vector<std::vector<EditOperation>>& operations) {
        open(ofs, path, std::ios::out);
        for (size_t counter = 0; counter < results.size(); ++counter) {
            const INDEX source_id = results[counter].graph_ids.first;
            const INDEX target_id = results[counter].graph_ids.second;
            for (INDEX step_id = 0; step_id < operations[counter].size(); ++step_id) {
                // operator<< ends the line itself
                ofs << source_id << " " << step_id << " " << target_id << " " << operations[counter][step_id];
            }
        }
        ofs.close();
    };
    write_text(output_path + "_edit_paths_data.txt", edit_operations);
    // the operation ids in the current graph space
    write_text(output_path + "_edit_paths_data_current.txt", edit_operations_current);
}

/* Reads an _edit_paths_data(_current).bin file. Throws std::runtime_error if it cannot be opened or is truncated. */
inline void ReadEditPathInfo(const std::string& edit_path_info, std::vector<std::tuple<INDEX, INDEX, INDEX, EditOperation>>& info) {
    std::ifstream ifs(edit_path_info, std::ios::binary);
    if (!ifs) {
        throw std::runtime_error("Error opening file for reading: " + edit_path_info);
    }
    info.clear();
    INDEX entries = 0;
    ifs.read(reinterpret_cast<char *>(&entries), sizeof(entries));
    if (!ifs) {
        throw std::runtime_error("Truncated edit path info file: " + edit_path_info);
    }
    for (INDEX i = 0; i < entries; ++i) {
        EditOperation op{};
        INDEX source_id = 0;
        INDEX step_id = 0;
        INDEX target_id = 0;
        ifs.read(reinterpret_cast<char *>(&source_id), sizeof(source_id));
        ifs.read(reinterpret_cast<char *>(&step_id), sizeof(step_id));
        ifs.read(reinterpret_cast<char *>(&target_id), sizeof(target_id));
        op.ReadFromBinary(ifs);
        if (!ifs) {
            throw std::runtime_error("Truncated edit path info file: " + edit_path_info);
        }
        info.emplace_back(source_id, step_id, target_id, op);
    }
}

template <typename T>
class BGFStreamingWriter {
public:
    BGFStreamingWriter(const std::string& output_dir, const std::string& base_name, bool labeled)
        : _output_dir(output_dir),
          _base_name(base_name),
          _final_file(_output_dir + _base_name + ".bgf"),
          _meta_tmp_file(_output_dir + _base_name + ".bgf.meta.tmp"),
          _payload_tmp_file(_output_dir + _base_name + ".bgf.payload.tmp"),
          _params(SaveParams{.graphPath = "", .Name = "", .Format = GraphFormat::BGF, .Labeled = labeled}) {
        _meta_out.open(_meta_tmp_file, std::ios::binary | std::ios::trunc);
        _payload_out.open(_payload_tmp_file, std::ios::binary | std::ios::trunc);
        if (!_meta_out || !_payload_out) {
            throw std::runtime_error("Could not open temporary files for streaming BGF output.");
        }
    }

    ~BGFStreamingWriter() {
        _meta_out.close();
        _payload_out.close();
    }

    void AddGraph(T& graph) {
        graph.WriteGraph(_meta_out, _params);
        graph.WriteNodeFeatures(_payload_out, _params);
        graph.WriteEdges(_payload_out, _params);
        ++_graph_count;
    }

    void Finalize() {
        _meta_out.close();
        _payload_out.close();

        std::ofstream out(_final_file, std::ios::binary | std::ios::trunc);
        if (!out) {
            throw std::runtime_error("Could not open final BGF output file for writing: " + _final_file);
        }

        int save_version = 1;
        out.write(reinterpret_cast<const char*>(&save_version), sizeof(save_version));
        out.write(reinterpret_cast<const char*>(&_graph_count), sizeof(_graph_count));

        std::ifstream meta_in(_meta_tmp_file, std::ios::binary);
        std::ifstream payload_in(_payload_tmp_file, std::ios::binary);
        if (!meta_in || !payload_in) {
            throw std::runtime_error("Could not open temporary BGF chunks during finalization.");
        }
        out << meta_in.rdbuf();
        out << payload_in.rdbuf();
        out.close();
        meta_in.close();
        payload_in.close();

        std::filesystem::remove(_meta_tmp_file);
        std::filesystem::remove(_payload_tmp_file);
    }

    [[nodiscard]] int GraphCount() const { return _graph_count; }

private:
    std::string _output_dir;
    std::string _base_name;
    std::string _final_file;
    std::string _meta_tmp_file;
    std::string _payload_tmp_file;
    SaveParams _params;
    std::ofstream _meta_out;
    std::ofstream _payload_out;
    int _graph_count = 0;
};

namespace ged_detail {
/* Connectivity computed from scratch. The cached GetConnectivity() can be stale after RemoveNode/AddNodes
 * (C4-05, P-14 in the core) and crashes on 0-node graphs, so the connected_only filter does not use it.
 */
template<typename T>
bool IsConnected(const T& graph) {
    const INDEX n = graph.nodes();
    if (n <= 1) {
        return true;
    }
    std::vector<char> seen(n, 0);
    std::vector<NodeId> stack{0};
    seen[0] = 1;
    INDEX reached = 1;
    while (!stack.empty()) {
        const NodeId u = stack.back();
        stack.pop_back();
        for (const NodeId v : graph.get_neighbors(u)) {
            if (!seen[v]) {
                seen[v] = 1;
                ++reached;
                stack.push_back(v);
            }
        }
    }
    return reached == n;
}
} // namespace ged_detail

/* Creates the edit paths of all results and streams their graphs into <output><name>_edit_paths.bgf, plus the
 * edit-path info files (WriteEditPathInfo). Results that are not valid (result.valid == false, e.g. time-limited
 * F1/F2 runs or inconsistent mappings saved by ComputeGEDResults) are skipped (C4-09). With connected_only, only
 * the connected graphs of each path are written; graph names carry the real step index.
 */
template<typename T>
void CreateAllEditPaths(const std::vector<GEDEvaluation<T>> &results, const GraphData<T> &graph_data, const std::string &edit_path_output = "../Data/EditPaths/", int seed = 42, bool connected_only = false, std::vector<EditPathStrategy> strategies = {EditPathStrategy::Random}) {
    // check whether file already exists
    if (std::filesystem::exists(edit_path_output + graph_data.GetName() + "_edit_paths.bgf")) {
        std::cout << "Edit paths for " << graph_data.GetName() << " already exist." << std::endl;
        return;
    }
    BGFStreamingWriter<T> writer(edit_path_output, graph_data.GetName() + "_edit_paths", true);
    std::vector<GEDEvaluation<T>> used_results; // the results whose paths were written, in order
    std::vector<std::vector<EditOperation>> edit_operations;
    std::vector<std::vector<EditOperation>> edit_operations_current;
    // time variable
    std::chrono::steady_clock::time_point begin = std::chrono::steady_clock::now();
    int results_counter = 0;
    int skipped = 0;
    for (const auto& result : results) {
        ++results_counter;
        if (!result.valid || !result.consistent_node_mapping()) {
            ++skipped;
            continue;
        }
        std::cout << "Processing result " << results_counter << " of " << results.size() << '\n';
        std::cout << "Computing Path between graph " << result.graph_ids.first << " and graph " << result.graph_ids.second << '\n';
        // estimated time in minutes
        std::chrono::steady_clock::time_point end = std::chrono::steady_clock::now();
        const double elapsed_seconds = std::chrono::duration_cast<std::chrono::seconds>(end - begin).count();
        const double estimated_total_time = (elapsed_seconds / results_counter) * results.size();
        const double estimated_time_left = estimated_total_time - elapsed_seconds;
        std::cout << "Estimated time left: " << estimated_time_left / 60 << " minutes" << std::endl;
        auto edit_path = CreateEditPath<T>(result, seed, connected_only, strategies);
        // K19: the path must realise exactly the operations derived from the mapping. This is independent of
        // the cost model (the old check against round(distance) assumed unit costs and threw otherwise).
        if (edit_path.sequence_of_operations.size() != edit_path.edit_operations.size()) {
            throw std::runtime_error("Error: Edit path length does not match the number of edit operations for graphs " + std::to_string(result.graph_ids.first) + " and " + std::to_string(result.graph_ids.second)
                + ". Edit path length: " + std::to_string(edit_path.sequence_of_operations.size()) + ", Number of edit operations: " + std::to_string(edit_path.edit_operations.size()));
        }
        if (edit_path.edit_path_graphs.size() - 1 != edit_path.sequence_of_operations.size()) {
            throw std::runtime_error("Error: Edit path graphs do not match the sequence of operations for graphs " + std::to_string(result.graph_ids.first) + " and " + std::to_string(result.graph_ids.second)
                + ". Edit path graphs: " + std::to_string(edit_path.edit_path_graphs.size()) + ", Number of operations: " + std::to_string(edit_path.sequence_of_operations.size()));
        }
        for (size_t step = 0; step < edit_path.edit_path_graphs.size(); ++step) {
            auto& g = edit_path.edit_path_graphs[step];
            if (connected_only && !ged_detail::IsConnected(g)) {
                continue;
            }
            // C4-06: the suffix is the step index in the path, also when connected_only skips graphs
            g.SetName(graph_data.GetName() + "_" + std::to_string(result.graph_ids.first) + "_" + std::to_string(result.graph_ids.second) + "_" + std::to_string(step));
            writer.AddGraph(g);
        }
        edit_operations.push_back(std::move(edit_path.sequence_of_operations));
        edit_operations_current.push_back(std::move(edit_path.sequence_of_operations_current));
        used_results.push_back(result);
    }
    writer.Finalize();
    const INDEX number_of_path_graphs = static_cast<INDEX>(writer.GraphCount());
    std::cout << "Saved " << number_of_path_graphs << " edit path graphs to " << edit_path_output + graph_data.GetName() + "_edit_paths.bgf" << '\n';
    if (skipped > 0) {
        std::cout << "Skipped " << skipped << " invalid results" << '\n';
    }
    WriteEditPathInfo(used_results, edit_operations, edit_operations_current, graph_data, edit_path_output + graph_data.GetName());
}


namespace ged_detail {

/* One GED result record (the layout of *_ged_mapping.bin, unchanged): source_id, target_id (INDEX), the forward
 * and backward maps (size_t length + NodeId values), the dataset name (size_t length + chars), time, distance,
 * lower bound, upper bound (double) and the valid flag (bool).
 */
template<typename T>
void WriteGEDRecord(std::ofstream& ofs, const GEDEvaluation<T>& result) {
    const INDEX source_id = result.graph_ids.first;
    const INDEX target_id = result.graph_ids.second;
    const std::vector<NodeId>& i_to_j = result.node_mapping.first;
    const std::vector<NodeId>& j_to_i = result.node_mapping.second;
    ofs.write(reinterpret_cast<const char *>(&source_id), sizeof(INDEX));
    ofs.write(reinterpret_cast<const char *>(&target_id), sizeof(INDEX));
    const size_t size_i_to_j = i_to_j.size();
    ofs.write(reinterpret_cast<const char *>(&size_i_to_j), sizeof(size_i_to_j));
    ofs.write(reinterpret_cast<const char *>(i_to_j.data()), static_cast<std::streamsize>(size_i_to_j * sizeof(NodeId)));
    const size_t size_j_to_i = j_to_i.size();
    ofs.write(reinterpret_cast<const char *>(&size_j_to_i), sizeof(size_j_to_i));
    ofs.write(reinterpret_cast<const char *>(j_to_i.data()), static_cast<std::streamsize>(size_j_to_i * sizeof(NodeId)));
    const size_t name_size = result.graph_data_name.size();
    ofs.write(reinterpret_cast<const char *>(&name_size), sizeof(name_size));
    ofs.write(result.graph_data_name.data(), static_cast<std::streamsize>(name_size));
    ofs.write(reinterpret_cast<const char *>(&result.time), sizeof(double));
    ofs.write(reinterpret_cast<const char *>(&result.distance), sizeof(double));
    ofs.write(reinterpret_cast<const char *>(&result.lower_bound), sizeof(double));
    ofs.write(reinterpret_cast<const char *>(&result.upper_bound), sizeof(double));
    ofs.write(reinterpret_cast<const char *>(&result.valid), sizeof(bool));
}

/* Reads one record and resolves its graphs in graph_data. Every read is checked, and ids and map sizes are
 * validated against graph_data (C4-11), so a truncated file or a file of another dataset throws
 * std::runtime_error instead of reading out of bounds or allocating garbage sizes.
 */
template<typename T>
void ReadGEDRecord(std::ifstream& ifs, const std::string& input_path, const GraphData<T>& graph_data, GEDEvaluation<T>& result) {
    auto fail = [&input_path](const std::string& what) {
        throw std::runtime_error("Corrupt GED result file " + input_path + ": " + what);
    };
    auto read = [&](void* target, const size_t bytes, const char* what) {
        ifs.read(static_cast<char*>(target), static_cast<std::streamsize>(bytes));
        if (!ifs) fail(std::string("truncated while reading ") + what);
    };
    read(&result.graph_ids.first, sizeof(INDEX), "source_id");
    read(&result.graph_ids.second, sizeof(INDEX), "target_id");
    if (result.graph_ids.first >= graph_data.size() || result.graph_ids.second >= graph_data.size()) {
        fail("graph ids " + std::to_string(result.graph_ids.first) + "/" + std::to_string(result.graph_ids.second) +
             " out of range for " + std::to_string(graph_data.size()) + " graphs");
    }
    const T& source = graph_data.graphData[result.graph_ids.first];
    const T& target = graph_data.graphData[result.graph_ids.second];
    size_t size_i_to_j = 0;
    read(&size_i_to_j, sizeof(size_i_to_j), "forward map size");
    if (size_i_to_j != source.nodes()) fail("forward map size does not match the source graph");
    result.node_mapping.first.resize(size_i_to_j);
    read(result.node_mapping.first.data(), size_i_to_j * sizeof(NodeId), "forward map");
    size_t size_j_to_i = 0;
    read(&size_j_to_i, sizeof(size_j_to_i), "backward map size");
    if (size_j_to_i != target.nodes()) fail("backward map size does not match the target graph");
    result.node_mapping.second.resize(size_j_to_i);
    read(result.node_mapping.second.data(), size_j_to_i * sizeof(NodeId), "backward map");
    size_t name_size = 0;
    read(&name_size, sizeof(name_size), "name size");
    if (name_size > (size_t{1} << 16)) fail("implausible name length");
    result.graph_data_name.resize(name_size);
    read(result.graph_data_name.data(), name_size, "name");
    read(&result.time, sizeof(double), "time");
    read(&result.distance, sizeof(double), "distance");
    read(&result.lower_bound, sizeof(double), "lower bound");
    read(&result.upper_bound, sizeof(double), "upper bound");
    read(&result.valid, sizeof(bool), "valid flag");
    // resolve the graphs by id in the dataset (const_cast: GEDEvaluation stores non-const pointers)
    result.graphs.first = const_cast<T*>(&source);
    result.graphs.second = const_cast<T*>(&target);
}

/* True for the per-pair result files of one dataset, "<name>_<i>_<j>_ged_mapping.bin" with decimal i and j.
 * The match is on the file name only and exact (C4-11: substring matching on the full path let PTC also take,
 * and delete, the files of PTC_MR, and a directory named "<name>_..." matched every file in it).
 */
inline bool IsPairResultFile(const std::filesystem::path& path, const std::string& dataset_name) {
    const std::string file = path.filename().string();
    const std::string prefix = dataset_name + "_";
    const std::string suffix = "_ged_mapping.bin";
    if (file.size() <= prefix.size() + suffix.size() || file.compare(0, prefix.size(), prefix) != 0 ||
        file.compare(file.size() - suffix.size(), suffix.size(), suffix) != 0) {
        return false;
    }
    const std::string middle = file.substr(prefix.size(), file.size() - prefix.size() - suffix.size());
    const size_t underscore = middle.find('_');
    if (underscore == std::string::npos || underscore == 0 || underscore + 1 == middle.size()) {
        return false;
    }
    auto digits = [](const std::string& s) {
        return !s.empty() && std::all_of(s.begin(), s.end(), [](const char c) { return c >= '0' && c <= '9'; });
    };
    return digits(middle.substr(0, underscore)) && digits(middle.substr(underscore + 1));
}

/* The dataset name of a search string: older callers passed "<name>_" */
inline std::string DatasetNameFromSearchString(std::string search_string) {
    while (!search_string.empty() && search_string.back() == '_') {
        search_string.pop_back();
    }
    return search_string;
}

/* Sorts by (source_id, target_id) and keeps one result per pair: the LAST one in the input order (C4-12: a
 * recomputed result must replace an older one). O(R log R) instead of the old O(R^2) search (C4-15).
 */
template<typename T>
void SortAndDeduplicate(std::vector<GEDEvaluation<T>>& results) {
    std::stable_sort(results.begin(), results.end(), [](const GEDEvaluation<T>& a, const GEDEvaluation<T>& b) {
        return a.graph_ids < b.graph_ids;
    });
    std::vector<GEDEvaluation<T>> unique;
    unique.reserve(results.size());
    for (size_t i = 0; i < results.size(); ++i) {
        if (i + 1 < results.size() && results[i + 1].graph_ids == results[i].graph_ids) {
            continue; // a later record for the same pair wins
        }
        unique.push_back(std::move(results[i]));
    }
    results = std::move(unique);
}

} // namespace ged_detail

/* Writes one result to <target_path><name>_<i>_<j>_ged_mapping.bin. The file is truncated (C4-12: it was opened
 * in append mode, so a rerun after a crash added a second record and the merge kept the stale first one).
 */
template <typename T>
inline void GEDResultToBinary(const std::string &target_path, GEDEvaluation<T> &result) {
    // create output target_path if it does not exist
    if (!std::filesystem::exists(target_path)) {
        std::filesystem::create_directories(target_path);
    }
    const std::string file_path = target_path + result.graph_data_name + "_" + std::to_string(result.graph_ids.first) + "_" + std::to_string(result.graph_ids.second) + "_ged_mapping.bin";
    std::ofstream ofs(file_path, std::ios::binary | std::ios::trunc);
    if (!ofs) {
        throw std::runtime_error("Error opening file for writing: " + file_path);
    }
    ged_detail::WriteGEDRecord(ofs, result);
    if (!ofs) {
        throw std::runtime_error("Error writing file: " + file_path);
    }
}

/* Writes all results (the same record layout, one after the other) to <output_path><name>_ged_mapping.bin. */
template <typename T>
inline void GEDResultToBinary(const std::string &output_path, std::vector<GEDEvaluation<T>> &results) {
    if (results.empty()) {
        std::cerr << "No results to save." << std::endl;
        return;
    }
    const std::string file_path = output_path + results[0].graph_data_name + "_ged_mapping.bin";
    if (!std::filesystem::exists(output_path)) {
        std::filesystem::create_directories(output_path);
    }
    std::ofstream ofs(file_path, std::ios::binary | std::ios::trunc);
    if (!ofs) {
        throw std::runtime_error("Error opening file for writing: " + file_path);
    }
    for (const auto& result : results) {
        ged_detail::WriteGEDRecord(ofs, result);
    }
    if (!ofs) {
        throw std::runtime_error("Error writing file: " + file_path);
    }
}

/* Reads the first record of input_path. Throws std::runtime_error if the file cannot be opened or is corrupt. */
template<typename T>
inline void BinaryToGEDResult(const std::string &input_path, const GraphData<T>& graph_data, GEDEvaluation<T> &result) {
    std::ifstream ifs(input_path, std::ios::binary);
    if (!ifs) {
        throw std::runtime_error("Error opening file for reading: " + input_path);
    }
    ged_detail::ReadGEDRecord(ifs, input_path, graph_data, result);
}

/* Appends every record of input_path to results. Throws std::runtime_error if the file cannot be opened or is
 * corrupt (truncated, ids or map sizes that do not fit graph_data).
 */
template<typename T>
void BinaryToGEDResult(const std::string &input_path, const GraphData<T>& graph_data, std::vector<GEDEvaluation<T>> &results) {
    std::ifstream ifs(input_path, std::ios::binary);
    if (!ifs) {
        throw std::runtime_error("Error opening file for reading: " + input_path);
    }
    while (ifs.peek() != std::char_traits<char>::eof()) {
        GEDEvaluation<T> result;
        ged_detail::ReadGEDRecord(ifs, input_path, graph_data, result);
        results.push_back(std::move(result));
    }
}

/* Reads all per-pair result files of the dataset search_string ("<name>_<i>_<j>_ged_mapping.bin", searched
 * recursively below input_path) and sorts them by graph ids, one result per pair (the last one read wins).
 */
template<typename T>
void MergeBinaries(const std::string& input_path, const std::string& search_string, const GraphData<T>& graph_data, std::vector<GEDEvaluation<T>> &results) {
    const std::string name = ged_detail::DatasetNameFromSearchString(search_string);
    std::vector<std::filesystem::path> files;
    for (const auto& entry : std::filesystem::recursive_directory_iterator(input_path)) {
        if (entry.is_regular_file() && ged_detail::IsPairResultFile(entry.path(), name)) {
            files.push_back(entry.path());
        }
    }
    // a fixed order, so that "the last record wins" does not depend on the directory iteration order
    std::ranges::sort(files);
    for (const auto& file : files) {
        BinaryToGEDResult(file.string(), graph_data, results);
    }
    ged_detail::SortAndDeduplicate(results);
}

/* Writes source_id,target_id,lower_bound,upper_bound,approximated_distance,time,valid (C4-19: the header had
 * spaces after the commas and there was no valid column).
 */
template<typename T>
inline void CSVFromGEDResults(const std::string &results_path, const std::vector<GEDEvaluation<T>> &results) {
    std::ofstream distance_ofs(results_path, std::ios::out | std::ios::trunc);
    if (!distance_ofs) {
        throw std::runtime_error("Error opening file for writing: " + results_path);
    }
    distance_ofs << "source_id,target_id,lower_bound,upper_bound,approximated_distance,time,valid\n";
    for (const auto& result : results) {
        distance_ofs << result.graph_ids.first << "," << result.graph_ids.second << "," << result.lower_bound << "," << result.upper_bound << "," << result.distance << "," << result.time << "," << (result.valid ? 1 : 0) << '\n';
    }
}

/* Merges the per-pair results in tmp_path into <results_path><name>_ged_mapping.bin (existing results there are
 * kept; a pair present in both is taken from tmp_path, the newer one), then deletes the merged per-pair files.
 * Only files of exactly this dataset are read and deleted (see ged_detail::IsPairResultFile).
 */
template<typename T>
void MergeGEDResults(const std::string &tmp_path, const std::string &results_path, const std::string& search_string, const GraphData<T>& graph_data) {
    std::vector<GEDEvaluation<T>> merged;
    const std::string merged_file = results_path + graph_data.GetName() + "_ged_mapping.bin";
    if (std::filesystem::exists(merged_file)) {
        BinaryToGEDResult(merged_file, graph_data, merged);
    }
    std::vector<GEDEvaluation<T>> tmp_results;
    MergeBinaries(tmp_path, search_string, graph_data, tmp_results);
    merged.reserve(merged.size() + tmp_results.size());
    std::move(tmp_results.begin(), tmp_results.end(), std::back_inserter(merged));
    ged_detail::SortAndDeduplicate(merged);

    // Save final result
    GEDResultToBinary(results_path, merged);
    // remove the merged per-pair files of this dataset (the same files MergeBinaries read)
    const std::string name = ged_detail::DatasetNameFromSearchString(search_string);
    std::vector<std::filesystem::path> to_remove;
    for (const auto& entry : std::filesystem::recursive_directory_iterator(tmp_path)) {
        if (entry.is_regular_file() && ged_detail::IsPairResultFile(entry.path(), name)) {
            to_remove.push_back(entry.path());
        }
    }
    for (const auto& file : to_remove) {
        std::filesystem::remove(file);
    }
}

#endif //GED_FUNCTIONS_H
