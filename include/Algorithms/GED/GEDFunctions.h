//
// Created by florian on 29.08.25.
//

#ifndef GED_FUNCTIONS_H
#define GED_FUNCTIONS_H
#include "GEDEvaluation.h"
#include "typedefs.h"
#include "GraphDataStructures/GraphData.h"
#include <cstdio>
#include <fstream>
#include <utility>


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

template<typename T>
inline void WriteEditPathInfo(const std::vector<GEDEvaluation<T>>& results, const std::vector<std::vector<EditOperation>>& edit_operations, const std::vector<std::vector<EditOperation>>& edit_operations_current, const GraphData<T>& graph_data, const std::string& output_path) {
    // create also a MUTAG_edit_paths.bin storing source_id, step_id, target_id for each graph
    // create one edit_path_pairs.txt file per dataset storing source_id, step_id, target_id for each graph
    std::string edit_path_pairs = output_path + "_edit_paths_pairs.txt";
    std::ofstream ofs(edit_path_pairs, std::ios::out);
    INDEX counter = 0;
    INDEX entries = 0;
    for (const auto& result : results) {
        INDEX source_id = result.graph_ids.first;
        INDEX target_id = result.graph_ids.second;
        for (INDEX step_id = 0; step_id < edit_operations[counter].size(); ++step_id) {
            ofs << source_id << " " << step_id << " " << target_id << std::endl;
            ++entries;
        }
        ++counter;
    }
    // remove last empty line
    ofs.seekp(-1, std::ios_base::end);
    ofs.close();

    // write a binary file with source_id, step_id, target_id, edit_operation
    std::string edit_path_data = output_path + "_edit_paths_data.bin";
    ofs.open(edit_path_data, std::ios::binary);
    counter = 0;
    // write number of entries
    ofs.write(reinterpret_cast<const char *>(&entries), sizeof(entries));
    for (const auto& result : results) {
        std::cout << "Writing edit path data for graphs " << result.graph_ids.first << " and " << result.graph_ids.second << std::endl;
        INDEX source_id = result.graph_ids.first;
        INDEX target_id = result.graph_ids.second;
        for (INDEX step_id = 0; step_id < edit_operations[counter].size(); ++step_id) {
            // write source_id, step_id, target_id
            ofs.write(reinterpret_cast<const char *>(&source_id), sizeof(source_id));
            ofs.write(reinterpret_cast<const char *>(&step_id), sizeof(step_id));
            ofs.write(reinterpret_cast<const char *>(&target_id), sizeof(target_id));
            edit_operations[counter][step_id].WriteToBinary(ofs);
        }
        ++counter;
    }
    ofs.close();

    // write a binary file with source_id, step_id, target_id, edit_operation_current
    std::string edit_path_data_current = output_path + "_edit_paths_data_current.bin";
    ofs.open(edit_path_data_current, std::ios::binary);
    counter = 0;
    // write number of entries
    ofs.write(reinterpret_cast<const char *>(&entries), sizeof(entries));
    for (const auto& result : results) {
        INDEX source_id = result.graph_ids.first;
        INDEX target_id = result.graph_ids.second;
        for (INDEX step_id = 0; step_id < edit_operations_current[counter].size(); ++step_id) {
            // write source_id, step_id, target_id
            ofs.write(reinterpret_cast<const char *>(&source_id), sizeof(source_id));
            ofs.write(reinterpret_cast<const char *>(&step_id), sizeof(step_id));
            ofs.write(reinterpret_cast<const char *>(&target_id), sizeof(target_id));
            edit_operations_current[counter][step_id].WriteToBinary(ofs);
        }
        ++counter;
    }
    ofs.close();

   counter = 0;
    // create also a text file with source_id, step_id, target_id, edit_operation
    std::string edit_path_data_txt = output_path + "_edit_paths_data.txt";
    ofs.open(edit_path_data_txt, std::ios::out);
    for (const auto& result : results) {
        INDEX source_id = result.graph_ids.first;
        INDEX target_id = result.graph_ids.second;
        for (INDEX step_id = 0; step_id < edit_operations[counter].size(); ++step_id) {
            ofs << source_id << " " << step_id << " " << target_id << " " << edit_operations[counter][step_id];
        }
        ++counter;
    }
    // remove last empty line
    ofs.seekp(-1, std::ios_base::end);
    ofs.close();
    // create an edit_paths_data_current.txt to use the operation ids in the current graph space
    counter = 0;
    std::string edit_path_data_current_txt = output_path + "_edit_paths_data_current.txt";
    ofs.open(edit_path_data_current_txt, std::ios::out);
    for (const auto& result : results) {
        INDEX source_id = result.graph_ids.first;
        INDEX target_id = result.graph_ids.second;
        for (INDEX step_id = 0; step_id < edit_operations_current[counter].size(); ++step_id) {
            ofs << source_id << " " << step_id << " " << target_id << " " << edit_operations_current[counter][step_id];
        }
        ++counter;
    }
    // remove last empty line
    ofs.seekp(-1, std::ios_base::end);
    ofs.close();
}

inline void ReadEditPathInfo(std::string& edit_path_info, std::vector<std::tuple<INDEX, INDEX, INDEX, EditOperation>>& info) {
    // open binary file
    std::ifstream ifs(edit_path_info, std::ios::binary);
    if (!ifs) {
        std::cerr << "Error opening file for reading: " << edit_path_info << std::endl;
        return;
    }
    info.clear();
    // read number of entries
    INDEX entries;
    ifs.read(reinterpret_cast<char *>(&entries), sizeof(entries));
    for (INDEX i = 0; i < entries; ++i) {
        EditOperation op;
        INDEX source_id;
        INDEX step_id;
        INDEX target_id;
        ifs.read(reinterpret_cast<char *>(&source_id), sizeof(source_id));
        ifs.read(reinterpret_cast<char *>(&step_id), sizeof(step_id));
        ifs.read(reinterpret_cast<char *>(&target_id), sizeof(target_id));
        // Read Edit Operation
        op.ReadFromBinary(ifs);
        info.emplace_back(std::make_tuple(source_id, step_id, target_id, op));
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


template <typename T>
inline void GEDResultToBinary(const std::string &target_path, GEDEvaluation<T> &result) {
    // create output target_path if it does not exist
    if (!std::filesystem::exists(target_path)) {
        std::filesystem::create_directories(target_path);
    }
    const INDEX source_id = result.graph_ids.first;
    const INDEX target_id = result.graph_ids.second;
    const std::vector<NodeId>& i_to_j = result.node_mapping.first;
    const std::vector<NodeId>& j_to_i = result.node_mapping.second;
    // open binary file
    std::string file_path = target_path + result.graph_data_name + "_" + std::to_string(source_id) + "_" + std::to_string(target_id) + "_ged_mapping.bin";
    std::ofstream ofs(file_path, std::ios::binary | std::ios::app);
    if (!ofs) {
        std::cerr << "Error opening file for writing: " << file_path << std::endl;
        return;
    }
    // write source_id and target_id
    ofs.write(reinterpret_cast<const char *>(&source_id), sizeof(INDEX));
    ofs.write(reinterpret_cast<const char *>(&target_id), sizeof(INDEX));
    // write size of i_to_j
    size_t size_i_to_j = i_to_j.size();
    ofs.write(reinterpret_cast<const char *>(&size_i_to_j), sizeof(size_i_to_j));
    // write i_to_j
    ofs.write(reinterpret_cast<const char *>(i_to_j.data()), size_i_to_j * sizeof(NodeId));
    // write size of j_to_i
    size_t size_j_to_i = j_to_i.size();
    ofs.write(reinterpret_cast<const char *>(&size_j_to_i), sizeof(size_j_to_i));
    // write j_to_i
    ofs.write(reinterpret_cast<const char *>(j_to_i.data()), size_j_to_i * sizeof(NodeId));
    // write graph_database_name
    size_t name_size = result.graph_data_name.size();
    ofs.write(reinterpret_cast<const char *>(&name_size), sizeof(name_size));
    ofs.write(result.graph_data_name.c_str(), name_size);
    // write time
    ofs.write(reinterpret_cast<const char *>(&result.time), sizeof(double));
    // write distance
    ofs.write(reinterpret_cast<const char *>(&result.distance), sizeof(double));
    // write lower bound
    ofs.write(reinterpret_cast<const char *>(&result.lower_bound), sizeof(double));
    // write upper bound
    ofs.write(reinterpret_cast<const char *>(&result.upper_bound), sizeof(double));
    // valid flag
    ofs.write(reinterpret_cast<const char *>(&result.valid), sizeof(bool));
    ofs.close();
}

template <typename T>
inline void GEDResultToBinary(const std::string &output_path, std::vector<GEDEvaluation<T>> &results) {
    // set file path
    if (results.empty()) {
        std::cerr << "No results to save." << std::endl;
        return;
    }
    const std::string graph_data_name = results[0].graph_data_name;
    const std::string file_path = output_path + graph_data_name + "_ged_mapping.bin";
    // create output target_path if it does not exist
    if (!std::filesystem::exists(output_path)) {
        std::filesystem::create_directories(output_path);
    }

    // open binary file
    std::ofstream ofs(file_path, std::ios::binary);
    if (!ofs) {
        std::cerr << "Error opening file for writing: " << file_path << std::endl;
        return;
    }
    for (const auto& result : results) {
        INDEX source_id = result.graph_ids.first;
        INDEX target_id = result.graph_ids.second;
        const std::vector<NodeId>& i_to_j = result.node_mapping.first;
        const std::vector<NodeId>& j_to_i = result.node_mapping.second;
        // write source_id and target_id
        ofs.write(reinterpret_cast<const char *>(&source_id), sizeof(INDEX));
        ofs.write(reinterpret_cast<const char *>(&target_id), sizeof(INDEX));
        // write size of i_to_j
        size_t size_i_to_j = i_to_j.size();
        ofs.write(reinterpret_cast<const char *>(&size_i_to_j), sizeof(size_i_to_j));
        // write i_to_j
        ofs.write(reinterpret_cast<const char *>(i_to_j.data()), size_i_to_j * sizeof(NodeId));
        // write size of j_to_i
        size_t size_j_to_i = j_to_i.size();
        ofs.write(reinterpret_cast<const char *>(&size_j_to_i), sizeof(size_j_to_i));
        // write j_to_i
        ofs.write(reinterpret_cast<const char *>(j_to_i.data()), size_j_to_i * sizeof(NodeId));
        // write graph_database_name
        size_t name_size = result.graph_data_name.size();
        ofs.write(reinterpret_cast<const char *>(&name_size), sizeof(name_size));
        ofs.write(result.graph_data_name.c_str(), name_size);
        // write time
        ofs.write(reinterpret_cast<const char *>(&result.time), sizeof(double));
        // write distance
        ofs.write(reinterpret_cast<const char *>(&result.distance), sizeof(double));
        // write lower bound
        ofs.write(reinterpret_cast<const char *>(&result.lower_bound), sizeof(double));
        // write upper bound
        ofs.write(reinterpret_cast<const char *>(&result.upper_bound), sizeof(double));
        // valid flag
        ofs.write(reinterpret_cast<const char *>(&result.valid), sizeof(bool));
    }
    ofs.close();
}


template<typename T>
inline void BinaryToGEDResult(const std::string &input_path, const GraphData<T>& graph_data, GEDEvaluation<T> &result) {
    // open binary file
    std::ifstream ifs(input_path, std::ios::binary);
    if (!ifs) {
        std::cerr << "Error opening file for reading: " << input_path << std::endl;
        return;
    }
    // read source_id and target_id
    ifs.read(reinterpret_cast<char *>(&result.graph_ids.first), sizeof(INDEX));
    ifs.read(reinterpret_cast<char *>(&result.graph_ids.second), sizeof(INDEX));
    // read size of i_to_j
    size_t size_i_to_j;
    ifs.read(reinterpret_cast<char *>(&size_i_to_j), sizeof(size_i_to_j));
    // read i_to_j
    result.node_mapping.first.resize(size_i_to_j);
    ifs.read(reinterpret_cast<char *>(result.node_mapping.first.data()), size_i_to_j * sizeof(NodeId));
    // read size of j_to_i
    size_t size_j_to_i;
    ifs.read(reinterpret_cast<char *>(&size_j_to_i), sizeof(size_j_to_i));
    // read j_to_i
    result.node_mapping.second.resize(size_j_to_i);
    ifs.read(reinterpret_cast<char *>(result.node_mapping.second.data()), size_j_to_i * sizeof(NodeId));
    // read graph_database_name
    size_t name_size;
    ifs.read(reinterpret_cast<char *>(&name_size), sizeof(name_size));
    result.graph_data_name.resize(name_size);
    ifs.read(&result.graph_data_name[0], name_size);
    // read time
    ifs.read(reinterpret_cast<char *>(&result.time), sizeof(double));
    // read distance
    ifs.read(reinterpret_cast<char *>(&result.distance), sizeof(double));
    // read lower bound
    ifs.read(reinterpret_cast<char *>(&result.lower_bound), sizeof(double));
    // read upper bound
    ifs.read(reinterpret_cast<char *>(&result.upper_bound), sizeof(double));
    // set graphs
    result.graphs.first = const_cast<T*>(&(graph_data.graphData[result.graph_ids.first]));
    result.graphs.second = const_cast<T*>(&(graph_data.graphData[result.graph_ids.second]));
    // read valid flag
    ifs.read(reinterpret_cast<char *>(&result.valid), sizeof(bool));
    ifs.close();
}

template<typename T>
void BinaryToGEDResult(const std::string &input_path, const GraphData<T>& graph_data, std::vector<GEDEvaluation<T>> &results) {
    // open binary file
    std::ifstream ifs(input_path, std::ios::binary);
    if (!ifs) {
        std::cerr << "Error opening file for reading: " << input_path << std::endl;
        return;
    }
    while (ifs.peek() != EOF) {
        GEDEvaluation<T> result;
        // read source_id and target_id
        ifs.read(reinterpret_cast<char *>(&result.graph_ids.first), sizeof(result.graph_ids.first));
        ifs.read(reinterpret_cast<char *>(&result.graph_ids.second), sizeof(result.graph_ids.second));
        // read size of i_to_j
        size_t size_i_to_j;
        ifs.read(reinterpret_cast<char *>(&size_i_to_j), sizeof(size_i_to_j));
        // read i_to_j
        result.node_mapping.first.resize(size_i_to_j);
        ifs.read(reinterpret_cast<char *>(result.node_mapping.first.data()), size_i_to_j * sizeof(NodeId));
        // read size of j_to_i
        size_t size_j_to_i;
        ifs.read(reinterpret_cast<char *>(&size_j_to_i), sizeof(size_j_to_i));
        // read j_to_i
        result.node_mapping.second.resize(size_j_to_i);
        ifs.read(reinterpret_cast<char *>(result.node_mapping.second.data()), size_j_to_i * sizeof(NodeId));
        // read graph_database_name
        size_t name_size;
        ifs.read(reinterpret_cast<char *>(&name_size), sizeof(name_size));
        result.graph_data_name.resize(name_size);
        ifs.read(&result.graph_data_name[0], name_size);
        // read time
        ifs.read(reinterpret_cast<char *>(&result.time), sizeof(result.time));
        // read distance
        ifs.read(reinterpret_cast<char *>(&result.distance), sizeof(result.distance));
        // read lower bound
        ifs.read(reinterpret_cast<char *>(&result.lower_bound), sizeof(result.lower_bound));
        // read upper bound
        ifs.read(reinterpret_cast<char *>(&result.upper_bound), sizeof(result.upper_bound));
        // set graphs
        result.graphs.first = const_cast<T*>(&(graph_data.graphData[result.graph_ids.first]));
        result.graphs.second = const_cast<T*>(&(graph_data.graphData[result.graph_ids.second]));
        // read valid flag
        ifs.read(reinterpret_cast<char *>(&result.valid), sizeof(result.valid));

        // push back result
        results.push_back(result);
    }
    ifs.close();
}

template<typename T>
void MergeBinaries(const std::string& input_path, const std::string& search_string, const GraphData<T>& graph_data, std::vector<GEDEvaluation<T>> &results) {
    // read all mappings from binary files in the input path (search all paths in input_path with .bin extension and search_string in the filename)
    for (const auto& entry : std::filesystem::recursive_directory_iterator(input_path)) {
        if (entry.is_regular_file() && entry.path().extension() == ".bin") {
            if (entry.path().extension() == ".bin" && entry.path().filename().string().find(search_string) != std::string::npos) {
                BinaryToGEDResult(entry.path().string(), graph_data, results);
            }
        }
    }
    // sort results by graph ids (first, second)
    std::ranges::sort(results, [](const GEDEvaluation<T>& a, const GEDEvaluation<T>& b) {
        if (a.graph_ids.first != b.graph_ids.first) {
            return a.graph_ids.first < b.graph_ids.first;
        }
        return a.graph_ids.second < b.graph_ids.second;
    });
}

template<typename T>
inline void CSVFromGEDResults(const std::string &results_path, const std::vector<GEDEvaluation<T>> &results) {
    // write distance csv file source_id, target_id, distance
    std::ofstream distance_ofs(results_path, std::ios::out);
    if (!distance_ofs) {
        std::cerr << "Error opening file for writing: " << results_path << std::endl;
        return;
    }
    // Write Header source_id, target_id, lower_bound, upper_bound, distance
    distance_ofs << "source_id, target_id, lower_bound, upper_bound, approximated distance, time" << std::endl;
    for (const auto& result : results) {
        distance_ofs << result.graph_ids.first << "," << result.graph_ids.second << "," << result.lower_bound << "," << result.upper_bound << "," << result.distance << "," << result.time << std::endl;
    }
    distance_ofs.close();
}

template<typename T>
void MergeGEDResults(const std::string &tmp_path, const std::string &results_path, const std::string& search_string, const GraphData<T>& graph_data) {
    // Merge all mappings in tmp folder
    std::vector<GEDEvaluation<T>> tmp_results;
    MergeBinaries(tmp_path, search_string, graph_data, tmp_results);
    // Load existing results from the results_path
    std::vector<GEDEvaluation<T>> existing_results;
    if (std::filesystem::exists(results_path + graph_data.GetName() + "_ged_mapping.bin")) {
        const std::string path = results_path + graph_data.GetName() + "_ged_mapping.bin";
        BinaryToGEDResult(path, graph_data, existing_results);
    }
    // append tmp_results to existing results if not already present
    for (const auto& tmp_result : tmp_results) {
        auto it = std::ranges::find_if(existing_results, [&tmp_result](const GEDEvaluation<T>& res) {
            return res.graph_ids == tmp_result.graph_ids;
        });
        if (it == existing_results.end()) {
            existing_results.push_back(tmp_result);
        }
    }
    // sort final results by graph ids (first, second)
    std::ranges::sort(existing_results, [](const GEDEvaluation<T>& a, const GEDEvaluation<T>& b) {
        if (a.graph_ids.first != b.graph_ids.first) {
            return a.graph_ids.first < b.graph_ids.first;
        }
        return a.graph_ids.second < b.graph_ids.second;
    });

    // Save final result
    GEDResultToBinary(results_path, existing_results);
    // remove all databasename related files in tmp folder
    for (const auto& entry : std::filesystem::directory_iterator(tmp_path)) {
        if (entry.path().string().find(graph_data.GetName() + "_") != std::string::npos) {
            std::filesystem::remove(entry.path());
        }
    }
}





#endif //GED_FUNCTIONS_H
