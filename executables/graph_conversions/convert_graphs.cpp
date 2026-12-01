//
// Created by florian on 06.11.23.
//


#include <cstring>
#include <exception>
#include <filesystem>
#include <iostream>
#include <string>
#include "libGraph.h"


// load all graphs below a path and convert them into the given format(s)
// returns the number of files that could not be converted
int convert_graphs(const std::string& path, const std::string& extension, const std::string& format, const std::string& output_path){
    int failures = 0;
    // recursively iterate over all files in the given path
    for (const auto & entry : std::filesystem::recursive_directory_iterator(path)){
        if (!entry.is_regular_file() || entry.path().extension().string() != extension){
            continue; // exact extension match (".edges" used to match ".edges_backup" too)
        }
        if (entry.path().extension() == ".graphml"){
            std::cerr << "skipping " << entry.path() << ": graphml is not supported" << std::endl;
            continue; // used to fall through and load the file a second time
        }
        // per-file output directory if none is given (the first file's directory used to stick)
        const std::string out_dir = output_path.empty() ? entry.path().parent_path().string() + "/" : output_path;
        const std::string name = entry.path().stem().string();
        try {
            GraphData<GraphStruct> graphs(entry.path().string());
            if (format.find("bgfs") != std::string::npos){
                graphs.Save({.graphPath = out_dir, .Name = name, .Format = GraphFormat::BGFS});
            }
            if (format.find("edges") != std::string::npos){
                graphs.Save({.graphPath = out_dir, .Name = name, .Format = GraphFormat::EDGES});
            }
        } catch (const std::exception& e) {
            std::cerr << "cannot convert " << entry.path() << ": " << e.what() << std::endl;
            ++failures;
        }
    }
    return failures;
}

// main
int main(int argc, char* argv[]){
    // -p: path to the graphs
    // -j: number of threads
    // -e: file extension of the graphs
    // -f: output format
    // -o: output path

    std::string path;
    std::string extension = ".edges";
    std::string format = "bgfs";
    std::string output_path;

    for (int i = 0; i < argc; ++i) {
        // help
        if (strcmp(argv[i], "-h") == 0){
            std::cout << "Converts all graphs in the given path to the given output format." << std::endl;
            std::cout << "Arguments:" << std::endl;
            std::cout << "-p: path to the graphs" << std::endl;
            std::cout << "-j: ignored (kept for compatibility)" << std::endl;
            std::cout << "-e: file extension of the graphs (default: .edges)" << std::endl;
            std::cout << "-f: output format (default: bgfs)" << std::endl;
            std::cout << "-o: output path (default: empty, i.e., the same as the input path)" << std::endl;
            return 0;
        }
        // read the arguments
        if (strcmp(argv[i], "-p") == 0 && i + 1 < argc){
            path = argv[i + 1];
        }
        if (strcmp(argv[i], "-e") == 0 && i + 1 < argc){
            extension = argv[i + 1];
        }
        if (strcmp(argv[i], "-f") == 0 && i + 1 < argc){
            format = argv[i + 1];
        }
        if (strcmp(argv[i], "-o") == 0 && i + 1 < argc){
            output_path = argv[i + 1];
        }
    }
    if (path.empty() || !std::filesystem::is_directory(path)) {
        std::cerr << "convert_graphs: -p must name an existing directory (see -h)" << std::endl;
        return 1;
    }
    return convert_graphs(path, extension, format, output_path) == 0 ? 0 : 1;
}