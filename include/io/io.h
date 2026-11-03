#ifndef IO_IO_H
#define IO_IO_H

#include <algorithm>
#include <fstream>
#include <iostream>
#include <ostream>
#include <stdexcept>
#include <sstream>
#include <string>
#include <vector>

template <typename T>
class DataIO{
public:
    static void WriteTrivial(const std::string& s, const std::vector<T>& data );
    static void ReadTrivial(const std::string& s, std::vector<T>& data );
    static void WriteTrivialMatrix(const std::string& s, const std::vector<std::vector<T>>& data );
    static void ReadTrivialMatrix(const std::string& s, std::vector<std::vector<T>>& data );
    static void ToLatexTable(const std::string& path, const std::vector<std::vector<T>>& data);
};
#include "io.txx"

/// Parses the values after argv[i]: either a range "min .. max [.. step]" or a list of integers up to the next
/// "--" option. C5-37: every argv index is bounds-checked, step must be positive, and nothing is printed.
inline void ArgumentRange(char** argv, int argc, int i, std::vector<int>& output){
    output.clear();
    if (i + 1 >= argc) {
        throw std::invalid_argument("ArgumentRange: missing value after argument " + std::to_string(i));
    }
    auto is_dots = [&](const int k) { return k < argc && std::string(argv[k]).find("..") != std::string::npos; };
    auto is_option = [&](const int k) { return std::string(argv[k]).find("--") != std::string::npos; };
    if (is_dots(i + 2)) {
        if (i + 3 >= argc || is_option(i + 3)) {
            throw std::invalid_argument("ArgumentRange: a range needs an upper bound (min .. max [.. step])");
        }
        int min = std::stoi(argv[i + 1]);
        const int max = std::stoi(argv[i + 3]);
        int step = 1;
        if (is_dots(i + 4)) {
            if (i + 5 >= argc || is_option(i + 5)) {
                throw std::invalid_argument("ArgumentRange: missing step after the second '..'");
            }
            step = std::stoi(argv[i + 5]);
        }
        if (step <= 0) {
            throw std::invalid_argument("ArgumentRange: the step must be positive");
        }
        if (max < min) {
            return;
        }
        output.resize((max - min) / step + 1);
        min -= step;
        std::generate(output.begin(), output.end(), [&min, step] {return min += step;});
    }
    else {
        for (int j = i + 1; j < argc; ++j) {
            if (is_option(j)) {
                break;
            }
            output.emplace_back(std::stoi(argv[j]));
        }
    }
}
inline void ArgumentList(char** argv, int argc, int i, std::vector<std::string>& output) {
    output.clear();
    for (int j = i + 1; j < argc; ++j) {
        if (std::string(argv[j]).find("--") != std::string::npos) {
            break;
        } else {
            output.emplace_back(argv[j]);
        }
    }
}

inline void ArgumentList(char** argv, int argc, int i, std::vector<int>& output) {
    output.clear();
    for (int j = i + 1; j < argc; ++j) {
        if (std::string(argv[j]).find("--") != std::string::npos) {
            break;
        } else {
            output.emplace_back(std::stoi(argv[j]));
        }
    }
}


#endif
