#ifndef IO_IO_H
#define IO_IO_H

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <limits>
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

/// Parses one integer command-line value. The whole token must be an integer in the int range; an integral value in
/// floating-point notation ("1e9", "1000.0") is accepted. Throws std::invalid_argument otherwise (ChoPS-D6: std::stoi
/// read "1e9" silently as 1 and "10x" as 10).
inline int ParseIntArgument(const std::string& token) {
    auto fail = [&token]() {
        return std::invalid_argument("not an integer in the int range: '" + token + "'");
    };
    size_t pos = 0;
    long long value = 0;
    try {
        value = std::stoll(token, &pos);
    } catch (const std::exception&) {
        pos = 0;
    }
    if (pos == 0 || pos != token.size()) {
        double real = 0;
        try {
            real = std::stod(token, &pos);
        } catch (const std::exception&) {
            throw fail();
        }
        if (pos != token.size() || !std::isfinite(real) || real != std::floor(real) || std::abs(real) > 1e18) {
            throw fail();
        }
        value = static_cast<long long>(real);
    }
    if (value < std::numeric_limits<int>::min() || value > std::numeric_limits<int>::max()) {
        throw fail();
    }
    return static_cast<int>(value);
}

/// Parses the values after argv[i]: either a range "min .. max [.. step]" or a list of integers up to the next
/// "--" option. C5-37: every argv index is bounds-checked, step must be positive, and nothing is printed.
/// The range is arithmetic: min, min + step, min + 2 step, ... up to the largest value <= max (empty if max < min),
/// so "1 .. 10000 .. 1000" gives 1, 1001, ..., 9001 and "1000 .. 10000 .. 1000" gives 1000, 2000, ..., 10000.
/// Every value is parsed with ParseIntArgument (ChoPS-D6).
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
        const int min = ParseIntArgument(argv[i + 1]);
        const int max = ParseIntArgument(argv[i + 3]);
        int step = 1;
        if (is_dots(i + 4)) {
            if (i + 5 >= argc || is_option(i + 5)) {
                throw std::invalid_argument("ArgumentRange: missing step after the second '..'");
            }
            step = ParseIntArgument(argv[i + 5]);
        }
        if (step <= 0) {
            throw std::invalid_argument("ArgumentRange: the step must be positive");
        }
        if (max < min) {
            return;
        }
        // in 64 bit: max - min and the last value + step may exceed the int range
        for (long long value = min; value <= max; value += step) {
            output.emplace_back(static_cast<int>(value));
        }
    }
    else {
        for (int j = i + 1; j < argc; ++j) {
            if (is_option(j)) {
                break;
            }
            output.emplace_back(ParseIntArgument(argv[j]));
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
            output.emplace_back(ParseIntArgument(argv[j]));
        }
    }
}


#endif
