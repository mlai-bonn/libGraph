//
// Created by Florian on 13.04.2021.
//

#ifndef IOLIB_STATICFUNCTIONS_H
#define IOLIB_STATICFUNCTIONS_H


#include <string>
#include <map>
#include <math.h>
#include <numeric>
#include <algorithm>
#include "iostream"
#include <random>
#include <filesystem>
#include <cmath>
#include <fstream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <tuple>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <vector>
#include "typedefs.h"


class StaticFunctionsLib {
public:
    template<class T>
    static T mean(const std::vector<T>& vector);

    template<class T>
    static T standard_deviation(const std::vector<T>& vector);

    /// the median (the mean of the two middle elements for an even size); reorders the vector; throws on empty input
    template<class T>
    static T median(std::vector<T>& vector);

    template<class T1, class T2>
    static std::string print(T1 &Object, const std::string &delimiter = ",");

    template<class T1, class T2>
    static std::string print(T1 &Object, bool pair, const std::string &delimiter);

    template<class T2>
    static std::string pairToString(const T2 &object);

    // get the paths of directories inside path using the names in names
    static std::vector<std::string> directory_paths(const std::string & path, const std::vector<std::string>& names);
    // get the paths of files inside path using the names in names
    static std::vector<std::string> file_paths(const std::string & path, const std::vector<std::string>& names = {}, const std::vector<std::string>& extensions = {});

    static std::string printMap(const std::map<int, int> &map);
    static void write_csv(const std::string& path, const std::vector<std::vector<std::string>>& data, const char& delimiter = ',');
    static void load_csv(const std::string &path, std::vector<std::vector<std::string>>& out, const char& delimiter = ',');
    static void load_csv(const std::string &path, std::map<std::string, std::vector<std::string>>& out, const char& delimiter = ',');

    /**
     * Get k random elements from a set of n elements.
     * @param output
     * @param k
     * @param n
     * @param seed
     * @param input
     */
    static void get_k_from_n(std::vector<int>& output, int k, int n, int seed = 0, std::vector<int>* input = nullptr);
    static void get_k_from_n(std::set<NodeId>& output, NodeId k, NodeId n, int seed = 0, std::vector<NodeId>* input = nullptr);

    static size_t get_vector_position(const std::vector<size_t>& vector_lengths, const std::vector<int>& positions);

    // Comparison function to sort the vector elements
    // by second element of tuples
    static bool sortbysecond(const std::tuple<std::string, int>& a,
                      const std::tuple<std::string, int>& b)
    {
        return (std::get<1>(a) < std::get<1>(b));
    }

    static auto above(double threshold) {
        // This captures a copy of theta
        return [=](double value) {
            return value >= threshold;
        };
    };

    template<class T>
    static void save(const std::string &path, const std::vector<T> &values, const std::string &extension);

    static void load(const std::string &path, std::vector<double> &values);

    static void PrintStream(std::stringstream& stringstream);

    /// Splits 0..dataSize-1 into kFold disjoint test folds that cover every index (sizes differ by at most one),
    /// as (test, train) pairs; the folds depend on seed.
    static void GetkFoldIndices(int kFold, int dataSize, std::vector<std::pair<std::vector<int>, std::vector<int>>>& indices, int seed);

    template<class T1, class T2>
    static std::string mapToString(const std::unordered_map<T1, T2> &inputMap, const std::string &delimiter = ",");

    template<class T1, class T2>
    static std::string mapToString(const std::map<T1, T2> &inputMap, const std::string &delimiter = ",");

    template<class T1, class T2>
    static void print(std::unordered_map<T1, T2> &inputMap, const std::string &delimiter = ",");

    template<class T1, class T2>
    static void print(std::map<T1, T2> &inputMap, const std::string &delimiter = ",");

    /// "[a<delimiter>b<delimiter>c]"
    template<class T1>
    static std::string vectorToString(const std::vector<T1> &inputVector, const std::string &delimiter = ",");
    /// "[a<delimiter>b<delimiter>c]" written with the same delimiter (C5-38: it split on ' ' only)
    template<class T1>
    static std::string vectorToString(const std::vector<T1> &inputVector, char delimiter);
    /// reads what vectorToString writes ('[' and ']' are optional), splitting on delimiter
    template<class T1>
    static void stringToVector(std::vector<T1>& out, std::string& string, char delimiter = ',');

    template<class T1>
    static void print(const std::vector<T1> &inputVector, const std::string &delimiter = ",");

    static void saveValuesToFile(const std::string &path, const std::vector<std::string> &header,
                          const std::vector<std::string> &values, std::ios_base::openmode mode);
};

template <class T1, class T2>
inline std::string StaticFunctionsLib::print(T1& Object, const std::string &delimiter) {


    return "{" + std::accumulate(std::begin(Object),
                           std::end(Object),
                           std::string{},
                           [&delimiter](const std::string &a, const T2 &b) {
                               return a.empty() ? std::to_string(b)
                                                : a + delimiter + " " + std::to_string(b);
                           }) + "}";
}

template<class T1, class T2>
inline std::string StaticFunctionsLib::print(T1 &Object, bool pair, const std::string &delimiter) {
    if (pair) {
        return std::accumulate(std::begin(Object),
                               std::end(Object),
                               std::string{},
                               [&delimiter](const std::string &a, const T2 &b) {
                                   return a.empty() ? '"' + pairToString(b) + '"'
                                                    : a + delimiter +  " " + '"' + pairToString(b) + '"';
                               });
    }
    return "";
}

template<class T2>
inline std::string StaticFunctionsLib::pairToString(const T2 &object) {
    return "(" + std::to_string(object.first) + "," + std::to_string(object.second) + ")";
}

template<class T>
inline T StaticFunctionsLib::mean(const std::vector<T> &vector) {
    return std::accumulate(vector.begin(),  vector.end(), 0.0)/(double) vector.size();
}

template<class T>
inline T StaticFunctionsLib::standard_deviation(const std::vector<T> &vector) {
    // the sample standard deviation is undefined for fewer than two values (was 0/0)
    if (vector.size() < 2) {
        return T{0};
    }
    T m = StaticFunctionsLib::mean(vector);
    double accum = 0.0;
    std::for_each (vector.begin(),  vector.end(), [&](const double d) {
        accum += (d - m) * (d - m);
    });
    return std::sqrt(accum / (vector.size()-1));
}

template<class T>
inline T StaticFunctionsLib::median(std::vector<T> &vector) {
    if (vector.empty()) {
        throw std::invalid_argument("median of an empty vector");
    }
    // C5-35: the odd case never selected the element, the even case took an arbitrary second one
    const auto upper = vector.begin() + vector.size() / 2;
    std::nth_element(vector.begin(), upper, vector.end());
    if (vector.size() % 2 == 1) {
        return *upper;
    }
    // the lower middle element is the largest one below upper
    const auto lower = std::max_element(vector.begin(), upper);
    return (*lower + *upper) / 2;
}

inline std::string StaticFunctionsLib::printMap(const std::map<int, int> &map) {
    std::string out = "{";
    for (auto const & [key, value] : map) {
        out += "(";
        out += std::to_string(key);
        out += ":";
        out += std::to_string(value);
        out += ")";
    }
    out += "}";
    return out;
}


template<class T>
inline void StaticFunctionsLib::save(const std::string &path,const std::vector<T> &values, const std::string& extension) {
    std::string complete_path = path + extension;

    if (extension.find("bin") != std::string::npos){
        std::ofstream file(complete_path, std::ios::out | std::ios::binary);
        size_t size = (values.size());
        file.write((char*) (&size), sizeof(size_t));
        for (auto const val: values) {
            file.write((char*) (&val), sizeof(T));
        }
        file.close();
    }
    else {
        std::ofstream file(complete_path, std::ios::out);
        for (auto const val: values) {
            file << val << std::endl;
        }
        file.close();
    }
}
inline void StaticFunctionsLib::load(const std::string &path, std::vector<double> &values) {
    const std::string extension = std::filesystem::path(path).extension().string();
    if (extension.find("bin") != std::string::npos){
        std::ifstream file(path, std::ios::in | std::ios::binary);
        size_t size = 0;
        file.read((char*) (&size), sizeof(size_t));
        values = std::vector<double>(size, 0);
        for (auto & val: values) {
            file.read((char*) (&val), sizeof(double));
        }
        file.close();
    }
    else {
        std::ifstream file(path, std::ios::in);
        std::string row, item;
        values.clear();
        while(std::getline(file, row)) {
            std::istringstream ss(row);
            while (std::getline(ss, item)) {
                values.emplace_back(std::stod(item));
            }
        }
        file.close();
    }
}

inline void StaticFunctionsLib::write_csv(const std::string& path, const std::vector<std::vector<std::string>>& data, const char& delimiter)
{
    std::ofstream file(path);
    if (!file) {
        throw std::runtime_error("write_csv: cannot write " + path);
    }
    for (auto const& row : data) {
        for (size_t i = 0; i < row.size(); ++i) {
            file << row[i];
            if (i + 1 != row.size()) {
                file << delimiter; // C5-38: always wrote ','
            }
        }
        file << '\n';
    }
}

inline void StaticFunctionsLib::load_csv(const std::string &path, std::vector<std::vector<std::string>>& out, const char& delimiter) {
    std::string row, item;
    std::ifstream in(path);
    std::vector<std::string> R;
    while(std::getline(in, row))
    {
        R.clear();
        std::istringstream ss(row);
        while (std::getline(ss, item, delimiter)) {
            R.push_back(item);
        }
        out.push_back( R );
    }
    in.close();
}

inline void StaticFunctionsLib::load_csv(const std::string &path, std::map<std::string, std::vector<std::string>>& out, const char& delimiter) {
    std::string row, item;
    std::ifstream in(path);
    std::vector<std::string> R;
    std::vector<std::string> col_names;
    int row_counter = 0;
    while(std::getline(in, row))
    {
        R.clear();
        if (!row.empty() && row.back() == '\r') {
            row.pop_back();
        }
        std::istringstream ss(row);
        size_t col_counter = 0;
        while (std::getline(ss, item, delimiter)) {
            if (row_counter == 0) {
                col_names.push_back(item);
                out[item] = std::vector<std::string>();
            }
            else{
                // C5-38: a row with more fields than the header used to index col_names out of bounds
                if (col_counter >= col_names.size()) {
                    throw std::runtime_error("load_csv: row " + std::to_string(row_counter) + " of " + path + " has more fields than the header");
                }
                out[col_names[col_counter]].push_back(item);
            }
            ++col_counter;
        }
        ++row_counter;
    }
    in.close();
}

inline void StaticFunctionsLib::PrintStream(std::stringstream& stringstream) {
    std::cout << stringstream.str();
}

inline void StaticFunctionsLib::get_k_from_n(std::vector<int> &output, int k, int n, int seed, std::vector<int> *input) {
    if (k < 0 || k > n) {
        throw std::invalid_argument("get_k_from_n: k must be in [0, n]"); // C5-38: uniform_int_distribution(i, n-1) with i > n-1
    }
    std::mt19937_64 gen(seed);
    output.clear();
    if (input != nullptr && input->size() == static_cast<size_t>(n)){
        for (int i = 0; i < k; ++i) {
            int rand = std::uniform_int_distribution<int>(i, n-1)(gen);
            output.emplace_back((*input)[rand]);
            std::swap((*input)[rand], (*input)[i]);
        }
    }
    else{
        std::vector<int> vec = std::vector<int>(n, 0);
        std::iota(vec.begin(), vec.end(), 0);
        output.clear();
        for (int i = 0; i < k; ++i) {
            int rand = std::uniform_int_distribution<int>(i, n-1)(gen);
            output.emplace_back(vec[rand]);
            std::swap(vec[rand], vec[i]);
        }
    }
}

inline void StaticFunctionsLib::get_k_from_n(std::set<NodeId> &output, NodeId k, NodeId n, int seed, std::vector<NodeId> *input) {
    if (k > n) {
        throw std::invalid_argument("get_k_from_n: k must be in [0, n]");
    }
    std::mt19937_64 gen(seed);
    output.clear();
    if (input != nullptr && input->size() == n){
        for (NodeId i = 0; i < k; ++i) {
            NodeId rand = std::uniform_int_distribution<NodeId>(i, n-1)(gen);
            output.insert((*input)[rand]);
            std::swap((*input)[rand], (*input)[i]);
        }
    }
    else{
        std::vector<NodeId> vec = std::vector<NodeId>(n, 0);
        std::iota(vec.begin(), vec.end(), 0);
        output.clear();
        for (NodeId i = 0; i < k; ++i) {
            NodeId rand = std::uniform_int_distribution<NodeId>(i, n-1)(gen);
            output.insert(vec[rand]);
            std::swap(vec[rand], vec[i]);
        }
    }
}

inline size_t StaticFunctionsLib::get_vector_position(const std::vector<size_t>& vector_lengths, const std::vector<int>& positions) {
    if (vector_lengths.size() != positions.size()){
        throw std::range_error("The lengths of the two vectors have to be equal.");
    }
    size_t position = 0;
    for (size_t i = 0; i < vector_lengths.size(); ++i) {
        size_t result = 1;
        for (size_t j = i+1; j < vector_lengths.size(); ++j) {
            result *= vector_lengths[j];
        }
        position += positions[i] * result;
    }
    return position;
}

inline void StaticFunctionsLib::GetkFoldIndices(int kFold, int dataSize, std::vector<std::pair<std::vector<int>, std::vector<int>>>& indices, int seed) {
    if (kFold <= 0 || dataSize < 0) {
        throw std::invalid_argument("GetkFoldIndices: kFold must be positive and dataSize non-negative");
    }
    std::vector<int> ind = std::vector<int>(dataSize);
    std::iota(ind.begin(), ind.end(), 0);
    std::mt19937_64 gen(seed); // C5-35: the seed was ignored (gen(0))
    indices.clear();
    int maxIndex = (int) ind.size() - 1;
    for (int k = 0; k < kFold; ++k) {
        indices.emplace_back();
        // C5-35: round(n/k) per fold could leave indices in no test fold; the first n % k folds get one more
        const int size = dataSize / kFold + (k < dataSize % kFold ? 1 : 0);
        int counter = 0;
        while(maxIndex >= 0 && counter < size){
            int rand = std::uniform_int_distribution<int>(0, maxIndex)(gen);
            indices[k].first.emplace_back(ind[rand]);
            std::swap(ind[rand], ind[maxIndex]);
            --maxIndex;
            ++counter;
        }
    }
    // the training indices are the complement of the test fold (a mask instead of O(n^2) std::find)
    std::vector<char> in_fold(dataSize, 0);
    for (int k = 0; k < kFold; ++k) {
        for (const int x : indices[k].first) in_fold[x] = 1;
        for (int x = 0; x < dataSize; ++x) {
            if (!in_fold[x]) {
                indices[k].second.emplace_back(x);
            }
        }
        for (const int x : indices[k].first) in_fold[x] = 0;
    }
}

// C5-33: the first element is decided by position (it was decided by value, so every element equal to the first
// lost its delimiter: {1,2,1,3} gave [1,21,3])
template<typename T1, typename T2>
inline std::string StaticFunctionsLib::mapToString(const std::unordered_map<T1, T2> &inputMap, const std::string &delimiter) {
    std::stringstream ss;
    ss << std::fixed << "{";
    bool first = true;
    for (const auto &[k, v] : inputMap) {
        if (!first) {
            ss << delimiter << " ";
        }
        ss << k << " : " << v;
        first = false;
    }
    ss << "}";
    return ss.str();
}
template<typename T1, typename T2>
inline std::string StaticFunctionsLib::mapToString(const std::map<T1, T2> &inputMap, const std::string &delimiter) {
    std::stringstream ss;
    ss << std::fixed << "{";
    bool first = true;
    for (const auto &[k, v] : inputMap) {
        if (!first) {
            ss << delimiter << " ";
        }
        ss << k << " : " << v;
        first = false;
    }
    ss << "}";
    return ss.str();
}
template<typename T1, typename T2>
inline void StaticFunctionsLib::print(std::unordered_map<T1, T2> &inputMap, const std::string &delimiter) {
    std::cout << mapToString<T1, T2>(inputMap, delimiter) << std::endl;
}
template<typename T1, typename T2>
inline void StaticFunctionsLib::print(std::map<T1, T2> &inputMap, const std::string &delimiter) {
    std::cout << mapToString<T1, T2>(inputMap, delimiter) << std::endl;
}
template<typename T1>
inline std::string StaticFunctionsLib::vectorToString(const std::vector<T1> &inputVector, const std::string &delimiter) {
    std::stringstream ss;
    ss << std::fixed << "[";
    for (size_t i = 0; i < inputVector.size(); ++i) {
        if (i > 0) {
            ss << delimiter;
        }
        ss << inputVector[i];
    }
    ss << "]";
    return ss.str();
}

template<typename T1>
inline std::string StaticFunctionsLib::vectorToString(const std::vector<T1> &inputVector, const char delimiter) {
    return vectorToString(inputVector, std::string(1, delimiter));
}

template<typename T1>
inline void StaticFunctionsLib::print(const std::vector<T1> &inputVector, const std::string &delimiter) {
    std::cout << vectorToString<T1>(inputVector, delimiter) << std::endl;
}

inline void StaticFunctionsLib::saveValuesToFile(const std::string& path, const std::vector<std::string>& header, const std::vector<std::string>& values, std::ios_base::openmode mode) {
    // C5-38: the variable used to be called newFile but held exists()
    const bool fileExists = std::filesystem::exists(path);
    std::ofstream fs;
    fs.open(path, mode);
    if (!fs) {
        throw std::runtime_error("saveValuesToFile: cannot write " + path);
    }
    // write the file headers (for a new file, or when the file is overwritten)
    if (!fileExists || !(mode & std::ios_base::app)) {
        for (const auto& string : header) {
            fs << "," << string;
        }
        fs << '\n';
    }
    fs << std::fixed;
    for (const auto& string : values) {
        fs << "," << string;
    }
    fs << '\n';
}

inline std::vector<std::string> StaticFunctionsLib::directory_paths(const std::string& path, const std::vector<std::string>& names) {
    // search path for directories that match with entries in names
    std::vector<std::string> paths;
    // iterate recursively over the directory
    for (const auto& entry : std::filesystem::recursive_directory_iterator(path)) {
        // check if the entry is a directory
        if (std::filesystem::is_directory(entry)) {
            // check if the directory name is in the list of names
            if (std::find(names.begin(), names.end(), entry.path().filename().string()) != names.end()) {
                paths.emplace_back(entry.path().string());
            }
        }
    }
    // return the paths
    return paths;
}

inline std::vector<std::string>
StaticFunctionsLib::file_paths(const std::string &path, const std::vector<std::string> &names, const std::vector<std::string> &extensions) {
    // search path for files that match with entries in names
    std::vector<std::string> paths;
    // iterate recursively over the directory
    for (const auto& entry : std::filesystem::recursive_directory_iterator(path)) {
        if (!std::filesystem::is_regular_file(entry)) {
            continue;
        }
        const std::string filename = entry.path().filename().string();
        const std::string extension = entry.path().extension().string();
        const bool extension_matches = !extensions.empty() &&
            std::find(extensions.begin(), extensions.end(), extension) != extensions.end();
        const bool name_matches = !names.empty() && std::find(names.begin(), names.end(), filename) != names.end();
        // C5-38: a file whose name and extension both matched was added twice
        if (extension_matches || name_matches || (names.empty() && extensions.empty())) {
            paths.emplace_back(entry.path().string());
        }
    }
    // return the paths
    return paths;
}


template<class T1>
inline void StaticFunctionsLib::stringToVector(std::vector<T1>& out, std::string &string, char delimiter) {
    string.erase(std::remove(string.begin(), string.end(), '['), string.end());
    string.erase(std::remove(string.begin(), string.end(), ']'), string.end());

    std::stringstream ss(string);
    std::string segment;
    while (std::getline(ss, segment, delimiter)) {
        if (segment.empty()) {
            continue;
        }
        if constexpr (std::is_same_v<T1, std::string>) {
            out.emplace_back(segment);
        } else {
            // C5-38: (T1) std::string only compiled for T1 = std::string
            std::istringstream value_stream(segment);
            T1 value{};
            if (!(value_stream >> value)) {
                throw std::invalid_argument("stringToVector: cannot parse '" + segment + "'");
            }
            out.emplace_back(value);
        }
    }
}

#endif //IOLIB_STATICFUNCTIONS_H
