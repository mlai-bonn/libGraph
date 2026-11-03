//
// Created by florian on 21.10.21.
//

#ifndef CLOSURES_FILEEVALUATION_H
#define CLOSURES_FILEEVALUATION_H


#include <algorithm>
#include <ios>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include <iomanip>
#include <unordered_map>
#include <filesystem>
#include <fstream>

/// Collects columns of string values and writes them as a CSV-like file (every line starts with a ',').
/// A column shorter than the longest one repeats its last value; an empty column writes empty cells.
class FileEvaluation {
    std::string out_path;
    std::string name;
    std::vector<std::string> headers_all;
    std::unordered_map<std::string, std::vector<std::string>> values_all;
    std::vector<std::string> headers_summary;
    std::unordered_map<std::string, std::vector<std::string>> values_summary;
    std::string extension = ".csv";
public:
    FileEvaluation()= default;
    /// out_path is a directory (created if missing); the file is out_path/eval_name + extension
    explicit FileEvaluation(const std::string& out_path, const std::string& eval_name = "default", const std::string& extension = ".csv") : out_path(out_path), name(eval_name), extension(extension){};
    /// Appends (by default) the rows to the file. In append mode, an existing file whose header line differs from
    /// the current headers is not appended to (the columns would be misaligned, R-09): the rows go to the first free
    /// <name>_<k><extension> instead, with a warning on std::cerr.
    void save(bool summary = false, bool both = true, std::ios_base::openmode mode = std::ios_base::app);
    void save(const std::string& out_path, const std::string& eval_name, const std::string& extension = ".csv", bool summary = false, bool both = true, std::ios_base::openmode mode = std::ios_base::app);
    void to_latex_table();

    /// Sets the values of the given headers in one row. insert_position -1 appends a row (computed per column and
    /// per table, R-09), -2 keeps a single value, other values set that row.
    void headerValueInsert(const std::vector<std::string>& new_header, const std::vector<std::string>& new_values, int insert_position=-1, bool summary = false, bool both=false);
    void headerInsert(const std::vector<std::string>& new_header, bool summary = false, bool both=false);
    void clear();

    /// quotes a CSV cell that contains a ',', a '"' or a line break (RFC 4180), so that it stays one field
    static std::string QuoteCell(const std::string& cell);

private:
    static std::string HeaderLine(const std::vector<std::string>& headers);
    /// the value of a column in row i (the last value if the column is shorter, "" if it is empty)
    static const std::string& Cell(const std::vector<std::string>& column, size_t i);
    static void InsertValue(std::vector<std::string>& vals, int insert_position, const std::string& value);
};

inline std::string FileEvaluation::QuoteCell(const std::string& cell) {
    if (cell.find_first_of(",\"\n\r") == std::string::npos) {
        return cell;
    }
    std::string quoted = "\"";
    for (const char c : cell) {
        if (c == '"') {
            quoted += '"';
        }
        quoted += c;
    }
    quoted += '"';
    return quoted;
}

inline std::string FileEvaluation::HeaderLine(const std::vector<std::string>& headers) {
    std::string line;
    for (const auto& header : headers) {
        line += "," + QuoteCell(header);
    }
    return line;
}

inline const std::string& FileEvaluation::Cell(const std::vector<std::string>& column, const size_t i) {
    static const std::string empty;
    if (column.empty()) {
        return empty; // C5-34: used to index size() - 1 == SIZE_MAX
    }
    return i < column.size() ? column[i] : column.back();
}

inline void FileEvaluation::to_latex_table() {
    if (!out_path.empty()){
        std::filesystem::create_directories(out_path);
        std::ofstream out(std::filesystem::path(this->out_path) / (this->name + ".tex"), std::ios::out);
        if (!out) {
            throw std::runtime_error("FileEvaluation: cannot write " + this->out_path + this->name + ".tex");
        }
        // C5-34: the counter was redeclared per cell and never incremented, so no row was ever terminated
        for (size_t j = 0; j < headers_all.size(); ++j) {
            out << headers_all[j] << (j + 1 < headers_all.size() ? " & " : " \\\\\n");
        }

        size_t max_size = 0;
        for (const auto &header: headers_all) {
            max_size = std::max(max_size, values_all[header].size());
        }

        out << std::fixed;
        for (size_t i = 0; i < max_size; ++i) {
            for (size_t j = 0; j < headers_all.size(); ++j) {
                out << Cell(values_all[headers_all[j]], i) << (j + 1 < headers_all.size() ? " & " : " \\\\");
            }
            out << '\n';
        }
    }
}

inline void FileEvaluation::save(bool summary, bool both, std::ios_base::openmode mode) {
    if (out_path.empty()) {
        return;
    }
    std::filesystem::create_directories(out_path); // C5-34: create_directory threw for nested paths
    if (summary && both) {
        save(false, false, mode);
    }
    const std::string appendix = summary ? "_summary" + extension : extension;
    std::vector<std::string>& headers = summary ? headers_summary : headers_all;
    std::unordered_map<std::string, std::vector<std::string>>& values = summary ? values_summary : values_all;
    const std::string header_line = HeaderLine(headers);

    std::filesystem::path file = std::filesystem::path(this->out_path) / (this->name + appendix);
    const bool append = (mode & std::ios_base::app) != 0;
    if (append && std::filesystem::exists(file)) {
        // R-09: never append rows under a different header
        auto header_matches = [&header_line](const std::filesystem::path& path) {
            std::ifstream in(path);
            std::string first_line;
            std::getline(in, first_line);
            if (!first_line.empty() && first_line.back() == '\r') first_line.pop_back();
            return first_line == header_line;
        };
        if (!header_matches(file)) {
            int k = 1;
            std::filesystem::path alternative;
            do {
                alternative = std::filesystem::path(this->out_path) / (this->name + "_" + std::to_string(k) + appendix);
                ++k;
            } while (std::filesystem::exists(alternative) && !header_matches(alternative));
            std::cerr << "FileEvaluation: " << file.string() << " has a different header, writing to "
                      << alternative.string() << " instead" << std::endl;
            file = alternative;
        }
    }
    const bool newFile = !std::filesystem::exists(file) || !append;
    std::ofstream fs(file, mode);
    if (!fs) {
        throw std::runtime_error("FileEvaluation: cannot write " + file.string());
    }

    // write the file headers
    if (newFile) {
        fs << header_line << '\n';
    }

    size_t max_size = 0;
    for (const auto &header: headers) {
        max_size = std::max(max_size, values[header].size());
    }

    fs << std::fixed;
    for (size_t i = 0; i < max_size; ++i) {
        for (auto const& header : headers) {
            fs << "," << QuoteCell(Cell(values[header], i));
        }
        fs << '\n';
    }
}

inline void FileEvaluation::InsertValue(std::vector<std::string>& vals, int insert_position, const std::string& value) {
    if (insert_position == -1) {
        insert_position = static_cast<int>(vals.size());
    }
    if (insert_position == -2) {
        vals.resize(1, value);
        vals[0] = value;
    } else if (insert_position < 0) {
        throw std::invalid_argument("FileEvaluation: invalid insert position " + std::to_string(insert_position));
    } else {
        if (vals.size() <= static_cast<size_t>(insert_position)) {
            vals.resize(insert_position + 1, "");
        }
        vals[insert_position] = value;
    }
}

inline void FileEvaluation::headerValueInsert(const std::vector<std::string> &new_header, const std::vector<std::string> &new_values, int insert_position, bool summary, bool both) {
    if (new_header.size() != new_values.size()){
        throw std::length_error("Header and Value lengths do not fit!");
    }
    // R-09: with insert_position -1 the row is the next one of THIS table; it used to be taken from the first
    // header's column in values_all and then reused for every header and for the summary table
    int row_all = insert_position;
    int row_summary = insert_position;
    if (insert_position == -1) {
        size_t rows = 0;
        for (const auto& header : headers_all) rows = std::max(rows, values_all[header].size());
        row_all = static_cast<int>(rows);
        rows = 0;
        for (const auto& header : headers_summary) rows = std::max(rows, values_summary[header].size());
        row_summary = static_cast<int>(rows);
    }

    for (size_t i = 0; i < new_header.size(); ++i) {
        const std::string& header = new_header[i];

        if (!summary || both) {
            if (std::find(headers_all.begin(), headers_all.end(), header) == headers_all.end()) {
                headers_all.emplace_back(header);
                values_all.emplace(header, std::vector<std::string>());
            }
            InsertValue(values_all[header], row_all, new_values[i]);
        }

        if (summary) {
            if (std::find(headers_summary.begin(), headers_summary.end(), header) == headers_summary.end()) {
                headers_summary.emplace_back(header);
                values_summary.emplace(header, std::vector<std::string>());
            }
            InsertValue(values_summary[header], row_summary, new_values[i]);
        }
    }
}

inline void FileEvaluation::headerInsert(const std::vector<std::string> &new_header, bool summary, bool both) {
    for (const auto & header : new_header) {
        if (!summary || both) {
            if (std::find(headers_all.begin(), headers_all.end(), header) == headers_all.end()) {
                headers_all.emplace_back(header);
                values_all.emplace(header, std::vector<std::string>());
            }
        }

        if (summary) {
            if (std::find(headers_summary.begin(), headers_summary.end(), header) == headers_summary.end()) {
                headers_summary.emplace_back(header);
                values_summary.emplace(header, std::vector<std::string>());
            }
        }
    }
}


inline void FileEvaluation::clear() {
    headers_all.clear();
    headers_summary.clear();
    values_all.clear();
    values_summary.clear();
}

inline void FileEvaluation::save(const std::string &out_path, const std::string &eval_name, const std::string &extension,
                          bool summary, bool both, std::ios_base::openmode mode) {
    this->out_path = out_path;
    this->name = eval_name;
    this->extension = extension;
    save(summary, both, mode);

}


#endif //CLOSURES_FILEEVALUATION_H
