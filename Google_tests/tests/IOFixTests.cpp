// Regression tests for the io/ helpers and the dataset loaders (PLAN.md P-49, P-50, P-51).

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <map>
#include <set>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "libGraph.h"
#include "io/FileEvaluation.h"
#include "io/StaticFunctions.h"
#include "io/io.h"
#include "test_utils.h"

namespace {
std::vector<std::string> ReadLines(const std::string& path) {
    std::ifstream in(path);
    std::vector<std::string> lines;
    std::string line;
    while (std::getline(in, line)) lines.push_back(line);
    return lines;
}
} // namespace

// ---------------------------------------------------------------- P-50: string helpers

TEST(IOStringHelpers, VectorToStringUsesPositionsNotValues) {
    // C5-33: {1,2,1,3} became [1,21,3]
    EXPECT_EQ(StaticFunctionsLib::vectorToString(std::vector<int>{1, 2, 1, 3}), "[1,2,1,3]");
    EXPECT_EQ(StaticFunctionsLib::vectorToString(std::vector<int>{0, 0, 0}), "[0,0,0]");
    EXPECT_EQ(StaticFunctionsLib::vectorToString(std::vector<int>{}), "[]");
    EXPECT_EQ(StaticFunctionsLib::vectorToString(std::vector<int>{4, 5}, ' '), "[4 5]");
    const std::map<int, int> m{{1, 7}, {2, 7}, {3, 8}};
    EXPECT_EQ(StaticFunctionsLib::mapToString(m), "{1 : 7, 2 : 7, 3 : 8}");
}

TEST(IOStringHelpers, StringToVectorRoundTrip) {
    std::string s = StaticFunctionsLib::vectorToString(std::vector<int>{3, 1, 4, 1}, ' ');
    std::vector<int> back;
    StaticFunctionsLib::stringToVector(back, s, ' ');
    EXPECT_EQ(back, (std::vector<int>{3, 1, 4, 1}));
    std::string t = "[a,b]";
    std::vector<std::string> words;
    StaticFunctionsLib::stringToVector(words, t);
    EXPECT_EQ(words, (std::vector<std::string>{"a", "b"}));
}

TEST(IOStringHelpers, WriteCsvHonoursTheDelimiter) {
    const std::string dir = libgraph_test::OutDir("io_write_csv");
    StaticFunctionsLib::write_csv(dir + "a.csv", {{"x", "y"}, {"1", "2"}}, ';');
    EXPECT_EQ(ReadLines(dir + "a.csv"), (std::vector<std::string>{"x;y", "1;2"}));
    std::map<std::string, std::vector<std::string>> table;
    StaticFunctionsLib::load_csv(dir + "a.csv", table, ';');
    EXPECT_EQ(table["y"], (std::vector<std::string>{"2"}));
    // a row with more fields than the header used to read out of bounds
    StaticFunctionsLib::write_csv(dir + "b.csv", {{"x"}, {"1", "2"}});
    table.clear();
    EXPECT_THROW(StaticFunctionsLib::load_csv(dir + "b.csv", table), std::runtime_error);
}

// ---------------------------------------------------------------- P-50: FileEvaluation

TEST(IOFileEvaluation, HeaderOnlyColumnsDoNotReadOutOfBounds) {
    // C5-34: headerInsert({"Empty"}); headerValueInsert({"A"},{"1"}); save() aborted
    const std::string dir = libgraph_test::OutDir("io_file_eval_empty") + "nested/deeper/";
    FileEvaluation e(dir, "t");
    e.headerInsert({"Empty"});
    e.headerValueInsert({"A"}, {"1"});
    e.headerValueInsert({"A"}, {"2"});
    ASSERT_NO_THROW(e.save()); // the nested directory is created (create_directories)
    EXPECT_EQ(ReadLines(dir + "t.csv"), (std::vector<std::string>{",Empty,A", ",,1", ",,2"}));
}

TEST(IOFileEvaluation, CellsWithCommasAreQuoted) {
    const std::string dir = libgraph_test::OutDir("io_file_eval_quote");
    FileEvaluation e(dir, "q");
    e.headerValueInsert({"Vector", "Plain"}, {"[1,2]", "x"});
    e.save();
    EXPECT_EQ(ReadLines(dir + "q.csv"), (std::vector<std::string>{",Vector,Plain", ",\"[1,2]\",x"}));
}

TEST(IOFileEvaluation, AppendingWithADifferentHeaderWritesANewFile) {
    // R-09: rows were appended under the old header, misaligning the columns
    const std::string dir = libgraph_test::OutDir("io_file_eval_header");
    FileEvaluation first(dir, "r");
    first.headerValueInsert({"A", "B"}, {"1", "2"});
    first.save();
    FileEvaluation same(dir, "r");
    same.headerValueInsert({"A", "B"}, {"3", "4"});
    same.save();
    EXPECT_EQ(ReadLines(dir + "r.csv"), (std::vector<std::string>{",A,B", ",1,2", ",3,4"}));
    FileEvaluation other(dir, "r");
    other.headerValueInsert({"B", "A"}, {"5", "6"});
    other.save();
    EXPECT_EQ(ReadLines(dir + "r.csv").size(), 3u);
    EXPECT_EQ(ReadLines(dir + "r_1.csv"), (std::vector<std::string>{",B,A", ",5,6"}));
}

TEST(IOFileEvaluation, InsertPositionIsPerTable) {
    // R-09: the row index of the first header in values_all was reused for the summary table
    const std::string dir = libgraph_test::OutDir("io_file_eval_summary");
    FileEvaluation e(dir, "s");
    e.headerValueInsert({"A"}, {"1"});
    e.headerValueInsert({"A"}, {"2"});
    e.headerValueInsert({"A"}, {"3"}, -1, true, true); // row 2 of "all", row 0 of "summary"
    e.save(true, true);
    EXPECT_EQ(ReadLines(dir + "s.csv"), (std::vector<std::string>{",A", ",1", ",2", ",3"}));
    EXPECT_EQ(ReadLines(dir + "s_summary.csv"), (std::vector<std::string>{",A", ",3"}));
}

TEST(IOFileEvaluation, LatexRowsAreTerminated) {
    const std::string dir = libgraph_test::OutDir("io_file_eval_latex");
    FileEvaluation e(dir, "l");
    e.headerValueInsert({"A", "B"}, {"1", "2"});
    e.to_latex_table();
    EXPECT_EQ(ReadLines(dir + "l.tex"), (std::vector<std::string>{"A & B \\\\", "1 & 2 \\\\"}));
}

// ---------------------------------------------------------------- P-50: DataIO

TEST(IODataIO, RoundTripsAndLatex) {
    const std::string dir = libgraph_test::OutDir("io_dataio");
    DataIO<double>::WriteTrivial(dir + "v.bin", {1.5, 2.5});
    std::vector<double> v;
    DataIO<double>::ReadTrivial(dir + "v.bin", v);
    EXPECT_EQ(v, (std::vector<double>{1.5, 2.5}));
    DataIO<double>::WriteTrivial(dir + "e.bin", {}); // &data[0] on an empty vector was UB
    DataIO<double>::ReadTrivial(dir + "e.bin", v);
    EXPECT_TRUE(v.empty());
    const std::vector<std::vector<int>> m{{1, 2}, {}, {3}};
    DataIO<int>::WriteTrivialMatrix(dir + "m.bin", m);
    std::vector<std::vector<int>> back{{9}};
    DataIO<int>::ReadTrivialMatrix(dir + "m.bin", back);
    EXPECT_EQ(back, m);
    std::filesystem::resize_file(dir + "m.bin", std::filesystem::file_size(dir + "m.bin") - 2);
    EXPECT_THROW(DataIO<int>::ReadTrivialMatrix(dir + "m.bin", back), std::runtime_error);
    // C5-36: declared as a member but only defined as a free function (undefined reference)
    DataIO<int>::ToLatexTable(dir + "m.tex", {{1, 2}, {3, 4}});
    EXPECT_EQ(ReadLines(dir + "m.tex"), (std::vector<std::string>{"1 & 2 \\\\", "3 & 4 \\\\"}));
}

// ---------------------------------------------------------------- P-51: statistics and argv

TEST(IOStatistics, Median) {
    std::vector<int> odd{5, 1, 4};
    EXPECT_EQ(StaticFunctionsLib::median(odd), 4); // C5-35: returned 1
    std::vector<double> even{4, 1, 3, 2};
    EXPECT_DOUBLE_EQ(StaticFunctionsLib::median(even), 2.5);
    std::vector<double> big{9, 8, 7, 6, 5, 4, 3, 2, 1, 0};
    EXPECT_DOUBLE_EQ(StaticFunctionsLib::median(big), 4.5);
    std::vector<int> empty;
    EXPECT_THROW(StaticFunctionsLib::median(empty), std::invalid_argument);
    EXPECT_EQ(StaticFunctionsLib::standard_deviation(std::vector<double>{3.0}), 0.0); // was 0/0
}

TEST(IOStatistics, KFoldCoversEveryIndexAndUsesTheSeed) {
    std::vector<std::pair<std::vector<int>, std::vector<int>>> folds;
    StaticFunctionsLib::GetkFoldIndices(4, 9, folds, 1);
    ASSERT_EQ(folds.size(), 4u);
    std::multiset<int> tested;
    for (const auto& [test, train] : folds) {
        EXPECT_EQ(test.size() + train.size(), 9u);
        EXPECT_GE(test.size(), 2u);
        EXPECT_LE(test.size(), 3u);
        tested.insert(test.begin(), test.end());
        for (const int x : test) EXPECT_EQ(std::count(train.begin(), train.end(), x), 0);
    }
    EXPECT_EQ(tested, (std::multiset<int>{0, 1, 2, 3, 4, 5, 6, 7, 8})); // C5-35: 8 of 9 were covered
    std::vector<std::pair<std::vector<int>, std::vector<int>>> other;
    StaticFunctionsLib::GetkFoldIndices(4, 9, other, 2);
    EXPECT_NE(folds[0].first, other[0].first); // the seed was ignored
}

TEST(IOStatistics, GetKFromNRejectsKAboveN) {
    std::vector<int> out{42};
    EXPECT_THROW(StaticFunctionsLib::get_k_from_n(out, 5, 3), std::invalid_argument);
    StaticFunctionsLib::get_k_from_n(out, 3, 3);
    std::sort(out.begin(), out.end());
    EXPECT_EQ(out, (std::vector<int>{0, 1, 2}));
}

TEST(IOArguments, RangesAndListsAreBoundsChecked) {
    std::vector<std::string> storage = {"prog", "--n", "1", "..", "10", "..", "3", "--x", "7"};
    std::vector<char*> argv;
    for (auto& s : storage) argv.push_back(s.data());
    std::vector<int> out;
    ArgumentRange(argv.data(), 9, 1, out);
    EXPECT_EQ(out, (std::vector<int>{1, 4, 7, 10}));
    ArgumentRange(argv.data(), 9, 7, out);
    EXPECT_EQ(out, (std::vector<int>{7}));
    // C5-37: argv[i+3] / argv[i+5] were read past argc
    EXPECT_THROW(ArgumentRange(argv.data(), 4, 1, out), std::invalid_argument);
    EXPECT_THROW(ArgumentRange(argv.data(), 6, 1, out), std::invalid_argument);
    EXPECT_THROW(ArgumentRange(argv.data(), 2, 1, out), std::invalid_argument);
    std::vector<std::string> zero_step_storage = {"prog", "--n", "1", "..", "10", "..", "0"};
    std::vector<char*> zero_step;
    for (auto& s : zero_step_storage) zero_step.push_back(s.data());
    EXPECT_THROW(ArgumentRange(zero_step.data(), 7, 1, out), std::invalid_argument);
}
