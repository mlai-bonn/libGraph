// Shared helpers for the GoogleTest suite (not a test file: only tests/*.cpp are built).
#ifndef LIBGRAPH_TEST_UTILS_H
#define LIBGRAPH_TEST_UTILS_H

#include <cstdlib>
#include <filesystem>
#include <string>

#include <gtest/gtest.h>

namespace libgraph_test {

/// A fresh, existing output directory below ::testing::TempDir(), ending with '/'.
/// Tests write their files here instead of into the source tree.
inline std::string OutDir(const std::string& name) {
    const std::filesystem::path dir = std::filesystem::path(::testing::TempDir()) / "libGraph_tests" / name;
    std::filesystem::remove_all(dir);
    std::filesystem::create_directories(dir);
    return dir.string() + "/";
}

/// Root of the optional external graph data (e.g. RealWorld/Collaboration/CA-GrQc_component.bin),
/// by default the GraphData folder two levels above the repository. Override with LIBGRAPH_TEST_DATA.
/// Tests that need it call GTEST_SKIP() when the file is missing.
inline std::string ExternalDataDir() {
    if (const char* env = std::getenv("LIBGRAPH_TEST_DATA")) {
        return std::string(env) + "/";
    }
#ifdef LIBGRAPH_SOURCE_DIR
    return std::string(LIBGRAPH_SOURCE_DIR) + "/../../GraphData/";
#else
    return "../../GraphData/";
#endif
}

} // namespace libgraph_test

#endif //LIBGRAPH_TEST_UTILS_H
