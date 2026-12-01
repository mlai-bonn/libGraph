# Legacy manual test harness (not part of the root build, see PLAN.md P-05).
#
# The harness is kept for reference only: it does not compile against the current API (it uses
# GraphStruct::LoadGraphsFromPath, GraphStruct::Convert, GraphClosureSP, ... which no longer exist)
# and most of its checks read data sets from hard-coded paths outside the repository. Its
# self-contained load/save checks were ported to Google_tests/tests/LegacyHarnessTests.cpp.
#
# Configuring this directory directly fails on purpose, instead of producing a target that cannot build.
cmake_minimum_required(VERSION 3.20)
project(testGraphLib LANGUAGES CXX)
message(FATAL_ERROR "executables/test is a legacy harness that does not build against the current libGraph API. "
                    "Use the GoogleTest suite instead: cmake -S <repo> -B build && ctest --test-dir build")
