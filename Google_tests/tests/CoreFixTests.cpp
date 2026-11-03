// Regression tests for the Phase 1 core fixes of PLAN.md (GraphBase and the derived graph types).

#include <algorithm>
#include <random>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "libGraph.h"
#include "test_utils.h"

// ---------------------------------------------------------------- P-13: reverse label mapping

TEST(CoreLabelMapping, ReverseMappingIsInverseOfForwardMapping) {
    Labels labels{9, 5, 7, 5};
    const auto [forward, reverse] = GraphFunctions::GetLabelMappingPair(labels);
    ASSERT_EQ(forward.size(), 3);
    ASSERT_EQ(reverse.size(), 3);
    EXPECT_EQ(forward.at(5), 0);
    EXPECT_EQ(forward.at(7), 1);
    EXPECT_EQ(forward.at(9), 2);
    for (const auto& [label, id] : forward) {
        EXPECT_EQ(reverse.at(id), label);
    }
}
