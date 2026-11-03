//
// Created by florian on 31.10.23.
//

#ifndef GOOGLE_TESTS_ALGORITHMS_H
#define GOOGLE_TESTS_ALGORITHMS_H

// GED algorithms are not included here; use libGraphGED.h or Algorithms/GED/GED.h

// GeodesicCore Aglorithms
#include "GeodesicCore/CoreGrowAlgorithm.h"
#include "GeodesicCore/CoreRandomAlgorithm.h"
#include "GraphMetricApproximation/EvaluationGraphMetricApproximation.h"
#include "GraphMetricApproximation/Layering.h"
#include "Graph/GraphAlgorithms.h"
#include "Graph/SpanningTrees.h"
#include "Graph/OuterplanarSubgraph.h"
#include "Graph/OuterplanarSubgraphDFS.h"
// EXPERIMENTAL: OuterPlanarSubgraphMitchell::generate is quarantined (PLAN.md P-33)
#include "Graph/OuterplanarSubgraphMitchell.h"

#endif //GOOGLE_TESTS_ALGORITHMS_H
