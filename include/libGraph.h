//
// Created by florian on 23.01.23.
//

#ifndef TESTGRAPHLIB_LIBGRAPH_H
#define TESTGRAPHLIB_LIBGRAPH_H

// Core umbrella header: graph data structures, I/O, closures and graph algorithms.
// It needs neither Boost, OpenMP nor GEDLIB.
//  - Hops (subgraph counting):  #include "libGraphHops.h"
//  - GED (graph edit distance): #include "libGraphGED.h" (define GEDLIB for the GEDLIB wrapper)

#include "GraphDataStructures/GraphDataStructures.h"

#include "Enums.h"
#include "GraphFunctions.h"
#include "GraphStaticFunctions.h"
#include "Load.h"
#include "LoadSave.h"
#include "LoadSaveGraphDatasets.h"
#include "SimplePatterns.h"
#include "typedefs.h"

#include "io/FileEvaluation.h"
#include "io/io.h"
#include "io/StaticFunctions.h"

#include "Closures/BaseOperator.h"
#include "Closures/GraphClosures.h"

// Algorithms (without GED, see libGraphGED.h)
#include "Algorithms/algorithms.h"


#endif //TESTGRAPHLIB_LIBGRAPH_H
