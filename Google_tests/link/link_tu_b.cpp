// Second translation unit of the two-TU link test, see link_tu_a.cpp.
#include "libGraph.h"
#include "libGraphHops.h"
#include "libGraphGED.h"

int link_tu_b() {
    GraphStruct g("b", (INDEX) 4);
    return static_cast<int>(g.nodes());
}
