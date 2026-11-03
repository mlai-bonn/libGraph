// Two-TU link test (PLAN.md P-03): this file and link_tu_b.cpp include every umbrella header.
// If a header defines a non-inline function or variable, linking the two objects fails with
// "multiple definition of ...".
#include "libGraph.h"
#include "libGraphHops.h"
#include "libGraphGED.h"

int link_tu_b();

int main() {
    GraphStruct g("a", (INDEX) 3);
    return (g.nodes() == 3 && link_tu_b() == 4) ? 0 : 1;
}
