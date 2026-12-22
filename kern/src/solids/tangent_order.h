#pragma once
// Cyclic order of half-edges around a node.
#include "solids/cut_chart.h"

namespace wkern::freeform::boundary {
// Three half-edges directed away from the node. Does a come before b in a clockwise turn starting from the
// reversed incoming half-edge?
bool earlier(const CutBound& bound,Id face,int sense,Id node,Id back,Id a,Id b);
}
