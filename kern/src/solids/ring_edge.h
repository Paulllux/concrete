#pragma once
// Fillet and chamfer of selected circular edges (ring edge, roll edge).
#include "core/types.h"

namespace wkern::freeform {
std::optional<BRep> ring_edge(const std::vector<Operation>& ops,Names* names);
std::optional<BRep> roll_edge(const std::vector<Operation>& ops,Names* names);
}
