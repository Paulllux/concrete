#pragma once
// Intersection of three cylinders as an exact B-rep.
#include "core/types.h"

namespace wkern::freeform {
std::optional<BRep> triple_section(const std::vector<Operation>& ops);
}
