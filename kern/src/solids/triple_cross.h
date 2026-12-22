#pragma once
// Three perpendicular cylinders of equal radius through one point, as an exact B-rep.

#include "core/types.h"

namespace wkern::freeform {

std::optional<BRep> triple_crossing(const std::vector<Operation>& ops);

} // namespace wkern::freeform
