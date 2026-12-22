#pragma once
// Booleans of axis-aligned boxes as an exact B-rep.
#include "core/types.h"

namespace wkern::freeform {
std::optional<BRep> boxes(const std::vector<Operation>& ops);
}
