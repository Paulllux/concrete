#pragma once
// Two cylinders with parallel axes as an exact B-rep.
#include "core/types.h"

namespace wkern::freeform {
std::optional<BRep> parallel(const std::vector<Operation>& ops);
}
