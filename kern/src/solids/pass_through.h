#pragma once
// Two cylinders of which the narrow one passes through the wide one, as an exact B-rep.
#include "core/types.h"

namespace wkern::freeform {
std::optional<BRep> feedthrough(const std::vector<Operation>& ops);
}
