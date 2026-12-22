#pragma once
// Bores through a block as an exact B-rep.
#include "core/types.h"

namespace wkern::freeform {
std::optional<BRep> bore(const std::vector<Operation>& ops);
}
