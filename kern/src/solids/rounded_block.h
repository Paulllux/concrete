#pragma once
// Block fused with a sphere, as an exact B-rep.
#include "core/types.h"

namespace wkern::freeform {
std::optional<BRep> round_block(const std::vector<Operation>& ops);
std::optional<BRep> round_plate(const std::vector<Operation>& ops);
}
