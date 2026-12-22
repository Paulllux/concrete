#pragma once
// Boolean of a box and a sphere as an exact B-rep.

#include "core/types.h"

namespace wkern::freeform {
std::optional<BRep> sphere_hole(const std::vector<Operation>& ops);
}
