#pragma once
// Ring tori with radial cuts and separate rings as an exact B-rep.
#include "core/types.h"

namespace wkern::freeform {
// Radial sector cuts and provably separate ring tori.
std::optional<BRep> torus_group(const std::vector<Operation>& ops,bool local);
}
