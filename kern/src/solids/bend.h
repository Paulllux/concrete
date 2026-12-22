#pragma once
// Pipe bend with two straight legs and a quarter turn, and its volume.
#include "core/types.h"
#include "inhoud.h"

namespace wkern::freeform {
std::optional<BRep> bend(const std::vector<Operation>& ops);
algebra::volume::Bounds bend_volume(Point sizes,std::size_t bits);
}
