#pragma once
// Twee cilinders waarvan de smalle door de brede steekt, als exacte B-rep.
#include "kern.h"

namespace wkern::vrij {
std::optional<BRep> doorvoer(const std::vector<Bewerking>& ops);
}
