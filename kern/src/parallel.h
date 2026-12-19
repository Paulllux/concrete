#pragma once
// Twee cilinders met evenwijdige assen als exacte B-rep.
#include "kern.h"

namespace wkern::vrij {
std::optional<BRep> parallel(const std::vector<Bewerking>& ops);
}
