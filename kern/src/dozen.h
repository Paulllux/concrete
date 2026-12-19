#pragma once
// Booleans van asrechte dozen als exacte B-rep.
#include "kern.h"

namespace wkern::vrij {
std::optional<BRep> dozen(const std::vector<Bewerking>& ops);
}
