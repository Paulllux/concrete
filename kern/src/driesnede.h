#pragma once
// Doorsnede van drie cilinders als exacte B-rep.
#include "kern.h"

namespace wkern::vrij {
std::optional<BRep> driesnede(const std::vector<Bewerking>& ops);
}
