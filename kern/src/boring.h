#pragma once
// Boringen door een blok als exacte B-rep.
#include "kern.h"

namespace wkern::vrij {
std::optional<BRep> boring(const std::vector<Bewerking>& ops);
}
