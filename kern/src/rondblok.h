#pragma once
// Blok vergroeid met een bol, als exacte B-rep.
#include "kern.h"

namespace wkern::vrij {
std::optional<BRep> rondblok(const std::vector<Bewerking>& ops);
std::optional<BRep> rondplaat(const std::vector<Bewerking>& ops);
}
