#pragma once
// Ringtorussen met radiale sneden en losse ringen als exacte B-rep.
#include "kern.h"

namespace wkern::vrij {
// Radiale sectorsneden en aantoonbaar losse ringtorussen.
std::optional<BRep> torusgroep(const std::vector<Bewerking>& ops,bool lokaal);
}
