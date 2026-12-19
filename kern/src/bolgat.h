#pragma once
// Boolean van een doos en een bol als exacte B-rep.

#include "kern.h"

namespace wkern::vrij {
std::optional<BRep> bolgat(const std::vector<Bewerking>& ops);
}
