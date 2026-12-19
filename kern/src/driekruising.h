#pragma once
// Drie loodrechte cilinders met gelijke straal door één punt, als exacte B-rep.

#include "kern.h"

namespace wkern::vrij {

std::optional<BRep> driekruising(const std::vector<Bewerking>& ops);

} // namespace wkern::vrij
