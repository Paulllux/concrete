#pragma once
// Afronden en afschuinen van aangeduide cirkelranden (ringrand, rolrand).
#include "kern.h"

namespace wkern::vrij {
std::optional<BRep> ringrand(const std::vector<Bewerking>& ops,Namen* namen);
std::optional<BRep> rolrand(const std::vector<Bewerking>& ops,Namen* namen);
}
