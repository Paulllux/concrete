#pragma once
// Coaxial solids of revolution, cut in the meridian half-plane, as an exact B-rep.
#include "solids/free.h"

namespace wkern::freeform {
std::optional<BRep> meridian(const std::vector<Operation>&);
void pole_seam(BRep& b,Id face,algebra::Point pole);
}
