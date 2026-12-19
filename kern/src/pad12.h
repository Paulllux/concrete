#pragma once
// Vegen langs een samengesteld pad, en de sluiting van gekruiste balken.
#include "vrij11.h"

namespace wkern::pad12 {
using namespace vrij11;

Bouw sluiting(const Rij& d);
std::optional<Bouw> maak_pad(const std::string& bank,const std::string& naam);
M netmaat(const Net& net);
}
