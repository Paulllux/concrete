#pragma once
// Coaxiale omwentelingslichamen, gesneden in het meridiaanhalfvlak, als exacte B-rep.
#include "vrij.h"

namespace wkern::vrij {
std::optional<BRep> meridiaan(const std::vector<Bewerking>&);
void poolnaad(BRep& b,Id vlak,algebra::Punt pool);
}
