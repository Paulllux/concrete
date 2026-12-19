#pragma once
// Omwentelingslichamen: klassering tegenover een bol, en coaxiale booleans.
#include "kern.h"

namespace wkern::vrij {
struct Geometrie;
bool op_radiaal(const Geometrie&,Id drager,Id knoop);
// -1 geheel binnen, +1 geheel buiten, 0 bij contact, snede of onbeslist.
int bolgebied(const Bewerking& b,Punt p,Maat r);
// Booleans van omwentelingslichamen met een gemeenschappelijke as.
std::optional<BRep> omwenteling(const std::vector<Bewerking>& ops);
}
