#pragma once
// Invoertoets en bouw van een lichaam voor export.
#include "kern.h"

namespace wkern {

// Strikte invoer voor export. Het oudere receptformaat mag een getekend profiel
// over de as vouwen. Hier zijn profielen eenvoudige lussen met r >= 0.
void toets_invoer(const std::vector<Bewerking>& ops);
BRep bouw_voor_export(const std::vector<Bewerking>& ops);

} // namespace wkern
