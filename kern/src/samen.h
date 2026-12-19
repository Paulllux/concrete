#pragma once
// Samenvoegen van losse of geneste schillen.
#include "kern.h"

namespace wkern::vrij {
// Vereist bewezen losse grenzen, met de tweede binnen de eerste bij holte.
BRep voeg_schillen(BRep a,BRep b,bool holte);
std::optional<BRep> samen(const std::vector<Bewerking>& ops);
}
