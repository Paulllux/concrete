#pragma once
// Pijpbocht met twee rechte benen en een kwartslag, en haar inhoud.
#include "kern.h"
#include "inhoud.h"

namespace wkern::vrij {
std::optional<BRep> bocht(const std::vector<Bewerking>& ops);
algebra::inhoud::Grenzen bochtinhoud(Punt maten,std::size_t bits);
}
