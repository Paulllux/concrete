#pragma once
// Inhoud van de doorsnede van twee dragers, en verwante integralen.

#include "../../algebra/src/inhoud.h"

namespace wkern::vrij {

// Gemeenschappelijke inhoud in µm³. De cilinders zijn tweezijdig oneindig.
// De aanroeper controleert de eindvlakken vóór gebruik van deze functies.
algebra::inhoud::Grenzen bolbol(const algebra::Drager& a, const algebra::Drager& b,
                               std::size_t bits);
algebra::inhoud::Grenzen bolcilinder(const algebra::Drager& bol, const algebra::Drager& cil,
                                    std::size_t bits);
algebra::inhoud::Grenzen cilindercilinder(const algebra::Drager& a, const algebra::Drager& b,
                                         std::size_t bits);

// Drie loodrechte cilinders met gelijke straal waarvan de assen door één punt gaan.
algebra::inhoud::Grenzen driekruising(const algebra::Geheel& r, std::size_t bits);

// Primitieven van resp. 1, sqrt(r²-x²) en r²-x², geëvalueerd tussen x0 en x1.
std::array<algebra::inhoud::Grenzen,3> schijfintegralen(
    const algebra::Geheel& r, const algebra::Reeel& x0, const algebra::Reeel& x1,
    std::size_t bits);

} // namespace wkern::vrij
