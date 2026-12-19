#pragma once
// Gerichte inhoud van begrensde torus- en kegelmantels uit hun randen (omwenteling::flux).
#include "torus.h"
#include <optional>

namespace omwenteling {

// Een tak in één meridiaan- en azimutkaart. Bij vaste t of s blijft f leeg.
// In de andere gevallen is s de wortel met de gegeven rang in [-1,1]
// van som f[j](t) s^j, geteld vanaf nul en zonder dubbelingen.
struct TorusRand {
    algebra::inhoud::Drie u,v;
    int sector;
    bool achter;
    Reeel t0,t1,s0,s1;
    std::vector<algebra::Poly> f;
    int rang;
    std::optional<Torus> bron;
};

struct Gericht {
    const Boog* boog;
    int richting;  // +1 van -> tot, -1 tot -> van
    // Subinterval in de stijgende boogparameter, ook bij richting -1.
    // Een ontbrekende grens gebruikt het bijbehorende uiteinde van de boog.
    std::optional<Reeel> laag = {},hoog = {};
};
using Randen = std::vector<Gericht>;

// Gerichte rand van een gebied, met het materiaal links bij buitenaanzicht.
// De torus kiest de vertegenwoordiger met hoekoppervlakte tussen 0 en 4π².
// Een expliciete correctie telt zoveel hele torussen bij de ruwe randbijdrage.
algebra::inhoud::Grenzen flux(const Torus&, const Randen&, std::size_t bits,
                               std::optional<Geheel> correctie = {});
algebra::inhoud::Grenzen flux(const Kegel&, const Randen&, std::size_t bits);

// Vrij opgegeven, gesloten gerichte lussen in een enkele kaart. De parameters
// zijn die van algebra::inhoud::flux. Gebruik deze ingang ook bij eigen trims.
algebra::inhoud::Grenzen kaartflux(const Torus&, const std::vector<algebra::inhoud::Rand>&,
                                    std::size_t bits, Vector basis = {}, bool achter = false);
algebra::inhoud::Grenzen kaartflux(const Kegel&, const std::vector<algebra::inhoud::Rand>&,
                                    std::size_t bits, Vector basis = {});

} // namespace omwenteling
