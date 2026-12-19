#pragma once
// Gedraaide blokken (polytoop) als exacte B-rep, met namen en toets.
#include "kern.h"
#include "inhoud.h"

namespace wkern::vrij {
// Rijgewijs 3 bij 4. De laatste kolom is de translatie in invoereenheden.
std::array<algebra::inhoud::Grenzen,12> beweging(const Plaatsing& draai,
    Maat eenheid,std::size_t bits);
// Vlak 6*i+2*k+j is de onder- (j=0) of bovenzijde (j=1) langs lokale as k
// van bewerking i. De positieve normaal is steeds de gedraaide positieve as.
// Iedere knoop is de unieke snede van de drie vermelde vlakken.
struct Polytoop {
    std::vector<Bewerking> ops;
    std::vector<std::array<Id,3>> knopen;
    std::vector<Id> herkomst; // Per eindvlak de oorspronkelijke begrensde zijde.
};
std::optional<BRep> draaiblok(const std::vector<Bewerking>& ops);
void polytoopnamen(const BRep& b,Namen& namen);
std::size_t polyknopen(const BRep& b);
std::string toets_polytoop(const BRep& b);
}
