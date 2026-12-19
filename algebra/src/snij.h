#pragma once
// Exacte snijpunten van drie dragers, keerpunten van twee dragers en doorsneden bij een vaste coördinaat.
#include "punt.h"

namespace algebra {
struct Snede {
    std::vector<Punt> punten;
    // De drie vergelijkingen bepalen een positieve dimensie over C.
    // Er bestaat dan geen eindige lijst van alle complexe oplossingen.
    bool component = false;
};

// Alle verschillende reële oplossingen, inclusief enkelvoudig getelde raakpunten.
Snede snij(const Drager& a,const Drager& b,const Drager& c);
Snede keerpunten(const Drager& a,const Drager& b,Vector richting);

// Doorsnede bij vaste x, y of z. Lexicografisch op de andere assen
// (cyclische volgorde). Een taknummer is lokaal tussen wissels in die volgorde.
struct Krommepunt {
    Drager a,b;
    int as;
    Reeel t;
    std::size_t tak;
    Punt punt;
};
struct Doorsnede {
    std::vector<Krommepunt> punten;
    bool component = false; // deze projectie is niet eindig, wissel van as
};
Doorsnede doorsnede(const Drager& a,const Drager& b,int as,const Reeel& t);
int vergelijk(const Krommepunt& a,const Krommepunt& b);
} // namespace algebra
