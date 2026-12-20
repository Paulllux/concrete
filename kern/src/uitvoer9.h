#pragma once
// Uitvoer van het lusmodel naar net en STEP.
#include "model9.h"

namespace wkern::bew {
// Gedeelde ribben voor net en AP214. Positieve index vanaf 1,
// negatieve index voor een tegenlopend gebruik van dezelfde ribbe.
struct Boog9 { Id a,b; std::string soort; Vec c; Baan baan; };
struct Vlak9 {
    const Stuk* stuk;
    Vec c,n;
    bool positief;
    std::vector<std::vector<int>> lussen;
};
struct Huid {
    std::vector<Vec> punten;
    std::vector<Boog9> randen;
    std::vector<Vlak9> vlakken;
    explicit Huid(const Model& m);
    Net net(bool fijn=false) const;
};
void step(const Huid&,const std::string&);
std::string step_tekst(const Huid&); // dezelfde uitvoer als tekst (zonder bestand)
}
