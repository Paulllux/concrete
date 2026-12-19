#pragma once
// Massameting van een B-rep: oppervlakte, zwaartepunt en traagheid met foutgrens.
#include "kern.h"

namespace wkern {
// Oppervlakte in mm². De fout bij een Breuk is de halve intervalbreedte
// vóór de laatste, eenduidig bepaalde binary64-afronding.
Breuk oppervlakte(const BRep& grens);

struct Massameting {
    Breuk inhoud, oppervlakte;
    // Eenheidsdichtheid. Zwaartepunt in mm en centrale traagheid in mm^5.
    // Deze absolute foutgrenzen omvatten ook de afronding van het resultaat.
    std::array<double,3> zwaartepunt{}, fout_zwaartepunt{};
    std::array<std::array<double,3>,3> traagheid{}, fout_traagheid{};
};
Massameting meet(const BRep& grens);
}
