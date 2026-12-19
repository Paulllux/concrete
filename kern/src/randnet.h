#pragma once
// Net per vlakkaart met gedeelde randmonsters, binnenpunten en gescheiden waaiers.
#include "kern.h"

namespace wkern::vrij {
using Monster6=std::array<double,3>;
struct Netkaart {
    Vorm vorm; // box voor een vlak, anders cyl, kegel of bol
    Monster6 p,as; // punt op vlak of centrum/basis, eenheidsnormaal of eenheidsas
    double r,h,eind; // onderstraal, hoogte en bovenstraal
    Monster6 pool; // richting vanuit bolcentrum naar punt buiten actief gebied
    bool vierkant=false;
};
// Eén kaart per BRep-vlak. Eén rij per ribbe, inclusief begin en einde.
// net.monsters bevat de gedeelde knopen en randmonsters in invoereenheden.
void randnet(const BRep& grens,const std::vector<Netkaart>& kaarten,
             const std::vector<std::vector<Id>>& rijen,Net& net,bool herstel);
// Voeg binnenpunten in in een vlakke kaart, met behoud van alle randkoorden.
void verfijn_kaart(Net& kaart,const std::vector<Monster6>& punten);
void scheid_waaiers(Net& net);
}
