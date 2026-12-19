#pragma once
// Overname van een grens in de vrije representatie.
#include "kern.h"
#include "drager.h"

namespace wkern::vrij {
std::optional<BRep> overname(const std::vector<Bewerking>& ops);
// Dragers met as=-1 gebruiken de exacte definitie in de aanvullende lijst.
// Zonder krommen blijven de snijkrommen van de ribben leeg. Enkel voor
// lezers die de ribben zelf uit de dragers afleiden, zoals de STEP-uitvoer.
void neem_grens_over(BRep& b,const BRep& bron,
                     const std::vector<algebra::Drager>& aanvullend = {},
                     bool krommen = true);
}
