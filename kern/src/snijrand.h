#pragma once
// Snijranden van een vrije bewerkingsreeks.
#include "vrij.h"

namespace wkern::vrij {
struct Snijgrens;
std::optional<BRep> snijrand(const std::vector<Bewerking>& ops,bool lokaal);
std::string toets_snijrand(const BRep& grens);
std::size_t randknopen(const BRep& grens);
void randnamen(const BRep& grens,Namen& namen);
algebra::inhoud::Grenzen bolrandflux(Maat R,Maat r,const algebra::Reeel& d,
    int binnen,int buiten,std::size_t bits);
}
