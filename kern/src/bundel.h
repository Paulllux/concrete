#pragma once
// Bundel: de sectoren van de dragers rond een ribbe.
#include "snijkaart.h"

namespace wkern::vrij::rand {
struct Sector {
    Id a,c;
    int za,zc,richting;
};

// De uitgegeven halfribbe op a volgt de boog bij richting +1.
// nullopt betekent dat alleen a en c relevant zijn voor de uitdrukking.
std::optional<std::vector<Sector>> bundel(const Model&,const std::vector<Bewerking>&,bool lokaal,
                           std::pmr::vector<int>&,Id a,Id c,const Tak&,S x,const V& p);
}
