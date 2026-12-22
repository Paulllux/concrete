#pragma once
// Bundle: the sectors of the surfaces around an edge.
#include "solids/cut_chart.h"

namespace wkern::freeform::boundary {
struct Sector {
    Id a,c;
    int za,zc,direction;
};

// The half-edge issued on a follows the arc for direction +1. nullopt means that only a and c matter for the
// expression.
std::optional<std::vector<Sector>> bundle(const Model&,const std::vector<Operation>&,bool local,
                           std::pmr::vector<int>&,Id a,Id c,const Branch&,S x,const V& p);
}
