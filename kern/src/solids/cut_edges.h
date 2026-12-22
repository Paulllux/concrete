#pragma once
// Cut edges of a free operation sequence.
#include "solids/free.h"

namespace wkern::freeform {
struct CutBound;
std::optional<BRep> cut_edge(const std::vector<Operation>& ops,bool local);
std::string check_cut_edge(const BRep& bound);
std::size_t edge_nodes(const BRep& bound);
void edge_names(const BRep& bound,Names& names);
algebra::volume::Bounds sphere_edge_flux(Coord R,Coord r,const algebra::Real& d,
    int inner,int outer,std::size_t bits);
}
