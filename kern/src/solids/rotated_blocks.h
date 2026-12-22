#pragma once
// Rotated blocks (polytope) as an exact B-rep, with names and check.
#include "core/types.h"
#include "inhoud.h"

namespace wkern::freeform {
// Row-major 3 by 4. The last column is the translation in input units.
std::array<algebra::volume::Bounds,12> motion(const Placement& rotate,
    Coord unit,std::size_t bits);
// Face 6*i+2*k+j is the bottom (j=0) or top side (j=1) along local axis k of operation i. The positive normal
// is always the rotated positive axis. Every node is the unique intersection of the three faces listed.
struct Polytope {
    std::vector<Operation> ops;
    std::vector<std::array<Id,3>> knots;
    std::vector<Id> provenance; // Per final face the original bounded side.
};
std::optional<BRep> rotated_block(const std::vector<Operation>& ops);
void polytope_names(const BRep& b,Names& names);
std::size_t poly_knots(const BRep& b);
std::string check_polytope(const BRep& b);
}
