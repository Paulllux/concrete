#pragma once
// Two cylinders with skew axes as an exact B-rep, with their intersection arcs.
#include "solids/radical.h"

namespace wkern::freeform {
std::optional<BRep> cross(const std::vector<Operation>& ops);
// A longitudinal edge runs from x0 to x1 on the common perpendicular; on a transverse edge x is constant.
//   P(x) = p + x u + a sqrt(A) + b sqrt(B) + h sqrt(A-B), A = R²-x², B = r²-(x-d)²
struct IntersectArc {
    algebra::Real x0,x1;
    Radical R,r,d;
    std::array<Radical,3> p,u,a,b,h;
};
std::optional<IntersectArc> intersect_arc(const BRep& bound,Id edge);
std::optional<std::array<double,3>> cross_point(const BRep& bound,Id edge,double t);
}
