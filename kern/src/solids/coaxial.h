#pragma once
// Solids of revolution: classification against a sphere, and coaxial booleans.
#include "core/types.h"

namespace wkern::freeform {
struct Geometry;
bool on_radial(const Geometry&,Id surface,Id node);
// -1 entirely inside, +1 entirely outside, 0 on contact, intersection or undecided.
int sphere_region(const Operation& b,Point p,Coord r);
// Booleans of solids of revolution with a common axis.
std::optional<BRep> revolution(const std::vector<Operation>& ops);
}
