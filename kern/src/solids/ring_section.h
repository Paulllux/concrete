#pragma once
// Ring torus cut by a skew plane through the center.
#include "solids/free.h"
#include "exact/disk.h"

namespace wkern::freeform {
// Right-handed plane basis (cosine,0,sine), (0,1,0). The torus has center 0 and axis z. The material lies below
// the plane, n.X <= 0. R and r are in input units. The integer sizes and the placement determine the geometry.
// The disks serve measurement and display.
struct RingSection {
    boundary::S R,r,cosine,sine;
    Coord large,small;
    Placement placement;
    // Direction (u,v) in the plane basis, with u²+v²=1. Radius sqrt(R²-r²+d²) + branch*d, d²=r²-R²*sine²*u².
    struct Node { int u,v,branch; };
    std::array<Node,8> knots;
};

std::optional<BRep> ring_section(const std::vector<Operation>& ops);
std::string check_ring_section(const BRep& b);
std::size_t ring_nodes(const BRep& b);
}
