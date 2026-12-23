#pragma once
// Bounding candidate patches to an oriented shell. Every patch is a smooth piece of an envelope, an end position or
// another boundary surface. The kernel finds all intersection curves between the patches, divides every parameter
// domain into regions and keeps per region what lies on the boundary of the result according to the choice function.
// Shared sides and intersection curves become shared edges; free surfaces stay parametric until the STEP writer fits
// them.
#include "sweep/sweep_body.h"

namespace wkern::body_sweep {
struct Candidate {
    Field f;                 // du x dv outward
    // Optional: the place with both derivatives. Without it the bounding takes differences of f, five calls and ten digits less.
    std::function<void(double,double,V3&,V3&,V3&)> jet;
    // Optional: the same places along a line of constant v.
    IsolineOf line;
    Surface d;               // "spline", or "plane" with c and unit normal axis outward
    int part=0;             // operand (0 or 1)
    std::vector<V2> domain; // counter-clockwise; empty is the unit square
    std::string name;       // for messages
    // Optional: the outward normal per parameter point, for a patch with a fold running through it (du x dv reverses
    // there). Every kept region then gets the sense of this normal in its interior.
    std::function<V3(double,double)> outer;
    // The patch contains an edge of regression: neighboring patches cut it there at a small angle, also where the
    // meshes do not see that. The bounding then also looks for starting points from the jumps of the choice function
    // on the patch (see sweep/trim.cpp, tangential).
    bool turn_edge=false;
    // Optional, per side of the domain: the patch and the side of it that run along the same curve, point for point and in the opposite
    // direction, within 3e-9 times the scale; {-1,-1} if that patch was left out because it lies inside the result, and for a side that is
    // one point. For a maker that knows its neighbors: coinciding sides are then not searched for, and the two sides count as one also
    // where the patches meet only to their own accuracy. All patches of a bounding give it, or none.
    std::vector<std::array<int,2>> across;
    // With across: the patches of one smooth surface have the same number here. A fold runs on from one of them into the next.
    int region=-1;
};
struct Bounding {
    std::vector<Candidate> patches;
    // +1 point lies on the boundary of the result, -1 not, 0 doubt
    std::function<int(V3,int)> choose;
    // Optional, for searching: the same answer sooner, but it may take a point inside for one on the boundary now and then. The number is
    // kept from one point to the next one near it: it says where the proof of the last -1 was found, and that is tried first. It begins as NaN.
    std::function<int(V3,int,double&)> choose_near;
    // Optional: does the patch with this number certainly lie inside the result as a whole? Then only such patches drop out beforehand; without
    // it, those that lie inside at all test points.
    std::function<bool(std::size_t)> inside;
    // Optional: a 1-Lipschitz measure that is positive where a point certainly does not lie on the boundary. A patch
    // then drops out only if that holds with margin on a dense grid.
    std::function<double(V3,int)> margin;
    bool times[2]{false,false};  // reverse the kept faces of this operand
    double scale=1;
    double grid_cell=0;               // cell size of the meshes, 0 = scale/120
};
void limit(Shell&,const Bounding&);
}
