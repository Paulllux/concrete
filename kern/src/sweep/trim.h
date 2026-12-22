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
};
struct Bounding {
    std::vector<Candidate> patches;
    // +1 point lies on the boundary of the result, -1 not, 0 doubt
    std::function<int(V3,int)> choose;
    // Optional: a 1-Lipschitz measure that is positive where a point certainly does not lie on the boundary. A patch
    // then drops out only if that holds with margin on a dense grid.
    std::function<double(V3,int)> margin;
    bool times[2]{false,false};  // reverse the kept faces of this operand
    double scale=1;
    double grid_cell=0;               // cell size of the meshes, 0 = scale/120
};
void limit(Shell&,const Bounding&);
}
