// Growing a polyhedron by an ellipsoid with half axes along x, y and z (route "round"):
//
//   ["offset", [a, b, c]]
//
// With D the stretch that makes the ball of radius r into the ellipsoid E, A + E = D (D^-1 A + r B): an affine map
// distributes over a Minkowski sum (Schneider, Convex Bodies: The Brunn-Minkowski Theory, 2014, section 3.1). So the ball
// offset does all the work, between two stretches. A plane and a rational patch stay a plane and a rational patch under D
// (Piegl and Tiller, The NURBS Book, 1997, section 4.4: map the poles, keep the weights); a cylinder becomes an elliptic one
// and a sphere the ellipsoid. A curved face of A itself would no longer be a surface the ball offset knows: refused.
#include "offset/offset.h"
#include <algorithm>

namespace wkern::noffset {
using free11::P;
using rolling_ball::Hull;
using rolling_ball::Surface;
namespace {
P times(P a,P f) { return {a.x*f.x,a.y*f.y,a.z*f.z}; }
Hull stretched(const Hull& hull,P f) {
    Hull out;
    out.parts=hull.parts;
    for (P p:hull.points) out.points.push_back(times(p,f));
    out.edges=hull.edges;
    for (auto& e:out.edges) for (P& p:e.k.p) p=times(p,f);
    out.faces=hull.faces;
    const P back{1/f.x,1/f.y,1/f.z};
    for (auto& face:out.faces) {
        Surface& s=face.d;
        require(s.kind==Surface::plane,"offset by an ellipsoid: only of a body with planar faces");
        s.o=times(s.o,f);
        s.z=times(s.z,back); s.z=s.z/norm(s.z); // a normal goes with the inverse transpose
        s.x=times(s.x,f); s.x=s.x/norm(s.x);
    }
    return out;
}
}

nurbs::Solid ellipsoid_offset(const Hull& hull,P half_axes) {
    require(half_axes.x>0 && half_axes.y>0 && half_axes.z>0,"offset by an ellipsoid: half axes must be positive");
    const double r=std::max({half_axes.x,half_axes.y,half_axes.z});
    // Only the axes shorter than the longest one are stretched.
    auto grown=rolling_ball::solid(offset(stretched(hull,{r/half_axes.x,r/half_axes.y,r/half_axes.z}),r));
    grown.stretch(half_axes/r);
    return grown;
}
}
