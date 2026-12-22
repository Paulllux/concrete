#pragma once
// The faces of a body moved parallel over a distance along their outward normals (Rossignac and Requicha 1986, 2.6: a
// standard surface moves to a surface of the same kind): shared by growing (offset_convex.cpp) and shrinking
// (shrink_convex.cpp) a convex body.
#include "offset/offset.h"
#include <array>
#include <vector>

namespace wkern::noffset {
struct ParallelFaces {
    using P=free11::P;
    using Curve=nurbs::Curve;
    const rolling_ball::Hull& r;
    const double d;                          // outward, so negative when shrinking
    double size=1;                           // largest coordinate
    std::vector<std::array<int,2>> faces_of; // per edge: face that follows it (+), face against it (-)
    double deviation=0;                      // largest measured error of a fitted edge

    ParallelFaces(const rolling_ball::Hull& hull,double distance);
    // Outward normal of face f in q; the hint chooses the direction on an axis (the apex of a face).
    P normal(int f,P q,P hint) const;
    P translate(int f,P q,P hint) const { return q+normal(f,q,hint)*d; }
    // The curve k on face f, moved along: exactly a circle or line if the image is one, otherwise fitted.
    Curve translate_curve(int f,const Curve& k);
    rolling_ball::Surface parallel(const rolling_ball::Face& v) const;
};
// A convex body shrunk by t > 0 (offset/shrink_convex.cpp). open (per face, or empty): a planar face that stays where it
// is, so that the result ends on it: the cavity of a shell below the face it opens in. Refuses with the geometric cause;
// convex tells whether the body is one of the kind this is about at all (then that cause is the one to report).
rolling_ball::Hull shrink_convex(const rolling_ball::Hull& r,double t,const std::vector<char>& open,bool& convex);
}
